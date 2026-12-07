#!/usr/bin/env python3
"""Prepare and run an independent, continuous China MPAS-CoLM experiment."""

import argparse
from datetime import datetime, timedelta
import json
from pathlib import Path
import os
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
import fetch_inputs
import run_case as mpas


SIX_HOURS = timedelta(hours=6)
DAY = timedelta(days=1)
ACTIONS = ("mesh", "download", "atmos-input", "prepare", "land-surface", "land-init",
           "run", "resume", "compare", "all")


def monthly_windows(start, stop):
    """Assign each valid UTC record to one month, including the final endpoint."""
    while start <= stop:
        next_month = (start.replace(day=1) + timedelta(days=32)).replace(day=1)
        yield start, min(stop, next_month - SIX_HOURS)
        start = next_month


def dataset_args(ctx, start, end):
    return ["--start", start.isoformat(), "--end", end.isoformat(),
            "--initial", ctx.start.isoformat()]


def raw_dir(ctx, start):
    return ctx.data / "arco" / start.strftime("%Y-%m") / "raw"


def python_tool(script, *args):
    subprocess.run([sys.executable, HERE / script, *args], check=True)


def download_month(ctx, start, end):
    python_tool("arco/fetch.py", *dataset_args(ctx, start, end),
                "--output", raw_dir(ctx, start))


def make_mesh(ctx):
    ctx.data.mkdir(parents=True, exist_ok=True)
    fetch_inputs.mesh(ctx.data, ctx.parent)
    tool = mpas.path_env("MPAS_LIMITED_AREA", ctx.work / "tools/MPAS-Limited-Area")
    if not tool.exists():
        tool.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "clone", "https://github.com/MPAS-Dev/MPAS-Limited-Area.git", tool], check=True)
    mpas.make_mesh(ctx)


def verify_record(path, date, cells):
    from netCDF4 import Dataset, chartostring

    with Dataset(mpas.require(path)) as ds:
        times = [str(t).strip() for t in chartostring(ds["xtime"][:])]
        if times != [date.strftime(mpas.STAMP)] or len(ds.dimensions["nCells"]) != cells:
            raise ValueError(f"Unexpected time or mesh in {path}")


def verify_month(directory, start, end, landmask):
    import numpy as np
    from netCDF4 import Dataset

    cells = len(landmask)
    for date in mpas.run_times(start, end, SIX_HOURS):
        lbc = directory / "case9" / f"lbc.{date.strftime(mpas.FILE_STAMP)}.nc"
        verify_record(lbc, date, cells)
        if date.hour == 0:
            surface = directory / "case8" / f"sst.{date:%Y-%m-%d}.nc"
            verify_record(surface, date, cells)
            with Dataset(surface) as ds:
                sst, ice = [np.ma.filled(ds[key][:, ~landmask], np.nan) for key in ("sst", "xice")]
                if not (np.all((sst > 240) & (sst < 335)) and np.all((ice >= 0) & (ice <= 1))):
                    raise ValueError(f"Invalid ocean SST or sea ice in {surface}")


def forcing_dir(ctx, start):
    return ctx.root / "forcing" / start.strftime("%Y-%m")


def atmosphere_month(ctx, start, end):
    import numpy as np
    from netCDF4 import Dataset

    month = start.strftime("%Y-%m")
    output = ctx.root / "forcing"
    output.mkdir(exist_ok=True)
    target = forcing_dir(ctx, start)
    with Dataset(mpas.require(ctx.static)) as ds:
        landmask = np.asarray(ds["landmask"][:]) == 1
    if target.exists():
        verify_record(ctx.initial, ctx.start, len(landmask))
        verify_month(target, start, end, landmask)
        print(f"Reusing verified monthly input {target}", flush=True)
        return

    wps = ctx.data / "arco" / month / "wps"
    python_tool("arco/to_wps.py", *dataset_args(ctx, start, end),
                "--input", raw_dir(ctx, start), "--output", wps)
    work = Path(tempfile.mkdtemp(prefix=f"{month}.pending-", dir=output))
    if start == ctx.start and not ctx.initial.is_file():
        mpas.run_atmos_stage(ctx, work / "case7", 7, start, start, wps, wps)
        verify_record(work / "case7/mpas.init.nc", start, len(landmask))
        (work / "case7").rename(ctx.initial.parent)
    verify_record(ctx.initial, ctx.start, len(landmask))

    mpas.run_atmos_stage(ctx, work / "case9", 9, start, end, wps, wps, ranks=ctx.ranks)
    last_daily = end.replace(hour=0)
    mpas.run_atmos_stage(ctx, work / "case8", 8, start, last_daily, wps, wps, ranks=ctx.ranks, daily=True)
    verify_month(work, start, end, landmask)
    work.rename(target)
    print(f"Verified and published monthly input {target}", flush=True)


def check_forcing(ctx):
    for file in mpas.atmos_files(ctx):
        mpas.require(file)


def archive_after_checkpoint(ctx, variant):
    """Keep pre-checkpoint samples and archive later output before continuing."""
    from netCDF4 import Dataset

    run = ctx.root / "run" / variant
    checkpoint = ctx.checkpoint
    with Dataset(mpas.require(ctx.static)) as ds:
        cells = len(ds.dimensions["nCells"])
    for prefix in ("restart", "diag"):
        verify_record(run / f"{prefix}.{checkpoint.strftime(mpas.FILE_STAMP)}.nc", checkpoint, cells)
    archive = Path(tempfile.mkdtemp(prefix="before-resume-", dir=run))
    pattern = re.compile(r"(?:diag|history|restart)\.(\d{4}-\d\d-\d\d_\d\d\.\d\d\.\d\d)\.nc$")
    for path in run.iterdir():
        match = pattern.fullmatch(path.name)
        later = match and datetime.strptime(match[1], mpas.FILE_STAMP) > checkpoint
        if later or path.name.startswith(("namelist.", "streams.", "log.atmosphere.")) or path.name in (
            "stdout.log", "restart_timestamp",
        ):
            path.rename(archive / path.name)
    if variant == "colm":
        state = ctx.root / "land" / ctx.land_name / "restart"
        destination = archive / "colm-restart"
        destination.mkdir()
        for path in state.iterdir():
            if re.fullmatch(r"\d{4}-\d{3}-\d{5}", path.name) and path.name > mpas.co_date(checkpoint):
                path.rename(destination / path.name)
    print(f"Preserved later output in {archive}", flush=True)


def integrate(ctx, variants, resume=False):
    check_forcing(ctx)
    if "colm" in variants:
        state = ctx.root / "land" / ctx.land_name / "restart"
        instant = ctx.checkpoint if resume else ctx.start
        if not (state / mpas.co_date(instant)).is_dir() or not (state / "const").is_dir():
            raise FileNotFoundError(f"CoLM restart is missing for {instant.isoformat()}")
    for variant in variants:
        run = ctx.root / "run" / variant
        # Hold the lock outside run/ so a concurrent wrapper cannot archive active output.
        pid_file = ctx.root / f"{variant}.active"
        with pid_file.open("x") as active:
            active.write(f"{os.uname().nodename} {os.getpid()}\n")
        try:
            if resume:
                archive_after_checkpoint(ctx, variant)
            elif run.exists():
                raise FileExistsError(f"{run} exists; use resume with a verified checkpoint")
            mpas.integrate(ctx, resume=resume, variants=(variant,), in_place=resume)
        finally:
            pid_file.unlink()


def compare(ctx):
    python_tool("compare_monthly.py", ctx.root, "--start", ctx.start.isoformat(), "--stop", ctx.stop.isoformat())


def experiment_context(parser, args):
    ctx = mpas.case_context(parser, "china10y", case_data=True)
    ctx.monthly_forcing = True
    if args.start is not None:
        ctx.start = args.start
    if args.stop is not None:
        ctx.stop = args.stop
    if ctx.stop <= ctx.start or any(
        t != t.replace(hour=0, minute=0, second=0, microsecond=0, tzinfo=None)
        for t in (ctx.start, ctx.stop)
    ):
        parser.error("Use increasing, timezone-free UTC dates at 00:00:00")
    if args.checkpoint_days is not None:
        if args.checkpoint_days < 1:
            parser.error("--checkpoint-days must be positive")
        ctx.restart_interval = f"{args.checkpoint_days}_00:00:00"
    profile = {"start": ctx.start.isoformat(), "stop": ctx.stop.isoformat(), "ranks": ctx.ranks,
               "land_ranks": ctx.land_ranks, "restart_interval": ctx.restart_interval,
               "land_case": ctx.land_name, "data_dir": str(ctx.data)}
    path = ctx.root / "experiment.json"
    if not path.exists():
        with tempfile.NamedTemporaryFile("w", dir=ctx.root) as result:
            json.dump(profile, result, indent=2)
            result.write("\n")
            result.flush()
            try:
                os.link(result.name, path)
            except FileExistsError:
                pass
    if json.loads(path.read_text()) != profile:
        parser.error(f"Settings differ from {path}; select another MPAS_CASES directory")
    return ctx


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=ACTIONS)
    parser.add_argument("month", nargs="?", help="YYYY-MM for download, atmos-input or prepare")
    parser.add_argument("--start", type=datetime.fromisoformat, help="override the case's start at UTC midnight")
    parser.add_argument("--stop", type=datetime.fromisoformat, help="override the case's stop at UTC midnight")
    parser.add_argument("--scheme", choices=("noah", "colm", "both"), default="both")
    parser.add_argument("--restart-at", type=datetime.fromisoformat, help="verified UTC checkpoint for resume")
    parser.add_argument("--checkpoint-days", type=int, help="override the 30-day checkpoint interval")
    args = parser.parse_args()
    if args.month and args.action not in ("download", "atmos-input", "prepare"):
        parser.error("Only download, atmos-input and prepare take a month")
    ctx = experiment_context(parser, args)
    windows = [(a, b) for a, b in monthly_windows(ctx.start, ctx.stop)
               if not args.month or a.strftime("%Y-%m") == args.month]
    if not windows:
        parser.error(f"Month {args.month} is outside the experiment interval")
    variants = tuple(mpas.SCHEMES) if args.scheme == "both" else (args.scheme,)
    if args.action in ("mesh", "all"):
        make_mesh(ctx)
    if args.action in ("download", "atmos-input", "prepare", "all"):
        for start, end in windows:
            print(f"UTC window {start.isoformat()} – {end.isoformat()}", flush=True)
            if args.action == "download" or (args.action in ("prepare", "all") and not forcing_dir(ctx, start).exists()):
                download_month(ctx, start, end)
            if args.action in ("atmos-input", "prepare", "all"):
                atmosphere_month(ctx, start, end)
    if args.action in ("land-surface", "all"):
        mpas.make_land_surface(ctx)
    if args.action in ("land-init", "all"):
        mpas.make_land_initial(ctx)
    if args.action in ("run", "all"):
        integrate(ctx, variants)
    if args.action == "resume":
        ctx.checkpoint = args.restart_at
        if (not ctx.checkpoint or args.scheme == "both" or ctx.checkpoint.tzinfo is not None
                or not ctx.start < ctx.checkpoint < ctx.stop or (ctx.checkpoint - ctx.start) % SIX_HOURS):
            parser.error("Resume one scheme from an interior UTC checkpoint on the six-hour grid")
        integrate(ctx, variants, resume=True)
    if args.action in ("compare", "all") and args.scheme == "both":
        compare(ctx)


if __name__ == "__main__":
    main()
