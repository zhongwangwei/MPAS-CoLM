#!/usr/bin/env python3
"""Compare paired MPAS diagnostics over the interior land cells of a regional case."""

import argparse
import csv
from datetime import datetime, timedelta, timezone
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from netCDF4 import Dataset, chartostring


INTERVAL = timedelta(hours=6)
MEANS = ("t2m", "q2", "hfx", "lh", "skintemp")
COUNTERS = ("rainc", "rainnc", "sfcrunoff", "udrunoff")
FIELDS = MEANS + COUNTERS
SCHEMES = ("noah", "colm")


def utc_time(value):
    try:
        stamp = datetime.fromisoformat(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("expected an ISO 8601 UTC date and time") from exc
    if stamp.tzinfo is not None:
        stamp = stamp.astimezone(timezone.utc).replace(tzinfo=None)
    if stamp.hour % 6 or stamp.minute or stamp.second or stamp.microsecond:
        raise argparse.ArgumentTypeError("expected one of 00, 06, 12, or 18 UTC")
    return stamp


def read_snapshot(path, stamp, ids, interior, units):
    if not path.is_file():
        raise FileNotFoundError(f"Missing diagnostic for {stamp.isoformat()} UTC: {path}")
    with Dataset(path) as ds:
        actual = [str(value).strip() for value in chartostring(ds["xtime"][:])]
        if actual != [stamp.strftime("%Y-%m-%d_%H:%M:%S")]:
            raise ValueError(f"Expected exactly one record for {stamp.isoformat()} UTC in {path}, found {actual}")
        actual_ids = ds["indexToCellID"][:]
        if actual_ids.shape != ids.shape or not np.ma.allequal(actual_ids, ids, fill_value=False):
            raise ValueError(f"Cell IDs or ordering differ from the static mesh in {path}")
        for counter in ("i_rainc", "i_rainnc"):
            if counter in ds.variables and np.any(ds[counter][0, interior] != 0):
                raise ValueError(f"Precipitation bucket is active in {path}: {counter}")
        arrays = []
        for name in FIELDS:
            var = ds[name]
            if var.dimensions != ("Time", "nCells"):
                raise ValueError(f"Expected {name}(Time, nCells) in {path}, found {var.dimensions}")
            value = np.ma.filled(np.ma.asarray(var[0, interior], dtype=np.float64), np.nan)
            if not np.isfinite(value).all():
                raise ValueError(f"Missing or non-finite interior land data for {name} in {path}")
            unit = var.getncattr("units").strip() if "units" in var.ncattrs() else ""
            if not unit or units.setdefault(name, unit) != unit:
                raise ValueError(f"Missing or inconsistent units for {name} in {path}: {unit!r}")
            arrays.append(value)
    return np.stack(arrays)


def monthly_rows(case, start, stop):
    with Dataset(case / "mesh/mesh.static.nc") as mesh:
        ids = mesh["indexToCellID"][:]
        if np.ma.getmaskarray(ids).any() or len(np.unique(ids)) != len(ids):
            raise ValueError("Missing or duplicate cell IDs in mesh/mesh.static.nc")
        interior = np.ma.filled((mesh["landmask"][:] == 1) & (mesh["bdyMaskCell"][:] == 0), False)
        area = np.ma.filled(np.ma.asarray(mesh["areaCell"][:], dtype=np.float64), np.nan)[interior]
        if area.size == 0 or not np.isfinite(area).all() or np.any(area <= 0):
            raise ValueError("The static mesh has no interior land cells or invalid interior land cell areas")

    units = {}

    def pair_at(stamp):
        filename = stamp.strftime("diag.%Y-%m-%d_%H.%M.%S.nc")
        return np.stack([read_snapshot(case / "run" / model / filename, stamp, ids, interior, units)
                         for model in SCHEMES])

    stamp = start
    current = pair_at(stamp)
    if units["rainc"] != units["rainnc"]:
        raise ValueError("Convective and resolved precipitation must have the same units")
    while stamp < stop:
        month_start = stamp
        next_month = (stamp.replace(day=28) + timedelta(days=4)).replace(day=1, hour=0)
        month_stop = min(next_month, stop)
        first = current
        sample_sum = np.zeros((len(SCHEMES), len(MEANS)))
        samples = 0
        while stamp < month_stop:
            # A month-end snapshot is the next month's first mean sample.
            sample_sum += np.average(current[:, :len(MEANS), :], weights=area, axis=-1)
            stamp += INTERVAL
            following = pair_at(stamp)
            decreases = np.any(following[:, len(MEANS):, :] < current[:, len(MEANS):, :], axis=-1)
            if decreases.any():
                model, field = next(zip(*np.nonzero(decreases)))
                raise ValueError(f"Accumulated {COUNTERS[field]} decreased for {SCHEMES[model]} at "
                                 f"{stamp.isoformat()} UTC. Check bucket and restart settings.")
            current = following
            samples += 1

        accumulation = np.average((current - first)[:, len(MEANS):, :], weights=area, axis=-1)
        prefix = (month_start.strftime("%Y-%m"), month_start.isoformat(), month_stop.isoformat(), samples)
        fields = MEANS + ("precipitation", "sfcrunoff", "udrunoff")
        values = np.column_stack((sample_sum / samples, accumulation[:, :2].sum(axis=1), accumulation[:, 2:]))
        for name, (noah, colm) in zip(fields, values.T):
            unit = units["rainc" if name == "precipitation" else name]
            yield (*prefix, name, unit, noah, colm, colm - noah)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dir", type=Path)
    parser.add_argument("--start", type=utc_time, required=True)
    parser.add_argument("--stop", type=utc_time, required=True)
    args = parser.parse_args()
    if args.stop <= args.start:
        parser.error("--stop must follow --start")
    output = args.case_dir / "comparison-monthly.csv"
    temporary = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=args.case_dir,
                                prefix=f".{output.name}.", delete=False) as stream:
            temporary = Path(stream.name)
            writer = csv.writer(stream)
            writer.writerow(("month", "start_utc", "stop_utc", "samples", "field", "units",
                             "noah_mp", "colm", "colm_minus_noah_mp"))
            for row in monthly_rows(args.case_dir, args.start, args.stop):
                writer.writerow((*row[:-3], *(f"{value:.10g}" for value in row[-3:])))
        temporary.replace(output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    print(output)


if __name__ == "__main__":
    main()
