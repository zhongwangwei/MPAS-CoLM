#!/usr/bin/env python3
"""Download the public real-data inputs for the short MPAS-CoLM examples."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile


UCAR = "https://www2.mmm.ucar.edu/projects/mpas"
GDEX = "https://data.gdex.ucar.edu"
PRES = ("129_z.ll025sc", "133_q.ll025sc", "130_t.ll025sc", "131_u.ll025uv", "132_v.ll025uv")
SURFACE = ("034_sstk", "235_skt", "039_swvl1", "040_swvl2", "041_swvl3", "042_swvl4",
           "139_stl1", "170_stl2", "183_stl3", "236_stl4", "031_ci", "167_2t", "168_2d",
           "165_10u", "166_10v", "033_rsn", "141_sd", "151_msl")


def download(url, target):
    if target.is_file() and target.stat().st_size:
        return
    print(url, flush=True)
    partial = target.with_name(target.name + ".part")
    subprocess.run(["curl", "-fL", "--retry", "3", "--continue-at", "-", "-o", partial, url], check=True)
    partial.replace(target)


def extract(url, directory, names):
    archive = directory / url.rsplit("/", 1)[1]
    download(url, archive)
    with tarfile.open(archive) as tar:
        for output, names_to_match in names.items():
            target = directory / output
            if target.is_file() and target.stat().st_size:
                continue
            matches = [m for m in tar.getmembers() if m.isfile() and Path(m.name).name in names_to_match]
            if len(matches) != 1:
                raise ValueError(f"Expected one member for {output} in {archive}. Found {[m.name for m in matches]}")
            partial = target.with_name(target.name + ".part")
            with tar.extractfile(matches[0]) as source, partial.open("wb") as dest:
                shutil.copyfileobj(source, dest)
            partial.replace(target)


def mesh(directory, name):
    extract(f"{UCAR}/atmosphere_meshes/{name}_static.tar.gz", directory, {
        f"{name}.static.nc": {f"{name}.static.nc"},
        f"{name}.graph.info": {f"{name}.graph.info", "graph.info"},
    })


def era5_files():
    for field in PRES:
        yield f"d633000/e5.oper.an.pl/200101/e5.oper.an.pl.128_{field}.2001010100_2001010123.nc"
    for field in SURFACE:
        yield f"d633000/e5.oper.an.sfc/200101/e5.oper.an.sfc.128_{field}.ll025sc.2001010100_2001013123.nc"
    for start, end in (("00", "05"), ("06", "11"), ("12", "17")):
        yield f"d633006/e5.oper.an.ml/200101/e5.oper.an.ml.128_134_sp.regn320sc.20010101{start}_20010101{end}.nc"
    yield "d633000/e5.oper.invariant/197901/e5.oper.invariant.128_172_lsm.ll025sc.1979010100_1979010100.nc"
    yield "d633006/e5.oper.invariant/e5.oper.invariant.128_129_z.regn320sc.2016010100_2016010100.nc"


def convert_era5(directory, converter):
    raw = directory / "era5-pilot/raw"
    out = directory / "era5-pilot/wps"
    for path in (raw, out):
        path.mkdir(parents=True, exist_ok=True)
    if not converter.is_file():
        raise FileNotFoundError(f"Missing NCAR converter: {converter}")
    for path in era5_files():
        download(f"{GDEX}/{path}", raw / Path(path).name)
    met = [f"ERA5:2001-01-01_{hour}" for hour in ("00", "06", "12")]
    ocean = ["ERA5:2001-01-01_00", "ERA5:2001-01-02_00"]
    command = [sys.executable, converter, "--isobaric", "--path", raw]
    for names, options, prefix in (
        (met, ["2001-01-01_00", "2001-01-01_12", "6"], "ERA5"),
        (ocean, ["--variables", "LANDSEA,SST,SEAICE", "2001-01-01_00", "2001-01-02_00", "24"], "ERA5_SST"),
    ):
        targets = [out / name.replace("ERA5:", prefix + ":", 1) for name in names]
        if all(p.is_file() and p.stat().st_size for p in targets):
            continue
        # Convert in separate directories to keep SKINTEMP out of case 8.
        stage = out.parent / prefix
        stage.mkdir(exist_ok=True)
        subprocess.run([*command, *options], cwd=stage, check=True)
        for name, target in zip(names, targets):
            if (stage / name).stat().st_size == 0:
                raise ValueError(f"Empty intermediate file: {stage / name}")
            (stage / name).replace(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", choices=("mesh120", "regional-era5", "global-cfsr"))
    args = parser.parse_args()
    work = Path(os.environ["MPAS_WORK"]).expanduser().resolve()
    data = Path(os.environ.get("MPAS_DATA", work / "data/examples")).expanduser().resolve()
    data.mkdir(parents=True, exist_ok=True)
    if args.source == "global-cfsr":
        mesh(data, "x1.2562")
        field = "CFSR:2010-10-23_00"
        extract(f"{UCAR}/real/cfsr.2010102300.tar.gz", data, {field: {field}})
    else:
        mesh(data, "x1.40962")
        if args.source == "regional-era5":
            repo = Path(os.environ.get("ERA5_TO_INT", work / "tools/era5_to_int")).expanduser().resolve()
            convert_era5(data, repo / "era5_to_int.py")


if __name__ == "__main__":
    main()
