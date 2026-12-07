#!/usr/bin/env python3
"""Download a six-hourly China subset directly from public Google ARCO ERA5."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from functools import cache
from itertools import groupby
import fcntl
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import requests
from netCDF4 import Dataset, date2num
from numcodecs import get_codec
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from blosc_range import read_times
from schema import COLD_FINE, OCEAN, PRESSURE, dates_between, fields_at, raw_name, time_arguments


URI = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/"
COARSE = "1959-2022-1h-360x181_equiangular_with_poles_conservative.zarr"
FINE = "full_37-1h-0p25deg-chunk-1.zarr-v3"
LAT = np.arange(5, 72)
LON = np.arange(53, 155)
TIME_UNITS = "hours since 2001-01-01 00:00:00"


def http_session():
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=Retry(
        total=3, backoff_factor=1, status_forcelist=(429, 500, 502, 503, 504),
    )))
    return session


class Source:
    def __init__(self, store):
        self.url = URI + store + "/"
        with http_session() as session:
            response = session.get(self.url + ".zmetadata", timeout=(15, 180))
            response.raise_for_status()
            self.meta = response.json()["metadata"]

            self.indices = {}
            for axis, target in (("latitude", LAT), ("longitude", LON)):
                coords = self.chunk(session, axis, [0])
                nearest = np.argmin(np.abs(coords[:, None] - target[None, :]), axis=0)
                np.testing.assert_allclose(coords[nearest], target, rtol=0, atol=1e-6)
                self.indices[axis] = nearest

        units = self.attrs("time")["units"]
        if not units.startswith("hours since "):
            raise ValueError(f"Unsupported ARCO time coordinate units: {units}")
        self.epoch = datetime.fromisoformat(units.removeprefix("hours since "))

    def attrs(self, name):
        return self.meta[name + "/.zattrs"]

    def spec(self, name):
        spec = self.meta[name + "/.zarray"]
        if spec["filters"] or spec["zarr_format"] != 2:
            raise ValueError(f"Unsupported ARCO Zarr encoding: {self.url}{name}")
        return spec

    def chunk_url(self, name, spec, indices):
        key = spec.get("dimension_separator", ".").join(map(str, indices))
        return f"{self.url}{name}/{key}"

    def chunk(self, session, name, indices):
        spec = self.spec(name)
        url = self.chunk_url(name, spec, indices)
        response = session.get(url, timeout=(15, 180))
        response.raise_for_status()
        decoded = get_codec(spec["compressor"]).decode(response.content)
        return np.frombuffer(decoded, dtype=spec["dtype"]).reshape(spec["chunks"], order=spec["order"])

    @cache
    def time_chunk(self, block):
        with http_session() as session:
            return self.chunk(session, "time", [block])

    def index(self, date):
        index = int((date - self.epoch).total_seconds() // 3600)
        size, length = self.spec("time")["chunks"][0], self.spec("time")["shape"][0]
        if not 0 <= index < length:
            raise ValueError(f"{date:%Y-%m-%d %H:%M} UTC is outside {self.url} coverage")
        block, offset = divmod(index, size)
        if self.time_chunk(block)[offset] != index:
            raise ValueError(f"No ARCO record at {date:%Y-%m-%d %H:%M} UTC in {self.url}")
        return index

    def crop(self, slab, dims, ordered):
        slab = slab.transpose([dims.index(dim) for dim in ordered])
        # Slice both horizontal axes together to avoid copying the global slab.
        return slab[..., self.indices["latitude"][:, None], self.indices["longitude"][None, :]]

    @cache
    def static_field(self, name, dims, ordered):
        with http_session() as session:
            slab = self.chunk(session, name, [0] * len(dims))
        return self.crop(slab, dims, ordered)

    def load(self, name, dates):
        dims = tuple(self.attrs(name)["_ARRAY_DIMENSIONS"])
        spec = self.spec(name)
        has_time = bool(dims and dims[0] == "time")
        horizontal = dims[1:] if has_time else dims
        ordered = (("level",) if "level" in horizontal else ()) + ("latitude", "longitude")
        if set(horizontal) != set(ordered) or any(
            spec["chunks"][dims.index(dim)] != spec["shape"][dims.index(dim)] for dim in horizontal
        ):
            raise ValueError(f"Unexpected dimensions or spatial chunking for {self.url}{name}")

        units = self.attrs(name).get("units", "1")
        if not has_time:
            value = self.static_field(name, dims, ordered)
            return units, ordered, {date: value for date in dates}

        groups = defaultdict(dict)
        for date in dates:
            block, offset = divmod(self.index(date), spec["chunks"][0])
            groups[block][offset] = date
        fields = {}
        with http_session() as session:
            for block, requested in groups.items():
                indices = [block] + [0] * len(horizontal)
                if name in PRESSURE:
                    if spec["order"] != "C" or spec["compressor"].get("id") != "blosc":
                        raise ValueError(f"Unsupported pressure encoding for {self.url}{name}")
                    url = self.chunk_url(name, spec, indices)
                    slabs, _, _ = read_times(session, url, spec["chunks"], spec["dtype"], requested)
                else:
                    slabs = self.chunk(session, name, indices)
                for offset, date in requested.items():
                    fields[date] = self.crop(slabs[offset], horizontal, ordered)
        return units, ordered, fields


def validate(path, date, expected):
    try:
        with Dataset(path) as ds:
            coords_ok = np.array_equal(ds["latitude"][:], LAT) and np.array_equal(ds["longitude"][:], LON)
            levels = np.asarray(ds["level"][:])
            if not coords_ok or len(levels) != 37 or np.unique(levels).size != 37 or levels.min() != 1 or levels.max() != 1000:
                raise ValueError("Unexpected grid or pressure levels")
            time = ds["time"]
            if ds.valid_time_utc != date.isoformat() + "Z" or float(time[...]) != date2num(date, time.units):
                raise ValueError("Wrong or missing analysis time")
            for name in expected:
                variable = ds[name]
                dims = (("level",) if name in PRESSURE else ()) + ("latitude", "longitude")
                if variable.dimensions != dims:
                    raise ValueError(f"{name} has dimensions {variable.dimensions}, expected {dims}")
                finite = np.isfinite(np.ma.filled(variable[:], np.nan))
                if (not finite.all() if name in PRESSURE else not finite.any()):
                    raise ValueError(f"Missing data in {name}")
    except (OSError, RuntimeError, KeyError, AttributeError, TypeError, ValueError, IndexError) as error:
        raise ValueError(f"Invalid ARCO NetCDF {path}: {error}. Move it aside and retry.") from error


def write(path, date, levels, fields):
    with NamedTemporaryFile(prefix=f".{path.name}.", suffix=".part", dir=path.parent, delete=False) as f:
        partial = Path(f.name)
    try:
        with Dataset(partial, "w", format="NETCDF4_CLASSIC") as nc:
            nc.source = f"Google ARCO ERA5 {COARSE}; ocean and extra surface fields from {FINE}"
            nc.valid_time_utc = date.isoformat() + "Z"
            for name, vals, units in (("latitude", LAT, "degrees_north"),
                                      ("longitude", LON, "degrees_east"), ("level", levels, "hPa")):
                nc.createDimension(name, len(vals))
                coord = nc.createVariable(name, "f4", (name,))
                coord.units = units
                coord[:] = vals
            time = nc.createVariable("time", "f8")
            time.units = TIME_UNITS
            time.assignValue(date2num(date, TIME_UNITS))
            for name, (units, dims, values) in fields.items():
                var = nc.createVariable(name, "f4", dims, fill_value=np.float32(np.nan), zlib=True, complevel=2)
                var.units = units
                var[:] = values
        validate(partial, date, fields)
        partial.rename(path)
    finally:
        partial.unlink(missing_ok=True)


def fetch(start, end, initial, directory):
    coarse = fine = None
    with ThreadPoolExecutor(max_workers=6) as pool:
        for _, group in groupby(dates_between(start, end), key=lambda date: date.date()):
            requests_by_field = defaultdict(list)
            pending = {}
            for date in group:
                path = directory / raw_name(date)
                expected = fields_at(date, initial)
                if path.exists() or path.is_symlink():
                    validate(path, date, expected)
                    continue
                pending[date] = path
                for name in expected:
                    requests_by_field[name].append(date)

            if not pending:
                continue
            if coarse is None:
                coarse, fine = Source(COARSE), Source(FINE)
                with http_session() as session:
                    levels = coarse.chunk(session, "level", [0])
            jobs = {
                name: pool.submit((fine if name in OCEAN + COLD_FINE else coarse).load, name, dates)
                for name, dates in requests_by_field.items()
            }
            fields = {name: job.result() for name, job in jobs.items()}
            for date, path in pending.items():
                write(path, date, levels, {
                    name: (fields[name][0], fields[name][1], fields[name][2][date])
                    for name in fields_at(date, initial)
                })
                print(f"Ready {path}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    time_arguments(parser)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / ".fetch.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        fetch(args.start, args.end, args.initial, args.output)


if __name__ == "__main__":
    main()
