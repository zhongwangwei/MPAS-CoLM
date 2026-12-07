#!/usr/bin/env python3
"""Convert a six-hourly ARCO ERA5 batch to WPS v5 intermediate files for MPAS."""

import argparse
from collections import Counter
import fcntl
import struct
from itertools import chain
from pathlib import Path
from tempfile import NamedTemporaryFile

import netCDF4 as nc
import numpy as np

from schema import dates_between, raw_name, time_arguments

SURFACE = 200100.0
MISSING = -1.0e30
GRAVITY = 9.80665
ATMOSPHERE = (
    ("UU", "m s-1", "u_component_of_wind", 1.0),
    ("VV", "m s-1", "v_component_of_wind", 1.0),
    ("TT", "K", "temperature", 1.0),
    ("GHT", "m", "geopotential", 1.0 / GRAVITY),
    ("SPECHUMD", "kg kg-1", "specific_humidity", 1.0),
)
SOIL_DEPTHS = ("000007", "007028", "028100", "100289")
HEADER = struct.Struct(">24sf32s9s25s46sfiii")


def write_record(stream, data):
    length = struct.pack(">i", len(data))
    stream.write(length)
    stream.write(data)
    stream.write(length)


def values(ds, name, dimensions):
    field = ds[name]
    if "time" in field.dimensions:
        if len(ds.dimensions["time"]) != 1:
            raise ValueError(f"{name} must contain only one analysis time")
        index = field.dimensions.index("time")
        selection = [slice(None)] * field.ndim
        selection[index] = 0
        array = field[tuple(selection)]
    else:
        array = field[:]
    kept_dims = tuple(dim for dim in field.dimensions if dim != "time")
    if set(kept_dims) != set(dimensions):
        raise ValueError(f"{name} has dimensions {kept_dims}, expected {dimensions}")
    data = np.ma.filled(np.ma.asarray(array, dtype=np.float64), np.nan)
    return np.transpose(data, [kept_dims.index(dim) for dim in dimensions])


def surface(ds, name):
    return values(ds, name, ("latitude", "longitude"))


def regular_axis(ds, name):
    coord = np.array(ds[name][:], dtype=np.float64)
    if coord.ndim != 1 or len(coord) < 2 or not np.all(np.isfinite(coord)):
        raise ValueError(f"Invalid {name} axis")
    order = np.argsort(coord)
    coord = coord[order]
    if coord[1] <= coord[0] or not np.allclose(np.diff(coord), coord[1] - coord[0]):
        raise ValueError(f"{name} is not regularly spaced")
    return coord, order

def atmospheric_records(ds, initial):
    levels = np.asarray(ds["level"][:], dtype=np.float64)
    if (levels.size != 37 or np.unique(levels).size != 37 or not np.all(np.isfinite(levels)) or
            levels.min() != 1 or levels.max() != 1000):
        raise ValueError("Expected all 37 ERA5 pressure levels, in hPa")
    level_order = np.argsort(levels)[::-1]
    for field, units, name, scale in ATMOSPHERE:
        array = values(ds, name, ("level", "latitude", "longitude"))
        if not np.all(np.isfinite(array)):
            raise ValueError(f"{name} contains missing pressure-level values")
        if name == "specific_humidity":
            array = np.maximum(0.0, array)
        for index in level_order:
            yield field, units, levels[index] * 100.0, array[index] * scale
    terrain_height = surface(ds, "geopotential_at_surface") / GRAVITY
    yield "SOILHGT", "m", SURFACE, terrain_height

    # MPAS sorts the near-surface sentinel last and excludes it from vertical interpolation.
    yield "GHT", "m", SURFACE, terrain_height
    if initial:
        air_temp = surface(ds, "2m_temperature")
        yield "TT", "K", SURFACE, air_temp
        dew_point = surface(ds, "2m_dewpoint_temperature")
        humidity = 100.0 * np.exp(
            17.67 * ((dew_point - 273.15)/(dew_point - 29.65) -
                     (air_temp - 273.15)/(air_temp - 29.65))
        )
        yield "RH", "%", SURFACE, np.clip(humidity, 0.0, 100.0)
        for field, units, name, level in (
            ("UU", "m s-1", "10m_u_component_of_wind", SURFACE),
            ("VV", "m s-1", "10m_v_component_of_wind", SURFACE),
            ("PSFC", "Pa", "surface_pressure", SURFACE),
            ("PMSL", "Pa", "mean_sea_level_pressure", 201300.0),
            ("SKINTEMP", "K", "skin_temperature", SURFACE),
        ):
            yield field, units, level, surface(ds, name)
        yield "SNOW", "kg m-2", SURFACE, surface(ds, "snow_depth") * 1000.0
        for layer, depth in enumerate(SOIL_DEPTHS, 1):
            yield "ST" + depth, "K", SURFACE, surface(ds, f"soil_temperature_level_{layer}")
            yield "SM" + depth, "m3 m-3", SURFACE, surface(ds, f"volumetric_soil_water_layer_{layer}")


def surface_records(ds):
    mask = (surface(ds, "land_sea_mask") >= 0.5).astype(np.float64)
    yield "LANDSEA", "1", SURFACE, mask
    yield "SST", "K", SURFACE, surface(ds, "sea_surface_temperature")
    # ERA5 sea-ice concentrations are only defined over water.
    ice = surface(ds, "sea_ice_cover")
    yield "SEAICE", "1", SURFACE, np.where(mask == 0, ice, np.nan)


def expected_records(initial, ocean):
    if ocean:
        return Counter(("LANDSEA", "SST", "SEAICE"))
    expected = Counter({field: 37 for field, _, _, _ in ATMOSPHERE})
    expected.update(("SOILHGT", "GHT"))
    if initial:
        expected.update(("LANDSEA", "SEAICE", "TT", "RH", "UU", "VV", "PSFC", "PMSL", "SKINTEMP", "SNOW"))
        expected.update(prefix + depth for depth in SOIL_DEPTHS for prefix in ("ST", "SM"))
    return expected


def read_record(file, size, skip=False):
    marker = struct.pack(">i", size)
    if file.read(4) != marker:
        raise ValueError(f"Invalid record start, expected {size} bytes")
    if skip:
        file.seek(size, 1)
        data = None
    else:
        data = file.read(size)
    if file.read(4) != marker:
        raise ValueError(f"Invalid record end, expected {size} bytes")
    return data


def validate(path, timestamp, expected):
    fields = Counter()
    grid = None
    try:
        with path.open("rb") as file:
            size = path.stat().st_size
            while file.tell() < size:
                if read_record(file, 4) != struct.pack(">i", 5):
                    raise ValueError("Expected WPS format version 5")
                date, _, _, name, _, _, level, nx, ny, proj = HEADER.unpack(read_record(file, HEADER.size))
                if date.decode().strip() != timestamp or nx < 2 or ny < 2 or proj != 0 or not np.isfinite(level):
                    raise ValueError("Invalid WPS time, projection, dimensions or level")
                proj_info = read_record(file, 28)
                if grid is not None and grid != (nx, ny, proj_info):
                    raise ValueError("Inconsistent grid between WPS fields")
                grid = (nx, ny, proj_info)
                read_record(file, 4)
                read_record(file, nx * ny * 4, skip=True)
                fields[name.decode().strip()] += 1
        if fields != expected:
            raise ValueError(f"Missing fields: {expected - fields}; unexpected fields: {fields - expected}")
    except (OSError, struct.error, UnicodeError, OverflowError, ValueError) as error:
        raise ValueError(f"Invalid WPS file {path}: {error}. Move it aside and retry.") from error


def write_wps(path, timestamp, lat, lon, ilat, ilon, records, expected):
    with NamedTemporaryFile(prefix=f".{path.name}.", suffix=".part", dir=path.parent, delete=False) as stream:
        partial = Path(stream.name)
        try:
            for field, units, level, data in records:
                if data.shape != (len(lat), len(lon)) or not np.any(np.isfinite(data)):
                    raise ValueError(f"{field} on {level} has invalid values or dimensions")
                data = data[np.ix_(ilat, ilon)]
                data = np.where(np.isfinite(data), data, MISSING).astype(">f4")
                write_record(stream, struct.pack(">i", 5))
                write_record(stream, HEADER.pack(
                    timestamp.encode().ljust(24), 0.0, b"ERA5".ljust(32), field.encode().ljust(9),
                    units.encode().ljust(25), field.encode().ljust(46), level, len(lon), len(lat), 0,
                ))
                write_record(stream, struct.pack(
                    ">8s5f", b"SWCORNER", lat[0], lon[0], lat[1] - lat[0], lon[1] - lon[0], 6371.229,
                ))
                write_record(stream, struct.pack(">i", 0))
                write_record(stream, data.tobytes())
            stream.flush()
            validate(partial, timestamp, expected)
            partial.rename(path)
        finally:
            partial.unlink(missing_ok=True)


def convert(source, destination, date, initial):
    timestamp = date.strftime("%Y-%m-%d_%H:%M:%S")
    cold = date == initial
    outputs = [(destination / ("ERA5:" + timestamp[:13]), False)]
    if date.hour == 0 or cold:
        outputs.append((destination / ("ERA5_SST:" + timestamp[:13]), True))

    pending = []
    for path, ocean in outputs:
        expected = expected_records(cold, ocean)
        if path.exists() or path.is_symlink():
            validate(path, timestamp, expected)
        else:
            pending.append((path, ocean, expected))
    if not pending:
        return

    with nc.Dataset(source) as ds:
        time = ds["time"]
        actual = nc.num2date(np.asarray(time[...]).item(), time.units, getattr(time, "calendar", "standard"))
        if actual.strftime("%Y-%m-%d_%H:%M:%S") != timestamp:
            raise ValueError(f"Expected {timestamp} UTC in {source}, got {actual}")
        lat, ilat = regular_axis(ds, "latitude")
        lon, ilon = regular_axis(ds, "longitude")
        for path, ocean, expected in pending:
            if ocean:
                records = surface_records(ds)
            else:
                records = atmospheric_records(ds, cold)
                if cold:
                    # Initial land diagnostics also use the source land/sea mask and sea ice.
                    mask, _, ice = surface_records(ds)
                    records = chain((mask,), records, (ice,))
            write_wps(path, timestamp, lat, lon, ilat, ilon, records, expected)
            print(f"Ready {path}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    time_arguments(parser)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / ".convert.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for date in dates_between(args.start, args.end):
            convert(args.input / raw_name(date), args.output, date, args.initial)


if __name__ == "__main__":
    main()
