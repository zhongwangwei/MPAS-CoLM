#!/usr/bin/env python3
"""Rasterize global MPAS land-cell IDs for CoLM UNSTRUCTURED."""

import argparse
from pathlib import Path

import numpy as np
from netCDF4 import Dataset
from scipy.spatial import cKDTree


def xyz(latitude, longitude):
    latitude, longitude = np.broadcast_arrays(latitude, longitude)
    return np.stack(
        (np.cos(latitude) * np.cos(longitude),
         np.cos(latitude) * np.sin(longitude),
         np.sin(latitude)),
        axis=-1,
    )


def rasterize(input_path, output_path, resolution):
    if not np.isfinite(resolution) or resolution <= 0:
        raise ValueError("resolution must be positive")
    nlat, nlon = round(180 / resolution), round(360 / resolution)
    if nlat < 1 or nlon < 1 or not np.isclose(nlat * resolution, 180):
        raise ValueError("resolution must divide 180 degrees")

    with Dataset(input_path) as source:
        if source.on_a_sphere.strip().upper() != "YES" or np.any(source["cellsOnEdge"][:] <= 0):
            raise ValueError("the rasterizer requires a global spherical MPAS mesh")
        fields = [source[name][:] for name in ("latCell", "lonCell", "indexToCellID", "landmask")]
    if any(np.ma.is_masked(field) for field in fields):
        raise ValueError("MPAS cell coordinates, IDs and land mask must be populated")
    latitude, longitude, ids, land = [np.asarray(field) for field in fields]
    if ids.ndim != 1 or not (latitude.shape == longitude.shape == ids.shape == land.shape):
        raise ValueError("MPAS cell fields must have matching dimensions")
    if not np.isin(land, [0, 1]).all() or not land.any():
        raise ValueError("MPAS landmask must contain at least one land cell and only use 0/1")
    if ids.min() <= 0 or ids.max() > np.iinfo(np.int32).max or np.unique(ids).size != ids.size:
        raise ValueError("MPAS cell IDs must be unique positive 32-bit integers")

    # shortcut: pixel centres approximate Voronoi edges; refine spacing for smaller cells.
    tree = cKDTree(xyz(latitude, longitude))
    raster_ids = np.where(land, ids, 0)
    lat_edges = np.linspace(-90, 90, nlat + 1)
    lon_edges = np.linspace(-180, 180, nlon + 1)
    lat_radians = np.deg2rad((lat_edges[:-1] + lat_edges[1:]) / 2)
    lon_radians = np.deg2rad((lon_edges[:-1] + lon_edges[1:]) / 2)

    output_path = Path(output_path)
    destination = Dataset(output_path, "w", clobber=False, format="NETCDF4_CLASSIC")
    try:
        with destination:
            destination.createDimension("nlat", nlat)
            destination.createDimension("nlon", nlon)
            destination.createVariable("lat_s", "f8", ("nlat",))[:] = lat_edges[:-1]
            destination.createVariable("lat_n", "f8", ("nlat",))[:] = lat_edges[1:]
            destination.createVariable("lon_w", "f8", ("nlon",))[:] = lon_edges[:-1]
            destination.createVariable("lon_e", "f8", ("nlon",))[:] = lon_edges[1:]
            mesh = destination.createVariable(
                "elmindex", "i4", ("nlat", "nlon"), zlib=True, complevel=1
            )
            covered = np.zeros(ids.size, dtype=bool)
            for start in range(0, nlat, 32):
                rows = slice(start, start + 32)
                _, nearest = tree.query(xyz(lat_radians[rows, None], lon_radians))
                mesh[rows, :] = raster_ids[nearest]
                covered[nearest] = True
            missing = ids[(land == 1) & ~covered]
            if missing.size:
                raise ValueError(f"{missing.size} land cells lack pixels. Use a finer resolution.")
    except BaseException:
        output_path.unlink()
        raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_path", help="MPAS static or initial-condition NetCDF file")
    parser.add_argument("output_path", help="new CoLM mesh NetCDF file")
    parser.add_argument("--resolution", default=0.25, type=float, help="raster spacing in degrees")
    arguments = parser.parse_args()
    rasterize(arguments.input_path, arguments.output_path, arguments.resolution)
