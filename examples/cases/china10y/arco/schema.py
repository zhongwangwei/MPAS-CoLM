"""Dates and field names shared by the ARCO downloader and converter."""

from argparse import ArgumentTypeError
from datetime import datetime, timedelta, timezone


PRESSURE = ("temperature", "u_component_of_wind", "v_component_of_wind", "specific_humidity", "geopotential")
TERRAIN = "geopotential_at_surface"
OCEAN = ("sea_surface_temperature", "sea_ice_cover", "land_sea_mask")
COLD_COARSE = ("surface_pressure", "mean_sea_level_pressure", "2m_temperature", "10m_u_component_of_wind",
               "10m_v_component_of_wind")
COLD_FINE = ("skin_temperature", "2m_dewpoint_temperature", "snow_depth") + tuple(
    f"{name}_{layer}" for name in ("soil_temperature_level", "volumetric_soil_water_layer")
    for layer in range(1, 5)
)


def utc_time(text):
    try:
        date = datetime.fromisoformat(text)
    except ValueError as error:
        raise ArgumentTypeError("Expected an ISO UTC time, for example 2001-01-01T00:00:00") from error
    if date.tzinfo is not None:
        date = date.astimezone(timezone.utc).replace(tzinfo=None)
    if date.hour % 6 or date.minute or date.second or date.microsecond:
        raise ArgumentTypeError("Time must be on a six-hour UTC boundary")
    return date


def time_arguments(parser):
    parser.add_argument("--start", type=utc_time, required=True, help="First UTC analysis, inclusive")
    parser.add_argument("--end", type=utc_time, required=True, help="Last UTC analysis, inclusive")
    parser.add_argument("--initial", type=utc_time, required=True, help="UTC cold start, possibly outside this batch")


def dates_between(start, end):
    if end < start:
        raise ValueError("End must not precede start")
    while start <= end:
        yield start
        start += timedelta(hours=6)


def fields_at(date, initial):
    atmos = PRESSURE + (TERRAIN,)
    if date == initial:
        atmos += COLD_COARSE + COLD_FINE
    if date.hour == 0 or date == initial:
        atmos += OCEAN
    return atmos


def raw_name(date):
    return f"era5-{date:%Y%m%d%H}.nc"
