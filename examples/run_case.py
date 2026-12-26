#!/usr/bin/env python3
"""Prepare, run and check the real-data MPAS-CoLM examples."""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET


CASES = ("china120", "conus120", "global480")
STAMP = "%Y-%m-%d_%H:%M:%S"
FILE_STAMP = "%Y-%m-%d_%H.%M.%S"
LBC = "lbc.$Y-$M-$D_$h.$m.$s.nc"
RESTART = "restart.$Y-$M-$D_$h.$m.$s.nc"
SCHEMES = {"noah": "sf_noahmp", "colm": "sf_colm"}
FIELDS = ("t2m", "q2", "hfx", "lh", "skintemp", "rainc", "rainnc", "sfcrunoff", "udrunoff")
DIAG_EXTRA_FIELDS = ("t2m_min", "t2m_max")
CO2_SCENARIOS = ("fixed", "historical", "ssp126", "ssp245", "ssp370", "ssp585")
SOURCE = Path(__file__).resolve().parent.parent


def path_env(key, default=None):
    value = os.environ.get(key, default)
    if value is None:
        raise ValueError(f"Set {key} before running this step")
    return Path(value).expanduser().resolve()


def require(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise FileNotFoundError(f"Missing input or output: {path}")
    return path


def link(source, target):
    target.symlink_to(require(source).resolve())


def execute(command, directory, log):
    print(f"{directory}  $ {shlex.join(str(arg) for arg in command)}", flush=True)
    with (directory / log).open("w") as output:
        status = subprocess.run(command, cwd=directory, stdout=output, stderr=subprocess.STDOUT)
    if status.returncode:
        raise RuntimeError(f"Exit {status.returncode}. See {directory / log}")


def mpi(program, ranks, directory, log, *args):
    execute([os.environ.get("MPAS_LAUNCHER", "mpiexec"), "-n", str(ranks), require(program), *args],
            directory, log)


def run_times(start, stop, step):
    while start <= stop:
        yield start
        start += step


def fstr(value):
    return "'" + str(value).replace("'", "''") + "'"


def logical(value):
    return ".true." if value else ".false."


def namelist(groups, template=""):
    """Set each option within its own group, including options absent from defaults."""
    for group, options in groups.items():
        pattern = rf"(?im)^\s*&{group}\b[^\n]*\n(.*?)^[ \t]*/[ \t]*$"
        match = re.search(pattern, template, flags=re.S)
        body = match[1] if match else ""
        for key, value in options.items():
            body = re.sub(rf"(?im)^[ \t]*{re.escape(key)}\s*=.*\n?", "", body)
            body += f"    {key} = {value}\n"
        block = f"&{group}\n{body}/"
        template = template[:match.start()] + block + template[match.end():] if match else template + block + "\n"
    return template


def write_streams(directory, suffix, changes, template=None):
    root = ET.parse(template).getroot() if template else ET.Element("streams")
    for name, attrs in changes.items():
        stream = root.find(f"./*[@name='{name}']")
        if stream is None:
            if template:
                raise ValueError(f"No {name} stream in {template}")
            stream = ET.SubElement(root, "immutable_stream", {"name": name})
        stream.attrib.update(attrs)
    ET.indent(root)
    (directory / ("streams." + suffix)).write_text(ET.tostring(root, encoding="unicode") + "\n")


def remap_raster(parent_file, regional_file, raster_file, output_file):
    import numpy as np
    from netCDF4 import Dataset
    from scipy.spatial import cKDTree
    sys.path.insert(0, str(SOURCE / "colm"))
    from mpas_to_colm_mesh import xyz

    with Dataset(parent_file) as parent, Dataset(regional_file) as region:
        def coords(mesh):
            return xyz(np.asarray(mesh["latCell"][:]), np.asarray(mesh["lonCell"][:]))

        distance, matches = cKDTree(coords(parent)).query(coords(region))
        if np.any(distance > 1e-6) or len(np.unique(matches)) != len(matches):
            raise ValueError("Regional cell centers do not uniquely match the parent mesh")
        parent_ids = np.asarray(parent["indexToCellID"][:])
        region_ids = np.asarray(region["indexToCellID"][:])
        land = np.asarray(region["landmask"][:]) == 1
        np.testing.assert_array_equal(np.asarray(parent["landmask"][:])[matches] == 1, land)
        if not land.any():
            raise ValueError("Regional mesh has no land")

    mapping = np.zeros(parent_ids.max() + 1, dtype=np.int32)
    mapping[parent_ids[matches[land]]] = region_ids[land]
    with Dataset(raster_file) as raster, Dataset(output_file, "w", clobber=False, format="NETCDF4_CLASSIC") as output:
        ids = mapping[np.asarray(raster["elmindex"][:])]
        np.testing.assert_array_equal(np.unique(ids[ids > 0]), np.sort(region_ids[land]))
        for key, dimension in raster.dimensions.items():
            output.createDimension(key, len(dimension))
        for key, variable in raster.variables.items():
            output.createVariable(key, variable.dtype, variable.dimensions, zlib=(key == "elmindex"))[:] = (
                ids if key == "elmindex" else variable[:])


def mesh_bounds(raster, regional):
    if not regional:
        return dict(edges=-90.0, edgen=90.0, edgew=-180.0, edgee=180.0)
    import numpy as np
    from netCDF4 import Dataset
    with Dataset(raster) as ds:
        y, x = np.nonzero(ds["elmindex"][:] > 0)
        return {key: float(ds[var][index]) for key, var, index in (
            ("edges", "lat_s", y.min()), ("edgen", "lat_n", y.max()),
            ("edgew", "lon_w", x.min()), ("edgee", "lon_e", x.max()))}


def make_mesh(ctx):
    directory = ctx.root / "mesh"
    directory.mkdir()
    parent = require(ctx.data / f"{ctx.parent}.static.nc")
    graph = require(ctx.data / f"{ctx.parent}.graph.info")
    if ctx.region:
        points = SOURCE / "examples" / "cases" / ctx.case / "domain.pts"
        tool = path_env("MPAS_LIMITED_AREA", ctx.work / "tools/MPAS-Limited-Area") / "create_region"
        execute([sys.executable, require(tool), points, parent], directory, "create_region.log")
        regional_mesh = directory / f"{ctx.region}.region.nc"
        if not regional_mesh.is_file():
            regional_mesh = directory / f"{ctx.region}.static.nc"
        require(regional_mesh).rename(ctx.static)
        (directory / f"{ctx.region}.graph.info").rename(directory / "mesh.graph.info")
    else:
        link(parent, ctx.static)
        shutil.copyfile(graph, directory / "mesh.graph.info")
    if ctx.ranks > 1:
        execute([os.environ.get("GPMETIS", "gpmetis"), "mesh.graph.info", str(ctx.ranks)], directory, "gpmetis.log")
        require(ctx.partition)
    resolution = "0.125" if ctx.region else "0.25"
    parent_raster = directory / "parent.colm.nc" if ctx.region else ctx.raster
    execute([sys.executable, SOURCE / "colm/mpas_to_colm_mesh.py", parent, parent_raster,
             "--resolution", resolution], directory, "raster.log")
    if ctx.region:
        remap_raster(parent, ctx.static, parent_raster, ctx.raster)
    print(f"CoLM bounds: {mesh_bounds(ctx.raster, ctx.region)}")


def make_atmos(ctx):
    met = path_env("MPAS_MET", ctx.data / ("era5-pilot/wps" if ctx.region else "."))
    sst = path_env("MPAS_SST", met)
    surface_end = (ctx.stop + timedelta(hours=23, minutes=59)).replace(hour=0, minute=0, second=0)
    first = f"{ctx.driver}:{ctx.start:%Y-%m-%d_%H}"
    require(met / first)
    if ctx.region:
        for date in run_times(ctx.start, ctx.stop, timedelta(hours=6)):
            require(met / f"{ctx.driver}:{date:%Y-%m-%d_%H}")
        for date in run_times(ctx.start, surface_end, timedelta(days=1)):
            require(sst / f"ERA5_SST:{date:%Y-%m-%d_%H}")

    for number, end in ((7, ctx.start), (9, ctx.stop), (8, surface_end)) if ctx.region else ((7, ctx.start),):
        run_atmos_stage(ctx, ctx.root / f"case{number}", number, ctx.start, end, met, sst)
    for path in atmos_files(ctx):
        require(path)


def run_atmos_stage(ctx, directory, number, start, end, met, sst, *, ranks=1, daily=False):
    directory.mkdir()
    first = f"{ctx.driver}:{start:%Y-%m-%d_%H}"
    link(ctx.initial if number == 9 else ctx.static, directory / "input.nc")
    if number == 7:
        link(met / first, directory / first)
    if number == 9:
        for date in run_times(start, end, timedelta(hours=6)):
            name = f"{ctx.driver}:{date:%Y-%m-%d_%H}"
            link(met / name, directory / name)
    if number == 8:
        for date in run_times(start, end, timedelta(days=1)):
            name = f"ERA5_SST:{date:%Y-%m-%d_%H}"
            link(sst / name, directory / name)
    config = {
        "nhyd_model": {"config_init_case": number, "config_start_time": fstr(start.strftime(STAMP)),
                       "config_stop_time": fstr(end.strftime(STAMP)), "config_theta_adv_order": 3,
                       "config_coef_3rd_order": 0.25},
        "dimensions": {"config_nvertlevels": 55, "config_nsoillevels": 4, "config_nfglevels": 38,
                       "config_nfgsoillevels": 4},
        "data_sources": {"config_met_prefix": fstr(ctx.driver), "config_sfc_prefix": "'ERA5_SST'",
                         "config_fg_interval": 21600 if number == 9 else 86400,
                         "config_use_spechumd": logical(ctx.driver == "ERA5")},
        "vertical_grid": {"config_ztop": 30000.0, "config_nsmterrain": 1, "config_smooth_surfaces": ".true.",
                          "config_dzmin": 0.3, "config_nsm": 30, "config_tc_vertical_grid": ".true.",
                          "config_blend_bdy_terrain": logical(number == 7 and ctx.region)},
        "interpolation_control": {"config_extrap_airtemp": "'linear'"},
        "preproc_stages": {"config_static_interp": ".false.", "config_native_gwd_static": ".false.",
                           "config_vertical_grid": logical(number == 7), "config_met_interp": logical(number == 7),
                           "config_input_sst": logical(number == 8), "config_frac_seaice": ".true."},
    }
    if ranks > 1:
        link(ctx.partition, directory / ctx.partition.name)
        config["decomposition"] = {"config_block_decomp_file_prefix": "'mesh.graph.info.part.'"}
    (directory / "namelist.init_atmosphere").write_text(namelist(config))
    write_streams(directory, "init_atmosphere", {
        "input": {"type": "input", "filename_template": "input.nc", "input_interval": "initial_only"},
        "output": {"type": "output", "filename_template": "mpas.init.nc" if number == 7 else "inactive.nc",
                   "packages": "initial_conds", "output_interval": "initial_only"},
        "lbc": {"type": "output", "filename_template": LBC, "filename_interval": "output_interval",
                "packages": "lbcs", "output_interval": "06:00:00"},
        "surface": {"type": "output", "filename_template": "sst.$Y-$M-$D.nc" if daily else "sfc_update.nc",
                    "filename_interval": "output_interval" if daily else "none",
                    "packages": "sfc_update", "output_interval": "86400"},
    })
    mpi(path_env("MPAS_INIT_EXE", ctx.bin / "init_atmosphere_model"), ranks, directory, "stdout.log")


def atmos_files(ctx):
    yield ctx.initial
    if getattr(ctx, "monthly_forcing", False):
        for time in run_times(ctx.start, ctx.stop, timedelta(hours=6)):
            month = ctx.root / "forcing" / time.strftime("%Y-%m")
            yield month / "case9" / ("lbc." + time.strftime(FILE_STAMP) + ".nc")
            if time.hour == 0:
                yield month / "case8" / f"sst.{time:%Y-%m-%d}.nc"
    elif ctx.region:
        yield ctx.root / "case8/sfc_update.nc"
        for time in run_times(ctx.start, ctx.stop, timedelta(hours=6)):
            yield ctx.root / "case9" / ("lbc." + time.strftime(FILE_STAMP) + ".nc")


def land_config(ctx, output):
    catalog = path_env("COLM_CATALOG", ctx.data / "colm-catalog")
    raw = path_env("COLM_RAW")
    runtime = path_env("COLM_RUNTIME")
    for directory in (raw, runtime):
        if not directory.is_dir():
            raise FileNotFoundError(directory)
    options = {
        "DEF_CASE_NAME": fstr(ctx.land_name),
        "DEF_dir_rawdata": fstr(raw), "DEF_dir_runtime": fstr(runtime),
        "DEF_dir_output": fstr(output), "DEF_file_mesh": fstr(require(ctx.raster)),
        "DEF_rawdata_namelist": fstr(require(catalog / "colm2024.nml")),
        "DEF_forcing_namelist": fstr(require(catalog / "ERA5.nml")),
        "DEF_LC_YEAR": ctx.year, "DEF_LANDONLY": ".true.", "DEF_USE_LCT": ".false.",
        "DEF_USE_PFT": ".false.", "DEF_USE_PC": ".true.", "DEF_FAST_PC": ".true.",
        "DEF_PC_CROP_SPLIT": ".true.", "DEF_PC_RAD_1D": ".true.", "DEF_PIO_groupsize": 4,
        "DEF_RSS_SCHEME": 5, "DEF_USE_SNICAR": ".true.",
        "DEF_USE_SoilInit": ".false.", "DEF_USE_SnowInit": ".false.",
        "DEF_USE_SOILPAR_UPS_FIT": ".false.", "DEF_USE_GridRiverLakeFlow": ".false.",
        "DEF_Aerosol_Readin": ".true.", "DEF_Aerosol_Clim": ".true.", "DEF_LAI_MONTHLY": ".true.",
        "DEF_LAI_CHANGE_YEARLY": ".false.",
        "DEF_simulation_time%greenwich": ".true.", "DEF_simulation_time%timestep": float(ctx.dt),
    }
    for key, value in mesh_bounds(ctx.raster, ctx.region).items():
        options[f"DEF_domain%{key}"] = value
    for group, date in (("start", ctx.start), ("spinup", ctx.start), ("end", ctx.stop)):
        seconds = date.hour * 3600 + date.minute * 60 + date.second
        for key, value in (("year", date.year), ("month", date.month), ("day", date.day), ("sec", seconds)):
            options[f"DEF_simulation_time%{group}_{key}"] = value
    soilstate = runtime / "soilstate.nc"
    if soilstate.is_file():
        options["DEF_USE_SoilInit"] = ".true."
        options["DEF_file_SoilInit"] = fstr(soilstate)
        options["DEF_USE_SnowInit"] = ".true."
        options["DEF_file_SnowInit"] = fstr(soilstate)
    unitcatchment = getattr(ctx, "unitcatchment", None)
    if unitcatchment is not None:
        regional = getattr(ctx, "unitcatchment_regional", None)
        if regional is None:
            regional = bool(ctx.region)
        flood_feedback = bool(getattr(ctx, "flood_feedback", False))
        options["DEF_USE_GridRiverLakeFlow"] = ".true."
        options["DEF_UnitCatchment_file"] = fstr(require(Path(unitcatchment).expanduser().resolve()))
        options["DEF_UnitCatchment_regional"] = logical(regional)
        options["DEF_GridRiverLake_FloodFeedback"] = logical(flood_feedback)
        if flood_feedback:
            options["DEF_Runoff_SCHEME"] = 0
        options["DEF_HIST_FREQ"] = fstr(getattr(ctx, "river_hist_freq", "DAILY"))
        options["DEF_HIST_groupby"] = fstr(getattr(ctx, "river_hist_groupby", "MONTH"))
    return namelist({"nl_colm": options})


def co_date(date):
    return f"{date:%Y-%j}-{date.hour*3600 + date.minute*60 + date.second:05d}"


def make_land_surface(ctx):
    directory = ctx.root / "land"
    directory.mkdir()
    (directory / "colm.nml").write_text(land_config(ctx, directory))
    mpi(path_env("COLM_PREP_BIN", ctx.bin) / "mksrfdata.x", ctx.land_ranks, directory, "mksrfdata.log", "colm.nml")
    if not (directory / ctx.land_name / "landdata").is_dir():
        raise FileNotFoundError(directory / ctx.land_name / "landdata")


def make_land_initial(ctx):
    directory = ctx.root / "land"
    require(directory / "colm.nml")
    landdata = directory / ctx.land_name / "landdata"
    if not landdata.is_dir():
        raise FileNotFoundError(landdata)
    restart = directory / ctx.land_name / "restart"
    initial = restart / co_date(ctx.start)
    if initial.exists():
        raise FileExistsError(initial)
    mpi(path_env("COLM_PREP_BIN", ctx.bin) / "mkinidata.x", ctx.land_ranks, directory, "mkinidata.log", "colm.nml")
    for path in (restart / "const", initial):
        if not path.is_dir():
            raise FileNotFoundError(path)


def coupled_restart(ctx, directory):
    source = ctx.root / "land"
    output = directory / "land"
    (output / ctx.land_name / "restart").mkdir(parents=True)
    base = output / ctx.land_name
    (base / "landdata").symlink_to((source / ctx.land_name / "landdata").resolve(strict=True), target_is_directory=True)
    riverlake = source / ctx.land_name / "riverlake"
    if riverlake.is_dir():
        (base / "riverlake").symlink_to(riverlake.resolve(strict=True), target_is_directory=True)
    for key in ("const", co_date(ctx.checkpoint)):
        shutil.copytree(source / ctx.land_name / "restart" / key, base / "restart" / key)
    return namelist({"nl_colm": {"DEF_dir_output": fstr(output)}}, require(source / "colm.nml").read_text())


def integrate(ctx, resume=False, *, variants=tuple(SCHEMES), in_place=False):
    templates = path_env("MPAS_TEMPLATES", ctx.bin / "atmosphere-defaults")
    tables = path_env("MPAS_TABLES", SOURCE)
    physics_files = sorted({p for pattern in ("*TBL", "*DATA*") for p in tables.glob(pattern)})
    if not physics_files:
        raise FileNotFoundError(f"No MPAS physics tables in {tables}")
    exe = require(path_env("MPAS_ATM_EXE", ctx.bin / "atmosphere_model"))
    namelist_template = require(templates / "namelist.atmosphere")
    streams_template = require(templates / "streams.atmosphere")
    stream_lists = sorted(templates.glob("stream_list.atmosphere.*"))
    if not stream_lists:
        raise FileNotFoundError(f"No stream_list.atmosphere.* files in {templates}")
    atmos_inputs = [require(path) for path in atmos_files(ctx)]
    partition_files = (require(ctx.partition),) if ctx.ranks > 1 else ()
    start = ctx.checkpoint if resume else ctx.start
    if "colm" in variants:
        require(ctx.root / "land/colm.nml")
        if resume and not in_place:
            (ctx.root / "land" / ctx.land_name / "landdata").resolve(strict=True)
            for key in ("const", co_date(ctx.checkpoint)):
                if not (ctx.root / "land" / ctx.land_name / "restart" / key).is_dir():
                    raise FileNotFoundError(f"Missing CoLM restart directory: {key}")
    if resume and not in_place:
        for variant in variants:
            require(ctx.root / "run" / variant / ("restart." + start.strftime(FILE_STAMP) + ".nc"))

    for variant in variants:
        lsm = SCHEMES[variant]
        directory = ctx.root / ("resume" if resume and not in_place else "run") / variant
        if not in_place:
            directory.mkdir(parents=True)
            for path in (*atmos_inputs, *physics_files, *partition_files):
                link(path, directory / path.name)
        if resume and not in_place:
            name = "restart." + start.strftime(FILE_STAMP) + ".nc"
            link(ctx.root / "run" / variant / name, directory / name)
        options = {
            "nhyd_model": {"config_start_time": fstr(start.strftime(STAMP)),
                           "config_stop_time": fstr(ctx.stop.strftime(STAMP)),
                           "config_run_duration": "'none'", "config_dt": float(ctx.dt),
                           "config_len_disp": float(ctx.length)},
            "decomposition": {"config_block_decomp_file_prefix": "'mesh.graph.info.part.'"},
            "limited_area": {"config_apply_lbcs": logical(bool(ctx.region))},
            "restart": {"config_do_restart": logical(resume)},
            "physics": {"config_physics_suite": "'mesoscale_reference'", "config_pbl_interval": "'none'",
                        "config_lsm_scheme": fstr(lsm), "config_sst_update": logical(bool(ctx.region)),
                        "config_radtsw_interval": fstr(ctx.radiation_interval),
                        "config_radtlw_interval": fstr(ctx.radiation_interval),
                        "config_ysu_topo_wind": int(getattr(ctx, "ysu_topo_wind", 2)),
                        "config_co2_scenario": fstr(getattr(ctx, "co2_scenario", "fixed"))},
        }
        colm_co2 = getattr(ctx, "colm_co2", None)
        if colm_co2 is not None:
            options["physics"]["config_colm_co2"] = float(colm_co2)
        daily_surface = getattr(ctx, "monthly_forcing", False)
        if daily_surface:
            options["physics"]["config_bucket_update"] = "'none'"
        if variant == "colm":
            source = ctx.root / "land/colm.nml"
            if resume and not in_place:
                source = directory / "colm.nml"
                source.write_text(coupled_restart(ctx, directory))
            options["physics"]["config_colm_namelist"] = fstr(require(source))
        (directory / "namelist.atmosphere").write_text(namelist(options, namelist_template.read_text()))
        start_ref = ctx.start.strftime(STAMP)
        write_streams(directory, "atmosphere", {
            "input": {"filename_template": "mpas.init.nc"},
            "lbc_in": {"filename_template": LBC, "input_interval": "06:00:00" if ctx.region else "none",
                       "filename_interval": "input_interval"},
            "surface": {"filename_template": "sst.$Y-$M-$D.nc" if daily_surface else "sfc_update.nc",
                        "input_interval": "1_00:00:00" if ctx.region else "none",
                        "filename_interval": "input_interval" if daily_surface else "none"},
            "diagnostics": {"output_interval": ctx.diagnostics_interval, "reference_time": start_ref},
            "restart": {"filename_template": RESTART, "output_interval": ctx.restart_interval},
            "output": {"output_interval": ctx.history_interval, "reference_time": start_ref},
        }, template=streams_template)
        for path in stream_lists:
            shutil.copyfile(path, directory / path.name)
        field_list = directory / "stream_list.atmosphere.diagnostics"
        fields = require(field_list).read_text().split()
        field_list.write_text("\n".join(dict.fromkeys((*fields, "indexToCellID", *FIELDS, *DIAG_EXTRA_FIELDS))) + "\n")
        mpi(exe, ctx.ranks, directory, "stdout.log")
        require(directory / ("diag." + ctx.stop.strftime(FILE_STAMP) + ".nc"))


def compare(ctx):
    import numpy as np
    from netCDF4 import Dataset, chartostring

    with Dataset(ctx.static) as mesh:
        ids = np.asarray(mesh["indexToCellID"][:])
        land = np.asarray(mesh["landmask"][:]) == 1
        if ctx.region:
            land &= np.asarray(mesh["bdyMaskCell"][:]) == 0
        area = np.asarray(mesh["areaCell"][:])[land]

    name = "diag." + ctx.stop.strftime(FILE_STAMP) + ".nc"
    files = [ctx.root / "run" / variant / name for variant in SCHEMES]
    with Dataset(require(files[0])) as noah, Dataset(require(files[1])) as colm:
        for ds in (noah, colm):
            timestamps = [str(t).strip() for t in chartostring(ds["xtime"][:])]
            if timestamps[-1] != ctx.stop.strftime(STAMP):
                raise ValueError(f"Wrong diagnostic time in {ds.filepath()}: {timestamps}")
            np.testing.assert_array_equal(ds["indexToCellID"][:], ids)
        lines = ["field,units,noah_mp,colm,colm_minus_noah_mp"]
        for key in FIELDS:
            values = [np.asarray(np.ma.filled(ds[key][-1, :], np.nan))[land] for ds in (noah, colm)]
            ok = np.isfinite(values[0]) & np.isfinite(values[1])
            if not ok.any():
                raise ValueError(f"No finite paired land data for {key}")
            a, b = (np.average(v[ok], weights=area[ok]) for v in values)
            lines.append(f"{key},{noah[key].units},{a:.9g},{b:.9g},{b-a:.9g}")
            for variant, ds in zip(SCHEMES, (noah, colm)):
                resumed = ctx.root / "resume" / variant / name
                if resumed.is_file():
                    with Dataset(resumed) as check:
                        np.testing.assert_allclose(
                            check[key][-1, :], ds[key][-1, :], rtol=1e-6, atol=1e-6,
                            err_msg=f"{variant} {key} differs between the resumed and continuous runs",
                        )
    output = ctx.root / "comparison.csv"
    output.write_text("\n".join(lines) + "\n")
    print(output)


def main():
    actions = {"mesh": make_mesh, "atmos-input": make_atmos, "land-surface": make_land_surface,
               "land-init": make_land_initial, "run": integrate,
               "resume": lambda ctx: integrate(ctx, resume=True), "compare": compare}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("step", choices=actions)
    parser.add_argument("--unitcatchment", type=Path, default=None,
                        help="enable GridRiverLakeFlow using this unit-catchment NetCDF file")
    parser.add_argument("--unitcatchment-regional", action=argparse.BooleanOptionalAction, default=None,
                        help="subset unit catchments to the land domain (default: on for regional cases)")
    parser.add_argument("--flood-feedback", action="store_true",
                        help="enable two-way GridRiverLake flood feedback (sets DEF_Runoff_SCHEME = 0)")
    parser.add_argument("--river-hist-freq", default="DAILY",
                        help="river history frequency when --unitcatchment is set (default: DAILY)")
    parser.add_argument("--river-hist-groupby", default="MONTH",
                        help="river history grouping when --unitcatchment is set (default: MONTH)")
    parser.add_argument("--ysu-topo-wind", type=int, choices=(0, 1, 2), default=2,
                        help="YSU subgrid orographic wind drag option (0=off, 1=Jimenez-Dudhia 2012 full, 2=subgrid variance drag-only; default: 2)")
    parser.add_argument("--co2-scenario", choices=CO2_SCENARIOS, default="fixed",
                        help="shared atmosphere/land CO2 scenario (default: fixed)")
    parser.add_argument("--colm-co2", type=float, default=None,
                        help="fixed CO2 mole fraction for RRTMG and CoLM when --co2-scenario fixed (Registry default: 0.000379)")
    args = parser.parse_args()
    if args.flood_feedback and args.unitcatchment is None:
        parser.error("--flood-feedback requires --unitcatchment")
    if args.colm_co2 is not None and not (0.0 < args.colm_co2 < 1.0):
        parser.error("--colm-co2 must be a mole fraction in (0, 1)")
    ctx = case_context(parser, args.case)
    ctx.unitcatchment = args.unitcatchment
    ctx.unitcatchment_regional = args.unitcatchment_regional
    ctx.flood_feedback = args.flood_feedback
    ctx.river_hist_freq = args.river_hist_freq
    ctx.river_hist_groupby = args.river_hist_groupby
    ctx.ysu_topo_wind = args.ysu_topo_wind
    ctx.co2_scenario = args.co2_scenario
    ctx.colm_co2 = args.colm_co2
    if not ctx.start < ctx.checkpoint < ctx.stop:
        parser.error("The checkpoint must lie between the case start and stop times")
    actions[args.step](ctx)


def case_context(parser, case, *, case_data=False):
    profile = SOURCE / "examples" / "cases" / case / "case.json"
    ctx = argparse.Namespace(case=case, **json.loads(profile.read_text()))
    ctx.start = datetime.fromisoformat(ctx.start)
    ctx.stop = datetime.fromisoformat(ctx.stop)
    ctx.checkpoint = datetime.fromisoformat(ctx.checkpoint)
    ctx.ranks = int(os.environ.get("MPAS_RANKS", ctx.ranks))
    ctx.land_ranks = int(os.environ.get("COLM_RANKS", ctx.land_ranks))
    ctx.land_name = os.environ.get("COLM_CASE_NAME", ctx.case)
    if Path(ctx.land_name).name != ctx.land_name or ctx.land_name in ("", ".", ".."):
        parser.error("COLM_CASE_NAME must be a single directory name")
    if ctx.ranks < 1 or ctx.land_ranks < 1:
        parser.error("MPAS_RANKS and COLM_RANKS must be at least 1")
    ctx.work = path_env("MPAS_WORK")
    ctx.bin = path_env("BIN", ctx.work / "bin")
    ctx.root = path_env("MPAS_CASES", ctx.work / "cases") / ctx.case
    ctx.data = path_env("MPAS_DATA", ctx.root / "data" if case_data else ctx.work / "data/examples")
    ctx.root.mkdir(parents=True, exist_ok=True)
    ctx.static = ctx.root / "mesh/mesh.static.nc"
    ctx.raster = ctx.root / "mesh/colm.mesh.nc"
    ctx.partition = ctx.root / f"mesh/mesh.graph.info.part.{ctx.ranks}"
    ctx.initial = ctx.root / "case7/mpas.init.nc"
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    return ctx


if __name__ == "__main__":
    main()
