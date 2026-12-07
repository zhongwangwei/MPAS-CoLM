# The Common Land Model Version 202X (CoLM202X)

[![Build_CoLM202X_gnu](https://github.com/CoLM-SYSU/CoLM202X/actions/workflows/build_CoLM_gnu.yml/badge.svg)](https://github.com/CoLM-SYSU/CoLM202X/actions/workflows/build_CoLM_gnu.yml)

The Fortran sources here come from `vendor/CoLM202X` in CoLM-Desktop commit
`4713abfc04cc17691e3a6777baf33d0fba85f97e`. Its `vendor/PROVENANCE.md` records
the upstream revisions and CoLM-Desktop changes. This copy uses the
unstructured mesh, grouped MPI, and column hydrology without river routing.

From the MPAS root, build `make gfortran CORE=atmosphere COLM=1` with the
standard MPAS MPI, NetCDF and PnetCDF settings. This build also needs LAPACK and
BLAS (Accelerate is used by default on macOS). The CoLM archive and Fortran
modules are built with the same MPI compiler as MPAS. To clean this build, run
`make clean CORE=atmosphere COLM=1`.

Build the matching CoLM surface and initial-condition preprocessors with
`make -C colm mksrfdata.x mkinidata.x` using the same MPI and NetCDF
installation. The programs are written under `colm/run/`.


## Select the land surface model

In `namelist.atmosphere`, set the options in the `&physics` group.

```fortran
&physics
    config_lsm_scheme = 'sf_colm'
    config_colm_namelist = 'colm.nml'
    config_colm_co2 = 420.e-6
/
```

Use `config_lsm_scheme = 'sf_noahmp'` to select MPAS Noah-MP in the same
executable. The CoLM options apply only to `sf_colm`. Set the CO2 value as a
mole fraction (mol/mol) appropriate to the experiment.

## Prepare CoLM inputs

1. Run `python3 colm/mpas_to_colm_mesh.py MPAS_STATIC.nc colm_mesh.nc` with
   NumPy, SciPy, and netCDF4 installed. Use the MPAS static or initial file
   for the run, with its `indexToCellID` and `landmask`. The converter supports
   global spherical MPAS meshes. It assigns
   raster pixels to the closest MPAS cell center. Set `--resolution` fine
   enough to capture the cells and coastline of the experiment.
2. Set `DEF_file_mesh` in the CoLM namelist to the generated mesh and use
   the corresponding `DEF_domain`, raw-data paths, land-cover year and
   runtime parameters. Run `mksrfdata.x colm.nml` and then
   `mkinidata.x colm.nml`. Use the MPAS start time in UTC for initial soil,
   vegetation and snow state. The coupled executable reads the generated
   CoLM land surface, time-invariant and time-variable files.
3. Run MPAS with one block per MPI rank and at least three ranks for CoLM's
   grouped I/O. Use the MPAS surface-layer scheme and equal PBL and dynamics
   time steps. This build uses Gregorian whole-second timestamps. The
   CoLM precipitation, wind, humidity, temperature, radiation and pressure
   inputs come from MPAS at each step. CoLM returns area-weighted heat and
   moisture fluxes, snow, surface temperature, albedo, roughness and runoff.
   MPAS supplies its surface-layer 10 m wind and surface humidity diagnostics.

Keep routing, irrigation, BGC, land-use change, material transport, forcing
downscaling, external ozone/aerosol/satellite emissivity inputs and the
virtual WMO patch disabled in coupled mode. In particular, set
`DEF_USE_GridRiverLakeFlow = .false.` and `DEF_Aerosol_Readin = .false.`.
MPAS still runs its own ocean and sea-ice schemes.

When the MPAS restart stream writes, CoLM writes its state for the same
timestamp to its configured restart directory. Keep both files and the
original CoLM surface data together for a resumed run.

## Validation

The tms17l acceptance case used the MPAS x1.2562 mesh, CFSR atmospheric
initial conditions and CoLM raw surface data for three retained land cells.
Four MPI ranks ran 30 minutes with both schemes. With CoLM, four ranks also
resumed from the 10-minute atmosphere and land checkpoints. The six checked
surface flux and near-surface fields matched the continuous run at 30 minutes.
The case is under `/tera11/zhwei/mpas-colm-work/run/acceptance`.

CoLM soil columns are stored in the CoLM restart. MPAS's generic four-layer
soil diagnostics are not mapped to the CoLM vertical grid. The exchange
replicates global cell buffers on each rank and was tested on the coarse
mesh above.

The three-land-cell case also passed a 24-hour run and a restart at hour 12
after correcting the fixed-wetland subsurface runoff output. The hourly
land runoff fields were finite and nonnegative. Twelve surface diagnostics
and four atmospheric fields matched exactly at hour 24. Logs and the
comparison script are under
`/tera11/zhwei/mpas-colm-work/run/smoke-day-runoff-fix`.

The unmodified x1.2562 land mask has 660 land cells. The global test's
CoLM preprocessing mapped 7,012 active patches to those 660 IDs. The
24-hour Noah-MP control passed. The full CoLM run and its restart comparison
depend on the global raw-data preprocessing in
`/tera11/zhwei/mpas-colm-work/run/full-land-v1`.
