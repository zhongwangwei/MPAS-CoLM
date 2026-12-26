# MPAS-CoLM

MPAS-CoLM 在 MPAS-Atmosphere v8.4.2 中接入了 CoLM-Desktop 的 Fortran 陆面模式。同一个大气可执行文件可以用 `config_lsm_scheme` 选择原生 **Noah-MP**（`sf_noahmp`）或在线耦合 **CoLM**（`sf_colm`）。

MPAS 提供逐时间步的近地层气象、降水和辐射。CoLM 在陆面斑块上推进土壤、积雪和植被状态，再按斑块面积汇总通量并反馈给 MPAS。海洋和海冰沿用 MPAS 的处理。

## 从哪里开始

每个算例都有独立的 `download.sh` 和 `run.sh`。下载默认保存到该算例的 `data/`。 [算例入口](examples/cases/README.md)

- [中文用户手册](docs/user-guide.zh-CN.md)覆盖依赖安装、资料下载、网格制备、初始场和边界场、双方案运行、重启、输出检查及常见问题。
- [中国区域实操](examples/cases/china120/README.md)从网格和 ERA5 输入开始，完成 12 小时配对积分和续跑。
- [中国十年独立算例](examples/cases/china10y/README.md)从公共 ARCO 下载开始，逐月制备输入，连续积分 2001–2010 年并逐月对照。
- [美国本土区域实操](examples/cases/conus120/README.md)使用 120 公里 CONUS 网格，给出数据下载、初值、侧边界、陆面制备和双方案运行命令。
- [全球实操](examples/cases/global480/README.md)使用 480 公里全球静态网格和 UCAR CFSR 样例起报，给出 30 分钟双方案短跑和续跑命令。

## 构建和运行

准备同一套 GNU Fortran、MPI、NetCDF C/Fortran、PnetCDF 及 BLAS/LAPACK 后，在仓库根目录构建：

```bash
make gfortran CORE=init_atmosphere
make gfortran CORE=atmosphere COLM=1 AUTOCLEAN=true
make -C colm mksrfdata.x mkinidata.x FF='mpif90 -fopenmp' CC=mpicc
```

编译会生成大气初值程序 `init_atmosphere_model`、双方案大气程序 `atmosphere_model`，以及 `colm/run/` 下的两个 CoLM 预处理程序。`CORE=atmosphere COLM=1` 默认按 `OPENMP=false` 编译（如需启用可传 `OPENMP=true`），`colm/Makefile` 会在 `colm/.bld/.build_flags` 中跟踪编译与 OpenMP 选项并在切换 `OPENMP` 时自动重编，避免混用构建产物；若 NetCDF 头文件不在系统默认路径，构建 `mksrfdata.x`/`mkinidata.x` 时补充 `NETCDF_INC="${NETCDFF:-$NETCDF}/include"`。初次配置依赖、保留缺省模板和重新构建的方法见[安装与编译](docs/user-guide.zh-CN.md#安装与编译)。

## 下载和制备数据

### 1. 下载网格和气象资料

先完成上面的编译并设置 `MPAS_WORK`。在仓库根目录，按所做算例执行下面对应的命令。

```bash
bash examples/cases/china120/download.sh
bash examples/cases/conus120/download.sh
bash examples/cases/global480/download.sh
```

| 输入 | 下载内容 | 算例内的默认位置 |
|---|---|---|
| MPAS 静态网格 | 区域使用 UCAR 的 120 公里 `x1.40962` 父网格，全球使用 480 公里 `x1.2562`。各归档包含静态 NetCDF 和同网格的 `graph.info`。 | `data/` 下的 `*.static.nc`、`*.graph.info` 和原始归档 |
| 区域 ERA5 | NCAR GDEX 气压层和单层 NetCDF。案例请求 2001-01-01 的 00、06、12 UTC，并准备 1 月 1 日、2 日 00 UTC 海表资料。 | `data/era5-pilot/raw/`，转换后在 `data/era5-pilot/wps/` |
| 全球 CFSR | UCAR 的 2010-10-23 00 UTC 单时次样例，解压后已是 WPS 中间格式。 | `data/CFSR:2010-10-23_00` |

算例根目录默认为 `$MPAS_WORK/cases/<case>`。如已设置 `MPAS_CASES`，则为 `$MPAS_CASES/<case>`。中国和美国可以通过 `export MPAS_DATA=/实际路径` 共用一套公开 ERA5 和父网格。公共 ERA5 短跑需 28 个归档文件，原始资料约 22.6 GB。下载器可续传，并已将大气和海表分别转换为 `ERA5:` 和 `ERA5_SST:` 文件。气压层包括 37 层的温度、风、比湿和位势。单层及静态场包括地表和海平面气压、近地气象、地表位势、陆海掩膜、积雪、四层土温和土壤水分，以及海温和海冰。 [UCAR 网格下载](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/meshes.html) · [NCAR ERA5 档案](https://gdex.ucar.edu/datasets/d633000/) · [UCAR CFSR 样例](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/real_data.html) · [完整下载清单](examples/fetch_inputs.py)

中国 ARCO 路线可直接从公共 Zarr 下载。下面的批处理按日期完成下载和转换，适用于本仓库生成的同一格式 ARCO NetCDF。起报时刻自动补齐冷启动字段。

```bash
arco=examples/cases/china10y/arco
data="$MPAS_WORK/data/china-arco"
dates=(--start 2001-01-01T00:00:00 --end 2001-01-02T00:00:00 --initial 2001-01-01T00:00:00)
python3 "$arco/fetch.py" "${dates[@]}" --output "$data/raw"
python3 "$arco/to_wps.py" "${dates[@]}" --input "$data/raw" --output "$data/wps"
ls -lh "$data/wps"
```

十年试验使用独立 case，脚本按月生成六小时边界和每日海表。下面的命令从空目录下载父网格与 ERA5，制作全部输入，分别运行两组并写出月度对照表。

```bash
example=examples/cases/china10y
bash "$example/run.sh" mesh
bash "$example/download.sh" 2001-01
bash "$example/run.sh" atmos-input 2001-01
bash "$example/run.sh" prepare
bash "$example/run.sh" land-surface
bash "$example/run.sh" land-init
bash "$example/run.sh" run
bash "$example/run.sh" compare
```

默认数据位于 `$MPAS_WORK/cases/china10y/data/`，制备后的边界和海表在 `forcing/YYYY-MM/`。完整期为 2001-01-01 00 UTC 至 2011-01-01 00 UTC，终点时刻也会准备。工作流显式将 `diagnostics` 与 `output`（`history.*`）流的 `reference_time` 固定为初始起报时间（避免自定义 `--checkpoint-days` 续跑后输出日期漂移），首次启动若在产出模型 `.nc` 文件前失败可直接重试 `run`，续跑前会在 `<scheme>.active` 锁保护下核对 MPAS 及 CoLM 各分块检查点后再归档后续输出。 [十年算例完整流程](examples/cases/china10y/README.md)

裸 MPAS 网格需要先下载 WPS 地理资料，将 `config_geog_data_path` 指向解压目录，用一个进程在 case 7 启用 `config_static_interp` 和 `config_native_gwd_static`，关闭大气垂直网格和天气场插值，制作 `mesh.static.nc`。多日或多年 CFSR 试验从 GDEX `d093000` 取六小时气压层 `pgbh06`、地面 `flxf06` 和海表场，2011 年起的对应档案为 CFSv2 `d094000`。在 WPS 转换目录链接匹配的 `Vtable` 和 GRIB 文件，将 `interval_seconds` 设为 21600、`out_format` 设为 `WPS`，执行 `ungrib.exe`。按有效时刻准备 `CFSR:`，每日海表用独立前缀。 [ERA5 下载与转换](docs/user-guide.zh-CN.md#era5-下载和转换) · [MPAS 静态场](docs/user-guide.zh-CN.md#用裸网格制备-mpas-静态场) · [CFSR 连续试验资料](docs/user-guide.zh-CN.md#cfsr-连续试验资料)

### 2. 准备 CoLM 原始地表资料

在线 CoLM 需要匹配版本的土地覆盖、LAI/SAI、植被高度、土壤、湖深和地形资料，以及运行辅助表。案例使用的目录配置为 `colm2024.nml` 和 `ERA5.nml`。前者给出原始地表资料的产品与文件名，后者在 CoLM 初始化时读入。在线逐时间步强迫由 MPAS 提供。

```bash
# tms17l 上的 CoLM 原始资料
export COLM_RAW=/shr03/CoLMrawdata
export COLM_RUNTIME=/shr03/CoLMruntime
export COLM_CATALOG="$MPAS_WORK/data/colm-catalog"
mkdir -p "$COLM_CATALOG"
catalog_source=https://raw.githubusercontent.com/zhongwangwei/CoLM-Desktop/4713abfc04cc17691e3a6777baf33d0fba85f97e/vendor/CoLM202X/run
curl -fL --retry 3 "$catalog_source/rawdata/colm2024.nml" -o "$COLM_CATALOG/colm2024.nml"
curl -fL --retry 3 "$catalog_source/forcing/ERA5.nml" -o "$COLM_CATALOG/ERA5.nml"
test -d "$COLM_RAW" && test -d "$COLM_RUNTIME"
test -s "$COLM_CATALOG/colm2024.nml" && test -s "$COLM_CATALOG/ERA5.nml"
```

其他机器可以下载同一份目录配置，将匹配版本的高分辨率资料按原目录布局解压到自己的 `COLM_RAW`，将运行表放在 `COLM_RUNTIME`。中国与美国短跑用 2001 年土地覆盖和月 LAI，全球 CFSR 样例用 2010 年资料。固定季节循环需一年的 12 个月场，逐年变化的试验要备齐各模拟年份。 [原始资料、运行表和目录配置](docs/user-guide.zh-CN.md#colm-原始资料和目录)

### 3. 制作可供模式读取的文件

下面选择中国算例。用 `conus120` 或 `global480` 可运行同一套分步命令。

```bash
case_name=china120
case_scripts="examples/cases/$case_name"
case_dir="${MPAS_CASES:-$MPAS_WORK/cases}/$case_name"
bash "$case_scripts/run.sh" mesh
bash "$case_scripts/run.sh" atmos-input
bash "$case_scripts/run.sh" land-surface
bash "$case_scripts/run.sh" land-init
```

首次在空目录开始时，也可以用 `bash "$case_scripts/run.sh" all`，按相同顺序完成下载、制备、两组积分、续跑和对比。每个算例目录内的 `README.md`、`case.json`，以及区域的 `domain.pts`，记录本例实际步骤与设置。

| 制备步骤 | 输入和处理 | 产物 |
|---|---|---|
| `mesh` | 以父静态网格裁剪区域、按积分进程数分区，并生成 CoLM 像元到 MPAS 格点的映射。全球直接栅格化。 | `mesh/mesh.static.nc`、`mesh/mesh.graph.info.part.N`、`mesh/colm.mesh.nc` |
| `atmos-input` 的 case 7 | 用静态网格和起报时刻 WPS 文件生成垂直网格并插值气象、海表和 Noah-MP 初始土壤。 | `case7/mpas.init.nc` |
| 区域 case 9 | 用 case 7 的初值网格和逐六小时大气 WPS 场制作初始时刻到结束时刻的边界。 | `case9/lbc.*.nc` |
| 区域 case 8 | 用静态网格和逐日海表 WPS 场插值海温、海冰。 | `case8/sfc_update.nc` |
| `land-surface` | `mksrfdata.x` 按陆面像元与地表原始资料聚合斑块和参数。 | `land/colm.nml`、`land/<CoLM case>/landdata/` |
| `land-init` | `mkinidata.x` 根据同一地表参数和 UTC 起报时间生成 CoLM 初始状态。 | `land/<CoLM case>/restart/const/`、`restart/YYYY-DDD-SSSSS/` |

```bash
ncdump -v xtime "$case_dir/case7/mpas.init.nc" | tail -8
# 区域算例还要检查全部侧边界和逐日海表记录
ls -lh "$case_dir/case9"/lbc.*.nc
ncdump -v xtime "$case_dir/case8/sfc_update.nc" | tail -8
ls -ld "$case_dir/land/china120"/{landdata,restart/const,restart/2001-001-00000}
```

全球 CFSR 的 30 分钟短跑只做 case 7，海温海冰沿用初值。区域案例需要同时提供三类 MPAS 输入。Noah-MP 用 MPAS 初值内的陆面状态，CoLM 另读自己的地表参数和冷启动状态。保存各步骤生成的 namelist、streams 和日志，便于记录所用源数据、时间和网格。 [大气制备](docs/user-guide.zh-CN.md#制备网格和大气输入) · [CoLM 陆面制备](docs/user-guide.zh-CN.md#生成-colm-网格和陆面初值)

## 选择陆面方案并积分

完成大气输入和 CoLM 陆面预处理后，在算例目录的 `namelist.atmosphere` 中设置：

```fortran
&physics
    config_lsm_scheme = 'sf_colm'
    config_colm_namelist = '/absolute/path/to/colm.nml'
/
```

把这两行合并到已有的 `&physics` 组。用 `mpiexec -n 4 /absolute/path/to/atmosphere_model` 启动时，算例还需要对应的 4 进程 MPAS 分区文件。切换为 `sf_noahmp` 后，大气输入可以复用，Noah-MP 无需 CoLM 的陆面文件。

在线耦合与重启约定：
- CoLM 启用多核扁平 SPMD（`FLAT_SPMD`）构建：所有 MPI 进程都参与陆面斑块计算，不再单独划分 Master/IO/Worker 角色，支持任意进程数（`N >= 1`），且与原有按分块组织的 `landdata`/`restart` 文件格式完全兼容。
- 耦合层通过 [mpas_colm_map.F90](colm/mpas_colm_map.F90) 使用分布式 rendezvous 目录与持久非阻塞点对点 MPI 通信替换全域 `MPI_Allreduce`，消除 `O(N_global)` 通信数组，为高分辨率并行扩展提供基础。
- CoLM 冬季热力学与稳定边界层已完成修复：移除雪-土界面导热系数硬下限、按液/冰比例平滑土壤导热率、将冻土过冷水曲线下限 `theta_r` 置零并在 `SoilInit` 中按平衡过冷水分配冻结层液/冰水，同时采用 Beljaars & Holtslag (1991) 稳定面层函数与 `zeta_max = 5`。
- 算例脚本（`examples/run_case.py` 及 `china10y/workflow.py`）默认采用 **FastPC**（`DEF_USE_PC = .true.`、`DEF_FAST_PC = .true.`、`DEF_PC_CROP_SPLIT = .true.`、`DEF_PC_RAD_1D = .true.`）、`DEF_RSS_SCHEME = 5`、`DEF_USE_SNICAR = .true.`、`DEF_Aerosol_Readin = .true.`、`DEF_Aerosol_Clim = .true.`，检测到 `COLM_RUNTIME/soilstate.nc` 时自动开启 `DEF_USE_SoilInit`/`DEF_USE_SnowInit`；大气侧默认开启 `config_ysu_topo_wind = 2`（Jiménez & Dudhia 2012 纯次网格方差拖曳，二进制 `Registry.xml` 默认仍为 `0`），并在 `diagnostics` 中输出积分步级 `t2m_min`/`t2m_max`。
- 大气 RRTMG 与 CoLM 共享统一 CO₂ 浓度（默认对齐 `379 ppmv`）：可通过 `config_co2_scenario`（`'fixed'` / `'historical'` / `'ssp126'` / `'ssp245'` / `'ssp370'` / `'ssp585'`）或脚本参数 `--co2-scenario` / `--colm-co2` 控制。
- 耦合层同步回写 CoLM 土壤温湿（`tslb`/`smois`/`sh2o`）与累计积雪/融雪（`acsnow`/`acsnom`）诊断。
- CoLM 在线阶段固定采用 `HEIGHT_mode = 'absolute'`（读取 MPAS 底层强迫高度），使用物理块体发射率 `1 - (1 - emg) * thermk^2`、夜间反照率保持、与近地层方案一致的 `qsfc` 回写；启用 `DEF_URBAN_RUN` 时在斑块聚合前将城市 `qref`（相对湿度）统一转为比湿并防饱和溢出，保证 MPAS `q2` 正确。
- 默认 `vanGenuchten_Mualem_SOIL_MODEL` 自动启用 `DEF_USE_VariablySaturatedFlow`（`WATER_VSF`）；`WATER_2014` 与 `WATER_VSF` 均传入 `defer_surface_ice_overflow = (patchtype == 0)` 处理冬季表层凝霜孔隙溢出。
- 河湖耦合（`GridRiverLakeFlow`）已编入并默认开启（`DEF_USE_GridRiverLakeFlow = .true.`），提供 `DEF_UnitCatchment_file` 并用 `mkinidata.x` 预置初始 `_restart_gridriver_*.nc` 即可运行单元汇流、可选洪水双向反馈（`DEF_GridRiverLake_FloodFeedback`）、水库（`DEF_Reservoir_Method`）、堤防（`DEF_USE_LEVEE`）、分汊（`DEF_USE_BIFURCATION`）、区域裁剪（`DEF_UnitCatchment_regional`）以及 `<casename>_hist_unitcat_*.nc` 河道历史与同步重启输出；日内重启会通过 `MOD_HistAccRestart.F90` 写出/恢复 `.river` 伴随文件以保证河湖历史累积量连续。若仅运行陆面柱水文，需显式设置 `DEF_USE_GridRiverLakeFlow = .false.`。
- MPAS `restart` 流包含 `coszr` 与 `swdnb` 以保持辐射耦合重启一致，且仅在重启文件写入成功后才更新 `restart_timestamp`。

## 源码入口

| 位置 | 用途 |
|---|---|
| [`src/core_atmosphere/`](src/core_atmosphere) | MPAS 大气核、原生陆面方案和耦合入口 |
| [`colm/`](colm) | CoLM Fortran 源码、预处理、网格转换和通量交换 |
| [`src/core_init_atmosphere/`](src/core_init_atmosphere) | 大气初值、海面更新和区域侧边界生成 |

ERA5、CFSR、CoLM 原始地表资料及试验输出需另行准备。源码版本来源与验证范围见 [CoLM 组件说明](colm/README.md)。上游 MPAS 项目由 NCAR 和 LANL 等机构共同开发。 [MPAS 项目主页](https://mpas-dev.github.io/) · [上游许可](LICENSE)
