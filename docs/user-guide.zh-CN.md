# MPAS-CoLM 中文用户手册

本手册面向从真实气象资料起报的 MPAS-Atmosphere v8.4.2 试验。用编译了 `COLM=1` 的同一程序，可以分别跑 `sf_noahmp` 和 `sf_colm`。下文给出中国区域、美国本土和全球三个例子，分别标明已验证范围。

## 全流程

1. 安装 GNU Fortran、MPI 和 NetCDF 等依赖，编译大气初始化、大气积分和 CoLM 陆面预处理程序。
2. 确定 MPAS 静态网格和陆海掩膜，下载大气资料以及与 CoLM 配置匹配的原始地表资料。
3. 做大气初值。区域试验另做侧边界。若要随时间更新海温和海冰，再做海表更新文件。
4. 用同一 MPAS 网格生成 CoLM 像元映射，依次生成陆面斑块、参数和冷启动状态。
5. 建立两个独立的运行目录，使用相同的大气输入分别积分。保存检查点，按相同时间和空间范围比较结果。

**两个 namelist 都有效。** `namelist.atmosphere` 管理大气时钟、步长、陆面方案和输入输出。CoLM 的 `colm.nml` 管理陆面数据路径、土地覆盖年份和陆面选项，预处理程序与在线耦合都要读它。在线时 CoLM 每步从 MPAS 接收气象强迫。ERA5、CFSR 等再分析资料用于 MPAS 初值、侧边界和海表条件。

## 安装与编译

### 依赖与目录

在 Linux 或集群环境准备 Git、GNU Make、C 编译器、GNU Fortran、MPI（已用 MPICH 验证）、NetCDF C、NetCDF Fortran、PnetCDF、BLAS 和 LAPACK。NetCDF 需要能读 CoLM 使用的 NetCDF4 文件。MPI 包装器、Fortran 模块和库应来自兼容的工具链。静态网格裁剪用 Python、NumPy、SciPy、netCDF4 和 MPAS-Limited-Area，MPI 图分区用 METIS 的 `gpmetis`。WPS 的 `ungrib.exe` 只在采用 GRIB 转换路线时使用。优先使用集群模块或管理员提供的依赖安装前缀。 [MPAS 依赖与构建文档](https://www2.mmm.ucar.edu/projects/mpas/site/documentation/users_guide/building_mpas.html)

以下是 Bash 示例。将 `/work/yourname` 和 `/opt/...` 换成自己的实际目录。在集群上按站点要求提交编译和计算作业。

```bash
export MPAS_WORK=/work/yourname/mpas-colm
mkdir -p "$MPAS_WORK"/{bin,data,tools,cases}
git clone https://github.com/zhongwangwei/MPAS-CoLM.git "$MPAS_WORK/source"
export MPAS_SRC="$MPAS_WORK/source"
export BIN="$MPAS_WORK/bin"

export NETCDF=/opt/netcdf-gnu
export PNETCDF=/opt/pnetcdf-gnu
# NetCDF Fortran 若装在单独的前缀，按实际路径启用 NETCDFF。
# export NETCDFF=/opt/netcdf-fortran-gnu
export PATH="${NETCDFF:-$NETCDF}/bin:$PNETCDF/bin:$PATH"
unset PIO                             # 使用仓库的默认 SMIOL
command -v gfortran mpicc mpif90 mpiexec nf-config
mpif90 -show
nf-config --fflags
nf-config --flibs
pnetcdf-config --version

python3 -m venv "$MPAS_WORK/venv"
source "$MPAS_WORK/venv/bin/activate"
python -m pip install numpy scipy netCDF4
```

`NETCDF`、`NETCDFF` 和 `PNETCDF` 填安装前缀，包含 `include/` 与库目录。若运行时找不到共享库，用集群的环境模块或相应库目录设置 `LD_LIBRARY_PATH`。在 `tms17l` 用 `source /opt/netcdf-stack-env.sh` 加载 GNU 工具链。自行安装匹配 MPICH 的 PnetCDF 时，可执行中国十年案例的安装命令。该服务器已有试验的输入和中间文件位于下表所列目录。 [tms17l 从零安装命令](../examples/cases/china10y/README.md#1-建立新目录并安装)

在 tms17l 的 Ubuntu 环境里，如果没有 `gpmetis`，可以把系统包解压到自己的工具目录，无需安装到系统。其他环境可使用管理员提供的 METIS 模块。

```bash
mkdir -p "$MPAS_WORK/tools/metis"
(
    cd "$MPAS_WORK/tools/metis"
    apt-get download metis libmetis5
    for deb in ./*.deb; do dpkg-deb -x "$deb" install; done
)
export GPMETIS="$MPAS_WORK/tools/metis/install/usr/bin/gpmetis"
export PATH="$(dirname "$GPMETIS"):$PATH"
export LD_LIBRARY_PATH="$MPAS_WORK/tools/metis/install/usr/lib/x86_64-linux-gnu:${LD_LIBRARY_PATH:-}"
```

| 工作区内的目录 | 内容 |
|---|---|
| `data/era5-china/` | ARCO ERA5 中国子域的分月下载 |
| `run/china10y/atmos_input/monthly/` | 分月处理的大气输入和各月日志 |
| `run/china10y/pilot/` | 短时试跑 |

### 编译四个程序

```bash
cd "$MPAS_SRC"
make gfortran CORE=init_atmosphere
cp init_atmosphere_model "$BIN/"
cp -R default_inputs "$BIN/init-defaults"

make gfortran CORE=atmosphere COLM=1 AUTOCLEAN=true
cp atmosphere_model "$BIN/"
mkdir -p "$BIN/atmosphere-defaults"
cp default_inputs/namelist.atmosphere default_inputs/streams.atmosphere \
   default_inputs/stream_list.atmosphere.* "$BIN/atmosphere-defaults/"

make -C colm mksrfdata.x mkinidata.x FF='mpif90 -fopenmp' CC=mpicc
cp colm/run/mksrfdata.x colm/run/mkinidata.x "$BIN/"
ls -lh "$BIN"/{init_atmosphere_model,atmosphere_model,mksrfdata.x,mkinidata.x}
```

这里使用仓库的 GNU Make 耦合入口，默认按 `OPENMP=false` 编译 `atmosphere_model`（如需 OpenMP 可显式传 `OPENMP=true`）。`colm/Makefile` 会将编译器与 OpenMP 编译选项记录在 `colm/.bld/.build_flags` 中，切换 `OPENMP` 时会自动触发 CoLM 全量重编，避免混用 OpenMP 与非 OpenMP 目标文件。若 NetCDF 头文件位于自定义前缀，构建 `mksrfdata.x` 和 `mkinidata.x` 时补充 `NETCDF_INC="${NETCDFF:-$NETCDF}/include"`。第二次构建建议保留 `AUTOCLEAN=true` 以重编选项有变化的 MPAS 共享代码；可用 `ldd "$BIN/atmosphere_model" | grep gomp` 核对最终是否链接了 OpenMP 库。编译会在源码根目录生成大气物理查找表链接，运行时需要这些文件。更换 MPI 或编译器时，使用独立构建目录，或先保存所需程序和模板，再以相应的 `CORE` 执行 `make clean` 后重编译。

## 下载和准备输入资料

### 从算例目录开始

在仓库根目录，运行本例的 `download.sh`。下例使用中国网格。另两个算例将 `case_name` 改成 `conus120` 或 `global480`。

```bash
case_name=china120
case_scripts="examples/cases/$case_name"
case_dir="${MPAS_CASES:-$MPAS_WORK/cases}/$case_name"
bash "$case_scripts/download.sh"
find "$case_dir/data" -maxdepth 3 -type f -print | sort
```

区域的公开下载保存原始归档和已转换的 WPS 中间场。全球样例的 CFSR 文件已经是 WPS 中间格式。下载中断后可重跑同一命令续传。需要复用已有驱动时，设置 `MPAS_DATA` 指向包含父网格和图文件的目录，对区域另用 `MPAS_MET`、`MPAS_SST` 指向已转换的中间场目录。生成的气象和陆面文件仍放在相应算例下。 [算例入口](../examples/cases/README.md)

```text
<case>/
  data/                        父静态网格、图文件和气象输入
    era5-pilot/raw/             区域公开 ERA5 原始 NetCDF
    era5-pilot/wps/             区域 ERA5: 与 ERA5_SST: 中间文件
    CFSR:2010-10-23_00          全球样例的单时次 WPS 文件
  mesh/                        运行网格、MPI 分区和 CoLM 像元映射
  case7/mpas.init.nc            MPAS 初值
  case9/lbc.*.nc                区域逐时次侧边界
  case8/sfc_update.nc           时变海温和海冰
  land/<CoLM case>/landdata/    CoLM 斑块和地表参数
  land/<CoLM case>/restart/     CoLM 冷启动状态和后续检查点
```

| 输入 | 用途 | 获取方式 |
|---|---|---|
| MPAS 全球静态网格及图文件 | 已含地形、陆海掩膜和植被等 MPAS 静态场，可直接使用或裁剪区域 | [UCAR 网格和静态文件](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/meshes.html) |
| ERA5 气压层与地面资料 | 真实大气初值、区域侧边界、海温和海冰更新 | [NCAR ERA5 档案](https://gdex.ucar.edu/datasets/d633000/)或 [CDS 气压层](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels)和[单层](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels) |
| UCAR CFSR 样例中间文件 | 2010-10-23 00 UTC 的单时次大气起报资料 | [UCAR 真实资料样例](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/real_data.html) |
| CoLM 原始地表和运行资料 | 土地覆盖、土壤、LAI/SAI、湖深、地形等陆面参数 | 已有数据归档、项目或数据提供方。高分辨率地表资料可从论文所列的数据入口查找。 [数据出处](https://gmd.copernicus.org/articles/18/6517/2025/#section11) |

### MPAS 静态网格和 CFSR 样例

下面给出两个分辨率的 UCAR 归档，按需下载。静态网格归档内带有同网格的图文件，解压后可直接进入网格裁剪和初值制备。只有裸网格时，按后面的静态场步骤先做插值。 [MPAS 静态插值说明](https://www2.mmm.ucar.edu/projects/mpas/site/documentation/users_guide/running.html#static-fields) · [WPS 地理资料](https://www2.mmm.ucar.edu/wrf/site/access_code/geog_data.html)

```bash
mkdir -p "$MPAS_WORK/data"/{mpas120,mpas480,cfsr}
mesh_url=https://www2.mmm.ucar.edu/projects/mpas/atmosphere_meshes
(
    cd "$MPAS_WORK/data/mpas120"
    curl -fL --retry 3 -O "$mesh_url/x1.40962_static.tar.gz"
    tar xzf x1.40962_static.tar.gz
)
(
    cd "$MPAS_WORK/data/mpas480"
    curl -fL --retry 3 -O "$mesh_url/x1.2562_static.tar.gz"
    tar xzf x1.2562_static.tar.gz
)
(
    cd "$MPAS_WORK/data/cfsr"
    curl -fL --retry 3 -O \
        https://www2.mmm.ucar.edu/projects/mpas/real/cfsr.2010102300.tar.gz
    tar xzf cfsr.2010102300.tar.gz
    test -s 'CFSR:2010-10-23_00'
)
```

#### 用裸网格制备 MPAS 静态场

从 WPS 地理资料页下载地形、土地覆盖、土壤类别、植被比例、地表反照率和积雪反照率等数据。解压后保持各地理数据集的子目录和 `index` 文件。按所选地表类型核对相应数据集。本步骤直接由 MPAS 初始化核读取 WPS 地理资料。 [WPS 地理资料](https://www2.mmm.ucar.edu/wrf/site/access_code/geog_data.html)

在独立目录复制 `$BIN/init-defaults/` 中的初始化模板并链接裸网格。把下列设置合并到 namelist 的相应组中。保留缺省 streams 的其他条目，将 `input` 的 `filename_template` 改成 `mesh.grid.nc`，`output` 改成 `mesh.static.nc`。

```fortran
&nhyd_model
    config_init_case = 7
/
&dimensions
    config_nvertlevels = 1
    config_nsoillevels = 1
    config_nfglevels = 1
    config_nfgsoillevels = 1
/
&data_sources
    config_geog_data_path = '/absolute/path/to/WPS_GEOG'
    config_landuse_data = 'MODIFIED_IGBP_MODIS_NOAH'
    config_topo_data = 'GMTED2010'
    config_vegfrac_data = 'MODIS'
    config_albedo_data = 'MODIS'
    config_maxsnowalbedo_data = 'MODIS'
/
&preproc_stages
    config_static_interp = .true.
    config_native_gwd_static = .true.
    config_vertical_grid = .false.
    config_met_interp = .false.
    config_input_sst = .false.
    config_frac_seaice = .false.
/
```

```bash
mpiexec -n 1 "$BIN/init_atmosphere_model" > stdout.log 2>&1
ncdump -h mesh.static.nc | head -45
```

检查新静态网格的 `nCells`、陆海掩膜、地形和地表类别。图文件须与裸网格相符。区域算例随后用新静态文件裁剪，全球可直接制作初值。 [MPAS 静态场设置](https://www2.mmm.ucar.edu/projects/mpas/site/documentation/users_guide/running.html#static-fields)

### ERA5 下载和转换

- **大气层**用覆盖模式顶的气压层温度、东西风、南北风、比湿和位势。可从 37 层气压资料开始，常用侧边界间隔为 6 小时。
- **冷启动地面场**还需要地面和海平面气压、源网格地形和陆海标记、近地面温湿风、地表温度、积雪及四层土温和土壤含水量。海温和海冰也要覆盖起报时刻。
- **时变海表**通常每日准备海温、海冰浓度及来源网格的陆海标记。下载时间要覆盖运行结束时刻，或覆盖其后的第一个更新时刻。区域裁剪范围需覆盖带侧边界缓冲区的整个 MPAS 网格，再保留插值余量。

#### NCAR GDEX 公开档案

案例的下载入口可自动获取下面这 28 个 NetCDF 文件。中国和美国采用相同的 2001-01-01 起报日期，可以用同一份全球原始缓存。需留出约 22.6 GB 原始文件空间，以及转换和模式输出空间。

| 档案与类别 | 要下载的时段和变量 |
|---|---|
| `d633000` 气压层，5 个日文件 | 2001-01-01 的 37 层 `z`、`q`、`t`、`u`、`v` |
| `d633000` 单层，18 个月文件 | 2001 年 1 月的 `sstk`、`skt`、`swvl1–4`、`stl1–4`、`ci`、`2t`、`2d`、`10u`、`10v`、`rsn`、`sd`、`msl` |
| `d633006` 地面气压，3 个分块文件 | 2001-01-01 的 00–05、06–11、12–17 UTC 分块，变量 `sp` |
| 两份静态文件 | `d633000` 的 1979-01-01 陆海掩膜 `lsm`，以及 `d633006` 的 2016-01-01 地表位势 `z`。两者均与起报日期无关。 |

```bash
case_name=china120
bash "examples/cases/$case_name/download.sh"
data_dir="${MPAS_DATA:-${MPAS_CASES:-$MPAS_WORK/cases}/$case_name/data}"
find "$data_dir/era5-pilot/raw" -maxdepth 1 -name '*.nc' | wc -l
for hour in 00 06 12; do
    test -s "$data_dir/era5-pilot/wps/ERA5:2001-01-01_$hour" || exit 1
done
for day in 01 02; do
    test -s "$data_dir/era5-pilot/wps/ERA5_SST:2001-01-${day}_00" || exit 1
done
```

完整文件名、时间分块和直链由下载器中的 `era5_files()` 列出。自动下载失败时，也可在 GDEX 的下载页选择相同文件放入 `era5-pilot/raw/`，再执行相同 `download.sh` 续做转换。 [ERA5 下载清单源码](../examples/fetch_inputs.py) · [GDEX 气压层及地面档案](https://gdex.ucar.edu/datasets/d633000/dataaccess/) · [GDEX 地面气压档案](https://gdex.ucar.edu/datasets/d633006/dataaccess/)

采用 **NCAR 原始 NetCDF 档案**时，用 Python 3.11 或更新版本。从 `d633000` 下载气压层日文件、单层月文件及静态陆海掩膜。从 `d633006` 补齐地面气压 `e5.oper.an.ml.128_134_sp.regn320sc.*` 及固定的地表位势 `e5.oper.invariant.128_129_z.regn320sc.2016010100_2016010100.nc`。先补齐以下 24 小时示例所需文件并验证转换，随后按月准备长试验。保留档案中的原始文件名。转换器直接查找 `--path` 指定的目录。文件分开放时，传入以逗号分隔的实际文件所在目录。 [NCAR 变量清单](https://github.com/NCAR/era5_to_int#overview) · [d633006 档案](https://gdex.ucar.edu/datasets/d633006/)

```bash
git clone https://github.com/NCAR/era5_to_int.git "$MPAS_WORK/tools/era5_to_int"
mkdir -p "$MPAS_WORK/data/era5-wps"
cd "$MPAS_WORK/data/era5-wps"
# 此例把气压层、单层、地面气压和静态场分开放，按实际存放路径修改。
era5_dirs=/data/era5/pl,/data/era5/sfc,/data/era5/sp,/data/era5/invariant
mkdir -p met sst
converter="$MPAS_WORK/tools/era5_to_int/era5_to_int.py"
(cd met && python "$converter" --isobaric --path "$era5_dirs" 2001-01-01_00 2001-01-01_12 6)
(cd sst && python "$converter" --isobaric --path "$era5_dirs" \
    --variables LANDSEA,SST,SEAICE 2001-01-01_00 2001-01-02_00 24)
ls -lh met/ERA5:2001-01-* sst/ERA5:2001-01-*
```

#### 从 Google ARCO 下载和转换

仓库带有可以直接访问公共 ARCO Zarr 的批量下载工具和 WPS 转换工具。中国下载框为 5–71°N、53–154°E。使用 Python 3.11 或更新版本以及 NumPy、netCDF4、requests、numcodecs 和系统 Blosc 动态库。

```bash
arco=examples/cases/china10y/arco
stage="$MPAS_WORK/data/china-arco"
dates=(--start 2001-01-01T00:00:00 --end 2001-01-02T00:00:00 --initial 2001-01-01T00:00:00)
python3 "$arco/fetch.py" "${dates[@]}" --output "$stage/raw"
python3 "$arco/to_wps.py" "${dates[@]}" --input "$stage/raw" --output "$stage/wps"
export MPAS_MET="$stage/wps" MPAS_SST="$stage/wps"
ncdump -h "$stage/raw/era5-2001010100.nc" | head -30
ls -lh "$stage/wps"
```

`--start` 和 `--end` 都包含在内。每六小时生成一份大气场，00 UTC 同时生成海表。 `--initial` 指定整个试验的起报时刻，只有该时刻补齐冷启动字段。脚本会校验并复用已有的有效文件。转换器接受此下载脚本所写的 NetCDF 变量和时间坐标，适合批处理不同时段。其他来源的文件需先统一字段、单位和坐标，或使用该来源的转换程序。 [Google ARCO ERA5](https://github.com/google-research/arco-era5)

十年 case 用相同程序自动拆分月份。每月生成本月的六小时边界和逐日海表，2011-01-01 00 UTC 单独补齐终点。以 1 月为例：

```bash
long=examples/cases/china10y
bash "$long/run.sh" mesh
bash "$long/download.sh" 2001-01
bash "$long/run.sh" atmos-input 2001-01
bash "$long/run.sh" prepare
```

`prepare` 会逐月完成其余下载和制备。整个流程也可用 `run.sh all`，随后依次做陆面制备、两组积分和逐月对比。 [从空目录做中国十年试验](../examples/cases/china10y/README.md)

在 tms17l，如需查看以前试验所保存的资料，中国子域 NetCDF 在 `/tera11/zhwei/mpas-colm-work/data/era5-china/`，美国本土的 NetCDF 和 WPS 中间场在美国算例的 `data/raw/` 与 `data/wps/`。这些目录可供查阅，空目录流程按上面的公开源地址下载。 [美国本土资料](../examples/cases/conus120/README.md)

#### 从 CDS 下载区域 GRIB

在 CDS 启用 ERA5 的气压层和单层数据集，接受各自的数据条款。选择再分析产品、GRIB 格式和所需区域。CDS 的区域顺序为北、西、南、东。中国短跑可用 `[71, 53, 5, 154]`，美国短跑可用 `[68, -150, 8, -45]`。

1. 气压层选择位势、比湿、温度、东西风和南北风，选全 37 层。短跑的日期选 2001-01-01，时间选 00、06、12 UTC。长跑按六小时间隔补齐运行结束时刻。
2. 单层选择地表气压、海平面气压、2 米气温和露点、10 米风、地表位势、陆海掩膜、地表肤温、积雪、水分和温度各四个土层，以及海温和海冰。海表另保存日更新时次。下载时可直接下载生成文件，或复制 CDS 页自动生成的 API 请求，在配置好 `cdsapi` 的机器分月执行。
3. 使用对应 ECMWF GRIB 编码的 WPS `Vtable`，用下面的 [GRIB 转换步骤](#通用-grib-转-wps-中间文件) 制作 `ERA5:` 文件。对每日海表另用只保留 `LANDSEA`、`SST` 和 `SEAICE` 的匹配变量表，输出 `ERA5_SST:`。转换后核对中间文件的变量、层数和时次。

CDS 和 NCAR 可提供不同的网格与编码。验证具体 GRIB 产品和 `Vtable` 后，再将它用于长试验。 [CDS 气压层](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels) · [CDS 单层](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels) · [CDS API 配置](https://cds.climate.copernicus.eu/en/how-to-api)

### CFSR 连续试验资料

单时次全球样例用 `bash examples/cases/global480/download.sh` 即可。多日或多年试验从 GDEX 的 **Web Download** 选择以下产品，保留原文件名和实际有效时刻。

| 类别 | 下载与制备 |
|---|---|
| 气压层 `pgbh06` | 按 UTC 00、06、12、18 取指定分辨率。检查温度、风、湿度和位势高度以及覆盖模式顶的层数。 |
| 地面 `flxf06` 及对应分析场 | 补齐地面气压、近地面气象、陆海和地形、积雪、四层土温和土壤水分。用字段有效时刻和气压层文件配对。 |
| 海表 | 下载覆盖运行时段的海温和海冰，并保存其资料网格对应的陆海标记。日更新用每天同一 UTC 时次，单独生成 `SST:` 中间场。 |

将下载的 GRIB 按气压层、地面和海表分开放置。用 WPS 的 `Vtable.CFSR` 或站点上按相应产品准备的 `Vtable.CFSR_press_pgbh06`、`Vtable.CFSR_sfc_flxf06` 分别转换。若分两批写成 `CFSR_PL:` 和 `CFSR_SFC:`，核对两份中间文件的实际有效时刻和字段后，将同一时刻的 WPS 记录合并成 `CFSR:YYYY-MM-DD_HH`。检查同名字段出现的次数，起报时刻须包含四层土壤和所需近地面场。跨到 2011 年时，NCAR 对应档案从 1 月 1 日起为 CFSv2，记录来源切换并核对边界连贯性。 [CFSR 六小时档案](https://gdex.ucar.edu/datasets/d093000/dataaccess/) · [CFSv2 六小时档案](https://gdex.ucar.edu/datasets/d094000/) · [WPS 对应变量表](https://www2.mmm.ucar.edu/wrf/users/tutorial/presentation_pdfs/uk2019/werner_data_util.pdf#page=7)

#### 通用 GRIB 转 WPS 中间文件

在已经编译 WPS 的机器上，为每套资料建立一个空的转换目录。将下列代码中的路径改成实际目录。气压层和地面用不同变量表时分别转换，`prefix` 用来区分产物。

```bash
export WPS=/absolute/path/to/WPS
export GRIB_DIR=/absolute/path/to/grib-files
export VTABLE=/absolute/path/to/matching/Vtable
mkdir -p "$MPAS_WORK/data/wps-met"
cd "$MPAS_WORK/data/wps-met"
cp "$WPS/namelist.wps" ./
ln -s "$VTABLE" Vtable
"$WPS/link_grib.csh" "$GRIB_DIR"/*.grb2
```

在 `namelist.wps` 的相应组设置实际时段与前缀。例如，六小时 CFSR 气压层可以设置：

```fortran
&share
    start_date = '2010-10-23_00:00:00',
    end_date = '2010-10-23_12:00:00',
    interval_seconds = 21600,
/
&ungrib
    out_format = 'WPS',
    prefix = 'CFSR_PL',
/
```

```bash
"$WPS/ungrib.exe" > ungrib.stdout.log 2>&1
ls -lh CFSR_PL:2010-10-23_*
"$WPS/util/rd_intermediate.exe" 'CFSR_PL:2010-10-23_00' | head -50
```

地面场转换时将 `prefix` 设为 `CFSR_SFC`。若结果需合并，可在第三个目录按同一有效时刻执行 `cat "$pressure_dir/CFSR_PL:$stamp" "$surface_dir/CFSR_SFC:$stamp" > "CFSR:$stamp"`，其中 `stamp=2010-10-23_00` 是单个时次示例。对每个需要的时次检查变量名、层数和有效时间。ERA5 GRIB 可按相同流程输出 `ERA5:`。制作日海表文件时用 `interval_seconds=86400`，只保留让 case 8 使用的海温、海冰和海陆标记。 [WPS 官方转换步骤](https://github.com/wrf-model/WPS#running-wps-for-serially-compiled-code) · [WRF 用户手册的中间格式和 Vtable](https://www2.mmm.ucar.edu/wrf/site/documentation/users_guide/wps.html)

要同时比较两种大气资料和两种陆面方案，可为 ERA5 和 CFSR 各准备一套完整的大气输入，每套配对运行 Noah-MP 和 CoLM。四组使用同一 MPAS 网格、时段和输出时次。

### CoLM 原始资料和目录

如果在 `tms17l` 工作，可复用 `/shr03/CoLMrawdata` 和 `/shr03/CoLMruntime`。其他机器上，将匹配版本的原始资料和运行辅助文件放在自己的数据目录，按原始资料 namelist 中的子目录和文件命名组织。可先用 `ncdump -h` 检查栅格、变量及年份，再开始耗时的聚合。仓库源码本身不附这些大文件。

| 数据 | 用途与核对方法 |
|---|---|
| 土地覆盖 `landcover/`、`landtypes/` | 由 `DEF_LC_YEAR` 和原始数据目录配置选择数据。案例用 LCT，区域为 2001 年，全球短跑为 2010 年。使用所选产品的一致地类编号。 |
| LAI/SAI 与植被高度 | 按 `colm2024.nml` 中的产品和命名选择。共享归档包含 `plant_15s/`、`lai_15s_8day/` 和 `Forest_Height.nc` 等产品或目录。月 LAI 固定循环时，检查土地覆盖年份都有相应的 12 个月记录。逐年变化时备齐模拟所需年份。 |
| 土壤 | 共享归档中的 `soil/`、`soil_properties/`、`soil_thermal_hydraulic/`、`soil_albedo/` 等提供纹理、水热参数和反照率。用所选产品的层次、变量名和网格检查原始文件。 |
| 湖深、基岩和地形 | 共享归档可见 `lake_depth.nc`、`lake_depth_HydroLakes.nc`、`bedrock.nc` 和 `elevation.nc`。按目录配置和所启用功能选取，保持源坐标和掩膜。 |
| 运行辅助表 | `COLM_RUNTIME` 保存所选过程所需的辅助表。例如 `snicar/snicar_optics_5bnd_mam_c211006.nc` 和 `snicar/snicar_drdt_bst_fit_60_c070416.nc`。具体由 CoLM namelist 和编译选项决定。 |
| 两份目录 namelist | `colm2024.nml` 给出原始地表产品、子目录和字段，`ERA5.nml` 提供 CoLM 初始化阶段的强迫目录格式定义，两份都要可读。 |

在 tms17l 使用共享原始数据。将两份目录配置从匹配的 CoLM-Desktop 源码提交下载到新试验目录：

```bash
export COLM_RAW=/shr03/CoLMrawdata
export COLM_RUNTIME=/shr03/CoLMruntime
export COLM_CATALOG="$MPAS_WORK/data/colm-catalog"
mkdir -p "$COLM_CATALOG"
catalog_source=https://raw.githubusercontent.com/zhongwangwei/CoLM-Desktop/4713abfc04cc17691e3a6777baf33d0fba85f97e/vendor/CoLM202X/run
curl -fL --retry 3 "$catalog_source/rawdata/colm2024.nml" -o "$COLM_CATALOG/colm2024.nml"
curl -fL --retry 3 "$catalog_source/forcing/ERA5.nml" -o "$COLM_CATALOG/ERA5.nml"
ls -ld "$COLM_RAW" "$COLM_RUNTIME"
test -s "$COLM_CATALOG/colm2024.nml"
test -s "$COLM_CATALOG/ERA5.nml"
ls -lh "$COLM_RUNTIME"/snicar/*.nc
ncdump -h "$COLM_RAW/elevation.nc" | head -35
```

在其他机器，从 CoLM 地表数据提供方获取匹配版本的产品，解压后将父目录设为 `COLM_RAW`。运行辅助文件使用同一版本的归档，父目录设为 `COLM_RUNTIME`。以 `colm2024.nml` 选中的产品和 `mksrfdata.log` 打开的文件路径为准核对文件名，保持原相对路径。 [CoLM 地表数据出处](https://gmd.copernicus.org/articles/18/6517/2025/#section11)

还要取得与源码匹配的两份小型目录配置。CoLM-Desktop 对应版本中的原始路径为 `vendor/CoLM202X/run/rawdata/colm2024.nml` 和 `vendor/CoLM202X/run/forcing/ERA5.nml`。如已持有 CoLM-Desktop 源码，按下例复制。保留 `colm2024.nml` 文件名，代码会用它判断部分原始 LAI 数据命名。

```bash
export COLM_DESKTOP=/path/to/CoLM-Desktop
export COLM_CATALOG="$MPAS_WORK/data/colm-catalog"
mkdir -p "$COLM_CATALOG"
cp "$COLM_DESKTOP/vendor/CoLM202X/run/rawdata/colm2024.nml" "$COLM_CATALOG/"
cp "$COLM_DESKTOP/vendor/CoLM202X/run/forcing/ERA5.nml" "$COLM_CATALOG/"
```

`DEF_rawdata_namelist` 和 `DEF_forcing_namelist` 都要指向可解析的文件。在线由 MPAS 提供逐步强迫，仍需后者完成 CoLM 配置解析。图中或旧算例里出现的离线强迫目录，可与本次 MPAS 的 ERA5 下载目录分别管理。 [CoLM namelist 读取代码](../colm/share/MOD_Namelist.F90)

## 制备网格和大气输入

### 网格和 MPI 图分区

区域算例应从全球 `static.nc` 裁剪，以保留原始陆海掩膜和静态场。裁剪程序还会生成侧边界掩膜和独立的区域图文件。

```bash
git clone https://github.com/MPAS-Dev/MPAS-Limited-Area.git "$MPAS_WORK/tools/MPAS-Limited-Area"
python -m pip install -r "$MPAS_WORK/tools/MPAS-Limited-Area/requirements.txt"
```

进入算例网格目录后运行 `create_region 域定义.pts 全球.static.nc`。后面的中国和美国例子给出域定义。下面假设当前算例的网格与图文件已统一命名为 `mesh.static.nc` 和 `mesh.graph.info`。

```bash
gpmetis mesh.graph.info 16
test -s mesh.graph.info.part.16
```

在 MPAS namelist 的 `&decomposition` 组设置 `config_block_decomp_file_prefix = 'mesh.graph.info.part.'`，运行 16 个进程时程序读取 `mesh.graph.info.part.16`。按实际进程数生成分区文件。预处理用 1 个进程时可采用默认单进程分解。耦合积分采用默认进程分解、每进程一个 block；在当前启用的扁平 SPMD（`FLAT_SPMD`）模式下，所有 MPI 进程都同时参与大气和 CoLM 陆面计算，不再单独划分 Master/IO 进程，支持任意进程数（`>= 1`）。 [MPAS-Limited-Area](https://github.com/MPAS-Dev/MPAS-Limited-Area)

### 生成大气初值、LBC 和海表更新

每一步用独立目录，复制 `"$BIN/init-defaults/"` 中的 `namelist.init_atmosphere`、`streams.init_atmosphere` 和相应的 `stream_list.init_atmosphere.*`。把本步骤的静态网格、上一步产生的初值和所需 WPS 文件链接进去。以下是对缺省模板的修改，保留文件中的其余配置和流。

| 步骤 | `namelist.init_atmosphere` 关键设置 | `streams.init_atmosphere` 关键设置 |
|---|---|---|
| **case 7** 大气初值 | `config_init_case=7`，start 和 stop 均为起报时间。已有 static 时关闭 `config_static_interp` 和 `config_native_gwd_static`，启用 `config_vertical_grid`、`config_met_interp` 和 `config_frac_seaice`。区域 `config_blend_bdy_terrain=.true.`，全球用 `.false.`。 | `input` 指向 `mesh.static.nc`，`output` 指向 `mpas.init.nc`，保持 `packages="initial_conds"`。 |
| **case 9** 区域侧边界 | `config_init_case=9`，设置驱动的起止时刻，`config_fg_interval=21600` 对应 6 小时。使用 case 7 同一套垂直网格。 | `input` 读 case 7 的 `mpas.init.nc`，另给闲置的 `output` 一个不同文件名。`lbc` 流写 `lbc.$Y-$M-$D_$h.$m.$s.nc`，`output_interval="06:00:00"`、`filename_interval="output_interval"`，保持 `packages="lbcs"`。 |
| **case 8** 海温海冰 | `config_init_case=8`，设置日更新的起止时间，`config_fg_interval=86400`，`config_sfc_prefix` 为含海表场的 WPS 前缀。`&preproc_stages` 中启用 `config_input_sst` 和 `config_frac_seaice`，关闭 `config_static_interp`、`config_native_gwd_static`、`config_vertical_grid`、`config_met_interp`。 | `input` 读 `mesh.static.nc`。`surface` 流写 `sfc_update.nc`，`output_interval="1_00:00:00"`、`filename_interval="none"`，保持 `packages="sfc_update"`。 |

起止时间和 case 编号在 `&nhyd_model` 组。在 `&data_sources` 中设置 `config_met_prefix='ERA5'` 或 `'CFSR'`，使之与文件前缀一致。用上面的 NCAR 转换命令时，将 `met/` 的文件给 case 7/9，将 `sst/` 的文件给 case 8，后者可设 `config_sfc_prefix='ERA5'`。仓库案例下载器将海表文件另命名为 `ERA5_SST:`。海表文件保持独立，避免初始化程序读到地表肤温后覆盖海温。区域需要制作 LBC，全球无需运行 case 9。case 8 和 case 9 的流间隔必须与 `config_fg_interval` 相等。 [UCAR case 7/8/9 说明](https://www2.mmm.ucar.edu/projects/mpas/site/documentation/users_guide/model_options.html)

维度和单位要与实际中间文件一致。已验证的 ERA5 配置在 `&dimensions` 中使用 `config_nvertlevels=55`、`config_nsoillevels=4`、`config_nfgsoillevels=4`、`config_nfglevels=38`（37 个气压层加近地面记录），在 `&vertical_grid` 中设置 `config_ztop=30000.0` 和地形混合选项，在 `&data_sources` 中设置 `config_use_spechumd=.true.`。使用 UCAR 的 CFSR 样例时可用 `config_nfglevels=38` 和 `config_use_spechumd=.false.`。更换气象来源时，查看初始化日志的层数及字段检查结果。

在配置完整的各步骤目录运行：

```bash
export OMP_NUM_THREADS=1
mpiexec -n 1 "$BIN/init_atmosphere_model" > stdout.log 2>&1
```

完成后检查初始化日志和 NetCDF 维度。区域 LBC 要从起报时刻开始，每个要求的时次都有文件，并至少覆盖结束时刻。海表更新文件也需覆盖运行所需的时次。长试验可以按月制作 LBC 和每日海表文件，逐月核对时间连续性以及跨月交接的 00 UTC 记录。

以区域短跑为例，可直接检查下列产物。初值应有 55 大气层，三份 LBC 的 `xtime` 应为 00、06、12 UTC，海表应有 1 月 1 日和 2 日各一条 00 UTC 记录。

```bash
case_dir="${MPAS_CASES:-$MPAS_WORK/cases}/china120"
ncdump -h "$case_dir/case7/mpas.init.nc" | head -24
for hour in 00 06 12; do
    f="$case_dir/case9/lbc.2001-01-01_${hour}.00.00.nc"
    test -s "$f" || exit 1
    ncdump -v xtime "$f" | tail -6
done
ncdump -v xtime "$case_dir/case8/sfc_update.nc" | tail -8
```

这些文件应有同一份网格的格点和排序。在中国和美国的实跑中，大气域分别是 3,397 和 2,971 个格点。海表核查时，在海洋格点检查 `sst`、`xice` 有限且海冰浓度在 0–1。全球固定海表短跑检查 `mpas.init.nc`，其静态网格有 2,562 个格点。

## 生成 CoLM 网格和陆面初值

### 全球和区域用同一格点标识

先在全球父网格上栅格化。工具按球面最近格点中心给像元赋 MPAS 格点 ID，海洋为 0。以下的 `0.125°` 是 120 公里父网格示例，480 公里全球算例可用 `0.25°`。栅格间距必须能均分 180°，并要足以覆盖全部陆地格点。

```bash
python "$MPAS_SRC/colm/mpas_to_colm_mesh.py" \
    /absolute/path/to/parent.static.nc parent.colm.nc --resolution 0.125
```

全球运行可直接把 `parent.colm.nc` 作为 CoLM 网格。**区域运行先用父网格栅格，再把父格点 ID 换成裁剪后区域文件的 ID。** 这样能保留父网格的像元边界，排除区域外的像元。仓库转换器的直接输入要求是全球球面网格。以下片段用于中国和美国两个区域例子。参数依次为同一父网格、区域静态文件、父网格栅格和新文件名。

```bash
python - parent.static.nc mesh.static.nc parent.colm.nc regional.colm.nc <<'PY'
import sys

import numpy as np
from netCDF4 import Dataset
from scipy.spatial import cKDTree

parent_file, region_file, raster_file, output_file = sys.argv[1:]

def coordinates(dataset):
    lat, lon = (np.asarray(dataset[name][:], dtype=float) for name in ("latCell", "lonCell"))
    return np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))

with Dataset(parent_file) as parent, Dataset(region_file) as region:
    distance, matches = cKDTree(coordinates(parent)).query(coordinates(region))
    if np.any(distance > 1e-6) or np.unique(matches).size != matches.size:
        raise ValueError("区域格点无法与父网格一一对应")
    parent_ids = np.asarray(parent["indexToCellID"][:])
    region_ids = np.asarray(region["indexToCellID"][:])
    land = np.asarray(region["landmask"][:]) == 1
    np.testing.assert_array_equal(np.asarray(parent["landmask"][:])[matches] == 1, land)
    if not land.any():
        raise ValueError("区域中没有陆地格点")

mapping = np.zeros(parent_ids.max() + 1, dtype=np.int32)
mapping[parent_ids[matches[land]]] = region_ids[land]
with Dataset(raster_file) as source:
    ids = mapping[np.asarray(source["elmindex"][:])]
    np.testing.assert_array_equal(np.unique(ids[ids > 0]), np.sort(region_ids[land]))
    with Dataset(output_file, "w", clobber=False, format="NETCDF4_CLASSIC") as target:
        for name, dim in source.dimensions.items():
            target.createDimension(name, len(dim))
        for name, var in source.variables.items():
            dst = target.createVariable(name, var.dtype, var.dimensions, zlib=(name == "elmindex"))
            dst[:] = ids if name == "elmindex" else var[:]
    y, x = np.where(ids > 0)
    for key, name, index in [
        ("edges", "lat_s", y.min()), ("edgen", "lat_n", y.max()),
        ("edgew", "lon_w", x.min()), ("edgee", "lon_e", x.max()),
    ]:
        print(f"DEF_domain%{key} = {float(source[name][index])}")
print(f"CoLM 覆盖 {land.sum()} 个区域陆地格点")
PY
```

### CoLM namelist 与执行顺序

下例对应 2001-01-01 00 UTC 起报的 120 公里区域试跑。用上一步打印的经纬度替换示例范围，设置实际路径和土地覆盖年份。中国实际用的 `edge` 取自匹配后栅格，不是区域多边形的四个输入坐标。全球算例的范围用南北 `-90, 90`、东西 `-180, 180`。

```fortran
&nl_colm
    DEF_CASE_NAME = 'china120'
    DEF_dir_rawdata = '/data/CoLMrawdata'
    DEF_dir_runtime = '/data/CoLMruntime'
    DEF_dir_output = '/work/yourname/china120/land'
    DEF_rawdata_namelist = '/data/colm-catalog/colm2024.nml'
    DEF_forcing_namelist = '/data/colm-catalog/ERA5.nml'
    DEF_file_mesh = '/work/yourname/china120/mesh/regional.colm.nc'

    DEF_domain%edges = 9.5
    DEF_domain%edgen = 67.125
    DEF_domain%edgew = 56.625
    DEF_domain%edgee = 145.375
    DEF_LC_YEAR = 2001
    DEF_LANDONLY = .true.
    DEF_USE_LCT = .false.
    DEF_USE_PFT = .false.
    DEF_USE_PC = .true.
    DEF_FAST_PC = .true.
    DEF_PC_CROP_SPLIT = .true.
    DEF_PC_RAD_1D = .true.
    DEF_PIO_groupsize = 4    ! FLAT_SPMD 下保留以兼容 namelist，运行时忽略

    DEF_simulation_time%greenwich = .true.
    DEF_simulation_time%start_year = 2001
    DEF_simulation_time%start_month = 1
    DEF_simulation_time%start_day = 1
    DEF_simulation_time%start_sec = 0
    DEF_simulation_time%end_year = 2001
    DEF_simulation_time%end_month = 1
    DEF_simulation_time%end_day = 1
    DEF_simulation_time%end_sec = 43200
    DEF_simulation_time%spinup_year = 2001
    DEF_simulation_time%spinup_month = 1
    DEF_simulation_time%spinup_day = 1
    DEF_simulation_time%spinup_sec = 0
    DEF_simulation_time%timestep = 300.

    DEF_RSS_SCHEME = 5
    DEF_USE_SNICAR = .true.
    DEF_Aerosol_Readin = .true.
    DEF_Aerosol_Clim = .true.
    DEF_USE_SoilInit = .true.    ! run_case.py 在检测到 soilstate.nc 时自动开启
    DEF_USE_SnowInit = .true.
    DEF_USE_SOILPAR_UPS_FIT = .false.
    DEF_USE_GridRiverLakeFlow = .false.
/
```

`examples/run_case.py` 当前默认采用 FastPC（`DEF_USE_PC`/`DEF_FAST_PC`/`DEF_PC_CROP_SPLIT`/`DEF_PC_RAD_1D = .true.`）、`DEF_RSS_SCHEME = 5`、`DEF_USE_SNICAR = .true.` 以及气溶胶沉降气候态（`DEF_Aerosol_Readin = .true.`、`DEF_Aerosol_Clim = .true.`），并在检测到 `COLM_RUNTIME/soilstate.nc` 时自动开启 `DEF_USE_SoilInit`/`DEF_USE_SnowInit`（否则退回 CoLM 冷启动）。MPAS Noah-MP 的初始土壤状态来自大气预处理；若比较长时陆面反馈，应记录初始化差异并单独检查初期过渡段。耦合版要求 BGC、灌溉、动态土地利用变化、物质输运、强迫降尺度、卫星发射率、虚拟 WMO 斑块和离线基流优化处于关闭状态；`GridRiverLakeFlow` 河道路由已接入（默认 `DEF_USE_GridRiverLakeFlow = .true.`，上面不含河网的基准示例算例脚本显式设为 `.false.`）。[在线初始化检查](../colm/mpas_colm_land.F90)

在线耦合与水热过程细节：
- `colm/mpas_colm_map.F90` 使用分布式 rendezvous 目录与持久非阻塞点对点 MPI 交换取代全域 `MPI_Allreduce`，消除 `O(N_global)` 通信数组。
- 冬季稳定边界层与冻土热力学修复：移除雪-土界面导热系数硬下限、按液/冰比例 `f_ice` 平滑土壤导热率、解除过冷水曲线 `theta_r` 下限锁死并在 `SoilInit` 中按平衡过冷水分配冻结层液/冰水，同时采用 Beljaars & Holtslag (1991) 稳定面层函数与 `zeta_max = 5`；PC 模式下启用 `DEF_PC_RAD_1D = .true.` 使用 1D 双流短波近似以修复反照率偏低。
- 耦合层回写 CoLM 土壤温湿（`tslb`/`smois`/`sh2o`）与累计积雪/融雪（`acsnow`/`acsnom`）诊断。
- `mpas_colm_land.F90` 在初始化时自动设置 `HEIGHT_mode = 'absolute'`，与 MPAS 底层实际高度一致。
- 默认 `vanGenuchten_Mualem_SOIL_MODEL` 会自动启用 `DEF_USE_VariablySaturatedFlow` 并走 `WATER_VSF` 水文分支；`WATER_2014` 与 `WATER_VSF` 在 `CoLMMAIN.F90` 中均传入 `defer_surface_ice_overflow = (patchtype == 0)`，并已修正静态湿地径流。
- 当开启 `DEF_URBAN_RUN = .true.` 时，城市斑块的 2 米湿度 `qref`（相对湿度）会在斑块面积聚合前统一换算为比湿，再回传 MPAS 转为 `q2` 混合比（含饱和分母保护）。
- 在线初始化（`colm_initial_surface`，兼容 `DEF_SPLIT_SOILSNOW` 与 `DEF_USE_Dynamic_Lake`）使用发射率归一化的初始 `skintemp`；积分步内采用物理块体发射率 `1 - (1 - emg) * thermk^2`、夜间反照率保持以及与近地层方案一致的 `qsfc` 回写。
- **单元河湖汇流（`GridRiverLakeFlow`）**：编译期已启用 `#define GridRiverLakeFlow`，运行期默认 `DEF_USE_GridRiverLakeFlow = .true.`（与上游 CoLM 一致；若不开启河道路由，需在 `colm.nml` 中显式设 `DEF_USE_GridRiverLakeFlow = .false.`）。开启在线河湖汇流时配置：
  - 必需项：`DEF_USE_GridRiverLakeFlow = .true.`、`DEF_UnitCatchment_file = '/path/to/unitcatchment.nc'`；区域裁剪算例可设 `DEF_UnitCatchment_regional = .true.`。
  - 可选项：`DEF_GridRiverLake_FloodFeedback`（洪水淹没双向反馈至陆面蒸发与下渗，开启时会自动将 `DEF_Runoff_SCHEME` 设为 `0`）、`DEF_Reservoir_Method` 与 `DEF_ReservoirPara_file`（水库调度）、`DEF_USE_LEVEE`（堤防）、`DEF_USE_BIFURCATION`（分汊）、`DEF_GRIDBASED_ROUTING_MAX_DT`（最大汇流步长，默认 3600 s）。
  - 输出与重启：由 `DEF_HIST_FREQ`（`TIMESTEP`/`HOURLY`/`DAILY`/`MONTHLY`/`YEARLY`/`none`）和 `DEF_HIST_groupby`（`DAY`/`MONTH`/`YEAR`）控制向 `DEF_dir_history` 写出 `<DEF_CASE_NAME>_hist_unitcat_<cdate>.nc`；需先用含相同河网开关的 `colm.nml` 运行 `mkinidata.x` 生成初始 `<DEF_CASE_NAME>_restart_gridriver_<date>_lc<year>.nc`，在线运行写 MPAS/CoLM 检查点时也会同步写出并校验该河网重启文件，并通过 `MOD_HistAccRestart.F90` 写出/恢复 `.river` 伴随文件以保证日内重启后河湖历史累积量连续。
  - 算例脚本开关：`examples/run_case.py` 支持 `--unitcatchment PATH`、`--unitcatchment-regional` / `--no-unitcatchment-regional`、`--flood-feedback`、`--river-hist-freq`（默认 `DAILY`）与 `--river-hist-groupby`（默认 `MONTH`），并在 `resume` 时自动软链接 `riverlake/`。`FLAT_SPMD` 下脚本与耦合层均支持 `MPAS_RANKS >= 1` / `COLM_RANKS >= 1` 的单核或多核运行。

在 CoLM 算例目录先准备可写的 `DEF_dir_output`，再运行：

```bash
export OMP_NUM_THREADS=1
mpiexec -n 9 "$BIN/mksrfdata.x" colm.nml > mksrfdata.log 2>&1 &&
mpiexec -n 9 "$BIN/mkinidata.x" colm.nml > mkinidata.log 2>&1
```

进程数按资源选择，中国 120 公里预处理曾用 33 进程。输出根目录为 `${DEF_dir_output}/${DEF_CASE_NAME}/`。第一步生成 `landdata/`，第二步在 `restart/const/` 写常量并在 `restart/年-年内日-日内秒/` 写起报状态。例如 2001-01-01 00 UTC 是 `restart/2001-001-00000/`。这套文件用于第一次冷启动。相同网格、陆海掩膜和地表资料配置可复用 `landdata/`，更换起报时间时要有相应时刻的陆面状态。高分辨率原始土壤聚合通常是这一阶段最耗时的步骤。

## 大气积分与续跑

### 建立运行目录

为两个陆面方案各建一个目录。复制 `"$BIN/atmosphere-defaults/"` 下的 namelist、streams 和 stream list 模板，以及大气物理查找表。把同一套大气初值、图分区、区域 LBC 和海表更新文件分别链接到两个目录。两组输出分别放置，避免文件名冲突。

```bash
cp -L "$MPAS_SRC"/*TBL "$MPAS_SRC"/*DATA* /absolute/path/to/run/
```

以下设置合并到各自 namelist 已有的组中。区域算例使用 `config_apply_lbcs=.true.`，全球设为 `.false.`。120 公里试跑用 300 秒、`mesoscale_reference` 物理套件。粗全球例子用 600 秒。不同分辨率下的动力和物理配置要重新核对。

```fortran
&nhyd_model
    config_start_time = '2001-01-01_00:00:00'
    config_stop_time = '2001-01-01_12:00:00'
    config_run_duration = 'none'
    config_dt = 300.0
    config_len_disp = 120000.0
/
&limited_area
    config_apply_lbcs = .true.
/
&decomposition
    config_block_decomp_file_prefix = 'mesh.graph.info.part.'
/
&restart
    config_do_restart = .false.
/
&physics
    config_physics_suite = 'mesoscale_reference'
    config_pbl_interval = 'none'
    config_sst_update = .true.
    config_ysu_topo_wind = 2
    config_co2_scenario = 'fixed'
    config_colm_co2 = 0.000379
    config_lsm_scheme = 'sf_colm'
    config_colm_namelist = '/absolute/path/to/colm.nml'
/
```

CoLM 要求 MPAS 使用 Gregorian 历法和整秒时钟，近地层方案启用，PBL 时间步与动力时间步相同，且要求 `config_dt` 与 CoLM `DEF_simulation_time%timestep` 一致。保留 `config_pbl_interval='none'` 可让 PBL 沿用动力时间步。`rrtmg_sw` 下 CoLM 优先采用 MPAS 计算的直射/散射辐射 `swddir`/`swddif`（其余短波方案回退经验分配），并以面积加权均方根聚合 `ustar` 保持动量通量一致。
- **共享 CO₂ 配置**：`Registry.xml` 中 `config_colm_co2` 默认已对齐 RRTMG 的 `0.000379` mol/mol（`379 ppmv`）；新增 `config_co2_scenario`（默认 `'fixed'`，可选 `'historical'`、`'ssp126'`、`'ssp245'`、`'ssp370'`、`'ssp585'`，由 `mpas_atmphys_co2.F` 按月线性插值后同步驱动 RRTMG SW/LW 辐射与 CoLM）。`examples/run_case.py` 和 `china10y/workflow.py` 分别提供 `--co2-scenario` 与 `--colm-co2` 参数。
- **YSU 次网格地形拖曳**：`config_ysu_topo_wind`（`Registry.xml` 默认 `0`；`examples/run_case.py` 与 `china10y/workflow.py` 默认设为 `2` 并可通过 `--ysu-topo-wind` 覆盖）支持 `0`（关闭）、`1`（Jiménez & Dudhia 2012 含拉普拉斯山顶加速完整版）与 `2`（仅基于 `var2d` 的次网格地形方差拖曳 `ctopo = max(1, ln(var2d))`、`ctopo2 = 1`，区别于 WRF 的 `topo_wind = 2`，在 120 km 冬夏试验中可同时压低 10 m 偏高风速和夜间 `Tmin` 且不伤白天 `Tmax`）。
- **步长级极值温度诊断**：`examples/run_case.py` 会自动向 `stream_list.atmosphere.diagnostics` 加入 `t2m_min` 与 `t2m_max`（逐积分步追踪，避免 6 小时采样低估日较差）。Noah-MP 组将 `config_lsm_scheme` 改为 `'sf_noahmp'`，可以省去 `config_colm_namelist`。

在 `streams.atmosphere` 里编辑已有流：

| 输入输出流 | 示例设置 |
|---|---|
| `input` | `filename_template="mpas.init.nc"`，保留 `input_interval="initial_only"` |
| `lbc_in` | 区域使用 `lbc.$Y-$M-$D_$h.$m.$s.nc`，`filename_interval="input_interval"`，`input_interval="06:00:00"`。全球保留停用配置。 |
| `surface` | case 8 合并输出用 `sfc_update.nc`、`filename_interval="none"`、`input_interval="1_00:00:00"`，并保留字段 `sst` 和 `xice`。固定海表的短试验可设 `config_sst_update=.false.` 并停用此流。 |
| `diagnostics` | 示例输出 `diag.$Y-$M-$D_$h.$m.$s.nc`，短跑可每小时输出分析所需变量。 |
| `restart` | 保留原有可读写流和 `restart.$Y-$M-$D_$h.$m.$s.nc` 模板。短跑可在第 6 小时写出，长跑可用 `output_interval="30_00:00:00"` 定期保存。 |

进入各自的运行目录，执行 `mpiexec -n 16 "$BIN/atmosphere_model" > stdout.log 2>&1`。若使用调度系统的原生启动命令，进程数仍须与分区文件一致。预处理和积分的进程数可不同。首次大作业前先跑少量时间步，再验证结束时间、有效气象场和陆面反馈。

### 联合重启

当 MPAS 的 restart 流写出时，CoLM 同时保存对应时刻的陆面状态。在线积分的步间状态保存在内存。Noah-MP 的重启状态由 MPAS 自己的重启流携带。CoLM 续跑还需保存其 `restart/const/`、同一时间的 CoLM 状态目录以及原来的 `landdata/`。例如 2001-01-01 06 UTC 需要配对：

- MPAS 的 `restart.2001-01-01_06.00.00.nc`。
- CoLM 的 `restart/2001-001-21600/`。

设置 `config_do_restart=.true.`，把 `config_start_time` 改为这对检查点的时刻。也可用 `config_start_time='file'` 读取正确的 `restart_timestamp`。MPAS 的 `restart` 流已包含 `coszr` 和 `swdnb`，以保持辐射耦合重启状态完整；并且 `mpas_atm_core.F` 仅在本次重启文件实际写入成功后才更新 `restart_timestamp`（避免在 `clobber_mode="never_modify"` 等情况下因写入被拒而误推前时间戳）。按新起止时间继续提供 LBC 和海表数据。两种陆面方案分别保存并使用各自的重启文件。 [MPAS-CoLM 重启写出代码](../src/core_atmosphere/mpas_atm_core.F)

做连续积分与续跑的同过程对照时，还要让检查点与长短波辐射等低频物理的更新周期对齐。MPAS 的辐射时钟与流输出周期默认以本次积分的起报时间计基准。全球 30 分钟短跑专门将长波和短波间隔都设为 10 分钟，以便从 00:10 UTC 精确对照。保留默认 30 分钟辐射时，应在与其对齐的时刻续跑，例如 00:30 UTC，并相应延长试验终点。在仓库 `examples/run_case.py` 与 `china10y` 工作流中，`diagnostics` 和 `output`（`history.*`）流显式把 `reference_time` 固定为整场试验最初的起报时间，防止使用自定义 `--checkpoint-days` 续跑后输出日期发生漂移。 [大气物理时钟初始化](../src/core_atmosphere/physics/mpas_atmphys_manager.F)

## 三个算例

每个算例目录中的 `README.md` 给出完整步骤，`case.json` 保存本例设置，区域还有 `domain.pts`。分别运行 `download.sh` 和各个 `run.sh` 阶段可逐步检查。完成依赖和 CoLM 原始资料配置后，`run.sh all` 顺序执行全流程。默认将输入下载到该算例的 `data/`，各阶段输出也保存在该算例目录下。 [各算例的下载及运行入口](../examples/cases/README.md)

### 例一：中国区域

[从零运行中国 120 公里 ERA5 算例](../examples/cases/china120/README.md)。从安装和数据目录开始，逐步裁剪网格、制备三类大气输入和 CoLM 地表、跑 12 小时、从 06 UTC 续跑，十年试验有独立的配置与日期控制。

### 例二：美国本土区域

[从零配置美国本土 120 公里 ERA5 算例](../examples/cases/conus120/README.md)。给出 CONUS 多边形、下载三时次大气和两次海表场的命令，以及美国子域的陆面制备、运行和重启步骤。

### 例三：全球区域

[从零配置全球 480 公里 CFSR 算例](../examples/cases/global480/README.md)。给出全球静态网格和单时次 CFSR 的下载命令、大气与陆面初值制作、30 分钟积分以及从第 10 分钟续跑的命令。

### 中国区域十年连续试验

本例以 2001-01-01 00 UTC 起报，连续积分至 2011-01-01 00 UTC。两组共用 ARCO ERA5 大气初值、六小时边界和逐日海表。CoLM 采用 2001 年土地覆盖和固定月 LAI/SAI 季节循环。安装四个程序并设置 `COLM_RAW`、`COLM_RUNTIME`、`COLM_CATALOG` 后，从仓库根目录分步执行。 [独立案例的安装和配置](../examples/cases/china10y/README.md)

```bash
export MPAS_CASES="$MPAS_WORK/cases"
export MPAS_RANKS=16 COLM_RANKS=33 OMP_NUM_THREADS=1
unset MPAS_DATA MPAS_MET MPAS_SST COLM_CASE_NAME
long=examples/cases/china10y
case_dir="$MPAS_CASES/china10y"
bash "$long/run.sh" mesh
bash "$long/download.sh" 2001-01
bash "$long/run.sh" atmos-input 2001-01
bash "$long/run.sh" prepare
bash "$long/run.sh" land-surface
bash "$long/run.sh" land-init
bash "$long/run.sh" run
bash "$long/run.sh" compare
```

`mesh` 下载 UCAR 父网格并裁剪中国域。`download.sh 2001-01` 从公共 ARCO 下载首月区域 NetCDF 到 `data/arco/2001-01/raw/`。`atmos-input` 批量生成 `wps/`，再生成 `case7/mpas.init.nc` 和首月 `forcing/2001-01/`。`prepare` 继续逐月下载和制备，复用核对通过的月份。整段时次包括 14,609 份边界和 3,653 份海表，最后一份位于 `forcing/2011-01/`。气象字段、两个 WPS 前缀和按日期批转换示例见本手册的[下载和转换步骤](#从-google-arco-下载和转换)。

陆面阶段生成实际使用的 `land/colm.nml`、地表参数和 CoLM 冷启动文件。`run/noah/` 与 `run/colm/` 分别保存大气输出和检查点。工作流会在 `<case>/<scheme>.active` 锁文件保护下操作运行目录（先加锁、再清理或归档）：若首次 `run` 在写出任何 `diag.*`/`history.*`/`restart.*` 文件之前失败（例如可执行文件路径错误），修正后可直接重跑 `run` 自动清理空残余目录重试；续跑时以该组最后一个完整检查点为起点，例如 `bash "$long/run.sh" resume --scheme colm --restart-at 2001-01-31T00:00:00`，并在归档后续输出至 `before-resume-*` 前核对 MPAS `restart` + `diag`（时间、格点数、`indexToCellID` 及必需变量）以及 CoLM `restart/const/` 与 `restart/YYYY-DDD-SSSSS/` 中每个非空 `landpatch` 分块的斑块数和必需变量。`diagnostics` 与 `history.*` 流的 `reference_time` 固定为初始起报时间，自定义 `--checkpoint-days` 续跑不会偏移输出日期。两个作业都结束后，`compare` 写 `comparison-monthly.csv`，保存两个方案的月统计量及差值。 [完整命令、产物及校验方法](../examples/cases/china10y/README.md)

## 输出检查和方案比较

1. 核对日志实际选中的 `sf_noahmp` 或 `sf_colm`、结束时间、退出状态和错误计数。检查 `diag` 或 `history` 文件存在，输入和输出的格点 ID 可一一对应。
2. 在诊断流的 field list 使用每行一个变量的格式，按需要加入 `indexToCellID`、`t2m`、`q2`、`hfx`、`lh`、`skintemp`、`rainc`、`rainnc`、`sfcrunoff`、`udrunoff` 等变量。计算空间平均时从网格文件读取 `areaCell` 和陆海掩膜，区域研究通常只比较内部格点（`bdyMaskCell=0`）。
3. 两组按 UTC 时刻匹配。温湿度和通量用同频率样本做时间平均。降水用 `rainc+rainnc` 的时段增量，径流也先求累积量增量。启用 MPAS bucket 时需结合 bucket 计数还原累积量。检查跨重启时间的序列衔接，再计算区域面积加权平均、季节变化及 `CoLM − Noah-MP`。
4. 续跑验证可从同一检查点比较连续积分末时和续跑末时。CoLM 自身的土壤温湿剖面在其原生状态文件中。方案间的土壤比较需要先统一深度区间和单位。

## 常见问题

| 现象 | 检查或处理 |
|---|---|
| 找不到 `netcdf.mod`、PnetCDF 或共享库 | 核对 `NETCDF`、`NETCDFF`、`PNETCDF` 及库目录是否指向同一套兼容的编译环境。 |
| 选择 `sf_colm` 时报构建错误 | 确认实际启动的是 `make gfortran CORE=atmosphere COLM=1` 生成的程序。 |
| MPI 分区找不到，或多 block 检查失败 | 文件后缀必须匹配启动进程数。使用默认进程分解，每进程一个 block。 |
| 区域运行开始时报 LBC 缺失 | 核对首末时次、文件名和 `streams.atmosphere` 的读入间隔，区域边界必须来自同一网格。 |
| CoLM 报 namelist、地表数据或重启缺失 | 核对两个目录 namelist 是否可读，以及 `DEF_dir_output`、`DEF_CASE_NAME`、`DEF_LC_YEAR` 和 UTC 时间戳是否一致。 |
| CoLM 报陆地没有有效斑块 | 核对 MPAS 静态文件、陆海掩膜、区域 ID 映射及 CoLM 文件是否来自同一网格。检查像元间距和 CoLM 经纬度范围。 |
| 两组结果出现输出冲突 | 将 Noah-MP 和 CoLM 的运行目录、日志、MPAS 检查点分别保留。需要多份 CoLM 分支试验时，为检查点配置独立输出目录。 |
| 切换 `OPENMP` 开关或排查是否误用线程库 | 仓库已在 `colm/.bld/.build_flags` 跟踪编译选项，切换 `OPENMP=true/false` 会自动触发 CoLM 全量重编；可用 `ldd "$BIN/atmosphere_model" \| grep gomp` 核对最终可执行文件。 |
| 重启文件已存在导致写入被拒 | 默认 `clobber_mode="never_modify"` 下遇到同名旧重启文件会拒绝覆盖，此时程序会跳过更新 `restart_timestamp`；续跑或复算前应先归档或清理目标目录内的旧重启文件。 |
| 异常中断后残留 `<scheme>.active` 锁文件 | 先查看锁文件中的主机名和 PID 确认对应作业确已退出，再将其改名或移走后重试 `run` 或 `resume`。 |
| 十年算例首次 `run` 失败后重试报错 | 若失败前尚未生成任何 `diag.*.nc`、`history.*.nc` 或 `restart.*.nc`，可直接重跑 `run.sh run` 自动清理残余运行目录并重试，无需手动删除目录或走 `resume`。 |
