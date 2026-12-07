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

`NETCDF`、`NETCDFF` 和 `PNETCDF` 填安装前缀，包含 `include/` 与库目录。若运行时找不到共享库，用集群的环境模块或相应库目录设置 `LD_LIBRARY_PATH`。在 `tms17l` 上曾用 `source /opt/netcdf-stack-env.sh` 加载 GNU 工具链。该服务器上的中国试验工作区是 `/tera11/zhwei/mpas-colm-work`，可在下表所列目录找已有的输入和中间文件。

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

这里使用仓库的 GNU Make 耦合入口。第二次构建用 `AUTOCLEAN=true` 重新编译构建选项有变化的共享代码。编译会在源码根目录生成大气物理查找表链接，运行时需要这些文件。更换 MPI 或编译器时，使用独立构建目录，或先保存所需程序和模板，再以相应的 `CORE` 执行 `make clean` 后重编译。

## 下载和准备输入资料

| 输入 | 用途 | 获取方式 |
|---|---|---|
| MPAS 全球静态网格及图文件 | 已含地形、陆海掩膜和植被等 MPAS 静态场，可直接使用或裁剪区域 | [UCAR 网格和静态文件](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/meshes.html) |
| ERA5 气压层与地面资料 | 真实大气初值、区域侧边界、海温和海冰更新 | [NCAR ERA5 档案](https://gdex.ucar.edu/datasets/d633000/)或 [CDS 气压层](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels)和[单层](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels) |
| UCAR CFSR 样例中间文件 | 2010-10-23 00 UTC 的单时次大气起报资料 | [UCAR 真实资料样例](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/real_data.html) |
| CoLM 原始地表和运行资料 | 土地覆盖、土壤、LAI/SAI、湖深、地形等陆面参数 | 已有数据归档、项目或数据提供方。高分辨率地表资料可从论文所列的数据入口查找。 [数据出处](https://gmd.copernicus.org/articles/18/6517/2025/#section11) |

### MPAS 静态网格和 CFSR 样例

下面同时准备两个分辨率，按需下载即可。静态网格归档内有同网格的图文件。已有 `static.nc` 时可以跳过 MPAS 静态资料插值。只有裸网格时，先下载 WPS 地理资料并解压到 `WPS_GEOG/`。在 case 7 的独立目录里将 `config_geog_data_path` 指向该目录，仅启用 `config_static_interp` 和 `config_native_gwd_static`，将 `&dimensions` 中的四个层数设为 1。把 `input` 流指向裸网格、`output` 流指向 `mesh.static.nc`，用一个 MPI 进程运行。生成的静态文件可以复用。 [MPAS 静态插值说明](https://www2.mmm.ucar.edu/projects/mpas/site/documentation/users_guide/running.html#static-fields) · [WPS 地理资料](https://www2.mmm.ucar.edu/wrf/site/access_code/geog_data.html)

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

### ERA5 下载和转换

- **大气层**用覆盖模式顶的气压层温度、东西风、南北风、比湿和位势。可从 37 层气压资料开始，常用侧边界间隔为 6 小时。
- **冷启动地面场**还需要地面和海平面气压、源网格地形和陆海标记、近地面温湿风、地表温度、积雪及四层土温和土壤含水量。海温和海冰也要覆盖起报时刻。
- **时变海表**通常每日准备海温、海冰浓度及来源网格的陆海标记。下载时间要覆盖运行结束时刻，或覆盖其后的第一个更新时刻。区域裁剪范围需覆盖带侧边界缓冲区的整个 MPAS 网格，再保留插值余量。

采用 **NCAR 原始 NetCDF 档案**时，用 Python 3.11 或更新版本。从 `d633000` 下载气压层日文件、单层月文件及静态陆海掩膜。从 `d633006` 补齐地面气压 `e5.oper.an.ml.128_134_sp.regn320sc.*` 及固定的地表位势 `e5.oper.invariant.128_129_z.regn320sc.2016010100_2016010100.nc`。先补齐以下 24 小时示例所需文件并验证转换，随后按月准备长试验。保留档案中的原始文件名。转换器直接查找 `--path` 指定的目录。文件分开放时，传入以逗号分隔的实际文件所在目录。 [NCAR 变量清单](https://github.com/NCAR/era5_to_int#overview) · [d633006 档案](https://gdex.ucar.edu/datasets/d633006/)

```bash
git clone https://github.com/NCAR/era5_to_int.git "$MPAS_WORK/tools/era5_to_int"
mkdir -p "$MPAS_WORK/data/era5-wps"
cd "$MPAS_WORK/data/era5-wps"
# 此例把气压层、单层、地面气压和静态场分开放，按实际存放路径修改。
era5_dirs=/data/era5/pl,/data/era5/sfc,/data/era5/sp,/data/era5/invariant
python "$MPAS_WORK/tools/era5_to_int/era5_to_int.py" \
    --isobaric --path "$era5_dirs" 2001-01-01_00 2001-01-02_00 6
ls -lh ERA5:2001-01-*
```

采用 **CDS 的 GRIB** 时，在下载页选择上述两类资料，接受数据条款，保存 CDS 生成的 API 请求脚本，按月请求气压层和地面文件。用 WPS `ungrib.exe`、匹配 ERA5 GRIB 编码的 `Vtable` 和 `out_format='WPS'` 转成中间文件，设置所需前缀、UTC 起止时间和 `interval_seconds`。核对 ungrib 日志，确保气压层、比湿、海表和四层土壤所需变量确实写出。通用 ECMWF Vtable 要按具体 GRIB 版本及变量编码核对。 [CDS API 配置](https://cds.climate.copernicus.eu/en/how-to-api) · [WPS 输入和变量表说明](https://www2.mmm.ucar.edu/wrf/site/input_data.html)

已验证的 120 公里中国算例使用 **Google ARCO ERA5** 的中国子域。服务器脚本先提取区域 NetCDF，再写 WPS 中间文件，输出同样交给 `init_atmosphere_model`。在另一台机器复现可走上述 NCAR 或 CDS 路线，核对所用资料的网格、时次和变量。ARCO 区域 NetCDF 不能直接作为 WPS 中间文件使用。 [ARCO ERA5 数据和读取示例](https://github.com/google-research/arco-era5)

### CFSR 连续试验资料

多日或多年 CFSR 试验需要另下六小时档案里的大气分析、地面和土壤场，以及用于海表更新的海温和海冰。用 WPS 分别转换压力层 `pgbh06` 和地面 `flxf06` 产品，可从相应的 `Vtable.CFSR_press_pgbh06` 和 `Vtable.CFSR_sfc_flxf06` 开始，再核对具体时次和变量，按同一 UTC 时刻合并成一套 `CFSR:YYYY-MM-DD_HH` 中间场。跨到 2011 年时，NCAR 对应档案从 1 月 1 日起为 CFSv2，需记录来源切换并核对边界连贯性。 [CFSR 六小时档案](https://gdex.ucar.edu/datasets/d093000/dataaccess/) · [CFSv2 六小时档案](https://gdex.ucar.edu/datasets/d094000/) · [WPS 对应变量表](https://www2.mmm.ucar.edu/wrf/users/tutorial/presentation_pdfs/uk2019/werner_data_util.pdf#page=7)

要同时比较两种大气资料和两种陆面方案，可为 ERA5 和 CFSR 各准备一套完整的大气输入，每套配对运行 Noah-MP 和 CoLM。四组使用同一 MPAS 网格、时段和输出时次。

### CoLM 原始资料和目录

如果在 `tms17l` 工作，可复用 `/shr03/CoLMrawdata` 和 `/shr03/CoLMruntime`。其他机器上，将匹配版本的原始资料和运行辅助文件放在自己的数据目录，按原始资料 namelist 中的子目录和文件命名组织。可先用 `ncdump -h` 检查栅格、变量及年份，再开始耗时的聚合。仓库源码本身不附这些大文件。

还要取得与源码匹配的两份小型目录配置。CoLM-Desktop 对应版本中的原始路径为 `vendor/CoLM202X/run/rawdata/colm2024.nml` 和 `vendor/CoLM202X/run/forcing/ERA5.nml`。如已持有 CoLM-Desktop 源码，按下例复制。保留 `colm2024.nml` 文件名，代码会用它判断部分原始 LAI 数据命名。

```bash
export COLM_DESKTOP=/path/to/CoLM-Desktop
mkdir -p "$MPAS_WORK/data/colm-catalog"
cp "$COLM_DESKTOP/vendor/CoLM202X/run/rawdata/colm2024.nml" "$MPAS_WORK/data/colm-catalog/"
cp "$COLM_DESKTOP/vendor/CoLM202X/run/forcing/ERA5.nml" "$MPAS_WORK/data/colm-catalog/"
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

在 MPAS namelist 的 `&decomposition` 组设置 `config_block_decomp_file_prefix = 'mesh.graph.info.part.'`，运行 16 个进程时程序读取 `mesh.graph.info.part.16`。按实际进程数生成分区文件。预处理用 1 个进程时可采用默认单进程分解。耦合积分采用默认进程分解、每进程一个 block，分组 MPI 至少使用 3 个进程。 [MPAS-Limited-Area](https://github.com/MPAS-Dev/MPAS-Limited-Area)

### 生成大气初值、LBC 和海表更新

每一步用独立目录，复制 `"$BIN/init-defaults/"` 中的 `namelist.init_atmosphere`、`streams.init_atmosphere` 和相应的 `stream_list.init_atmosphere.*`。把本步骤的静态网格、上一步产生的初值和所需 WPS 文件链接进去。以下是对缺省模板的修改，保留文件中的其余配置和流。

| 步骤 | `namelist.init_atmosphere` 关键设置 | `streams.init_atmosphere` 关键设置 |
|---|---|---|
| **case 7** 大气初值 | `config_init_case=7`，start 和 stop 均为起报时间。已有 static 时关闭 `config_static_interp` 和 `config_native_gwd_static`，启用 `config_vertical_grid`、`config_met_interp` 和 `config_frac_seaice`。区域 `config_blend_bdy_terrain=.true.`，全球用 `.false.`。 | `input` 指向 `mesh.static.nc`，`output` 指向 `mpas.init.nc`，保持 `packages="initial_conds"`。 |
| **case 9** 区域侧边界 | `config_init_case=9`，设置驱动的起止时刻，`config_fg_interval=21600` 对应 6 小时。使用 case 7 同一套垂直网格。 | `input` 读 case 7 的 `mpas.init.nc`，另给闲置的 `output` 一个不同文件名。`lbc` 流写 `lbc.$Y-$M-$D_$h.$m.$s.nc`，`output_interval="06:00:00"`、`filename_interval="output_interval"`，保持 `packages="lbcs"`。 |
| **case 8** 海温海冰 | `config_init_case=8`，设置日更新的起止时间，`config_fg_interval=86400`，`config_sfc_prefix` 为含海表场的 WPS 前缀。`&preproc_stages` 中启用 `config_input_sst` 和 `config_frac_seaice`，关闭 `config_static_interp`、`config_native_gwd_static`、`config_vertical_grid`、`config_met_interp`。 | `input` 读 `mesh.static.nc`。`surface` 流写 `sfc_update.nc`，`output_interval="1_00:00:00"`、`filename_interval="none"`，保持 `packages="sfc_update"`。 |

起止时间和 case 编号在 `&nhyd_model` 组。在 `&data_sources` 中设置 `config_met_prefix='ERA5'` 或 `'CFSR'`，使之与文件前缀一致。上面的 NCAR 转换会将海表场写在同一 `ERA5:` 文件中，可以设 `config_sfc_prefix='ERA5'`。区域需要制作 LBC，全球无需运行 case 9。case 8 和 case 9 的流间隔必须与 `config_fg_interval` 相等。 [UCAR case 7/8/9 说明](https://www2.mmm.ucar.edu/projects/mpas/site/documentation/users_guide/model_options.html)

维度和单位要与实际中间文件一致。已验证的 ERA5 配置在 `&dimensions` 中使用 `config_nvertlevels=55`、`config_nsoillevels=4`、`config_nfgsoillevels=4`、`config_nfglevels=38`（37 个气压层加近地面记录），在 `&vertical_grid` 中设置 `config_ztop=30000.0` 和地形混合选项，在 `&data_sources` 中设置 `config_use_spechumd=.true.`。使用 UCAR 的 CFSR 样例时可用 `config_nfglevels=38` 和 `config_use_spechumd=.false.`。更换气象来源时，查看初始化日志的层数及字段检查结果。

在配置完整的各步骤目录运行：

```bash
export OMP_NUM_THREADS=1
mpiexec -n 1 "$BIN/init_atmosphere_model" > stdout.log 2>&1
```

完成后检查初始化日志和 NetCDF 维度。区域 LBC 要从起报时刻开始，每个要求的时次都有文件，并至少覆盖结束时刻。海表更新文件也需覆盖运行所需的时次。长试验可以按月制作 LBC 和每日海表文件，逐月核对时间连续性以及跨月交接的 00 UTC 记录。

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
    DEF_USE_LCT = .true.
    DEF_USE_PFT = .false.
    DEF_USE_PC = .false.
    DEF_PIO_groupsize = 4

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

    DEF_USE_SoilInit = .false.
    DEF_USE_SnowInit = .false.
    DEF_USE_SOILPAR_UPS_FIT = .false.
    DEF_USE_GridRiverLakeFlow = .false.
    DEF_Aerosol_Readin = .false.
/
```

这里采用 CoLM 自身的冷启动土壤和雪状态，MPAS Noah-MP 的初始土壤状态来自大气预处理。若比较长时陆面反馈，应记录初始化差异并单独检查初期过渡段。耦合版要求河道路由、BGC、灌溉、动态土地利用变化、物质输运、强迫降尺度、外部臭氧或气溶胶、卫星发射率、虚拟 WMO 斑块和离线基流优化处于关闭状态。从已验证的 LCT 配置起步时，保持其余可选功能的默认关闭设置。 [在线初始化检查](../colm/mpas_colm_land.F90)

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
    config_lsm_scheme = 'sf_colm'
    config_colm_namelist = '/absolute/path/to/colm.nml'
/
```

CoLM 要求 MPAS 使用 Gregorian 历法和整秒时钟，近地层方案启用，PBL 时间步与动力时间步相同。保留 `config_pbl_interval='none'` 可让 PBL 沿用动力时间步。若设置 `config_colm_co2`，单位是 mol/mol。Noah-MP 组将 `config_lsm_scheme` 改为 `'sf_noahmp'`，可以省去 `config_colm_namelist`。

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

设置 `config_do_restart=.true.`，把 `config_start_time` 改为这对检查点的时刻。也可用 `config_start_time='file'` 读取正确的 `restart_timestamp`。按新起止时间继续提供 LBC 和海表数据。两种陆面方案分别保存并使用各自的重启文件。 [MPAS-CoLM 重启写出代码](../src/core_atmosphere/mpas_atm_core.F)

## 三个算例

### 例一：中国区域

这个例子采用 120 公里父网格 `x1.40962`，ERA5 起报时间为 **2001-01-01 00 UTC**。先做 12 小时成对试跑。以下域定义是实际裁剪时采用的输入。裁剪工具会生成边界缓冲区，最终范围以输出网格为准。

```text
Name: china120
Type: custom
Point: 36.0, 104.0
55.0, 71.0
55.0, 136.0
17.0, 136.0
17.0, 71.0
```

把它保存为 `china120.pts`，在算例的网格目录内运行：

```bash
python "$MPAS_WORK/tools/MPAS-Limited-Area/create_region" china120.pts \
    "$MPAS_WORK/data/mpas120/x1.40962.static.nc"
mv china120.region.nc mesh.static.nc
cp china120.graph.info mesh.graph.info
gpmetis mesh.graph.info 16
```

1. 建 00、06、12 UTC 的 LBC，并准备 1 月 1 日和 2 日 00 UTC 海表输入。ARCO 方案的资料取自 **5–71°N、53–154°E**。换网格时重新核对边界外缘是否都被覆盖。
2. 用父网格生成 0.125° 的 CoLM 栅格并映射到区域 ID。按上面的 `colm.nml` 思路使用 2001 年陆面资料，制备 00 UTC 冷启动状态。
3. 两种方案均用 16 进程、300 秒步长、相同 ERA5 输入跑到 12 UTC。此前同网格 3,397 格点已完成这两组试跑。
4. 做 2001–2010 年连续对照时，把 MPAS 和 CoLM 的停止时间都延长至 `2011-01-01_00:00:00`，补齐六小时侧边界和逐日海表文件。两组使用相同的输出时刻和独立的检查点。需要跨年变化的植被叶面积指数（LAI）时，使用 `DEF_LAI_MONTHLY=.true.`、`DEF_LAI_CHANGE_YEARLY=.true.`，并在 `mksrfdata.x` 前准备覆盖这些年份的原始 LAI。固定季节循环的试验可用月 LAI、设 `DEF_LAI_CHANGE_YEARLY=.false.`，按 `DEF_LC_YEAR` 生成一套月场供各年循环使用。

### 例二：美国本土区域

本例示范将相同流程移到美国本土，使用 120 公里网格和同批 ERA5 资料。区域配置采用 MPAS-Limited-Area 随附的 CONUS 多边形。下面是配置示例，尚未在本项目跑完整套美国算例。

```bash
python "$MPAS_WORK/tools/MPAS-Limited-Area/create_region" \
    "$MPAS_WORK/tools/MPAS-Limited-Area/docs/points-examples/conus.custom.pts" \
    "$MPAS_WORK/data/mpas120/x1.40962.static.nc"
mv conus.region.nc mesh.static.nc
cp conus.graph.info mesh.graph.info
gpmetis mesh.graph.info 16
```

1. 先按裁剪后 `latCell`、`lonCell` 和边界范围决定 ERA5 下载框。采用东西经表示时，确认美国经度的负号，或在转换时统一 0–360° 经度坐标。用覆盖整个区域的资料生成 case 7、9、8 输出。
2. 复用同一 120 公里父网格栅格，重新映射成 CONUS 区域 ID。将 `DEF_CASE_NAME` 改为 `conus120`，用美国区域的 CoLM 经纬边界和独立输出路径重新运行 `mksrfdata.x` 和 `mkinidata.x`。
3. 分别配置 `sf_noahmp` 与 `sf_colm`，短试跑可仍选 2001-01-01 00–12 UTC、16 进程、300 秒，保持 `config_apply_lbcs=.true.`。两组共享这份 CONUS 的初值、海表和 LBC；输出各自存放。美国域需重新制作陆面参数和边界，全球父静态文件与原始资料可以共享。

### 例三：全球区域

使用原始 **480 公里 x1.2562** 静态网格和 **2010-10-23 00 UTC** CFSR 起报资料。先用 30 分钟检验从数据读入到陆面反馈的链路。全球的完整 CoLM 预处理要处理所有原始陆地，明显比区域短跑的制备耗时。

1. 将 `x1.2562.static.nc` 和同网格图文件放入网格目录，采用 `gpmetis mesh.graph.info 4` 生成分区。CFSR 文件链接到 case 7 的目录，只做起报初值，设 `config_met_prefix='CFSR'` 且 `config_blend_bdy_terrain=.false.`。
2. 直接栅格化全球父网格，不需区域裁剪或 ID 转换：

   ```bash
   python "$MPAS_SRC/colm/mpas_to_colm_mesh.py" \
       "$MPAS_WORK/data/mpas480/x1.2562.static.nc" global480.colm.nc --resolution 0.25
   ```

3. CoLM 用全球范围、`DEF_LC_YEAR=2010`、起报时刻 2010-10-23 00 UTC，生成整场陆面数据和初值。原始掩膜中有 660 个陆地格点；此前已核对这些 ID 均有 CoLM 斑块。
4. 两组用 4 进程、600 秒步长、`config_len_disp=480000.0`、`config_apply_lbcs=.false.`。本例使用单时次 CFSR 短跑，海表维持初值，设 `config_sst_update=.false.`。延长为气候试验时，准备全球、随时变化的海温与海冰，并用 case 8 生成输入流。完整陆海掩膜的 Noah-MP 已通过 24 小时测试。已验证的全球 CoLM 24 小时重启试跑采用三个测试陆地格点。 [现有验证范围](../colm/README.md#验证范围)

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
