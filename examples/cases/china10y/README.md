# 中国区域十年算例（从空目录开始）

本例用 ARCO ERA5 驱动 MPAS，在 120 公里的中国区域网格上分别运行 Noah-MP 和 CoLM。模拟从 **2001-01-01 00 UTC** 到 **2011-01-01 00 UTC**，覆盖 2001–2010 年。初值、边界、陆面参数和重启文件均在本算例目录生成。

本目录包括 [case.json](case.json)、[区域定义](domain.pts)、[下载脚本](download.sh)、[运行入口](run.sh)、[ARCO 下载程序](arco/fetch.py)、[WPS 批转换程序](arco/to_wps.py) 和[按月对比程序](compare_monthly.py)。默认用 16 个进程做大气预处理和积分，用 33 个进程制备 CoLM 陆面资料。两组大气方案共享 ERA5 初值、边界和海表输入，各自保存陆面状态与输出。

## 1. 建立新目录并安装

以下命令在 Bash 中执行。示例位置在 `tms17l` 的 `/tera11/zhwei/` 下，目录名可自行调整。

```bash
export MPAS_WORK=/tera11/zhwei/mpas-colm-china10y
export MPAS_CASES="$MPAS_WORK/cases"
export MPAS_SRC="$MPAS_WORK/source"
export BIN="$MPAS_WORK/bin"
export TMPDIR="$MPAS_WORK/tmp"
mkdir -p "$MPAS_WORK" "$BIN" "$TMPDIR"
git clone https://github.com/zhongwangwei/MPAS-CoLM.git "$MPAS_SRC"
cd "$MPAS_SRC"
```

下面从 tms17l 已安装的 GNU Fortran、MPICH、NetCDF 和 BLAS/LAPACK 开始，将 PnetCDF 和 METIS 装到本次试验目录。其他 Linux 机器按[安装章节](../../../docs/user-guide.zh-CN.md#安装与编译)设置同一套编译器、MPI 和库路径。已有相同 MPI 构建的 PnetCDF 时，可以直接设置 `PNETCDF` 指向其安装前缀。已有 METIS 时，设置 `GPMETIS` 指向 `gpmetis`。

```bash
source /opt/netcdf-stack-env.sh
export NETCDF="$(nf-config --prefix)"
unset PIO NETCDFF
export PNETCDF="$MPAS_WORK/tools/pnetcdf"
mkdir -p "$MPAS_WORK/tools/metis"
(
    cd "$MPAS_WORK/tools"
    curl -fL --retry 3 -O https://parallel-netcdf.github.io/Release/pnetcdf-1.14.1.tar.gz
    printf '%s\n' '48fe2ec23e09a8b16e5af4ce0fb0f2caa46b427d  pnetcdf-1.14.1.tar.gz' | sha1sum -c -
    tar -xzf pnetcdf-1.14.1.tar.gz
    cd pnetcdf-1.14.1
    ./configure --prefix="$PNETCDF" --with-mpi="$(dirname "$(dirname "$(command -v mpicc)")")" \
        --disable-maintainer-mode --enable-shared --disable-static --disable-fortran --disable-cxx CFLAGS=-O1
    make -j8
    make install
)
export PATH="$PNETCDF/bin:$PATH"
export LD_LIBRARY_PATH="$PNETCDF/lib:${LD_LIBRARY_PATH:-}"
(
    cd "$MPAS_WORK/tools/metis"
    apt-get download metis libmetis5
    for deb in ./*.deb; do dpkg-deb -x "$deb" install; done
)
export GPMETIS="$MPAS_WORK/tools/metis/install/usr/bin/gpmetis"
export LD_LIBRARY_PATH="$MPAS_WORK/tools/metis/install/usr/lib/x86_64-linux-gnu:$LD_LIBRARY_PATH"
"$GPMETIS" -help >/dev/null
pnetcdf-config --version
```

在源码目录编译初始化、双方案积分和两个陆面制备程序。`CORE=atmosphere COLM=1` 默认按 `OPENMP=false` 编译（如需启用可传 `OPENMP=true`），`colm/Makefile` 会通过 `colm/.bld/.build_flags` 自动跟踪编译与 OpenMP 选项并在切换时全量重编 CoLM 目标文件；若 NetCDF 头文件不在系统默认目录，编译 `mksrfdata.x` / `mkinidata.x` 时补充 `NETCDF_INC="${NETCDFF:-$NETCDF}/include"`。开新终端时重新设置库路径和下文的环境变量，再提交作业。 [PnetCDF 发布档案](https://parallel-netcdf.github.io/wiki/Download.html)

```bash
cd "$MPAS_SRC"
make -j4 gfortran CORE=init_atmosphere
cp init_atmosphere_model "$BIN/"
make -j4 gfortran CORE=atmosphere COLM=1 AUTOCLEAN=true
cp atmosphere_model "$BIN/"
mkdir -p "$BIN/atmosphere-defaults"
cp default_inputs/namelist.atmosphere default_inputs/streams.atmosphere \
   default_inputs/stream_list.atmosphere.* "$BIN/atmosphere-defaults/"
make -C colm mksrfdata.x mkinidata.x FF='mpif90 -fopenmp' CC=mpicc
cp colm/run/mksrfdata.x colm/run/mkinidata.x "$BIN/"
ls -lh "$BIN"/{init_atmosphere_model,atmosphere_model,mksrfdata.x,mkinidata.x}
```

ARCO 下载需要 Python 3.11 或更新版本、下列 Python 包和系统的 Blosc 动态库。tms17l 的系统 Python 已具备这些包。其他 Linux 机器可用系统包或环境模块提供 `libblosc`。若系统 Python 缺包，使用带 `venv` 和 `pip` 的 Python 创建独立环境：

```bash
if ! python3 -c 'import numpy, scipy, netCDF4, requests, numcodecs'; then
    python3 -m venv "$MPAS_WORK/venv"
    source "$MPAS_WORK/venv/bin/activate"
    python3 -m pip install numpy scipy netCDF4 requests numcodecs
fi
python3 --version
python3 -c 'import numpy, scipy, netCDF4, requests, numcodecs'
```

## 2. 配置 CoLM 原始地表资料

CoLM 需要土地覆盖、月 LAI/SAI、植被高度、湖深、土壤和地形，以及所用物理过程的运行表。这里采用 **2001 年土地覆盖**和**固定的 2001 年月 LAI/SAI 季节循环**。每年的植被季节变化按这套月场循环。选择逐年变化的地表输入时，需要另按所选年份制备，避免用本例的固定年份设置混合比较。

```bash
# tms17l 共享资料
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

在其他机器上，按地表资料入口获取匹配版本的 CoLM 原始数据与运行表，保留原有子目录，并按实际位置设置 `COLM_RAW` 和 `COLM_RUNTIME`。目录配置来自本仓库所用 CoLM-Desktop 源码版本。在线积分时，MPAS 提供 CoLM 的逐步大气强迫。 [CoLM 原始资料对应关系](../../../docs/user-guide.zh-CN.md#colm-原始资料和目录) · [高分辨率地表数据出处](https://gmd.copernicus.org/articles/18/6517/2025/#section11)

## 3. 下载父网格并生成区域网格

```bash
cd "$MPAS_SRC"
unset MPAS_DATA COLM_CASE_NAME MPAS_MET MPAS_SST
export MPAS_RANKS=16 COLM_RANKS=33 OMP_NUM_THREADS=1
example=examples/cases/china10y
case_dir="$MPAS_CASES/china10y"
bash "$example/run.sh" mesh
```

`mesh` 会从 UCAR 获取 `x1.40962_static.tar.gz`，在 `$case_dir/data/` 解压出父网格和图文件。若没有 MPAS-Limited-Area，脚本会从上游下载工具。随后用本例 `domain.pts` 裁剪出 3,397 个大气格点，生成 16 进程分区，再用 0.125° 像元生成 CoLM 到区域格点 ID 的映射。核对 `mesh/mesh.static.nc`、`mesh/mesh.graph.info.part.16` 和 `mesh/colm.mesh.nc`。 [UCAR 静态网格](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/meshes.html)

## 4. 从公共 ARCO 下载气象输入

下载使用中国区域 **5–71°N、53–154°E**。从公开 Google ARCO Zarr 读取，保存的是区域 NetCDF。程序以 1° 网格为输出，将较细的海表等字段选到同一坐标。压力层包括 37 层温度、风、比湿和位势。逐六小时大气记录还含地表位势。起报时刻另外补齐 2 米气温和露点、10 米风、地面和海平面气压、地表肤温、积雪、四层土温和四层土壤含水量。每日 00 UTC 保存海温、海冰及源陆海掩膜。 [Google ARCO ERA5 公共资料](https://github.com/google-research/arco-era5)

先下载第一个月，核对变量和时间：

```bash
bash "$example/download.sh" 2001-01
ls -lh "$case_dir/data/arco/2001-01/raw" | head -10
ncdump -h "$case_dir/data/arco/2001-01/raw/era5-2001010100.nc"
ncdump -v time "$case_dir/data/arco/2001-01/raw/era5-2001013118.nc" | tail -8
```

`download.sh 2001-01` 只下载 1 月。省略月份会按顺序下载整个试验时段。已核对的文件会复用，中断后重新执行原命令即可。默认 2001-01 到 2010-12 各处理本月的时次，并在 `2011-01` 补上 2011-01-01 00 UTC 终点。因此共需 **14,609 个大气时次**和 **3,653 个海表时次**。将原始 NetCDF、WPS 和 MPAS 输入留在这个 case 的目录内。

## 5. 批转换 WPS，并制作 MPAS 初边值

```bash
bash "$example/run.sh" atmos-input 2001-01
ncdump -v xtime "$case_dir/case7/mpas.init.nc" | tail -8
ls -lh "$case_dir/forcing/2001-01/case9/lbc.2001-01-01_00.00.00.nc"
ncdump -v xtime "$case_dir/forcing/2001-01/case8/sst.2001-01-31.nc" | tail -8
```

`atmos-input` 直接读该月 `raw/`，再由 [to_wps.py](arco/to_wps.py) 按日期批量生成 `wps/`。大气前缀为 `ERA5:`，海表前缀为 `ERA5_SST:`。批转换会根据时次区分大气起报场、六小时侧边界和每日海表，检查 NetCDF 的时间、坐标与必需字段。相同 NetCDF 约定下可以处理 ARCO 数据源所覆盖的其他年月。更换区域时，要重新核对下载框是否覆盖新网格的边界外缘。来自其他数据源的 NetCDF 需先统一字段、单位和网格，或采用与该数据源相配的转换方式。

例如单独下载、转换 2006 年 2 月，可执行下面三条命令。`--initial` 始终取整场试验的起报时刻，`--start` 和 `--end` 控制本批记录且包含两端。常规全流程由 `prepare` 自动传入这些参数。

```bash
month_dir="$case_dir/data/arco/2006-02"
dates=(--start 2006-02-01T00:00:00 --end 2006-02-28T18:00:00 --initial 2001-01-01T00:00:00)
python3 "$example/arco/fetch.py" "${dates[@]}" --output "$month_dir/raw"
python3 "$example/arco/to_wps.py" "${dates[@]}" --input "$month_dir/raw" --output "$month_dir/wps"
```

随后分别调用 MPAS 的三个初始化步骤：

| 步骤 | 读取和处理 | 写出 |
|---|---|---|
| case 7 | 只在整个试验首时刻运行。读取区域静态网格与起报 WPS 场，做地形混合，生成 55 层、30 公里模式顶的大气网格，并写 Noah-MP 的初始土壤。 | `case7/mpas.init.nc` |
| case 9 | 每月用同一初值网格，读取本月六小时 WPS 大气场。 | `forcing/YYYY-MM/case9/lbc.YYYY-MM-DD_HH.mm.ss.nc` |
| case 8 | 每月用区域静态网格，每日读 00 UTC 海表 WPS 场。海表单独转换，输入包含海温、海冰和源陆海掩膜。 | `forcing/YYYY-MM/case8/sst.YYYY-MM-DD.nc` |

可直接查看生成的 namelist 和 streams，其中 `config_init_case` 分别为 7、9、8，侧边界和海表的 `config_fg_interval` 分别是 21600 秒和 86400 秒。

```bash
cat "$case_dir/case7/namelist.init_atmosphere"
cat "$case_dir/forcing/2001-01/case9/namelist.init_atmosphere"
cat "$case_dir/forcing/2001-01/case8/streams.init_atmosphere"
```

1 月对应 124 份 LBC 和 31 份日海表。下一月的 1 日 00 UTC 记录由下一月生成。每月只有在所有期望文件的 `xtime`、格点数以及海洋 SST/海冰检查通过后，才会发布成正式的 `forcing/YYYY-MM/`。失败的工作目录保留为 `YYYY-MM.pending-*/`，可直接查看里面的 namelist、streams 和 `stdout.log`。修正后重跑该月，已核对的原始 NetCDF 和 WPS 中间场仍可复用。

完成首月检查后，用下面的命令按月完成其余时段。`prepare` 会对每个月先下载再制备，已通过检查的月份会跳过。也可以用同一命令只重做指定月份。

```bash
bash "$example/run.sh" prepare
# 仅处理一个月的例子
# bash "$example/run.sh" prepare 2006-03

test -s "$case_dir/forcing/2011-01/case9/lbc.2011-01-01_00.00.00.nc"
test -s "$case_dir/forcing/2011-01/case8/sst.2011-01-01.nc"
find "$case_dir/forcing" -type f -name 'lbc.*.nc' -path '*/????-??/case9/*' | wc -l
find "$case_dir/forcing" -type f -name 'sst.*.nc' -path '*/????-??/case8/*' | wc -l
```

## 6. 制作 CoLM 地表和冷启动

```bash
bash "$example/run.sh" land-surface
bash "$example/run.sh" land-init
tail -8 "$case_dir/land/mksrfdata.log"
tail -8 "$case_dir/land/mkinidata.log"
ls -ld "$case_dir/land/china10y"/{landdata,restart/const,restart/2001-001-00000}
```

`land-surface` 读取区域 CoLM 网格和原始地表资料，用 `mksrfdata.x` 制备斑块与地表参数。`land-init` 读取上述参数，用 `mkinidata.x` 生成与 2001-01-01 00 UTC 配对的陆面冷启动。两步共用这场十年试验的 `land/colm.nml`。CoLM 与 Noah-MP 各自使用相应陆面初始状态。

查看写入本次 `colm.nml` 的土地覆盖、LAI 和时间设置：

```bash
grep -E 'DEF_LC_YEAR|DEF_LAI_|DEF_simulation_time%' "$case_dir/land/colm.nml"
```

`DEF_LC_YEAR = 2001`、`DEF_USE_LCT = .false.`、`DEF_USE_PC = .true.`、`DEF_FAST_PC = .true.`、`DEF_PC_CROP_SPLIT = .true.`、`DEF_PC_RAD_1D = .true.`、`DEF_RSS_SCHEME = 5`、`DEF_USE_SNICAR = .true.`、`DEF_Aerosol_Readin = .true.`、`DEF_Aerosol_Clim = .true.`、`DEF_LAI_MONTHLY = .true.`、`DEF_LAI_CHANGE_YEARLY = .false.`。若 `COLM_RUNTIME/soilstate.nc` 存在，工作流自动开启 `DEF_USE_SoilInit = .true.` 和 `DEF_USE_SnowInit = .true.`（否则退回 CoLM 冷启动）。`DEF_simulation_time` 使用 UTC、300 秒步长，从 2001-01-01 到 2011-01-01。更改地表资料年份需要重新制备陆面资料和冷启动。

如果第一次地表制作失败，先检查 `land/mksrfdata.log` 中的输入路径，确认 MPI 已退出，再把失败的 `land/` 目录改名保存。修正输入后依次执行 `land-surface` 和 `land-init`。

## 7. 运行、续跑和对比

输入齐全后依次启动两组，或在不同作业中分别用 `--scheme noah` 与 `--scheme colm`。各 MPI 任务需要足够的资源。

```bash
bash "$example/run.sh" run
bash "$example/run.sh" compare
head "$case_dir/comparison-monthly.csv"
```

在 tms17l 上有 32 个可用进程时，可把上面的 `run` 换成两个并行作业。两条命令同时提交后，等两组都到 2011-01-01 00 UTC 再执行 `compare`。

```bash
nohup bash "$example/run.sh" run --scheme noah > "$case_dir/noah.log" 2>&1 </dev/null &
nohup bash "$example/run.sh" run --scheme colm > "$case_dir/colm.log" 2>&1 </dev/null &
```

积分步长为 300 秒，侧边界每六小时更新，海表每日更新。大气侧默认启用 `config_ysu_topo_wind = 2`（Jiménez & Dudhia 2012 纯次网格方差拖曳），可通过 `--ysu-topo-wind {0,1,2}` 覆盖；CO₂ 默认为 `'fixed'`（Registry 默认 `0.000379` mol/mol），可用 `--co2-scenario`（如 `historical`）或 `--colm-co2` 调整。大气诊断每六小时写一次（默认包含步长级 `t2m_min` 与 `t2m_max`），`diagnostics` 和 `output`（`history.*`）流均显式将 `reference_time` 固定为整场试验的初始起报时间，即使设置自定义 `--checkpoint-days` 续跑也不会漂移输出日期。默认每 30 天写一对 MPAS/CoLM 检查点。两组分别保存在 `run/noah/`、`run/colm/`，CoLM 状态写入本算例 `land/china10y/restart/`。MPAS 的降水 bucket 关闭，以便对累计量做时间差。 `comparison-monthly.csv` 按区域内部陆地进行面积加权，比较月均 2 米气温、湿度、地表肤温和通量，以及月降水和径流增量。

工作流会在操作运行目录前先取得 `$case_dir/<scheme>.active` 独占锁：
- **首次运行失败重试**：如果首次 `run` 在写出任何 `diag.*.nc`、`history.*.nc` 或 `restart.*.nc` 之前退出（例如 `MPAS_ATM_EXE` 路径写错），修正后直接重跑 `run.sh run` 即可安全清理空/残余运行目录并重试。
- **续跑前校验与归档**：`resume` 在将检查点之后的输出移入 `before-resume-*/` 前，会先校验目标检查点时刻的 MPAS `restart` 与 `diag`（时间戳、`nCells`、`indexToCellID` 和必需变量），并对 CoLM 核对 `restart/const/` 与 `restart/YYYY-DDD-SSSSS/` 中所有非空 `landpatch` 分块的斑块数及必需状态变量。

中断后先检查各组日志与检查点。确认该组的 MPI 进程已停止，再给出 UTC 检查点。例如第一个默认检查点为 2001-01-31 00 UTC。CoLM 还须有同一时刻的 `restart/2001-031-00000/` 和 `restart/const/`。

```bash
find "$case_dir/run" -type f -name 'restart.????-??-??_??.??.??.nc' | sort | tail -12
bash "$example/run.sh" resume --scheme noah --restart-at 2001-01-31T00:00:00
bash "$example/run.sh" resume --scheme colm --restart-at 2001-01-31T00:00:00
bash "$example/run.sh" compare
```

续跑保留检查点之前的诊断，将该组检查点之后的旧输出保存至该组 `before-resume-*/`，再接着输出到原时间序列。检查点必须与六小时诊断和半小时辐射时钟对齐。若异常中断留下 `<scheme>.active`，先查里面的主机与 PID 确认作业确已停止，再将旧标记改名保存。续跑完成后再做两组对照。

## 8. 两天验证和后台全流程

可在另一套空目录用同一脚本验证跨月、末时次和续跑。给每条命令使用同一组日期与检查点间隔参数：

```bash
export MPAS_CASES="$MPAS_WORK/smoke-cases"
short=(--start 2001-01-30T00:00:00 --stop 2001-02-01T00:00:00 --checkpoint-days 1)
bash "$example/run.sh" all "${short[@]}"
smoke="$MPAS_CASES/china10y"
cp "$smoke/comparison-monthly.csv" "$smoke/comparison-before-resume.csv"
bash "$example/run.sh" resume --scheme noah --restart-at 2001-01-31T00:00:00 "${short[@]}"
bash "$example/run.sh" resume --scheme colm --restart-at 2001-01-31T00:00:00 "${short[@]}"
bash "$example/run.sh" compare "${short[@]}"
cmp "$smoke/comparison-before-resume.csv" "$smoke/comparison-monthly.csv"
```

正式试验可在新目录将全部步骤放到后台，断开 SSH 后作业仍在服务器上运行。已经分步做过部分准备时，直接继续对应阶段，省去重做完整网格和陆面预处理。

```bash
export MPAS_CASES="$MPAS_WORK/cases"
cd "$MPAS_SRC"
nohup bash examples/cases/china10y/run.sh all > "$MPAS_WORK/china10y.log" 2>&1 </dev/null &
echo "$!" > "$MPAS_WORK/china10y.pid"
tail -f "$MPAS_WORK/china10y.log"
```

如只想在后台下载并制作大气输入，生成网格后可把 `all` 换成 `prepare`。

## 验证记录

在 `tms17l` 上从公共源重新下载了父网格和 2001-01-30 至 2001-02-01 的 ARCO 资料，制成 9 份 LBC 和 3 份逐日海表，并从共享原始地表资料重新生成了 CoLM 参数和冷启动。两种方案各用 16 个进程完成 48 小时积分，从 1 月 31 日 00 UTC 续跑到终点。续跑后的四个诊断时次中，九项诊断与连续积分的格点值在 `rtol=1e-6`、`atol=1e-6` 容差内一致。对照 CSV 逐字节相同。

源码安装在另一新目录核对，四个程序均成功构建。也单独从公共 ARCO 下载、转换了十年试验的 2011-01-01 00 UTC 终点。上述试验验证了全流程的短时运行与终点资料获取。十年全时段积分和月统计仍待验收。
