# 中国区域实操（china120）

本目录保存本例的[运行设置](case.json)、[下载入口](download.sh)和[运行入口](run.sh)。完成第 1 节的环境和 CoLM 资料设置后，可以逐项运行，也可以在仓库根目录执行完整流程：

```bash
bash examples/cases/china120/run.sh all
```

`all` 依次下载资料、生成网格、生成大气初边值与 CoLM 陆面输入、运行两组、检查续跑、写出对照表。初次用一个空的算例目录，输出默认为 `$MPAS_WORK/cases/china120/`。已有输入时按下文运行所需的阶段。

本例从 2001-01-01 00 UTC 起报，到当天 12 UTC 结束。对同一中国区域网格、ERA5 初值、边界和海表输入，分别跑 Noah-MP 和 CoLM。初次做算例建议先完成这 12 小时，再准备十年连续试验。

## 1. 环境和工作目录

先完成[编译与安装](../../../docs/user-guide.zh-CN.md#安装与编译)。以下示例假定源码在 `$MPAS_WORK/source`，四个程序在 `$MPAS_WORK/bin`，Python 环境包含 NumPy、SciPy 和 netCDF4，`mpiexec`、`gpmetis`、`curl` 和 `ncdump` 在 `PATH` 上。CoLM 需要[原始陆面资料与两个目录配置](../../../docs/user-guide.zh-CN.md#colm-原始资料和目录)。

在 Bash 中按实际安装位置调整下面前四个变量。其余命令在同一终端执行。

```bash
export MPAS_WORK=/tera11/zhwei/mpas-colm-work/china-tutorial
export MPAS_SRC="$MPAS_WORK/source"
export COLM_RAW=/shr03/CoLMrawdata COLM_RUNTIME=/shr03/CoLMruntime
export COLM_CATALOG="$MPAS_WORK/data/colm-catalog"
export BIN="$MPAS_WORK/bin"
export MPAS_CASES="$MPAS_WORK/cases"
export MPAS_RANKS=16 COLM_RANKS=33 OMP_NUM_THREADS=1
mkdir -p "$MPAS_WORK/tools" "$COLM_CATALOG"
catalog_source=https://raw.githubusercontent.com/zhongwangwei/CoLM-Desktop/4713abfc04cc17691e3a6777baf33d0fba85f97e/vendor/CoLM202X/run
curl -fL --retry 3 "$catalog_source/rawdata/colm2024.nml" -o "$COLM_CATALOG/colm2024.nml"
curl -fL --retry 3 "$catalog_source/forcing/ERA5.nml" -o "$COLM_CATALOG/ERA5.nml"
if [[ ! -d "$MPAS_SRC/.git" ]]; then
    git clone https://github.com/zhongwangwei/MPAS-CoLM.git "$MPAS_SRC"
fi
cd "$MPAS_SRC"
if [[ ! -d "$MPAS_WORK/tools/MPAS-Limited-Area" ]]; then
    git clone https://github.com/MPAS-Dev/MPAS-Limited-Area.git "$MPAS_WORK/tools/MPAS-Limited-Area"
fi
```

若沿用 `tms17l` 上已编译的程序，在后续步骤前执行下面这段。另一个工作目录里的资料与结果只读复用。

```bash
source /opt/netcdf-stack-env.sh
export ARCHIVE=/tera11/zhwei/mpas-colm-work
export LD_LIBRARY_PATH="$ARCHIVE/deps/cfast/install/lib:${LD_LIBRARY_PATH:-}"
export MPAS_INIT_EXE="$ARCHIVE/mpas-cfast/init_atmosphere_model"
export MPAS_ATM_EXE="$ARCHIVE/atmosphere/atmosphere_model"
export MPAS_TEMPLATES="$ARCHIVE/atmosphere/default_inputs"
export MPAS_TABLES="$ARCHIVE/atmosphere"
export COLM_PREP_BIN=/tera11/zhwei/mpas-colm-build/colm-relink/run
export MPAS_LIMITED_AREA="$ARCHIVE/deps/MPAS-Limited-Area"
```

## 2. 从公共 ERA5 下载气象资料

本例可以选择 ARCO 区域 NetCDF 或 NCAR 公开档案。下面先给出从公共 ARCO 数据源开始的步骤。所需时次为 2001-01-01 00、06、12 UTC 的大气场，以及 1 月 1 日、2 日 00 UTC 的海表场。

### 在空目录下载 ARCO 并批量转换

下载需要 Python 的 `requests`、`numcodecs` 和系统 Blosc 动态库。tms17l 的系统 Python 已安装这两个包。其他机器可在自己的 Python 环境中用 `python3 -m pip install requests numcodecs` 补齐。下载会提取 5–71°N、53–154°E，保存区域 NetCDF。以下命令先下载静态父网格，再直接请求公共 ARCO 资料。

```bash
cd "$MPAS_SRC"
python3 -c 'import requests, numcodecs'
case_dir="$MPAS_CASES/china120"
export MPAS_DATA="$case_dir/data"
python3 examples/fetch_inputs.py mesh120
arco=examples/cases/china10y/arco
arco_dates=(--start 2001-01-01T00:00:00 --end 2001-01-02T00:00:00 --initial 2001-01-01T00:00:00)
python3 "$arco/fetch.py" "${arco_dates[@]}" --output "$MPAS_DATA/arco/raw"
python3 "$arco/to_wps.py" "${arco_dates[@]}" \
    --input "$MPAS_DATA/arco/raw" --output "$MPAS_DATA/arco/wps"
export MPAS_MET="$MPAS_DATA/arco/wps"
export MPAS_SST="$MPAS_MET"
ls -lh "$MPAS_MET"/{ERA5:,ERA5_SST:}*
```

转换器按日期循环，并在起报时刻加入冷启动字段。上述日期范围还会生成 00/06/12 之外的末尾大气记录，MPAS 短跑只读取所需时次。此转换器面向本仓库约定的 ARCO 区域 NetCDF，可以处理其他年月。十年分月下载、转换及末时次管理使用[独立十年算例](../china10y/README.md)。 [Google ARCO 资料来源](https://github.com/google-research/arco-era5)

### 使用 NCAR 档案下载入口

```bash
cd "$MPAS_SRC"
unset MPAS_DATA MPAS_MET MPAS_SST
bash examples/cases/china120/download.sh
ls -lh "$MPAS_CASES/china120/data/era5-pilot/wps"
```

下载器获取 120 公里父网格、所需时次的公开 NCAR ERA5 气压层和地面文件，分别生成 `ERA5:` 与 `ERA5_SST:` 前缀。原始档案约 22.6 GB。两个来源的网格细节不同，连续积分和续跑应使用同一套气象来源。 [NCAR 变量与转换说明](https://github.com/NCAR/era5_to_int#overview)

## 3. 裁剪网格并制备三类大气输入

```bash
cd "$MPAS_SRC"
bash examples/cases/china120/run.sh mesh
bash examples/cases/china120/run.sh atmos-input
case_dir="$MPAS_CASES/china120"
ls -lh "$case_dir/mesh" "$case_dir/case7/mpas.init.nc"
ls -lh "$case_dir/case9"/lbc.*.nc
ncdump -v xtime "$case_dir/case8/sfc_update.nc" | tail -8
```

`mesh` 读取 [domain.pts](domain.pts) 中的域定义，裁剪后图文件用 `gpmetis mesh.graph.info 16` 分区。随后把父网格栅格化到 0.125°，再将陆面像元映射成区域格点 ID。预期有 3,397 个大气格点。已有经核对的同网格文件和 16 进程分区时，`tms17l` 上可用下列命令代替 `mesh` 步骤，然后继续执行 `atmos-input`。

```bash
case_dir="$MPAS_CASES/china120"
mkdir -p "$case_dir/mesh"
old="$ARCHIVE/run/china10y"
ln -s "$old/mesh/china120.region.nc" "$case_dir/mesh/mesh.static.nc"
ln -s "$old/mesh/china120.graph.info.part.16" "$case_dir/mesh/mesh.graph.info.part.16"
ln -s "$old/land/regional.colm.nc" "$case_dir/mesh/colm.mesh.nc"
```

| 目录 | 实际参数 | 预期产物 |
|---|---|---|
| `case7/` | `config_init_case=7`，2001-01-01 00 UTC，`config_nfglevels=38`，55 层 MPAS 大气，30 公里模式顶，开启地形混合，从 `ERA5:` 读入 | `mpas.init.nc` |
| `case9/` | `config_init_case=9`，2001-01-01 00–12 UTC，`config_fg_interval=21600`，从 case 7 初值文件读取垂直网格 | `lbc.2001-01-01_00.00.00.nc`、`lbc.2001-01-01_06.00.00.nc`、`lbc.2001-01-01_12.00.00.nc` |
| `case8/` | `config_init_case=8`，2001-01-01 00 至 1 月 2 日 00 UTC，`config_fg_interval=86400`，从 `ERA5_SST:` 读入 | `sfc_update.nc`，含两条 `xtime` 记录 |

每个目录都有实际运行时所用的 `namelist.init_atmosphere`、`streams.init_atmosphere` 和 `stdout.log`。命令与配置的生成逻辑也可直接查看。 [三例运行脚本](../../run_case.py)

查看侧边界配置：

```bash
cat "$case_dir/case9/namelist.init_atmosphere" "$case_dir/case9/streams.init_atmosphere"
```

## 4. 制备 CoLM 地表和冷启动

```bash
cd "$MPAS_SRC"
bash examples/cases/china120/run.sh land-surface
cat "$case_dir/land/colm.nml"
bash examples/cases/china120/run.sh land-init
ls -ld "$case_dir/land/china120"/{landdata,restart/const,restart/2001-001-00000}
tail -10 "$case_dir/land/mksrfdata.log"
tail -10 "$case_dir/land/mkinidata.log"
```

`land-surface` 执行 `mpiexec -n 33 mksrfdata.x colm.nml` 聚合地表数据，`land-init` 执行 `mpiexec -n 33 mkinidata.x colm.nml` 写陆面初值。生成的 `colm.nml` 使用 2001 年土地覆盖、月 LAI、UTC 起止时间、300 秒步长和 00 UTC 冷启动。按匹配后的陆面栅格计算域边界，本例为南 9.5°、北 67.125°、西 56.625°、东 145.375°。在 tms17l 上一次完整地表聚合约 26 分钟，实际耗时随 I/O 和 MPI 并发变化。

## 5. 分别运行、续跑和比较

```bash
cd "$MPAS_SRC"
bash examples/cases/china120/run.sh run
ncdump -v xtime "$case_dir/run/colm/diag.2001-01-01_12.00.00.nc" | tail -6
ls -lh "$case_dir/run"/{noah,colm}/restart.2001-01-01_06.00.00.nc
ls -ld "$case_dir/land/china120/restart/2001-001-21600"

bash examples/cases/china120/run.sh resume
bash examples/cases/china120/run.sh compare
cat "$case_dir/comparison.csv"
```

`run` 在 `run/noah/` 和 `run/colm/` 分别启动 16 进程。两组步长 300 秒、水平扩散长度 120000 米、同用 `mesoscale_reference` 物理套件，启用六小时边界和每日海表更新。各自的 `namelist.atmosphere` 中，`config_lsm_scheme` 分别为 `'sf_noahmp'` 和 `'sf_colm'`。两组每小时写诊断，每六小时写一次检查点。 `resume` 将 06 UTC 的配对检查点放进自己的运行目录，续跑至 12 UTC。 `compare` 检查末时和格点对应关系，输出内部陆地的面积加权诊断差值，并检查已生成的续跑末时是否与连续积分一致。

本例在 tms17l 用原 ARCO 数据重新裁剪网格、重建 case 7/8/9 输入并完成两组 12 小时积分。回归复用了原 16 进程图分区和已生成的 CoLM 冷启动资料，重新栅格化后的陆面格点 ID 与原算例一致。此次也用新生成的 `colm.nml` 和已有地表参数单独重做了 CoLM 冷启动。两组从 06 UTC 续跑，分别与各自连续积分的末时比较，通过九项诊断检查。积分回归目录为 `/tera11/zhwei/mpas-colm-work/reproduce-china.0gBt87/cases/china120`。

这些步骤会新建输出目录。排查失败时先查看该目录的 `stdout.log` 或 `log.atmosphere.0000.out`。保留旧目录并从干净目录重试。例如，要重做大气输入：

```bash
for n in 7 8 9; do
    if [[ -d "$case_dir/case$n" ]]; then
        mv "$case_dir/case$n" "$case_dir/case$n.failed.$(date +%s)"
    fi
done
bash examples/cases/china120/run.sh atmos-input
```

## 6. 从零做十年试验

[中国十年独立算例](../china10y/README.md)给出从公共 ARCO 下载、逐月制备到两组连续积分和按月对比的全部命令。十年 case 自己下载数据并生成网格、初值、侧边界和陆面文件，使用独立的配置和工作目录。
