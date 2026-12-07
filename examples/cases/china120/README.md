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
export COLM_CATALOG=/tera11/zhwei/mpas-colm-work/data
export BIN="$MPAS_WORK/bin"
export MPAS_CASES="$MPAS_WORK/cases"
export MPAS_RANKS=16 COLM_RANKS=33 OMP_NUM_THREADS=1
mkdir -p "$MPAS_WORK/tools"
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

## 2. 准备 ERA5 大气与海表文件

在 `tms17l` 上复现已跑过的 ARCO 算例，直接使用以下目录。源资料取自 5–71°N、53–154°E。大气和海表转换后的文件前缀分别为 `ERA5:` 和 `ERA5_SST:`。

```bash
export MPAS_DATA="$ARCHIVE/data/china120-grid"
export MPAS_MET="$ARCHIVE/run/china10y/atmos_input/intermediate"
export MPAS_SST="$MPAS_MET"
for hour in 00 06 12; do test -s "$MPAS_MET/ERA5:2001-01-01_$hour" || exit 1; done
test -s "$MPAS_SST/ERA5_SST:2001-01-01_00"
test -s "$MPAS_SST/ERA5_SST:2001-01-02_00"
```

需要从 tms17l 上已下载的 ARCO NetCDF 重新转换时，在新目录重新生成 WPS 文件：

```bash
export MPAS_MET="$MPAS_WORK/data/arco-wps"
export MPAS_SST="$MPAS_MET"
arco="$ARCHIVE/data/era5-china"
writer="$ARCHIVE/run/china10y/atmos_input/era5_to_wps.py"
python3 "$writer" "$arco/era5-2001010100.nc" "$MPAS_MET" --initial
python3 "$writer" "$arco/era5-2001010106.nc" "$MPAS_MET"
python3 "$writer" "$arco/era5-2001010112.nc" "$MPAS_MET"
python3 "$writer" "$arco/era5-2001010200.nc" "$MPAS_MET" --surface-only
ls -lh "$MPAS_MET"/{ERA5:,ERA5_SST:}*
```

在另一台机器从公开数据起步，可用下面的 NCAR 路线。它下载全球原始文件并在初始化时插值到中国网格。NCAR 源与 ARCO 试跑的源网格不同，结果可以比较，但逐值复现之前的短跑应使用同一份 ARCO 输入。预留至少 25 GB 原始数据存储空间，另留 WPS 文件和模式输出空间。下载中断后重跑同一命令继续。

```bash
cd "$MPAS_SRC"
unset MPAS_DATA MPAS_MET MPAS_SST
bash examples/cases/china120/download.sh
ls -lh "$MPAS_CASES/china120/data/era5-pilot/wps"
```

这条命令下载 120 公里父网格、3 个大气时次所需的 ERA5 气压层和地面文件，以及两天的海表输入。转换时单独写海温、海冰和陆海掩膜，避免地表肤温覆盖海温。 [下载脚本及文件清单](../../fetch_inputs.py) · [NCAR 变量与转换说明](https://github.com/NCAR/era5_to_int#overview)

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

## 6. 在 tms17l 扩展到 2001–2010 年

tms17l 已有这项试验的 ARCO 下载、按月制备、边界拼接和积分脚本。原工作目录为 `/tera11/zhwei/mpas-colm-work`，和上面的新试跑工作目录分开。先检查现有进程、检查点和完成标记，避免重复下载或启动同一个试验。

```bash
cd /tera11/zhwei/mpas-colm-work
tail -6 data/era5-china/decade-download.log
ls -l data/era5-china/decade-download.exit run/china10y/full-input/prepare.exit 2>/dev/null
for p in data/era5-china/decade-download.pid run/china10y/decade/{input,noah,colm,compare}.pid; do
    [[ ! -s "$p" ]] || ps -o pid,etime,args -p "$(cat "$p")"
done
```

已有的大气长期配置位于 `run/china10y/decade/{noah,colm}/namelist.atmosphere`，输入从 `run/china10y/full-input/` 链接。终点为 2011-01-01 00 UTC，六小时边界和每日海表文件都应覆盖终点。排队的 CoLM 作业使用 `run/china10y/decade/colm/land-decade/colm.nml`，其中固定使用 2001 年月 LAI，并将十年陆面检查点写入独立的 `land-decade` 目录。下面的命令用于复现和建立另一个试验副本。

如需恢复已停止的原批处理，先检查各脚本的输入依赖和上一条完成标记。已有同阶段进程时让它继续。下载和逐月制备可分别在前台运行以下命令，后者会等待各月下载标记。需要断开 SSH 时，从新的日志文件用 `nohup bash 脚本 > 日志 2>&1 &` 或集群调度器启动。

```bash
cd /tera11/zhwei/mpas-colm-work
(cd data/era5-china && bash download_2001_2010.sh)
(cd run/china10y && bash prepare_era5_decade.sh)
```

`prepare_era5_decade.sh` 检查 00、06、12、18 UTC 的 LBC 和每天 00 UTC 的海表输入。待制备成功后，从原输入另建一对运行目录。下面固定土地覆盖为 2001 年，并让 2001 年的月叶面积指数（LAI）在每年循环。已有同一长期试验在运行时，先按本节开头的命令核对其状态。

```bash
cd /tera11/zhwei/mpas-colm-work/run/china10y
test "$(cat full-input/prepare.exit)" = 0 || exit 1
test -s full-input/lateral/lbc.2011-01-01_00.00.00.nc || exit 1
test -s full-input/surface/sst.2011-01-01.nc || exit 1
python3 configure_atmosphere.py decade-fixed full-input 2011-01-01T00:00:00 \
    --interval-hours 6 --daily-sst
long_land="$PWD/decade-fixed/land"
old_land="$PWD/land/era5_china_2001"
new_land="$long_land/era5_china_2001"
mkdir -p "$new_land/restart"
ln -s "$old_land/landdata" "$new_land/landdata"
cp -a "$old_land/restart/const" "$old_land/restart/2001-001-00000" "$new_land/restart/"
python3 - "$long_land" <<'PY'
from pathlib import Path
import re
import sys

land = Path(sys.argv[1])
config = Path("land/colm.nml").read_text()
values = {
    "DEF_dir_output": f"'{land}'",
    "DEF_simulation_time%end_year": "2011",
    "DEF_simulation_time%end_month": "1",
    "DEF_simulation_time%end_day": "1",
    "DEF_simulation_time%end_sec": "0",
    "DEF_LAI_MONTHLY": ".true.",
    "DEF_LAI_CHANGE_YEARLY": ".false.",
}
for key, value in values.items():
    config, changed = re.subn(rf"(?im)^ *{re.escape(key)} *=.*$", f"    {key} = {value}", config)
    if not changed:
        config = config.replace("\n/", f"\n    {key} = {value}\n/", 1)
(land / "colm.nml").write_text(config)
path = Path("decade-fixed/colm/namelist.atmosphere")
config, changed = re.subn(r"(?im)^ *config_colm_namelist *=.*$",
                          f"    config_colm_namelist = '{land / 'colm.nml'}'", path.read_text())
assert changed == 1
path.write_text(config)
PY
```

要做逐年月 LAI 的敏感性试验，另建目录，将 `DEF_LAI_CHANGE_YEARLY` 设为 `.true.`，并在 `mksrfdata.x` 之前补齐覆盖整个试验时段的原始 LAI。重新生成陆面参数和冷启动文件后再启动。

```bash
source /opt/netcdf-stack-env.sh
export ARCHIVE=/tera11/zhwei/mpas-colm-work
export LD_LIBRARY_PATH="$ARCHIVE/deps/cfast/install/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1
for scheme in noah colm; do
    (
        cd "decade-fixed/$scheme"
        nohup mpiexec -n 16 "$ARCHIVE/atmosphere/atmosphere_model" > stdout.log 2>&1 &
        echo "$!" > model.pid
    )
done
```

遇到中断时用各自上一对完整检查点续跑。设置 `config_do_restart=.true.`，把 `config_start_time` 改成该检查点 UTC 时刻，保持结束时间不变。CoLM 要保留 `restart/const` 和同一时刻的陆面状态。两组达到共同的 2011-01-01 00 UTC 终点之后，执行月尺度对比：

```bash
python3 compare.py mesh/china120.static.nc decade-fixed/noah decade-fixed/colm \
    --stop 2011-01-01T00:00:00 --interval-hours 6 --output decade-fixed/monthly.csv
```
