# 美国本土实操（conus120）

本例覆盖美国本土及周边缓冲区。采用 120 公里 MPAS 网格，2001-01-01 00 UTC 起报，跑到当天 12 UTC。中国和美国两个区域可以共用一套公开的 ERA5 原始资料与 WPS 文件。

## 1. 设置路径和下载输入

完成[安装与编译](../user-guide.zh-CN.md#安装与编译)，设置 CoLM 的[原始资料和目录配置](../user-guide.zh-CN.md#colm-原始资料和目录)。如果已在同一工作目录做过中国区域，下面的公开 ERA5 资料和工具会复用。中国试跑的 ARCO 子域只覆盖东亚，需要切换到这里准备的全球 ERA5 文件。

```bash
# 把路径改为安装时所用目录。以下是 tms17l 示例。
export MPAS_WORK=/tera11/zhwei/mpas-colm-work/china-tutorial
export MPAS_SRC="$MPAS_WORK/source" BIN="$MPAS_WORK/bin"
export MPAS_CASES="$MPAS_WORK/cases" MPAS_DATA="$MPAS_WORK/data/examples"
export COLM_RAW=/shr03/CoLMrawdata COLM_RUNTIME=/shr03/CoLMruntime
export COLM_CATALOG=/tera11/zhwei/mpas-colm-work/data
export MPAS_RANKS=16 COLM_RANKS=33 OMP_NUM_THREADS=1
unset MPAS_MET MPAS_SST COLM_CASE_NAME
cd "$MPAS_SRC"
mkdir -p "$MPAS_WORK/tools"
if [[ ! -d "$MPAS_WORK/tools/MPAS-Limited-Area" ]]; then
    git clone https://github.com/MPAS-Dev/MPAS-Limited-Area.git "$MPAS_WORK/tools/MPAS-Limited-Area"
fi
if [[ ! -d "$MPAS_WORK/tools/era5_to_int" ]]; then
    git clone https://github.com/NCAR/era5_to_int.git "$MPAS_WORK/tools/era5_to_int"
fi
python3 examples/fetch_inputs.py regional-era5
ls -lh "$MPAS_DATA/era5-pilot/wps"
```

公开 ERA5 转换需要 Python 3.11 或更新版本，以及 NumPy 和 netCDF4。下载器生成 00、06、12 UTC 三份 `ERA5:` 大气文件及 1 月 1 日、2 日 00 UTC 两份 `ERA5_SST:` 文件。预留至少 25 GB 原始数据磁盘空间，另留运行和输出空间。 [NCAR ERA5 转换工具](https://github.com/NCAR/era5_to_int#overview)

## 2. 裁剪美国网格与制备 MPAS 输入

```bash
cd "$MPAS_SRC"
case_dir="$MPAS_CASES/conus120"
python3 examples/run_case.py conus120 mesh
python3 examples/run_case.py conus120 atmos-input
ncdump -h "$case_dir/mesh/mesh.static.nc" | head -17
ls -lh "$case_dir/case7/mpas.init.nc" "$case_dir/case9"/lbc.*.nc
ncdump -v xtime "$case_dir/case8/sfc_update.nc" | tail -8
```

裁剪使用 [conus.pts](../../examples/conus.pts) 中的美国本土多边形，中心为 40°N、100°W。实测裁剪后有 2,971 个大气格点，其中 1,250 个陆地格点。脚本用父网格的 0.125° CoLM 栅格做 ID 映射，并以区域图生成 `mesh.graph.info.part.16`。区域大气格点中心约在 12.905–62.518°N、141.509–52.121°W。如果改下载 ERA5 子域，应覆盖这四个端点并留出插值余量。MPAS 的 `latCell` 和 `lonCell` 用弧度存储。 [MPAS-Limited-Area 的 CONUS 示例](https://github.com/MPAS-Dev/MPAS-Limited-Area/blob/master/docs/points-examples/conus.custom.pts)

| 文件夹 | 生成设置 | 输出 |
|---|---|---|
| `case7` | 区域地形混合、55 层、30 公里模式顶、比湿、38 个大气输入层 | `mpas.init.nc` |
| `case9` | case 7 初值、间隔 21600 秒、输出到 12 UTC | 00、06、12 UTC 三个 `lbc.*.nc` 文件 |
| `case8` | 静态网格、`ERA5_SST` 前缀、间隔 86400 秒 | `sfc_update.nc`，含 1 月 1 日和 2 日的 00 UTC |

每一步生成的 `namelist.init_atmosphere` 和 `streams.init_atmosphere` 都保留在该目录，可直接查看或复制用于手动运行。

## 3. 生成 CoLM 地表和冷启动

```bash
cd "$MPAS_SRC"
python3 examples/run_case.py conus120 land-surface
grep -Ei 'DEF_(CASE_NAME|domain|LC_YEAR|file_mesh|dir_)' "$case_dir/land/colm.nml"
python3 examples/run_case.py conus120 land-init
ls -ld "$case_dir/land/conus120"/{landdata,restart/const,restart/2001-001-00000}
tail -10 "$case_dir/land/mksrfdata.log"
tail -10 "$case_dir/land/mkinidata.log"
```

CoLM 采用 2001 年土地覆盖、固定月 LAI 循环和 300 秒步长。按匹配后的陆面像元得到南 14.25°、北 62.875°、西 134.75°、东界 54°W。两项陆面预处理各用 33 进程。若调低 `COLM_RANKS`，分组 MPI 至少需 3 个进程。

## 4. 启动、重启与比较

```bash
cd "$MPAS_SRC"
python3 examples/run_case.py conus120 run
for scheme in noah colm; do
    echo "$scheme"
    grep -E 'config_(dt|start_time|stop_time|lsm_scheme|apply_lbcs|sst_update)' \
        "$case_dir/run/$scheme/namelist.atmosphere"
    ncdump -v xtime "$case_dir/run/$scheme/diag.2001-01-01_12.00.00.nc" | tail -6
done
python3 examples/run_case.py conus120 resume
python3 examples/run_case.py conus120 compare
cat "$case_dir/comparison.csv"
```

积分用 16 进程和 300 秒步长。两组共享同一初值、边界、海表流和图分区，`config_apply_lbcs=.true.`、`config_sst_update=.true.`，物理套件用 `mesoscale_reference`。分别选 `sf_noahmp` 和 `sf_colm`。两组每小时输出诊断，每六小时保存检查点。续跑时，MPAS 读取 06 UTC 检查点，CoLM 另读取 `restart/2001-001-21600/`。续跑输出都在 `resume/`。

`comparison.csv` 使用内部陆地格点的面积权重，报告两种方案的末时诊断及其差值。如果某一步失败，保留失败目录并改名，查看其中的日志后再重跑。tms17l 已验证美国网格裁剪、16 进程分区和 CoLM 像元映射，气象制备与完整双方案积分尚待验证。
