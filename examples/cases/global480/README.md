# 全球实操（global480）

本目录保存本例的[运行设置](case.json)、[下载入口](download.sh)和[运行入口](run.sh)。完成第 1 节的环境和 CoLM 资料设置后，可以逐项运行，也可以在仓库根目录执行完整流程：

```bash
bash examples/cases/global480/run.sh all
```

`all` 依次下载资料、生成网格、生成大气初边值与 CoLM 陆面输入、运行两组、检查续跑、写出对照表。初次用一个空的算例目录，输出默认为 `$MPAS_WORK/cases/global480/`。已有输入时按下文运行所需的阶段。

本例用 480 公里 `x1.2562` 全球静态网格，2010-10-23 00 UTC 用 UCAR 的单时次 CFSR 文件起报，积分 30 分钟。保留原始陆海掩膜，全球场有 2,562 个大气格点，其中 660 个陆地格点。全球无需区域侧边界，单时次短跑固定海温和海冰。

## 1. 设置环境并下载网格和 CFSR

先完成[安装与编译](../../../docs/user-guide.zh-CN.md#安装与编译)，以及[CoLM 原始资料与目录配置](../../../docs/user-guide.zh-CN.md#colm-原始资料和目录)。以下路径按实际安装修改，系列命令在同一终端运行。

```bash
export MPAS_WORK=/tera11/zhwei/mpas-colm-work/china-tutorial
export MPAS_SRC="$MPAS_WORK/source" BIN="$MPAS_WORK/bin"
export MPAS_CASES="$MPAS_WORK/cases"
export COLM_RAW=/shr03/CoLMrawdata COLM_RUNTIME=/shr03/CoLMruntime
export COLM_CATALOG=/tera11/zhwei/mpas-colm-work/data
export MPAS_RANKS=4 COLM_RANKS=9 OMP_NUM_THREADS=1
unset MPAS_DATA MPAS_MET MPAS_SST COLM_CASE_NAME
cd "$MPAS_SRC"
bash examples/cases/global480/download.sh
ls -lh "$MPAS_CASES/global480/data"/{x1.2562.static.nc,x1.2562.graph.info,CFSR:2010-10-23_00}
```

UCAR 的 CFSR 示例已经是 WPS 中间格式，可直接读入。这个步骤下载用于起报的单时次资料。 [UCAR 样例文件](https://www2.mmm.ucar.edu/projects/mpas/site/downloads/real_data.html)

## 2. 生成图分区、CoLM 网格和 MPAS 初值

```bash
cd "$MPAS_SRC"
case_dir="$MPAS_CASES/global480"
bash examples/cases/global480/run.sh mesh
bash examples/cases/global480/run.sh atmos-input
ls -lh "$case_dir"/mesh/{mesh.static.nc,mesh.graph.info.part.4,colm.mesh.nc}
cat "$case_dir/case7/namelist.init_atmosphere"
ls -lh "$case_dir/case7/mpas.init.nc"
```

- `mesh` 用 `gpmetis mesh.graph.info 4` 生成四进程分区。CoLM 映射直接对全球网格用 0.25° 栅格生成，跳过区域重新编号。
- `atmos-input` 在 `case7/` 运行一个 MPI 进程。初值时间为 2010-10-23 00 UTC，`config_met_prefix='CFSR'`、`config_nfglevels=38`、`config_nvertlevels=55`、`config_ztop=30000`、`config_use_spechumd=.false.`，关闭区域边界地形混合。

## 3. 生成全球 CoLM 地表和冷启动

```bash
cd "$MPAS_SRC"
bash examples/cases/global480/run.sh land-surface
cat "$case_dir/land/colm.nml"
bash examples/cases/global480/run.sh land-init
ls -ld "$case_dir/land/global480"/{landdata,restart/const,restart/2010-296-00000}
tail -10 "$case_dir/land/mksrfdata.log"
tail -10 "$case_dir/land/mkinidata.log"
```

CoLM 使用 2010 年土地覆盖和 2010-10-23 00 UTC 冷启动状态；经纬度覆盖南北极及全球经度。两项预处理各用 9 个进程。地表聚合处理全部陆地格点，耗时取决于共享文件系统和原始资料。

## 4. 跑两组、从 10 分钟续跑并比较

```bash
cd "$MPAS_SRC"
bash examples/cases/global480/run.sh run
for scheme in noah colm; do
    echo "$scheme"
    grep -E 'config_(dt|start_time|stop_time|lsm_scheme|apply_lbcs|sst_update)' \
        "$case_dir/run/$scheme/namelist.atmosphere"
    ncdump -v xtime "$case_dir/run/$scheme/diag.2010-10-23_00.30.00.nc" | tail -6
done
ls -ld "$case_dir/land/global480/restart/2010-296-00600"
bash examples/cases/global480/run.sh resume
bash examples/cases/global480/run.sh compare
cat "$case_dir/comparison.csv"
```

积分配置为 4 进程、600 秒步长、`config_len_disp=480000.0`、`config_apply_lbcs=.false.`、`config_sst_update=.false.`。分别选 `sf_noahmp` 和 `sf_colm`。每 10 分钟写诊断与检查点，脚本用 00:10 UTC 重启两组，再将两组续跑末时各自与连续积分比较。 `config_radtlw_interval` 和 `config_radtsw_interval` 都设为 `'00:10:00'`，与检查点对齐。保持默认 30 分钟辐射周期时，将检查点移到与辐射时钟对齐的时刻并延长模拟。做跨天试验时，另准备连续全球海温、海冰和海陆掩膜，生成 case 8 输入并启用海表更新。

短跑初次回归使用了 30 分钟辐射间隔，两组在 00:10 续跑时都提前触发辐射更新，所以末时诊断未通过一致性检查。将辐射间隔改为 10 分钟后，4 进程 Noah-MP 的九项诊断逐值相同。随后用 33 进程复测，完整陆海掩膜下 Noah-MP 和 CoLM 均完成连续积分与续跑，九项诊断均通过一致性检查。此次复测复用了同网格已生成的 CoLM 地表和冷启动资料，对照表位于 `/tera11/zhwei/mpas-colm-work/run/global480-rad.YFXkXw/cases/global480/comparison.csv`。

在 tms17l 的既有全陆面试验中，原始掩膜的 660 个陆地格点均参与计算。两组已完成 24 小时积分，CoLM 从与辐射时间对齐的第 12 小时续跑至第 24 小时，12 项地表诊断与连续积分逐值相同。验收记录在 `/tera11/zhwei/mpas-colm-work/run/full-land-v1/verify.log`。全球 CoLM 的首次读盘和初始化耗时可能长于 30 分钟算例的积分阶段。 [验证范围](../../../colm/README.md#验证范围)
