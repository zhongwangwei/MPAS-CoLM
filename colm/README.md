# CoLM 陆面组件

安装、数据准备、算例配置、运行和续跑请见[中文用户手册](../docs/user-guide.zh-CN.md)。本目录包含非结构网格版 CoLM Fortran 源码、陆面预处理程序和 MPAS 耦合适配层。

## 源码来源

这里的 CoLM Fortran 源码最初引入自 CoLM-Desktop 提交 `4713abfc04cc17691e3a6777baf33d0fba85f97e` 的 `vendor/CoLM202X`，后续已同步至 CoLM-Desktop 提交 `3ec0bca5`（涵盖 `HEIGHT_mode='absolute'`、夜间反照率保持、物理块体发射率、发射率归一化初始肤温、城市 `qref` 转比湿及 `q2`/`qsfc` 一致回写、静态湿地径流、`WATER_2014`/`WATER_VSF` 均传 `defer_surface_ice_overflow = (patchtype == 0)`、`FLAT_SPMD` 下 `MOD_MT_Rest`/`MOD_MT_Forcing` 串行读写与重启同步，以及 `OPENMP` 编译选项跟踪），并在耦合适配层补充了 `rrtmg_sw` 下 `swddir`/`swddif` 直射/散射直传、`ustar²` 面积加权均方根聚合并与 `config_dt` 做时间步一致性校验、修复 `MOD_UnitCatchmentRegional` 在 `FLAT_SPMD` 下的自收死锁，同时接入单元河湖汇流模块 **`GridRiverLakeFlow`**（默认 `DEF_USE_GridRiverLakeFlow = .true.`，支持径流汇流、洪水双向反馈、水库/堤防/分汊、区域裁剪、单元河道历史输出 `*_hist_unitcat_*.nc` 与同步河网重启 `_restart_gridriver_*.nc`；不跑汇流时可设 `DEF_USE_GridRiverLakeFlow = .false.`）。上游版本及修改来源见 CoLM-Desktop 的 `vendor/PROVENANCE.md`。本构建使用非结构网格、扁平 SPMD（`FLAT_SPMD`，所有进程均参与陆面计算，支持任意进程数 `N >= 1`）和柱水文。[CoLM 上游项目](https://github.com/CoLM-SYSU/CoLM)

- [`mpas_colm_land.F90`](mpas_colm_land.F90)读取陆面斑块、CoLM namelist 与初始/重启状态，并在启用 `DEF_USE_GridRiverLakeFlow` 时初始化河湖水网、洪水反馈与单元河道历史输出。
- [`mpas_colm_exchange.F90`](mpas_colm_exchange.F90)按 MPAS 格点 ID 下发大气强迫，调用 `CoLMDRIVER`，再驱动 `grid_riverlake_flow` 与河道历史写出，并按斑块面积回传通量。
- [`mpas_to_colm_mesh.py`](mpas_to_colm_mesh.py)生成全球球面 MPAS 网格与 CoLM 像元之间的映射。区域映射方法见[用户手册](../docs/user-guide.zh-CN.md#生成-colm-网格和陆面初值)。

## 验证范围

| 算例 | 已验证结果 |
|---|---|
| 全球 x1.2562，3 个测试陆地格点 | 4 个 MPI 进程。固定湿地径流修复后的 24 小时积分和第 12 小时续跑通过，12 项地表诊断和 4 项大气变量在第 24 小时逐值一致。最初的 30 分钟验收位于 `/tera11/zhwei/mpas-colm-work/run/acceptance`。 |
| 台湾及邻近区域，480 公里 | 222 个大气格点、76 个陆地格点，保留原始陆海掩膜。两种方案均完成 6 小时积分，起报来自 CFSR，侧边界来自同次全球 MPAS 预报。 |
| 中国区域，120 公里 | 3,397 个大气格点。16 个 MPI 进程下，ERA5 驱动的 Noah-MP 和 CoLM 均通过 12 小时试跑。 |
| 美国本土，120 公里 | 2,971 个大气格点，1,250 个陆地格点。16 个 MPI 进程下，两组使用同一套 ARCO ERA5 输入完成 12 小时积分。从第 6 小时续跑后，九项诊断通过一致性检查。 |
| 全球 x1.2562，完整陆海掩膜，30 分钟 | 辐射每 10 分钟计算一次。33 个 MPI 进程下，两组连续积分并从第 10 分钟续跑，九项末时诊断通过一致性检查。 |
| 全球 x1.2562，完整陆海掩膜 | 660 个陆地格点匹配 CoLM 斑块。tms17l 上两组完成 24 小时积分。CoLM 从第 12 小时续跑，12 项地表诊断在第 24 小时逐值相同。记录在 `/tera11/zhwei/mpas-colm-work/run/full-land-v1/verify.log`。 |
| 中国区域，120 公里（`GridRiverLakeFlow`） | `tms17l` 真实数据 16 进程完成单向汇流（`DEF_GridRiverLake_FloodFeedback=.false.`，12 h 积分耗时 145.94 s）与双向洪水反馈（`DEF_GridRiverLake_FloodFeedback=.true.`、`DEF_Runoff_SCHEME=0`，12 h 积分耗时 202.02 s）及各自第 6 小时续跑；逐小时 `*_hist_unitcat_2001-01-01.nc`、`06Z`/`12Z` `_restart_gridriver_*.nc`（`gridriver_restart_complete=1`）均完整写出，且 12 h 连续与 6 h→12 h 续跑在 MPAS `diag`/`history` 及 CoLM 河网重启变量上均实现 `0.0` 逐位一致。 |
| 中国十年（2001–2010），120 公里 | 3,397 个大气格点，两组各 16 个 MPI 进程在 `tms17l` 试验中：`Noah-MP` 组已完成至 `2011-01-01`；`CoLM` 组（`FLAT_SPMD`、`vanGenuchten_Mualem_SOIL_MODEL`/`WATER_VSF`）已在 `tms09` 积分过 `2004-08-31`，30 天配对检查点与重启写出已验证，全十年完成待验收。 |

在线 CoLM 的真实土壤剖面保存在 CoLM 的状态文件中。MPAS 通用四层土壤输出尚未映射到 CoLM 土层。当前 MPI 交换在各进程上使用全域格点缓冲区，扩大网格或增加进程前，应在目标网格测量内存和步速。
