# 算例入口

完成[依赖安装和编译](../../docs/user-guide.zh-CN.md#安装与编译)并设置 `MPAS_WORK` 后，从仓库根目录选一个算例。每个目录提供自己的下载入口和运行入口。

| 算例 | 输入 | 下载入口 | 实操手册 |
|---|---|---|---|
| 中国 | 120 公里父网格，2001-01-01 00/06/12 UTC ERA5，1 月 1 日和 2 日海表场 | [china120/download.sh](china120/download.sh) | [中国区域](china120/README.md) |
| 美国本土 | 同一 120 公里父网格和 ERA5 时次，在美国网格上分别插值 | [conus120/download.sh](conus120/download.sh) | [美国本土](conus120/README.md) |
| 全球 | 480 公里静态网格，2010-10-23 00 UTC CFSR 起报文件 | [global480/download.sh](global480/download.sh) | [全球区域](global480/README.md) |
| 中国十年 | 2001–2010 年逐六小时 ARCO ERA5，含 2011-01-01 终点 | [china10y/download.sh](china10y/download.sh) | [从空目录开始](china10y/README.md) |

每个算例内的 `README.md` 说明输入、制备、运行、续跑和检查。中国十年 case 的下载与预处理按月独立执行。 `case.json` 保存实际时间、网格、MPI 进程数及输出间隔。区域的多边形保存在该算例的 `domain.pts`。首次使用时可用 `run.sh all` 依次执行所有步骤。以中国算例为例：

```bash
bash examples/cases/china120/run.sh all
```

已有输入或只需重做某一步时，可分别执行：

```bash
case_scripts=examples/cases/china120
bash "$case_scripts/download.sh"
bash "$case_scripts/run.sh" mesh
bash "$case_scripts/run.sh" atmos-input
bash "$case_scripts/run.sh" land-surface
bash "$case_scripts/run.sh" land-init
bash "$case_scripts/run.sh" run
bash "$case_scripts/run.sh" resume
bash "$case_scripts/run.sh" compare
```

默认下载到 `$MPAS_WORK/cases/china120/data/`。同一目录下还有网格、气象预处理、陆面资料、积分和续跑输出。另两个算例用各自的 case 名。已设置 `MPAS_CASES` 时，以该目录为工作根。已有一套中国与美国共用的公开 ERA5 数据时，可在两个算例运行前统一设置 `MPAS_DATA`。CoLM 原始地表资料和运行资料由 `COLM_RAW` 和 `COLM_RUNTIME` 指向已有数据目录。
