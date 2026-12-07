# MPAS-CoLM

MPAS-CoLM 在 MPAS-Atmosphere v8.4.2 中接入了 CoLM-Desktop 的 Fortran 陆面模式。同一个大气可执行文件可以用 `config_lsm_scheme` 选择原生 **Noah-MP**（`sf_noahmp`）或在线耦合 **CoLM**（`sf_colm`）。

MPAS 提供逐时间步的近地层气象、降水和辐射。CoLM 在陆面斑块上推进土壤、积雪和植被状态，再按斑块面积汇总通量并反馈给 MPAS。海洋和海冰沿用 MPAS 的处理。

## 从哪里开始

每个算例都有独立的 `download.sh` 和 `run.sh`。下载默认保存到该算例的 `data/`。 [算例入口](examples/cases/README.md)

- [中文用户手册](docs/user-guide.zh-CN.md)覆盖依赖安装、资料下载、网格制备、初始场和边界场、双方案运行、重启、输出检查及常见问题。
- [中国区域实操](docs/examples/china120.zh-CN.md)从网格和 ERA5 输入开始，完成 12 小时配对积分和续跑，并给出 tms17l 上的十年试验命令。
- [美国本土区域实操](docs/examples/conus120.zh-CN.md)使用 120 公里 CONUS 网格，给出数据下载、初值、侧边界、陆面制备和双方案运行命令。
- [全球实操](docs/examples/global480.zh-CN.md)使用 480 公里全球静态网格和 UCAR CFSR 样例起报，给出 30 分钟双方案短跑和续跑命令。

## 构建和运行

准备同一套 GNU Fortran、MPI、NetCDF C/Fortran、PnetCDF 及 BLAS/LAPACK 后，在仓库根目录构建：

```bash
make gfortran CORE=init_atmosphere
make gfortran CORE=atmosphere COLM=1 AUTOCLEAN=true
make -C colm mksrfdata.x mkinidata.x FF='mpif90 -fopenmp' CC=mpicc
```

编译会生成大气初值程序 `init_atmosphere_model`、双方案大气程序 `atmosphere_model`，以及 `colm/run/` 下的两个 CoLM 预处理程序。初次配置依赖、保留缺省模板和重新构建的方法见[安装与编译](docs/user-guide.zh-CN.md#安装与编译)。

完成大气输入和 CoLM 陆面预处理后，在算例目录的 `namelist.atmosphere` 中设置：

```fortran
&physics
    config_lsm_scheme = 'sf_colm'
    config_colm_namelist = '/absolute/path/to/colm.nml'
/
```

把这两行合并到已有的 `&physics` 组。用 `mpiexec -n 4 /absolute/path/to/atmosphere_model` 启动时，算例还需要对应的 4 进程 MPAS 分区文件。切换为 `sf_noahmp` 后，大气输入可以复用，Noah-MP 无需 CoLM 的陆面文件。

## 源码入口

| 位置 | 用途 |
|---|---|
| [`src/core_atmosphere/`](src/core_atmosphere) | MPAS 大气核、原生陆面方案和耦合入口 |
| [`colm/`](colm) | CoLM Fortran 源码、预处理、网格转换和通量交换 |
| [`src/core_init_atmosphere/`](src/core_init_atmosphere) | 大气初值、海面更新和区域侧边界生成 |

ERA5、CFSR、CoLM 原始地表资料及试验输出需另行准备。源码版本来源与验证范围见 [CoLM 组件说明](colm/README.md)。上游 MPAS 项目由 NCAR 和 LANL 等机构共同开发。 [MPAS 项目主页](https://mpas-dev.github.io/) · [上游许可](LICENSE)
