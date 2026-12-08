# GMRES 与 ILUT 计时、内存和日志实施记录

日期：2026-11-23。按《GMRES_迭代耗时统计与输出修改方案.md》的最新简化内存格式实施。

**已完成代码接入及编译链接验证。本轮没有执行主程序、测试程序或任何算例。** 运行时输出、数值结果及性能仍待后续运行验证。

## 1. 实际改动

| 文件 | 改动 |
| --- | --- |
| `Code/GMRES.h` | 新增独立计时摘要；首次进入外层循环时开始计时，覆盖初始达标、迭代收敛、总步数耗尽、外循环结束及迭代异常路径；沿用 `verbose` |
| `Code/NearFieldILUT.h` | 物理初值已达标、未启动 GMRES 时，输出 `skipped_initial_converged` 零步摘要 |
| `Code/MLFMM.h`、`Code/MLFMM.cpp` | 缓存 ILUT 建立秒数；求解前输出 built/reused 和简化内存值；元数据原 `setup_seconds`、`factor_payload_bytes` 字段迁入独立统计行 |
| `Code/RunLogger.h` | 仅增加 ILUT 内部残差摘要、单站角度完成提示两类日志过滤；控制台显示保留 |
| `tests/gmres_timing_validation.cpp` | 为将来运行准备计时返回路径、异常、静默、格式和日志检查源码 |
| `tests/build_gmres_timing.ps1`、`tests/README_gmres_timing.md` | 串行/OpenMP 编译入口及说明，脚本不执行 EXE |

保留当前工作树已有改动。GMRES 线性代数计算、矩阵乘法调用顺序、容差、函数签名和解更新逻辑不变；CFIE-MLFMA 的 ILUT 限定条件及默认关闭设置不变。修改时保留了原文件的编码和换行。

## 2. 输出格式与范围

下面仅是格式示例，数值不是本轮实测结果：

```text
Matrix solver: GMRES (MLFMM)
ILUT timing: phase=setup, status=built, elapsed_s=0.123456
ILUT memory: payload_mib=19.211
Cycle 1.1 Res: ...
...
GMRES converged! Final residual: ...
GMRES timing: status=converged, n=12000, mr=50, iterations=10, cycles=1, elapsed_s=12.345678
ILUT: inner converged=1, physical residual=..., target=...
Mono angle point 1 / 3 completed: theta=..., phi=...
```

- `GMRES timing` 是迭代阶段墙钟时间，包含内部算子和预处理应用、正交化、回代、重启及循环内日志；不包含首次工作区分配、初始残差和 ILUT 最终物理复核。
- ILUT setup 在构造因子时计时，首次求解前报告；同一对象后续 RHS 报 `status=reused, elapsed_s=0.000000`，不重复累计建立成本。
- `ILUT memory` 只输出 `payload_mib`，由已有 `factorPayloadBytes()/1024²` 得到，显示三位小数。复用时仍占用同一份因子内存，数值不归零。它不代表分配容量、构造峰值或整个进程内存。
- 计时和内存用局部字符串流格式化，保留全局 cout 的精度、flags 和 locale；摘要写入失败不会改变求解器返回值或覆盖原异常。

## 3. 日志行为

运行日志成功开启时保留三类统计行：

```text
ILUT timing: ...
ILUT memory: payload_mib=...
GMRES timing: ...
```

以下两类行只显示在控制台，不写入 `_RUN_LOG`：

```text
ILUT: inner converged=..., physical residual=..., target=...
Mono angle point ... completed: theta=..., phi=...
```

原有 Matrix solver、Cycle 和 GMRES 结束提示的过滤规则保留。ILUT 元数据、原方程残差异常及任务失败行按原规则保留；物理残差校验和异常传播未被取消。

## 4. 编译链接结果

环境：Visual Studio 18 Community、MSVC v145、C++17、Eigen 3.4.0。

| 构建 | 结果 | 产物目录 |
| --- | --- | --- |
| 主工程 Release x64 | 成功；0 错误、103 警告 | `output/gmres_timing_build/release/bin/` |
| 主工程 Debug x64 | 成功；0 错误、103 警告 | `output/gmres_timing_build/debug/bin/` |
| 新计时验证源码 serial / OpenMP | 两种均编译链接成功，未执行 | `output/gmres_timing/` |
| 原 ILUT 验证源码 serial / OpenMP | 两种均编译链接成功，未执行 | `output/near_ilut/` |

主工程构建日志为 `output/gmres_timing_build/release/build.log`、`debug/build.log`。验证源码编译日志为同级 `validation_compile.log`、`near_ilut_compile.log`。主工程仍有源文件或第三方头文件的编码、类型转换、未用变量和 OpenMP 子句兼容性警告。

仅编译新增验证源码的入口：

```powershell
.\tests\build_gmres_timing.ps1
```

本轮主工程通过 MSBuild 的 Build 目标构建，IntDir/OutDir 指向独立的忽略目录；没有启动任何生成的 EXE。

## 5. 验证边界

已做相对本轮开始时工作树的差异审查，确认 GMRES 四个实际返回点、迭代异常传播、ILUT 初值早退、setup 缓存、payload_mib 格式及两条过滤规则均符合方案。

验证源码包含合成矩阵和内存字符串流检查，但按用户要求，本轮只编译，没有运行它们。编译成功不能证明计时数值、实际日志内容、数值收敛、散射精度或性能已经通过运行验收。
