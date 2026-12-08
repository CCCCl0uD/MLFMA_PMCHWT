# MLFMA-CFIE 近场 ILUT 实施与编译验证

日期：2026-11-23。依据《MLFMA_近场ILUT接入方案与可行性审核.md》的 CFIE 限定版本实施。

**代码已接入，默认关闭。主工程 x64 Release、Debug 均编译链接成功；本轮未运行主程序、测试程序或任何算例。** 以下结果只证明构建及静态接入完成，不能作为数值收敛或加速效果的验证。

## 1. 已实现内容

| 文件 | 实际改动 |
| --- | --- |
| `Code/NearFieldILUT.h` | 基于固定 Eigen 3.4.0 的复数 ILUT；近场副本转换、排序合并、输入和因子检查、统计；右预处理 GMRES 包装及原方程残差验收 |
| `Code/MLFMM.h`、`Code/MLFMM.cpp` | 对象内保存因子，仅在 CFIE 分支、`AssembleOnly` 返回前构造；统一求解入口限定 CFIE + GMRES、`n=row`；记录 setup 信息和因子有效载荷 |
| `Code/RCSExportConfig.h` | 默认关闭的三个配置字段、适用范围与参数校验，接入 `finalizeTask` |
| `Code/BatchRunner.h` | 严格配置解析、组合校验、任务生成及 Geometry/扫频/执行配置副本的完整传递 |
| `Code/main.cpp`、`Code/batch_config.txt` | 默认关闭的单次和批处理配置；保留原有模型、方程和运行参数 |
| `Code/MLFMA.vcxproj`、`.filters` | 声明可覆盖的 `EigenRoot` 并登记头文件；修复 Debug 优化选项冲突 |
| `tests/near_ilut_validation.cpp` | 为后续授权运行准备的合成矩阵、异常和配置检查源码；本轮仅编译 |
| `tests/build_near_ilut.ps1`、`tests/README_near_ilut.md` | 仅编译链接串行/OpenMP 验证程序的入口和说明，不自动执行生成的程序 |

原 `Z_near`、`Z_near_id` 与近远场乘法保留。公共 `GMRES.h`、`SolverVectorOps.h`、`CGS.h`、近场装配与远场算法未作修改。用户已有未提交改动保留，未执行回退或重置。

## 2. 启用方式

批处理只有以下组合可以启用：

```ini
algorithm=2
integral_equation=1
matrix_solver=0
calderon_v1=0
near_ilut=1
ilut_droptol=1e-3
ilut_fillfactor=5
```

提供的配置仍为 `near_ilut=0`。单次运行使用 `cfg.useNearILUT`、`cfg.ilutDropTol`、`cfg.ilutFillFactor`；开启前须确认既有算法、方程和求解器设置为 MLFMA、CFIE、GMRES。当前单次示例选择 PMCHWT，未替用户改换模型或方程，直接开启会明确报配置错误。

开启时拒绝 EFIE、PMCHWT、MoM、FMM、CGS 或 Calderón 组合。关闭时走原求解路径。一次 `MLFMM` 生命周期内复用因子；Geometry Moving 每帧重建，同帧 H/V 共用；不同频率或新对象重新分解。

`computeMem()` 补计近场列号和可获得的因子有效载荷。setup 日志明确这些是部分有效载荷估算，不是进程峰值内存。

## 3. 编译验证结果

工具链：Visual Studio 18 Community、MSVC v145、Windows SDK、C++17；Eigen 使用 `D:\eigen-3.4.0`，可用 MSBuild `EigenRoot` 属性覆盖。

| 构建项 | 结果 | 产物 |
| --- | --- | --- |
| 主工程 Release x64 | 编译、链接成功；0 错误、103 警告 | `output/near_ilut_build/release/bin/MLFMA.exe` |
| 主工程 Debug x64 | 编译、链接成功；0 错误、103 警告 | `output/near_ilut_build/debug/bin/MLFMA.exe` |
| 验证源码 serial | 编译、链接成功，未执行 | `output/near_ilut/validation_serial.exe` |
| 验证源码 OpenMP | 编译、链接成功，未执行 | `output/near_ilut/validation_openmp.exe` |

日志位于 `output/near_ilut_build/release/build.log`、`output/near_ilut_build/debug/build.log`、`output/near_ilut_build/validation_compile.log`。

主工程仍有源文件或第三方头文件的编码、大小类型转换、未使用局部变量和 OpenMP 子句兼容性警告。本次未批量转码或扩大为清理全工程警告，新增核心头文件未产生独立编译警告。

Debug 原配置同时采用 `/O2` 与默认 `/RTC1`，编译器报 D8016。已将 Debug Win32/x64 的 `Optimization` 改为 `Disabled`，保留运行时检查；Release 优化设置不变。Win32 未构建验证。

验证源码编译入口：

```powershell
.\tests\build_near_ilut.ps1
```

该脚本只编译链接。主工程使用 MSBuild 的 `Build` 目标，并把 `IntDir`、`OutDir` 定向到上述独立输出目录；没有启动生成的 EXE。受限环境首次读取 Windows SDK 元数据被拒绝后，已用获准的编译权限完成构建。

## 4. 验证边界

本轮做了实现与方案的静态对照、配置复制链审查、唯一 CFIE 构造点和 `AssembleOnly` 时机检查，以及编译链接检查。没有执行本次新增的合成矩阵测试，也没有执行真实电磁散射、运动或扫频算例。

原方案中的 117 次检查记录属于方案编写阶段的历史独立验证，不能视为当前工程改动的运行结果。当前源码的收敛性、散射精度、加速收益、实际填充和峰值内存仍需后续授权运行后验证。
