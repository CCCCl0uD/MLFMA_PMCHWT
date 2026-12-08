# GMRES 计时与日志过滤编译验证

在项目根目录执行：

```powershell
.\tests\build_gmres_timing.ps1
```

脚本只编译并链接串行、OpenMP 两个版本，不执行 EXE，不运行任何算例或测试程序。依赖 MSVC x64、Windows SDK 和已审核的 Eigen 3.4.0；Eigen 路径默认 `D:\eigen-3.4.0`，可通过 `-EigenRoot` 覆盖。产物写入已忽略的 `output/gmres_timing/`。

`gmres_timing_validation.cpp` 为将来明确授权运行时准备以下检查：

- 初始已收敛、正常收敛、总步数耗尽、外循环零预算返回；每次只输出一条 GMRES timing，迭代/轮数正确且不增加矩阵乘法。
- 重启路径、迭代回调异常的原样传播、迭代前异常不伪造已开始记录。
- `verbose=false` 静默、cout flags/precision/locale 不变。
- `emitTiming=false` 只推迟 timing 行，仍保留 Cycle：采用合成循环置换矩阵覆盖 `1.08`/`1.09`/`1.10` 和 `1.01`/`11.01` 的列对齐，同时检查算子次数及 cout fill/flags 不变。
- 同一 `IterationTotals` 跨多次 RHS 累计 calls、records、Arnoldi 步数、重启轮数及未舍入秒数；初始收敛记一次零步调用，正常 false 与迭代异常分别计数，静默仍累计。
- 迭代前回调异常增加 calls 和 initializationExceptionCalls，不伪造 records 或覆盖既有时间；迭代异常不重复记入初始化异常，新累计器从零开始。
- ILUT 向内部 GMRES 透传累计器；初始物理残差达标时保留 skipped 零步摘要，不增加 GMRES 调用，也不清零此前累计。
- 新 rhsRecord 接口分别统计 skipped 和最终物理残差失败；外层拒绝候选解不能冒充 GMRES 内核失败，也不能提前提交解。
- 旧独立调用的 `FilteredTeeBuf` 兼容夹具保留控制台所有原文；日志保留旧计时、内存和错误行，过滤 Cycle/迭代结束提示及两类指定行。托管程序的新集中输出格式与直接日志写入由 `run_statistics_validation.cpp` 单独覆盖。

检查只使用合成矩阵和内存字符串流，不读取网格、轨迹或运行真实散射流程。本轮按用户要求只编译，不能将编译成功表述为上述运行检查已通过。

统一统计的顶层生命周期、共享树与 setup 归属、极点复制计数及最终日志区块仍需静态审查或后续明确授权的集成运行验证。因子有效载荷是 MiB 估算，不代表进程峰值内存。
