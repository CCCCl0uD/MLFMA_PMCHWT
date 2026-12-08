# CFIE-MLFMA 多右端项：ILUT 与 GMRES 总耗时汇总方案

核对日期：2026-11-23。依据当前工作树中已经实现的逐次 `ILUT timing`、`ILUT memory` 和 `GMRES timing` 输出。

**实施状态（2026-11-23）：已按本方案修改代码，并完成编译链接验证；没有执行主程序、测试程序或任何算例。** 本方案承接既有计时方案，在一次普通 RCS 导出结束前增加累计汇总，保留现有逐次输出及日志过滤。第 1–7 节保留设计说明，第 8 节记录本次实施与验证结果。

## 1. 目标输出

以用户提供的三个 RHS 记录为例，在最后一条 GMRES timing 之后、`RCS export completed.` 之前增加：

```text
Solver timing total: scope=rcs_export, rhs_calls=3, gmres_calls=3, iterations=30, total_s=12.468825, ilut_setup_s=8.935889, gmres_s=3.532936, gmres_nonconverged=0, gmres_exceptions=0
RCS export completed.
```

三项耗时的含义如下：

| 字段 | 中文含义 | 统计方法 |
| --- | --- | --- |
| `total_s` | 本次导出的预处理建立与 GMRES 迭代合计时间 | `ilut_setup_s + gmres_s` |
| `ilut_setup_s` | ILUT 预处理器建立时间 | 读取该对象缓存的真实建立秒数；同一份因子只计一次 |
| `gmres_s` | 所有实际 GMRES 调用的累计迭代时间 | 累计公共 GMRES 内已经测得的迭代阶段秒数 |

这里把用户所说的“总的迭代时间”明确命名为 **预处理建立 + GMRES 迭代的合计统计时间**。它不包含 RHS 装配、初始残差、ILUT 解恢复及末尾物理复核、远场/RCS 后处理和结果写文件，不能标成整个仿真、整个导出或整个 `matrix_solver` 的墙钟时间。

迭代内 `P^-1*v` 的应用时间已经包含在 `gmres_s` 中，不另加到 `ilut_setup_s`，避免重复统计。如果以后需要完整求解调用耗时，应另设外层 wall-time 指标，不改变本次已有单条 GMRES timing 的口径。

其他字段：

- `rhs_calls`：本次导出实际调用 `MLFMM::matrix_solver` 的次数；不使用角度网格点数代替。
- `gmres_calls`：实际进入公共 `mgmres` 的次数。内部初始已收敛仍计一次，ILUT 包装提前跳过 GMRES 则不计。
- `iterations`：各次 GMRES 已开始的 Arnoldi 步数之和。示例为 `10+10+10=30`。
- `gmres_nonconverged`：正常返回 false 的 GMRES 次数，不把迭代异常混作正常耗尽。
- `gmres_exceptions`：公共 GMRES 迭代阶段捕获并原样重抛的异常次数。

不使用 `status=converged` 标记整个汇总：现有普通路径可能在 GMRES false 后继续输出 RCS，正常导出完成不等同于所有线性求解均已收敛。

## 2. 样本计算

用户给出的显示值：

\[
T_{GMRES}=1.201849+1.154894+1.176193=3.532936\ \mathrm{s},
\]

\[
T_{ILUT}=8.935889\ \mathrm{s},\qquad
T_{total}=8.935889+3.532936=12.468825\ \mathrm{s}.
\]

两条 `status=reused, elapsed_s=0.000000` 表示复用，没有新建立成本，不会再次加入 `8.935889`。`ILUT memory: payload_mib=238.656` 是同一份驻留因子，不能按三个 RHS 相加成总内存。

以上算术仅基于用户提供的日志，不是本轮运行结果。正式实现应累计内部未舍入 double，仅在最终输出时保留六位小数；最终值与手工相加每条已舍入日志，可能有末位差异。

## 3. 本次汇总范围

建议首先覆盖用户展示的 **普通静态 CFIE-MLFMA + GMRES** 单站扫角，同时接入相同完成标记的普通双站路径。ILUT 开启或关闭均可统计，关闭时 `ilut_setup_s=0`。不改变 ILUT 仅适用于 CFIE-MLFMA 的限制。

汇总边界为 **一个 `MLFMM` 对象执行的一次普通 RCS 导出**：

| 场景 | 行为 |
| --- | --- |
| 普通单站多角度 | 实际 RHS 求解累计，导出结束前输出一条总计 |
| 普通双站 | 一次入射 RHS 求解；多个观测方向不增加求解次数，输出一条总计 |
| 单站极点复制 | 复制已有结果，不调用求解器，不增加 RHS、GMRES 或迭代数 |
| 批处理 H/V | 当前分别构造对象，各自输出汇总，各自建立的 ILUT 都应计入各自范围 |
| 不同频率、不同入射任务 | 当前重新构造对象，计数重新初始化，不能混入上个对象的时间 |
| mergedRcs / frequency_range | 仍按当前一次导出统计；不是整个跨频汇总文件的发布或关闭事件 |
| CGS、MoM、FMM、非 CFIE 方程 | 保留原行为，本次不新增此类 Solver timing total |
| FSB、Accurate、ACA-RHS、Geometry Moving | 现有逐次记录保留；完成出口不同，本次不自动加入总计。若扩展，须按其真实 RHS/模态/帧边界另行接入 |

当前 `MLFMM` 构造函数中已经执行 RCS 导出，因此不能等构造返回或析构再输出，否则会晚于用户指定的 `RCS export completed.`。本方案只在当前普通 CFIE 导出分支开启累计；每个对象此分支执行一次，首版不设计同一对象多次重复导出的复位或跨对象累计接口。

## 4. 已核实的位置与未来改动范围

| 文件与位置 | 当前行为 | 拟修改 |
| --- | --- | --- |
| [GMRES.h:96](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:96) | 公共 GMRES 的 finish 已获得准确迭代秒数 | 增加可选累计器指针，在同一 finish 中累计，不另起时钟 |
| [NearFieldILUT.h:148](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NearFieldILUT.h:148) | 包装内部调用 GMRES，可能提前跳过 | 透传累计器；跳过时不增加 GMRES 计数 |
| [MLFMM.h:78](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.h:78) | 已有 setup 缓存和求解入口 | 新增对象内累计字段与汇总输出方法 |
| [MLFMM.cpp:250](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:250) | 分派 ILUT、普通 GMRES 或其他路径 | 累计实际 RHS 调用，并给 GMRES/ILUT 传累计器 |
| [MLFMM.cpp:648](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:648)、675 附近 | CFIE 普通双站和单站调用共享 RCS 模板 | 仅在普通分支开启汇总，传完成回调 |
| [RCS.h:308](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RCS.h:308)、398 | MoM/FMM/MLFMA 共用普通导出模板 | 增加默认空的完成回调，旧三参数调用兼容 |
| [RCS.h:379](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RCS.h:379)、483 | 两处普通导出完成提示 | 在提示前调用可选回调，输出总计 |

`RunLogger.h` 无需改动：`Solver timing total:` 不匹配当前过滤词。配置文件、主程序、MoM/FMM 代码、矩阵装配与乘法算法不需要为本次功能修改。后续测试需更新，以覆盖可选统计参数和共享模板的默认回调。

不从控制台或 `_RUN_LOG` 解析时间，不把累计放进打印函数，不引入 static、全局或 thread_local 计数。日志是否开启、`verbose` 是否为 false，都不能决定内部统计是否发生。

## 5. 推荐代码结构

以下均为拟修改片段，不是本轮已实施代码。统计只增加标量和一个可选参数，不移动数值计算或重新执行矩阵乘法。

### 5.1 `GMRES.h`：对象外部传入的累计器

增加 `<cstdint>`，在 `namespace MGMRES` 中定义：

```cpp
struct IterationTotals {
    double elapsedSeconds = 0.0;
    std::uint64_t calls = 0;
    std::uint64_t records = 0;
    std::uint64_t iterations = 0;
    std::uint64_t cycles = 0;
    std::uint64_t notConvergedCalls = 0;
    std::uint64_t exceptionCalls = 0;
};
```

`mgmres` 在现有 `verbose` 后追加默认 nullptr 的参数，原调用不需要修改：

```cpp
template<typename AxFunc>
bool mgmres(int n, std::complex<double>* x, const std::complex<double>* rhs,
    int itr_max, int mr, double tol_abs, double tol_rel,
    AxFunc ax, bool verbose = true, IterationTotals* totals = nullptr)
```

函数入口、首次工作区分配前增加 `if (totals) ++totals->calls;`。`calls` 表示实际进入公共 GMRES；不在打印函数里增加。

把现有 finish lambda 扩展为：

```cpp
const auto finish = [&](bool result, const char* status,
                        bool exceptional = false) noexcept {
    const double seconds = iterationStarted
        ? std::chrono::duration<double>(IterationClock::now() - iterationStart).count()
        : 0.0;
    if (totals) {
        totals->elapsedSeconds += seconds;
        totals->iterations += static_cast<std::uint64_t>(total_iter);
        totals->cycles += static_cast<std::uint64_t>(timingCycles);
        ++totals->records;
        if (exceptional) ++totals->exceptionCalls;
        else if (!result) ++totals->notConvergedCalls;
    }
    printIterationTiming(n, mr, total_iter, timingCycles, seconds, status, verbose);
    return result;
};
```

四个既有正常退出位置保持调用 finish，计时起止位置保持原样。迭代 catch 中改为：

```cpp
catch (...) {
    (void)finish(false, "exception", true);
    throw;
}
```

累计发生在格式化之前，使用原始秒数，与逐次 `GMRES timing` 使用相同区间。每次有效退出只调用一次 finish，不在调用方重复累加。`records` 表示生成了内部计时记录的调用次数，不是日志成功写入次数。

若初始 `ax`、初始范数或首次工作区分配在迭代 try 之前抛异常，`calls` 已增加，`records` 尚未增加，不能把未计时工作标成零秒成功完成。该异常仍原样传播，正常导出汇总不会被触发；将来如输出失败部分统计，须同时展示 `calls-records` 的未完成计时数。

### 5.2 `NearFieldILUT.h`：只透传累计器

包装函数末尾追加：

```cpp
const NearFieldILUT& pre, Ax ax, bool verbose = true,
MGMRES::IterationTotals* totals = nullptr)
```

内部调用改为：

```cpp
const bool innerOK = MGMRES::mgmres(
    n, y.data(), r.data(), itrMax, mr, 0.0, innerRel,
    rightProduct, verbose, totals);
```

初值达标的 skipped 分支只保留已有零步打印，不增加 `totals->calls` 或 records，因为没有进入公共 GMRES。不要清零传入的累计器，否则会覆盖此前 RHS 的统计。末尾物理残差复核、解恢复保持原样，不再次计入 GMRES 秒数。

### 5.3 `MLFMM`：对象内累计，setup 只读取一次

在私有成员中增加：

```cpp
MGMRES::IterationTotals rcsGMRESTotals_{};
std::uint64_t rcsRHSCalls_ = 0;
bool collectRCSTiming_ = false;
bool rcsTimingSummaryPrinted_ = false;
void reportRCSTimingSummary() noexcept;
```

这些成员按新对象初始化。现有 `nearIlutSetupSeconds_` 保留，不另建一份 setup 累加变量。对象内同一份因子建立一次，汇总时读取一次缓存；`nearIlutSetupTimingReported_` 仅用于逐次显示 built/reused，不用于判断建立成本是否存在。

在 `matrix_solver` 入口增加：

```cpp
auto* totals = collectRCSTiming_ ? &rcsGMRESTotals_ : nullptr;
if (totals) ++rcsRHSCalls_;
```

两种 GMRES 分派追加参数：

```cpp
// Existing near-ILUT branch:
solveRightILUTGMRES(n, x, rhs, itr_max, mr, tol_abs, tol_rel,
                   *nearIlut_, ax, true, totals);

// Existing ordinary solve lambda, GMRES branch only:
return MGMRES::mgmres(n, x, b, itr_max, mr, absTol, relTol,
                     product, true, totals);
```

实际 RHS 计数包含调用尝试，不宣称全部已收敛；极点复制没有进入该函数，所以不会误计。CGS 不接累计器，且本次不为 CGS 开启导出汇总。

拟新增最终报告函数：

```cpp
void MLFMM::reportRCSTimingSummary() noexcept {
    if (!collectRCSTiming_ || rcsTimingSummaryPrinted_) return;
    rcsTimingSummaryPrinted_ = true;
    collectRCSTiming_ = false;
    try {
        const double setup = nearIlut_ ? nearIlutSetupSeconds_ : 0.0;
        const double gmres = rcsGMRESTotals_.elapsedSeconds;
        std::ostringstream line;
        line.imbue(std::locale::classic());
        line << "Solver timing total: scope=rcs_export"
             << ", rhs_calls=" << rcsRHSCalls_
             << ", gmres_calls=" << rcsGMRESTotals_.calls
             << ", iterations=" << rcsGMRESTotals_.iterations
             << std::fixed << std::setprecision(6)
             << ", total_s=" << setup + gmres
             << ", ilut_setup_s=" << setup
             << ", gmres_s=" << gmres
             << ", gmres_nonconverged=" << rcsGMRESTotals_.notConvergedCalls
             << ", gmres_exceptions=" << rcsGMRESTotals_.exceptionCalls << '\n';
        std::cout << line.str();
    }
    catch (...) {
        // Summary output must not change the solver or export result.
    }
}
```

报告不重置累计值，以便调试查看；标志防止同一对象重复打印。没有 ILUT 时 setup 为零。即使全部 RHS 被初值检查跳过，已经建立的 ILUT 仍消耗过 setup 时间，不能因此把 setup 归零。

### 5.4 `RCS.h`：默认空完成回调，兼容共用模板

RCS 导出函数是 MoM、FMM 和 MLFMA 共用模板，不能直接写 `solver.reportRCSTimingSummary()`，否则其他求解器没有该方法时会编译失败。推荐增加一个默认空回调，只由 CFIE-MLFMA 调用处提供。

新增 `<functional>`，两个普通函数的参数末尾追加：

```cpp
template<typename SolverType, typename ComputeVFunc>
inline void computeMonoStatic(SolverType& solver, const RCSExportConfig& cfg,
    ComputeVFunc computeV, const std::function<void()>& beforeCompleted = {})
```

`computeDualStatic` 做同样扩展。原三参数调用仍使用空回调，不用给 MoM/FMM 添加无意义接口。

在各自原完成位置，只增加：

```cpp
// Keep existing file closing/cleanup and output before this point.
if (beforeCompleted) beforeCompleted();
std::cout << "RCS export completed." << std::endl;
```

单站对应当前 482 行关闭自有文件之后、483 行提示之前；双站对应当前 379 行提示之前。借用 `mergedRcs` 时不关闭外部流，沿用原所有权，不把这里当成跨频文件发布回调。

### 5.5 CFIE 调用处：只在普通分支开启

CFIE 普通单站分支由当前三参数调用改为：

```cpp
else {
    collectRCSTiming_ = matrixSolverType_ == 0;
    RCSUtils::computeMonoStatic(*this, cfg, computeV,
        [this] { reportRCSTimingSummary(); });
}
```

这段位于 Accurate/ACA-RHS/FSB Moving/FSB 各分支之后的最后一个普通 else，不在整段 CFIE 函数入口开启，以免把没有完成回调的其他模式误称已汇总。

CFIE 普通双站对应：

```cpp
collectRCSTiming_ = matrixSolverType_ == 0;
RCSUtils::computeDualStatic(*this, cfg, computeV,
    [this] { reportRCSTimingSummary(); });
```

这些是 CFIE 专有调用函数，其他方程调用点保持原样。每个对象的计数从零开始，不在角度循环或每次 GMRES 前清零，也不借用既有 built/reused 显示标志作累计状态。

## 6. 日志与输出规则

保留现有逐 RHS 的时间、内存行，再追加一条总计。`Solver timing total:` 不包含当前 `RunLogger` 的过滤词，可同时显示在控制台并写入 `_RUN_LOG`。不把总计拼到残差结束提示后面，不修改 RCS 数据文件的列。

原两条过滤继续有效：

- `ILUT: inner converged=...` 只显示在控制台，不写日志。
- `Mono angle point ... completed: ...` 只显示在控制台，不写日志。

`MLFMM computeMem reports partial payload only, not peak process memory.`、`ILUT memory: payload_mib=...` 和其他现有元数据按原规则保留；本次没有要求删除它们，也不增加重复内存累计。

正常走到导出完成处才执行汇总回调。GMRES 或物理残差检查抛异常时，不输出看似成功的总计或 `RCS export completed.`；保留原异常传播和任务失败日志。此版不新增异常导出的部分汇总功能。

## 7. 可行性与后续检查

方案可行：内部已有逐次准确秒数及 setup 缓存，只需直接累计和增加完成回调，不需要重建矩阵、重跑求解或解析日志。累计器跟随对象并按当前串行调用更新；现有 `MLFMM` 工作区本就不支持同一对象并发求解，不为本次统计引入并发共享状态。

后续实施应检查：

| 检查项 | 通过标准 |
| --- | --- |
| 用户样本 | 三个 GMRES 显示值对应累计 3.532936、setup 8.935889、两项合计 12.468825；实际以未舍入内部值输出 |
| setup 复用 | 一个 built、多个 reused 仍只累计一次真实建立时间，与日志是否写出无关 |
| ILUT 关闭 | setup 为零，总计等于 GMRES 迭代秒数之和 |
| 计数与极点 | 实际求解次数正确，复制极点不增加 RHS、GMRES 或迭代数 |
| 初始已收敛 | 内部 GMRES 初始收敛计一次调用、零迭代；ILUT skipped 只增加 RHS 调用，不增加 GMRES 调用 |
| 零预算/未收敛 | 保留 false 行为并计非收敛次数；导出完成不被写成全体数值收敛 |
| 异常 | 迭代异常累计一次部分迭代时间并原样抛出，无正常完成汇总；迭代前异常不能伪造完整计时 |
| 静默 | `verbose=false` 仍正确累计；输出逻辑与累计逻辑分开 |
| 模板兼容 | MoM/FMM/EFIE/PMCHWT 的原三参数 RCS 调用编译通过，不产生本次 CFIE 汇总 |
| 对象隔离 | 不同频率、H/V、NAS 和任务的统计不串入；mergedRcs 不把单次导出误算成整个合并文件 |
| 输出与算法 | 总计只一次，位于原 completed 前，日志保留；解、原残差、ax 次数及逐次时间口径不变 |
| 构建 | x64 Release/Debug 与串行/OpenMP 验证源码编译链接，所有受参数扩展影响的调用同时检查 |

方案编写阶段已完成源码位置、共享模板、极点缓存、对象生命周期、日志过滤和样本算术的只读核对；当时没有修改代码、编译或运行程序。后续实施结果见下节。

## 8. 实施与编译链接验证记录

实施日期：2026-11-23。按用户授权修改代码，仅进行编译链接，不执行生成的 EXE。

| 文件 | 实际改动 |
| --- | --- |
| `Code/GMRES.h` | 新增 `MGMRES::IterationTotals` 与可选末尾参数；函数入口记录调用，在原 `finish` 中累计未舍入秒数、步数、周期和状态；迭代异常原样重抛 |
| `Code/NearFieldILUT.h` | 透传可选累计器；初值已达标的 skipped 路径不增加 GMRES 调用，也不清除已有累计 |
| `Code/MLFMM.h`、`Code/MLFMM.cpp` | 对象内保存 RHS/GMRES 累计；仅在普通 CFIE + GMRES 单站、双站导出开启；读取一次缓存 setup，生成一次总计 |
| `Code/RCS.h` | 两个普通静态模板增加默认空回调，在原清理之后、完成提示之前调用；原三参数调用保持兼容 |
| `tests/gmres_timing_validation.cpp`、`tests/README_gmres_timing.md` | 扩展累计、静默、未收敛、异常、ILUT skipped 与日志保留的验证源码和说明；只编译，未执行断言 |

总计保持第 1 节格式，其中 `total_s = ilut_setup_s + gmres_s`。ILUT 应用已经包含在 GMRES 迭代内；setup 不按 RHS 重复计入，内存不累计相加。ILUT 关闭时 setup 为零。异常中止导出时不生成正常完成汇总。

已对本轮开始时的文件备份审核差异：`Code` 目录仅上述五个生产代码文件发生变化；保留原工作树其他修改，以及源文件原编码和换行。没有改变数值计算、算子调用顺序、收敛阈值、原有逐次计时边界或日志过滤规则。静态审核确认极点复制不增加求解次数，其他方程及 Moving/FSB 等分支不启用本次汇总。

编译环境：Visual Studio 18 Community、MSVC v145、C++17、Eigen 3.4.0。

| 验证项 | 结果 | 产物位置 |
| --- | --- | --- |
| 主工程 Release x64 | 编译链接成功，0 错误、103 警告 | `output/gmres_totals_build/release/bin/` |
| 主工程 Debug x64 | 编译链接成功，0 错误、103 警告 | `output/gmres_totals_build/debug/bin/` |
| GMRES 计时与累计验证源码，serial / OpenMP | 两种均编译链接成功，未执行 | `output/gmres_timing/` |
| 既有 ILUT 验证源码，serial / OpenMP | 两种均编译链接成功，未执行 | `output/near_ilut/` |

主工程构建日志分别为 `output/gmres_totals_build/release/build.log` 和 `output/gmres_totals_build/debug/build.log`。验证脚本仍仅编译链接，不执行 EXE。

**验证限制：** 本次未运行任何算例或测试程序，因此实际运行日志、数值结果、累计断言及性能尚未通过运行验证；文中用户样本仍是格式和算术示例，不是本轮实测数据。
