# GMRES 迭代耗时与 ILUT 建立耗时、内存统计输出修改方案

核对日期：2026-11-23。依据当前工作树，包括已经接入的 CFIE-MLFMA 近场 ILUT。

实施状态：已按本文最新版方案接入代码，完成编译链接验证，未运行算例或测试程序。实际变更与验证边界见[实施与编译记录](GMRES_ILUT_计时内存日志实施与编译验证.md)。下文保留设计基线，“本轮只编写方案文档”“拟修改”等表述描述此前方案编写阶段。

**本轮只编写方案文档，没有修改任何项目代码、工程配置或运行配置，也没有编译或运行程序。** 下文代码均为未来实施片段。

## 1. 推荐方案

在公共 `Code/GMRES.h` 的 `MGMRES::mgmres` 中，使用 `std::chrono::steady_clock` 统计**单次调用的迭代阶段墙钟时间**，结束时输出一条摘要到 `std::cout`。已有运行日志会接收该行，无需新增时间输出文件。

按本次补充要求，再单独输出 **ILUT 预处理器建立耗时**：在 `Matrix solver: GMRES (MLFMM)` 之后、首条 `Cycle` 之前显示，并写入 `_RUN_LOG`。该耗时实际在近场 ILUT 构造时测量，先缓存，再在指定位置报告；不把分解挪到每次求解内重新执行。

同时增加 **ILUT 因子内存统计**，紧随 ILUT timing 行显示，并写入运行日志，统一简化为 `ILUT memory: payload_mib=19.211`。只输出有效载荷的 MiB 数值，使用已有 `factorPayloadBytes()` 换算，不增加分配容量统计接口。这里统计 ILUT 因子及两份置换的有效载荷，不把它称为整个进程的内存或分解期间的峰值；具体口径见第 3.4 节。

建议输出：

```text
ILUT timing: phase=setup, status=built, elapsed_s=0.123456
ILUT memory: payload_mib=19.211
GMRES timing: status=converged, n=12000, mr=50, iterations=47, cycles=1, elapsed_s=12.345678
```

这里统计从第一次进入外层迭代循环，到返回前的整个迭代区间，包含内部矩阵乘法、预处理应用、正交化、回代、重启及循环内残差复核。它是用户实际等待的经过时间，不是各 OpenMP 线程 CPU 时间之和。

该改法统一覆盖 MoM、FMM、普通 MLFMA、Calderón 路径以及 CFIE-MLFMA 右 ILUT 内部的 GMRES 调用。**计时覆盖公共 GMRES，并不扩大 ILUT 的适用范围；ILUT 仍只允许 MLFMA + CFIE + GMRES。** CGS 不输出 GMRES 计时行。

另外在 `NearFieldILUT.h` 的初始物理残差已达标早退处，补一条零步摘要，明确表示本次没有启动 GMRES。这样 ILUT 的这条早退路径也有可辨认的记录。

**日志补充要求：`ILUT timing:`、`ILUT memory:` 和 `GMRES timing:` 三类统计摘要同时保留在控制台和运行日志。`ILUT: inner converged=...` 和 `Mono angle point ... completed: ...` 两类行仍只显示在控制台，不写入 `_RUN_LOG`；其他日志规则沿用现状。**

## 2. 当前已有统计及不足

| 当前代码位置 | 已有输出或行为 | 需要补充的统计 |
| --- | --- | --- |
| [main.cpp:156](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp:156)、171、180 | MoM/FMM/MLFMA 对象构造前后计时 | 包含装配、多次 RHS 求解和后处理，不能解释为单次 GMRES 时间 |
| [BatchRunner.h:1096](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:1096)、1149 | 整个批任务耗时 | 统计范围大于 GMRES |
| [MLFMM.cpp:141](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:141) | ILUT `setup_seconds` | 已有建立计时，但在构造阶段输出；本方案缓存结果，改为在 Matrix solver 行后用独立 ILUT timing 行报告 |
| [NearFieldILUT.h:136](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NearFieldILUT.h:136) | 已有 `factorPayloadBytes()`；构造日志输出 `factor_payload_bytes` | 复用已有字节统计，换算为 MiB 后输出独立的简短 ILUT memory 行 |
| [MLFMM.cpp:545](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:545) | Geometry Moving 的一次 `matrix_solver` 外层 `solve` 时间 | 包含求解包装和额外物理残差检查，范围大于 GMRES 核心迭代 |
| [GMRES.h:73](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:73) | 输出每步残差及结束状态，没有耗时摘要 | 此处适合统一增加计时 |

公共 GMRES 的实际调用位置已核对：

| 调用位置 | 路径 |
| --- | --- |
| [MoM.cpp:104](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MoM.cpp:104) | MoM |
| [FMM.cpp:409](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/FMM.cpp:409) | FMM |
| [MLFMM.cpp:425](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:425) | 普通 MLFMA，Calderón 也通过同一个求解 lambda |
| [NearFieldILUT.h:203](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NearFieldILUT.h:203) | CFIE-MLFMA 的 ILUT 右预处理包装 |

## 3. 计时、内存边界与字段含义

### 3.1 `elapsed_s` 包含什么

| 操作 | 是否计入 |
| --- | --- |
| GMRES 入口工作向量和 Krylov 存储的首次分配 | 否，位于迭代循环之前 |
| GMRES 初始 `A*x`、初始残差和初始收敛判断 | 否；若初始已达标，输出零步、零秒 |
| 每轮 Arnoldi 基初始化、Hessenberg 初始化 | 是 |
| 迭代内完整矩阵乘法 `ax` | 是，包含近场和远场计算 |
| ILUT 迭代回调里的 `P^-1*v`、完整 `A(P^-1*v)` 和有限值检查 | 是 |
| 两轮 Gram–Schmidt、范数、Givens、回代及解更新 | 是 |
| 循环内临时工作向量分配、重启与精确残差复核 | 是 |
| 现有循环内残差、收敛或未收敛输出 | 是，包含当时日志与控制台的 I/O 开销 |
| 新增计时摘要自己的格式化和输出 | 否，先取结束时间再输出 |
| 函数返回时工作向量析构释放 | 否，结束时间在返回前取得 |
| ILUT 分解建立 | 否，使用独立 `ILUT timing: phase=setup` 报告 |
| ILUT 包装层的初始物理残差、归一化、最终 `P^-1*y` 恢复及原方程复核 | 否，位于内部 GMRES 调用之外 |
| Calderón 的变换 RHS 构造及最后原方程残差验收 | 否，位于内部 GMRES 调用之外 |
| RHS 装配、远场/RCS 后处理、文件结果写出 | 否 |

初始 `ax` 不计入此指标，因此不能把 `elapsed_s` 称为整个 `mgmres` 函数的调用耗时。需要整体求解时间时，可参考 Geometry 已有的外层 `solve` 计时；普通路径的整体计时属于另一种口径，不能混用名称。

### 3.2 摘要字段

| 字段 | 定义 |
| --- | --- |
| `status` | `initial_converged`、`converged`、`not_converged`、`exception` 或 `skipped_initial_converged` |
| `n` | 实际求解向量长度；沿用调用方传入的维度 |
| `mr` | 当前 GMRES 使用的重启子空间参数；ILUT 包装使用已截断后的参数 |
| `iterations` | 复用现有 `total_iter`，不创建新的 Arnoldi 计数器 |
| `cycles` | 实际进入外层循环的次数，首轮也计一次；不是额外重启次数 |
| `elapsed_s` | 迭代阶段墙钟秒数，double 计算，示例输出六位小数 |

如需解释额外重启次数，应计算 `max(0, cycles-1)`，不能把 `itr_max` 当作重启次数：当前代码中 `itr_max` 限制的是 Arnoldi 总步数。

`total_iter` 在每一步开始时自增，见 [GMRES.h:115](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:115)。若该步途中抛异常，`iterations` 表示已经开始的步数，不能声称每步均完整完成。

`status=converged` 只描述内部 GMRES 的返回状态。ILUT 或 Calderón 后续仍可能在原方程残差验收时拒绝结果；时间摘要不能代替数值精度检查。

### 3.3 `ILUT timing` 的口径与多 RHS 复用

本方案把用户指定在首条 `Cycle` 前显示的“ILUT 预处理所用时间”定义为 **setup 时间**：从 `nearIlut_.emplace(...)` 前取起点，到该调用成功返回后取终点。它包括近场副本转换、排序合并、输入检查、AMD 排序、ILUT 分解和因子检查，不包括原近场装配、后续日志格式化及 GMRES。

这与迭代中反复调用 `pre.apply()` 的时间不同。迭代内 apply 已包含在 GMRES 的 `elapsed_s` 中，不再以 setup 名称重复累计；迭代尚未开始时也无法报告未来所有 apply 的实际总耗时。

| 场景 | 拟输出 |
| --- | --- |
| 一个新 `MLFMM` 对象首次使用已建立的 ILUT | `phase=setup, status=built, elapsed_s=实际建立秒数` |
| 同一对象的后续 RHS 使用同一份因子 | `phase=setup, status=reused, elapsed_s=0.000000`，表示本次没有重新建立 |
| ILUT 关闭 | 不输出 ILUT timing 或 ILUT memory 行 |
| Geometry 新帧、新频率或其他新对象 | 各对象独立记录建立时间；该对象首个 RHS 为 built |
| 物理初值已达标，未启动内部 GMRES | 仍报告此前已发生的 setup 或 reused，再输出 GMRES skipped 零步摘要 |

`built` 表示该对象的建立成本首次被报告，不表示此刻又做了一次分解。`reused` 的零秒仅表示没有新增 setup 成本，不表示三角回代免费。不能在每个 RHS 前反复输出同一个非零建立耗时，否则离线汇总会重复计算一次性成本。

### 3.4 `ILUT memory` 的统计口径

只保留一个输出字段：

| 字段 | 定义 |
| --- | --- |
| `payload_mib` | `factorPayloadBytes() / (1024.0*1024.0)`；已使用的 LU 数值、列号、行指针以及两份置换的有效载荷，单位 MiB，显示三位小数 |

设 `f=nnz(LU)`、`n=row`。当前复数 double 和 int 索引下，已有字节统计为：

\[
M_{payload}=f(\operatorname{sizeof}(Complex)+\operatorname{sizeof}(int))
+(n+1)\operatorname{sizeof}(int)+2n\operatorname{sizeof}(int).
\]

当前常见的元素大小为 16 和 4 字节，对应 `20*f+4*(n+1)+8*n`；实现仍使用 `sizeof`。LU 中 L 的单位对角隐式存储，不人为再加一份。字节数只作为内部计算值，不单独写入日志。

本例 `20,144,004 / 1,048,576` 四舍五入至三位小数为 `19.211`，完整输出行是：

```text
ILUT memory: payload_mib=19.211
```

该指标不计入数组未使用的预留容量、原始近场矩阵、建立时的排序缓冲/Eigen 副本/AMD/消元工作区、预处理 apply 临时空间、ILUT 包装及 GMRES 工作向量、对象自身字段、分配器头部/对齐和操作系统开销。因此它是有效载荷估算，不是“ILUT 在所有阶段消耗的总内存”，也不是分解峰值。

同一因子复用时，内存仍驻留：每次报告当前因子内存，数值保持不变，**不能像 reused setup 时间一样写成零**，也不能把每个 RHS 的同一份因子内存反复相加当作总内存。

## 4. 未来涉及的文件

| 文件 | 拟修改内容 |
| --- | --- |
| `Code/GMRES.h` | 增加 chrono/locale include、统一摘要输出函数、迭代计时和所有实际返回点的汇总；异常原样传播 |
| `Code/NearFieldILUT.h` | 初始物理残差已达标的早退处增加零步摘要；内存统计直接复用已有 `factorPayloadBytes()`，不新增内存接口 |
| `Code/MLFMM.h` | 缓存 ILUT 建立秒数及是否已报告的成员，声明建立耗时和内存的统一报告函数 |
| `Code/MLFMM.cpp` | 缓存 setup 时间，报告 built/reused 及当前因子内存；放在 Matrix solver 后、调用 ILUT 包装之前 |
| `Code/RunLogger.h` | 在日志过滤函数中增加 ILUT 内部残差摘要、单站角度完成提示两类规则；不影响控制台输出 |
| 后续计时验证源码或现有求解器测试 | 覆盖日志和返回路径，实施阶段再增加或更新 |

无需修改 `FMM.cpp`、`MoM.cpp`、`RCS.h`、`BatchRunner.h`、主程序、配置文件或工程依赖。公共求解函数签名、默认参数、容差、矩阵乘法顺序、预处理算法和解向量更新保持原样。

本次功能不增加全局计数器、每步计时、每步文件输出或新的批处理开关。公共 GMRES 与 ILUT 包装保留既有 `verbose` 语义：`true` 输出 GMRES 摘要，`false` 静默；当前生产路径均使用默认 true，ILUT 包装继续传递它的 `verbose`。`MLFMM::matrix_solver` 本身没有 `verbose` 参数，新增 ILUT setup 和内存报告与该层现有 `Matrix solver:` 行一样正常输出，不为此新增开关。

## 5. 拟修改代码片段

本节是按位置应用的修改片段，不是替换整个 GMRES 算法。循环中的线性代数计算及原有判断必须原样保留。

### 5.1 `GMRES.h`：include 与统一摘要函数

新增两个标准库 include；现有 `<iomanip>`、`<iostream>` 和 `<sstream>` 已存在：

```cpp
#include <chrono>
#include <locale>
```

在 `namespace MGMRES` 内增加 `inline` 函数。头文件定义使用 inline，避免多个翻译单元重复定义。函数采用独立字符串流，不改写全局 `std::cout` 的精度、科学计数法或 locale：

```cpp
inline void printIterationTiming(
    int n, int mr, int iterations, int cycles, double seconds,
    const char* status, bool verbose) noexcept
{
    if (!verbose) return;
    try {
        std::ostringstream line;
        line.imbue(std::locale::classic());
        line << "GMRES timing: status=" << status
             << ", n=" << n << ", mr=" << mr
             << ", iterations=" << iterations
             << ", cycles=" << cycles
             << ", elapsed_s=" << std::fixed << std::setprecision(6)
             << seconds << '\n';
        std::cout << line.str();
    }
    catch (...) {
        // Timing output must not change the solver result or mask an exception.
    }
}
```

输出是尽力写入：若格式化分配或流写入失败，不因此改变求解器的 bool 返回值，也不覆盖原异常。它不保证磁盘失败时仍能保存日志，沿用现有运行日志的错误处理范围。

### 5.2 `mgmres`：局部计时状态及统一正常退出

在现有 `int total_iter=0; double error=0.0;` 后、初始残差计算之前增加：

```cpp
using IterationClock = std::chrono::steady_clock;
IterationClock::time_point iterationStart{};
bool iterationStarted = false;
int timingCycles = 0;

const auto finish = [&](bool result, const char* status) noexcept {
    const double seconds = iterationStarted
        ? std::chrono::duration<double>(IterationClock::now() - iterationStart).count()
        : 0.0;
    printIterationTiming(n, mr, total_iter, timingCycles, seconds, status, verbose);
    return result;
};
```

现有初始 `ax` 和残差计算不动。将当前 [GMRES.h:95](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:95) 的初始成功早退改为：

```cpp
if (error < tol_rel || error < tol_abs)
    return finish(true, "initial_converged");
```

此时没有开始计时，摘要自然为 `iterations=0, cycles=0, elapsed_s=0.000000`。

### 5.3 外层循环：开始计时、统计轮数及异常摘要

把原外层循环及其末尾 `return false` 包在下面的 try/catch 中。每次进入外层循环时只增加计时状态；**第一轮进入时才开始计时**，不在每个 Arnoldi 步内调用时钟：

```cpp
try {
    for (int restart_cycle = 1; restart_cycle <= itr_max; ++restart_cycle) {
        if (!iterationStarted) {
            iterationStart = IterationClock::now();
            iterationStarted = true;
        }
        ++timingCycles;

        // Keep all existing cycle initialization and Arnoldi work here.
        // Keep the existing inner loop, rotations, solve update and exact residual.
        // Apply only the return replacements listed below.
    }
    return finish(false, "not_converged");
}
catch (...) {
    (void)finish(false, "exception");
    throw;
}
```

上述注释位置不是空循环实现：实施时必须保留原 `GMRES.h:99–211` 的全部循环体。只替换实际返回点：

| 当前位置 | 现有返回 | 拟替换 |
| --- | --- | --- |
| 第 95 行，初始达标 | `return true;` | `return finish(true, "initial_converged");` |
| 第 199 行，更新解并复核残差后达标 | `return true;` | `return finish(true, "converged");` |
| 第 203 行，达到总步数 | `return false;` | `return finish(false, "not_converged");` |
| 第 213 行，外层循环结束 | `return false;` | 放入 try 内，改为 `return finish(false, "not_converged");` |

第 209 行的 `return false` 当前是注释，不是有效返回点，不应顺手恢复或更改其算法逻辑。

正常返回只打印一次；迭代循环内发生异常时，打印一次 `status=exception` 后用 `throw;` 原样传播。向量首次分配、初始 `ax` 或初始范数阶段的异常发生在该 try 之前，不输出迭代摘要，因为迭代尚未启动；其原有异常行为保持不变。

`itr_max=0` 且初始未达标时，外层循环不会进入，因此返回 false 并记录零轮、零秒。无需为了计时改变已有边界行为。现有 happy breakdown 仍按原顺序处理，不能因为计时而提前退出或跳过解更新。

### 5.4 `NearFieldILUT.h`：未启动 GMRES 的早退

当前 [NearFieldILUT.h:188](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/NearFieldILUT.h:188) 可能在调用 GMRES 之前直接返回。将该单行早退替换为：

```cpp
if (beta <= target) {
    MGMRES::printIterationTiming(
        n, mr, 0, 0, 0.0, "skipped_initial_converged", verbose);
    return;
}
```

该状态明确表示**物理初值已达标，本次没有调用 GMRES**，不是“完成了一次耗时为零的迭代”。此处只复用摘要函数，不新增时钟或重复统计。正常进入内部 GMRES 后，计时只由公共 GMRES 输出一次。

ILUT 包装在内部 GMRES 之前发生参数错误、分解应用错误或其他异常时，不创建虚假的已迭代记录；仍保留原有错误日志。

### 5.5 `MLFMM.h/.cpp`：缓存并报告 ILUT 建立耗时及内存

在 `MLFMM` 私有成员的 `nearIlut_` 附近增加：

```cpp
double nearIlutSetupSeconds_ = 0.0;
bool nearIlutSetupTimingReported_ = false;
void reportNearILUTStatistics() noexcept;
```

在现有 `initNearILUT` 中保留构造时机与原 `nearIlut_.emplace`，将局部 `seconds` 改为缓存成员：

```cpp
const auto start = std::chrono::steady_clock::now();
nearIlut_.emplace(row, Z_near, Z_near_id, cfg.ilutDropTol, cfg.ilutFillFactor);
nearIlutSetupSeconds_ = std::chrono::duration<double>(
    std::chrono::steady_clock::now() - start).count();
nearIlutSetupTimingReported_ = false;
```

现有 `Near ILUT: Eigen=...` 行继续输出版本、参数、非零量和主元等元数据，但移除其中的 `setup_seconds` 和 `factor_payload_bytes` 字段；分别迁移到独立 ILUT timing 和 ILUT memory 行。`MLFMM.cpp` 已包含 chrono、locale、sstream 和 iomanip，不需要新增依赖。报告函数在前稿中名为 `reportNearILUTSetupTiming`，本稿统一改名为 `reportNearILUTStatistics`。

拟新增报告函数：

```cpp
void MLFMM::reportNearILUTStatistics() noexcept {
    if (!nearIlut_) return;
    try {
        const bool reused = nearIlutSetupTimingReported_;
        const auto payload = nearIlut_->factorPayloadBytes();
        constexpr double bytesPerMiB = 1024.0 * 1024.0;
        std::ostringstream line;
        line.imbue(std::locale::classic());
        line << "ILUT timing: phase=setup, status=" << (reused ? "reused" : "built")
             << ", elapsed_s=" << std::fixed << std::setprecision(6)
             << (reused ? 0.0 : nearIlutSetupSeconds_) << '\n';
        line << "ILUT memory: payload_mib=" << std::fixed << std::setprecision(3)
             << static_cast<double>(payload) / bytesPerMiB
             << '\n';
        std::cout << line.str();
        nearIlutSetupTimingReported_ = true;
    }
    catch (...) {
        // Timing output must not change the solve or mask an exception.
    }
}
```

在 [MLFMM.cpp:416](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:416) 的 `if (nearIlut_)` 分支中，保留现有 CFIE/GMRES/维度校验，在调用 `solveRightILUTGMRES` 之前增加报告：

```cpp
// The existing "Matrix solver:" output stays above this branch.
if (nearIlut_) {
    if (integralEquType_ != static_cast<int>(IntegralEquation::CFIE) ||
        matrixSolverType_ != 0 || calderon_ || n != row)
        throw std::logic_error("Near ILUT requires CFIE + GMRES with n=row");
    reportNearILUTStatistics();
    solveRightILUTGMRES(n, x, rhs, itr_max, mr, tol_abs, tol_rel, *nearIlut_, ax);
    return;
}
```

此位置保证控制台先显示 `Matrix solver: GMRES (MLFMM)`，再依次显示 ILUT timing、ILUT memory，之后才可能出现 Cycle。已有 `Matrix solver:` 日志过滤保留，所以日志不包含该标题，但会包含紧随其后的两条统计摘要。

首次 setup 若失败，程序不会进入对应的求解路径；原异常继续传播，不伪造 `status=built` 或零秒成功摘要。没有实际求解的 `AssembleOnly` 对象也不会输出求解前摘要。Geometry 正常路径会在其后调用 `matrix_solver`，因此可以在指定位置报告缓存时间。

上述两个成员属于每个 `MLFMM` 对象，不增加全局状态、不改变现有因子复用逻辑。若日志输出失败，沿用尽力写入语义，不保证故障日志中仍可无损累计时间。

### 5.6 复用现有有效载荷统计

保留现有 `NearFieldILUT::factorPayloadBytes()`，内存输出只需以下只读换算，不修改 Eigen 源码或分解数据：

```cpp
const double payloadMiB = static_cast<double>(nearIlut_->factorPayloadBytes())
    / (1024.0 * 1024.0);
```

该计算为 O(1)，不用遍历全部非零项，也不增加新的矩阵副本。当前 `NearFieldILUT` 构造完成后因子固定，报告时可直接读取，无需再缓存一份内存计数。原接口仍返回 uint64_t 字节数，MiB 仅在输出时换算为 double。前稿的分配容量统计片段不再属于本方案。

`MLFMM::computeMem()` 目前已经加过 `factorPayloadBytes()`，继续保持其**部分有效载荷**口径。独立 ILUT memory 行只展示其中 ILUT 因子的 MiB 数值，不再次加入整体内存估算。

## 6. 控制台与运行日志

### 6.1 保留耗时、内存摘要与现有规则

[RunLogger.h:86](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RunLogger.h:86) 的过滤按子串判断，会过滤 `GMRES converged`、`GMRES reached max iterations`、`Final residual`、`exact residual`、`Matrix solver:` 等现有行。

本方案使用独立的 `ILUT timing:`、`ILUT memory:`、`GMRES timing:` 前缀，不包含上述过滤子串，三类统计摘要本身不需要额外放行规则。必须单独成行、以 `\n` 结束，不能把统计拼接到原“GMRES converged”行后面，否则该整行仍会被过滤。为满足前次指定的两类行不写日志要求，继续保留第 6.2 节的过滤规则。

[main.cpp:110](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp:110) 与 [BatchRunner.h:1009](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:1009) 的 `ScopedRunLogger` 均覆盖实际求解过程。日志成功开启时，耗时和内存摘要都会同时显示在控制台和对应 `_RUN_LOG` 中。日志打开失败时沿用现有控制台告警，不另建文件。

拟输出示例，数值仅为格式示意，并非实测：

```text
ILUT timing: phase=setup, status=built, elapsed_s=0.123456
ILUT memory: payload_mib=19.211
ILUT timing: phase=setup, status=reused, elapsed_s=0.000000
ILUT memory: payload_mib=19.211
GMRES timing: status=initial_converged, n=12000, mr=50, iterations=0, cycles=0, elapsed_s=0.000000
GMRES timing: status=converged, n=12000, mr=50, iterations=47, cycles=1, elapsed_s=12.345678
GMRES timing: status=not_converged, n=12000, mr=50, iterations=120, cycles=3, elapsed_s=35.123456
GMRES timing: status=skipped_initial_converged, n=12000, mr=50, iterations=0, cycles=0, elapsed_s=0.000000
```

六位小数是显示精度，不意味着机器能提供微秒级计时准确度；非常短的工作可能被显示为 `0.000000`。需要比较性能时应关注足够长的完整计算，而不是用小样本输出的小数位数判断精度。

### 6.2 `RunLogger.h`：新增两类日志过滤

在 `FilteredTeeBuf::shouldFilterLine` 中，沿用已有 `const std::string t=trim(line)`。在现有 `Matrix solver:` 等过滤规则附近增加：

```cpp
if (t.rfind("ILUT: inner converged=", 0) == 0)
    return true;
if (t.rfind("Mono angle point ", 0) == 0 && contains(t, " completed:"))
    return true;
```

这里 `true` 的含义是**不写入日志文件**。当前 `FilteredTeeBuf::overflow`、`xsputn` 会先把原文本写到控制台缓冲，再交给日志过滤，因此新增规则不会删除控制台内容；不需要改 `NearFieldILUT.h:216` 或 `RCS.h:475` 的现有打印语句。

两条规则匹配的是行类型，不依赖 `inner converged` 的数值、角度序号、残差、目标值或小数位数。单站完成提示同时匹配固定前缀和 ` completed:`，避免过滤不同含义的错误提示。不要改成过滤所有 `ILUT:`、所有 `Mono` 或所有包含 `residual` 的行。

以下信息继续按原规则保留：

- `GMRES timing:` 的各类状态摘要，包括 `exception` 和 `skipped_initial_converged`。
- `ILUT timing: phase=setup, status=built|reused, elapsed_s=...` 的预处理建立耗时摘要。
- `ILUT memory: payload_mib=...` 的因子有效载荷内存摘要，仅显示 MiB 数值。
- `Near ILUT: Eigen=...` 等元数据及统计行；其中原 `setup_seconds`、`factor_payload_bytes` 字段按第 5.5 节迁移到独立统计摘要。
- ILUT 原方程残差不达标等异常信息，以及批任务失败日志。过滤诊断摘要不会取消物理残差判断或异常传播。

### 6.3 按用户给定输出核对日志结果

| 行类型 | 控制台 | `_RUN_LOG` |
| --- | --- | --- |
| `Matrix solver: GMRES (MLFMM)` | 保留 | 已有规则过滤 |
| `ILUT timing: phase=setup, status=built, elapsed_s=...` | **在 Matrix solver 后、Cycle 前显示** | **保留** |
| `ILUT timing: phase=setup, status=reused, elapsed_s=0.000000` | 复用同一对象因子时在相同位置显示 | **保留** |
| `ILUT memory: payload_mib=...` | 在 ILUT timing 后、Cycle 前显示；复用时仍显示当前有效载荷内存 | **保留** |
| `Cycle 1.1 Res: ...` 至 `Cycle 1.10 Res: ...` | 保留 | 已有规则过滤 |
| `GMRES converged! Final residual: ...` | 保留 | 已有规则过滤 |
| `ILUT: inner converged=1, physical residual=0.000, target=0.000` | 保留 | **新增规则过滤** |
| `Mono angle point 1 / 3 completed: theta=90.000, phi=0.000` | 保留 | **新增规则过滤** |
| `GMRES timing: status=converged, ... elapsed_s=...` | 保留 | **保留** |

因此，写入运行日志的统计记录包括 **ILUT 建立耗时、ILUT 因子内存和 GMRES 迭代耗时**；ILUT 内部物理残差摘要、单站角度完成提示继续不写日志。其他任务配置、元数据和错误信息等仍按既有规则处理，不把整个日志改为只记录统计的白名单。

示意日志内容：

```text
ILUT timing: phase=setup, status=built, elapsed_s=0.123456
ILUT memory: payload_mib=19.211
GMRES timing: status=converged, n=12000, mr=50, iterations=10, cycles=1, elapsed_s=12.345678
```

示例中的十步与 `Cycle 1.1` 至 `Cycle 1.10` 对应；维度、时间仅作格式示意，实际摘要读取当前 GMRES 计数。按方案的实际控制台顺序，可表示为：

```text
Matrix solver: GMRES (MLFMM)
ILUT timing: phase=setup, status=built, elapsed_s=0.123456
ILUT memory: payload_mib=19.211
Cycle 1.1 Res: 0.3271784
...
Cycle 1.10 Res: 0.0000544
GMRES converged! Final residual: 0.0000544
GMRES timing: status=converged, n=12000, mr=50, iterations=10, cycles=1, elapsed_s=12.345678
ILUT: inner converged=1, physical residual=0.000, target=0.000
Mono angle point 1 / 3 completed: theta=90.000, phi=0.000
```

ILUT timing 与 ILUT memory 依次放在 Cycle 前。GMRES timing 继续在内部 GMRES 返回前输出，因此位于后续 ILUT 物理复核和单站角度完成提示之前；不为移动显示顺序扩大其计时边界。日志保留上述三类统计行，以及其他未被原规则过滤的日志。

## 7. 多右端项及总时间解释

后续累计汇总需求：在 `RCS export completed.` 前新增总耗时行的具体修改方案，见[多右端项总耗时汇总方案](GMRES_ILUT_多右端项总耗时汇总修改方案.md)。该文定义对象内直接累计及输出位置；本节以下保留已实施逐次统计方案的原说明。

每次实际 GMRES 调用输出一条摘要，ILUT 初值早退另输出一条 skipped 摘要：

| 场景 | 一条摘要对应什么 |
| --- | --- |
| 双站 | 一次入射 RHS 求解；后续观测角扫描不增加 GMRES 摘要 |
| 单站扫角 | 一次入射方向 RHS 求解 |
| Accurate Moving | 一个需要直接求解的运动状态 |
| ACA-RHS | 一个低秩模态 RHS，不能解释为一个原始运动时间点 |
| FSB / FSB Moving | 一个准确采样 RHS，不能按全部插值方向计数 |
| Geometry Moving | 一帧的一个发射极化 RHS；同帧 H/V 分别输出 |
| 多频/批处理 | 每个任务内的各次 RHS 求解，沿用现有任务/频率/极化日志上下文 |

如需某个任务所有 GMRES 的累计迭代时间，可以离线汇总该任务的 `elapsed_s`：

\[
T_{\mathrm{GMRES,task}}=\sum_{q=1}^{Q}T_{\mathrm{iteration},q}.
\]

本版不增加跨任务全局累计量。求和得到的是各次迭代区间之和，不包括 ILUT setup、RHS、初始检查、包装层恢复或 RCS 后处理，不能替代任务总耗时。若任务中存在 `exception` 记录，该时间只是中止前的部分工作量，需要单独标注失败状态。

ILUT setup 可独立汇总各对象 `ILUT timing` 的秒数。每个对象只首次报告实际建立成本，后续 reused 行为零；Geometry 的不同帧或不同频率使用新对象，分别累计。即使把 setup 与 GMRES 迭代时间相加，仍未包含所有装配和外包装开销，不能把这个和称作完整任务总时间。

内存不能照时间求和：同一对象多个 RHS 报告的是同一份驻留因子；依次处理且已经销毁的 Geometry 帧或频率对象，也不能直接相加当作同时占用。比较单个因子的有效载荷可取其 payload_mib；比较同时存活因子的有效载荷，应按对象集合统计，不能用日志行数乘单行数值。本版不增加全局内存追踪器，也不声称测得进程峰值。

## 8. 可行性与后续验证计划

**可行性结论：可以在不改变求解数学流程、公共函数签名和调用点的情况下实现。** 标准 C++17 chrono 已符合当前工具链，时间统计在串行控制流程中进行，`ax` 和 OpenMP 工作完成后才返回，不需要锁或在线程内额外计时。

需要注意的限制：

- 迭代阶段的已有逐步日志开销仍计入。对比不同预处理方案时，线程数、日志方式、容差、输入和编译配置应一致。
- GMRES 的内部状态与最终物理残差验收分开解释，不能把时间行的 `converged` 当作散射结果已通过全部检查。
- 普通 GMRES 的既有绝对容差判断或数值击穿问题不属于此计时修改，不应顺便改动。
- `GMRES.h` 当前含非 UTF-8 注释；实施时保持原始字节和换行，只按明确锚点插入，避免整文件转码造成无关差异。
- `payload_mib` 只反映现有因子有效载荷，不包含未使用容量、构造峰值和分配器额外开销，不能解释为进程实际内存。

本轮已完成对公共返回点、所有 GMRES 调用、ILUT 建立与复用生命周期、现有有效载荷接口和日志过滤规则的只读审查，并将内存摘要统一简化为 `ILUT memory: payload_mib=...`。**未修改项目代码、未编译本节片段，也未运行计时测试或算例。**

未来实施后的检查建议：

| 检查 | 通过标准 |
| --- | --- |
| 构建 | 主工程 x64 Release/Debug、已有串行/OpenMP 头文件验证程序编译链接通过 |
| 初始收敛 | 一条 `initial_converged`，零步、零轮、零秒；返回值及 ax 次数不变 |
| 正常收敛与重启 | 每次调用一条摘要；步骤数沿用原值，cycles 准确，不重复计时 |
| 总步数耗尽和零预算 | 返回 false 不变，仍输出摘要；未进入循环时零秒 |
| 迭代内异常 | 一条 exception 摘要，原异常继续抛出；不转成普通 false |
| ILUT 初值早退 | 一条 skipped 摘要，内部 GMRES 未调用 |
| ILUT 正常路径 | 只有内部 GMRES 的一条时间摘要；因子建立和最后物理复核不混入 |
| ILUT 首次建立报告 | 新对象首个 RHS 在 Matrix solver 后、Cycle 前输出实际 setup 秒数，控制台和日志都有记录 |
| ILUT 多 RHS 复用 | 同对象后续 RHS 输出 reused、零 setup 秒数，不重复累计最初的建立成本 |
| ILUT 内存公式及格式 | 仅输出 `ILUT memory: payload_mib=...`；数值等于 `factorPayloadBytes()/1024²`，显示三位小数，无其他字段 |
| ILUT 内存复用 | 同一对象的后续 RHS 内存数值保持，不因 reused 状态变零，不按 RHS 次数累计 |
| 单位与统计边界 | 内部保留整数 bytes，日志只显示 MiB；统计只读，不改变因子、解、ax 次数或有效载荷口径 |
| ILUT 关闭及初始早退 | 关闭时无 ILUT timing 和 ILUT memory；启用且初值已达标时先报告 setup/reused 及内存，再记录 GMRES skipped |
| `verbose=false` | 直接调用 GMRES 或 ILUT 包装时不产生 GMRES timing 行，既有测试和基准静默行为不变；matrix_solver 层独立输出 ILUT setup 摘要 |
| 日志持久化 | 用 `FilteredTeeBuf` 捕获 ILUT timing、ILUT memory 与 GMRES timing 摘要，确认控制台和日志都保留，原逐步过滤仍生效 |
| 两类新增过滤 | ILUT 内部残差摘要、Mono angle point 完成提示在控制台保留，在日志中不存在；更换状态数值、角度和残差后仍有效 |
| 过滤边界 | ILUT setup、物理残差异常与任务失败仍按原规则保留；计时行包括 exception/skipped 状态均不被新规则过滤 |
| 输出流状态 | 调用前后 cout 精度、flags、locale 不变 |
| 数值不变 | 与修改前比较 bool、解向量、ax 调用次数及残差，计时不能增加矩阵乘法 |

上述运行检查须在后续获得运行授权后进行；本轮仅交付方案。计时本身不是求解器性能优化，也不预先承诺可测得的加速比例。
