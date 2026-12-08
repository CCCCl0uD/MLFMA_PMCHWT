# frequency_range 日志文件生成修改方案

日期：2026-11-21。状态：已按方案完成代码修改，完整编译和链接通过；按用户要求，未运行算例、测试程序或求解器。第 2 节保留修改前的原因分析，第 6 节记录本次实施结果。

## 1. 结论

修改前，普通静态 `frequency_range` 缺少运行日志的直接原因是：解析器会将 `mergeRcsOutput` 强制设为 `true`，而 `BatchRunner::run()` 只在 `mergeRcsOutput == false` 时构造日志对象。因此，范围扫频跳过了日志初始化。

已将日志初始化移出 RCS 输出的条件分支，使每次通过配置解析、任务生成及现有前置检查的批处理都尝试创建一个运行日志。继续复用 `ScopedRunLogger` 和现有命名规则，不增加配置项或依赖，不按频点或 H/V 分拆日志。

本结论依据当前工作区源码。实际运行的配置及可执行文件版本尚未核对；仓库模板目前启用的是 `frequencies = 2.0e9`，`frequency_range` 示例处于注释状态，不能据此视为已复现用户运行过程。

## 2. 修改前的原因与代码证据

本节行号和代码片段记录修复前的状态；修改后的入口见第 6 节。

### 2.1 范围配置隐式开启静态合并输出

位置：[BatchRunner.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:557)，当前第 557–562 行：

```cpp
const bool rangeSweep = frequencyKey == "frequency_range";
// Geometry Moving 的旧合并开关校验位于两条赋值语句之间。
cfg.mergeRcsOutput = (rangeSweep && !cfg.useGeometryMLFMAMoving) || legacyMergeRcsOutput;
```

普通静态模式下，只要使用 `frequency_range`，`mergeRcsOutput` 就是 `true`。即使配置写了 `merge_rcs_output = 0`，也不会关闭范围扫频的汇总输出，因此该配置不能解决日志问题。

### 2.2 日志初始化被绑定到非合并分支

位置：[BatchRunner.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:978)，当前第 978–1002 行的分支结构为：

```cpp
if (batchCfg.mergeRcsOutput && !rangeSweep) {
    // 创建旧版混合极化 RCS 汇总文件。
}
else if (!batchCfg.mergeRcsOutput) {
    runLogger.emplace(makeBatchLogPath(configPath));
    // 输出日志路径。
}
```

普通静态范围扫频的两个分支条件分别是 `true && false` 和 `!true`，均为 `false`。`runLogger` 保持未构造，后续控制台输出没有文件副本。H/V 范围结果则在任务循环中通过 `BatchSweepFiles` 单独创建，因此可以出现“RCS 文件正常生成、运行日志没有生成”的情况。

修改前，有效配置的行为如下：

| 模式 | `rangeSweep` | `mergeRcsOutput` | 修改前是否尝试创建运行日志 |
| --- | --- | --- | --- |
| 普通静态 `frequency_range`，旧合并开关为 0 或 1 | true | true | 否 |
| `frequencies`，`merge_rcs_output = 1` | false | true | 否，同样存在遗漏 |
| `frequencies`，合并开关关闭或省略 | false | false | 是 |
| Geometry Moving 的 `frequency_range`，合并开关关闭或省略 | true | false | 是 |

Geometry Moving 显式设置 `merge_rcs_output = 1` 会在配置解析时被拒绝，不属于可正常执行的组合。若缺日志发生在 Geometry Moving，需要另外核对日志目录、文件创建告警、是否在初始化前失败，以及运行的二进制是否与当前源码一致。

### 2.3 批处理不会执行单次模式的日志初始化

[main.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp:18) 在 `batch` 分支调用 `BatchRunner::run()` 后直接返回。第 106 行的 `ScopedRunLogger` 属于单次运行分支，不能为批处理补建日志。因此修复入口应放在 `BatchRunner::run()`，不需要修改单次模式。

## 3. 已实施的修改内容

### 3.1 必需修改：独立初始化批次日志

仅调整 [BatchRunner.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:960) 的 `BatchRunner::run()`：

1. 保留当前配置解析、任务生成和已有的 Geometry 空任务前置检查。
2. 将 `std::optional<ScopedRunLogger> runLogger;` 改为直接构造局部 `ScopedRunLogger`，调用现有 `makeBatchLogPath(configPath)`。
3. 在批处理标题、RCS 输出文件创建和任务循环之前初始化日志；成功时打印现有的 `Run log file: ...`。
4. 删除原来专门创建日志的 `else if (!batchCfg.mergeRcsOutput)` 分支。旧版 RCS 合并文件的 `if` 分支保留。
5. 日志对象保持在整个批处理函数的有效作用域内，覆盖所有 NAS、频点和 H/V 极化。

这样同时补齐普通静态范围扫频和旧版显式合并模式的日志；Geometry Moving 和非合并批处理继续使用同一个日志组件。无需改变解析器中 `mergeRcsOutput` 的含义。

### 3.2 同步实施：在日志有效期内记录运行异常

当前 [main.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/main.cpp:187) 的顶层异常处理打印 `Task failed: ...` 时，`BatchRunner::run()` 内的日志对象已经随栈展开销毁。单纯修复初始化后，不能保证这条最终异常信息进入日志。

已在同一个 `run()` 内增加运行阶段的异常记录：日志对象声明在 `try` 外，原有的输出初始化、任务循环、结果发布和完成摘要放在 `try` 内；`catch (const std::exception&)` 中输出 `Batch failed: ...` 并刷新，然后 `throw;`。这样可以记录范围输出文件创建失败、Geometry 异常和 `.part` 发布失败等已有错误，同时保留原来的失败传播与退出行为。

以下为已实施逻辑的结构示意，省略处保留现有业务逻辑：

```cpp
static void run(const std::string& configPath) {
    BatchConfig batchCfg = BatchConfigParser::parse(configPath);
    std::vector<SimTask> tasks = batchCfg.generateTasks();
    // 保留现有 Geometry 空任务前置检查。

    ScopedRunLogger runLogger(makeBatchLogPath(configPath));
    if (runLogger.enabled()) {
        std::cout << "Run log file: " << runLogger.path() << "\n\n";
    }

    try {
        // 原有流对象、时间戳、批处理标题、空任务检查等。
        if (batchCfg.mergeRcsOutput && !rangeSweep) {
            // 原有旧版 RCS 合并输出初始化。
        }
        // 原有逐任务计算、H/V 范围文件处理和完成摘要。
    }
    catch (const std::exception& error) {
        std::cerr << "Batch failed: " << error.what() << std::endl;
        throw;
    }
}
```

运行异常时，日志含有 `Batch failed`，控制台仍可能随后显示顶层 `Task failed`。不应为了避免两条提示而吞掉异常或将失败改成成功返回。

### 3.3 输出约定与兼容性

继续使用 [makeBatchLogPath()](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:1139) 的规则：

```text
<配置文件目录>/<配置文件名主体>_RUN_LOG_<YYYYMMDD_HHMMSS>.txt
```

例如使用 `D:\Batch\batch_config.txt` 时，日志为：

```text
D:\Batch\batch_config_RUN_LOG_20261121_153000.txt
```

时间戳仅作示例。运行日志扩展名是 `.txt`，输出目录是配置文件目录；H/V 范围结果的输出目录仍是各 NAS 所在目录。相对配置文件路径按进程当前工作目录解释。

每个批次只有一个运行日志，按现有执行顺序包含多个 NAS、全部频点和 H/V 的运行信息。RCS/Geometry 数据仍通过原来的结果流写入，保留现有 7/8/14 列格式、文件名、`.part` 文件及发布逻辑。

[RunLogger.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RunLogger.h:150) 无需为此次根因修复而修改。继续复用其控制台与文件双写、过滤和作用域恢复能力。

## 4. 验收方案（尚未执行）

以下保留为后续运行验收清单。本次依照用户“可以编译，但不要运行算例验证”的要求，仅完成编译和静态审查，未执行这些用例。

使用独立临时目录及已有的小型有效闭合网格，静态模式先取单个扫描角度；Geometry 模式使用最短有效轨迹。先验证文件与日志链路，再考虑完整扫频。

| 用例 | 验收要求 |
| --- | --- |
| 静态 `frequency_range = 5e9:5.1e9:5e7`，合并开关省略 | 3 个频点、6 次极化计算；配置目录生成 1 个非空运行日志；NAS 目录仍生成 H/V 两个 7 列范围文件。 |
| 上述静态范围配置分别设置 `merge_rcs_output = 0`、`1` | 两次都创建日志，范围结果组织方式保持一致。 |
| `frequency_range = 5e9:5e9:5e7` | 单点范围也生成日志，保留范围结果格式。 |
| 多 NAS 范围扫频 | 一个批次只创建一个日志，包含所有 NAS 和频点；每个 NAS 的 H/V 结果仍独立输出。 |
| `frequencies = 5e9,5.1e9`，分别关闭、开启旧合并开关 | 两种模式均生成日志；分别保持独立结果和原 8 列混合极化结果。 |
| Geometry Moving 范围扫频 | 创建日志；H/V 各自的 14 列轨迹数据和频率顺序保持原状。 |
| 日志初始化后人为触发网格读取、轨迹读取或输出文件冲突错误 | 日志保留已产生的上下文；实施 3.2 后还应包含异常原因；保留已有退出行为及未完成结果状态。可使用不存在的绝对 NAS 路径触发运行阶段读取失败；缺失的相对 NAS 会提前在解析阶段失败。 |
| 日志文件打开失败 | 核对现有 `Warning: cannot open run log file: ...` 告警及原有继续运行策略；不得误报日志创建成功。目录创建抛异常仍按已有异常策略处理。 |
| 普通单次运行 | 仍使用 `main.cpp` 自己的日志初始化，没有嵌套创建批处理日志。 |

日志内容至少核对：批处理标题、线程数、总任务数、任务编号、NAS、频率、极化开始/完成、任务完成情况和最终耗时；失败用例核对失败原因。正常结束后读取日志，避免把运行中缓冲尚未刷新误认为内容缺失。

已有 [frequency_range_output_validation.cpp](D:/MyCode/PMCHWT_MLFMA/MLFMA/tests/frequency_range_output_validation.cpp:1) 只验证配置和人工结果输出，没有调用 `BatchRunner::run()`，因此不能单独证明此次日志缺失问题已修复。实施后应保留该回归检查，并增加上述小算例的批处理入口验证；数值文件对照时忽略文件名时间戳。

## 5. 边界与本次交付范围

- 推荐初始化位置在配置解析和任务生成之后。因此配置格式错误、频率键冲突、相对 NAS 解析失败及此前的前置检查异常，仍可能只有控制台诊断；若需要记录这些错误，应另行将日志生命周期前移。
- 现有 `FilteredTeeBuf` 会过滤进度条、部分 GMRES/CGS 收敛及残差信息等，参见 [RunLogger.h](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RunLogger.h:86)。本方案修复文件创建，不改变过滤规则，也不承诺逐字保存全部控制台内容。
- 同一配置在同一秒启动多次可能使用同一个日志路径；现有 `std::ios::out` 打开方式存在覆盖风险。本方案沿用已有命名规则，若有并发运行需求，应另行处理日志重名。
- 本次代码修改仅涉及 `Code/BatchRunner.h` 的 `BatchRunner::run()`，并同步更新本文档。已比对修改前后的文件哈希，其他源码、配置及测试文件保持本次实施开始时的内容；验收表并非已完成的测试结果。

## 6. 实施与编译记录

- [独立初始化日志](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:966)：使用直接构造的局部日志对象，位于 RCS 初始化和批处理标题之前。
- [运行异常记录](D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/BatchRunner.h:1132)：业务资源在 `try` 内管理，异常处理时日志对象仍存活；输出 `Batch failed` 后原样重抛。
- 静态差异审查通过：修改仅影响该函数的日志创建和异常记录，原有 RCS 输出逻辑保持原语义；函数之外的原文件字节未变。
- 使用 MSVC x64、C++17、`/O2`、OpenMP 编译全部 13 个 C++ 翻译单元并链接成功，退出码为 0，编译日志未发现编译器或链接器错误。构建保留现有的 C4828 字符编码和 C4849 OpenMP 警告，没有改动工程配置或其他源文件来消除这些告警。
- 本次编译产物：[MLFMA.exe](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/frequency_range_log/MLFMA.exe)。完整记录：[build.log](D:/MyCode/PMCHWT_MLFMA/MLFMA/output/frequency_range_log/build.log)。产物位于独立输出目录，不替换其他目录的可执行文件。
- 未启动生成的程序，未运行算例、测试程序或求解器；日志的实际生成及结果文件回归仍待运行验收。
