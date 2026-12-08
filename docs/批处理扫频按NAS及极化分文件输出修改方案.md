# 批处理扫频按 NAS 及极化分文件输出修改方案

本文记录已实施的扫频分文件设计，代码、配置注释及相关说明已按下述规则更新。后续章节保留设计和验收要求；本次验证不运行算例，编译结果以本次交付说明为准。

## 1. 目标与适用范围

使用 `frequency_range` 时，将当前“整个批次共用一个扫频 TXT”改为：

1. 不同 NAS 的 RCS 结果写入不同文件。
2. 同一 NAS 的 H、V **发射极化**分别写入两个文件；每个文件汇集该 NAS、该发射极化的全部扫频结果。
3. 文件名包含 NAS 名称、算法、目标材质、积分方程、发射极化、高斯积分点数、起始频率、终止频率、步进频率、CFIE 系数和时间戳。
4. 文件写入对应 NAS 所在文件夹。

本文的 7 列静态输出适用于普通静态单站 MLFMA-CFIE，即 `algorithm = 2`、`integral_equation = 1`、`mono_dual = 1`，关闭静态 FSB、Calderon v1 及所有 Moving 模式。该分支的算法、材质和方程实际为 `MLFMA`、`PEC`、`CFIE`。Geometry Moving 另有独立的 14 列范围汇总，见[Geometry 范围方案](Geometry-MLFMA-Moving支持frequency_range多频计算修改方案.md)，不套用本文的静态列格式或文件名。

对于正常配置中的 N 个不同 NAS，最终生成 **2N 个扫频 TXT**。H/V 指发射极化；每个文件仍包含 V、H 两个接收通道的数据。

## 2. 文件命名与输出目录

### 2.1 文件名格式

需求中的 `*` 按字段分隔标记理解，实际统一使用下划线 `_`。Windows 文件名不能包含字面量 `*`。

```text
<NAS文件名>_<算法>_<目标材质>_<积分方程>_<极化>_<高斯积分点数>_<起始频率>_<终止频率>_<步进频率>_RCS_SWEEP_alpha<系数>_<时间戳>.txt
```

| 字段 | 取值规则 | 示例 |
| --- | --- | --- |
| NAS 文件名 | 取输入 NAS 的文件名主体，去掉最后的 `.nas` 扩展名，保留主体中的点、中文、空格和下划线。 | `A.nas` → `A` |
| 算法 | 复用 `RCSExportConfig::algoStr()`。 | `MLFMA` |
| 目标材质 | 复用 `materialStr()`，从最终确定的任务配置取值。 | `PEC` |
| 积分方程 | 复用 `integralEquStr()`。 | `CFIE` |
| 极化 | 复用 `polWaveStr()`，使用大写发射极化。 | `H` 或 `V` |
| 高斯积分点数 | 沿用现有文件名的 `<点数>pts` 表示法。 | `7pts` |
| 起始、终止、步进频率 | 取配置中 `frequency_range` 的三个数值，单位均为 Hz。 | `5e9_6e9_5e7` |
| CFIE 系数 | 复用 `cfieAlphaString()`，仅在规定的 `_alpha` 位置出现一次。 | `alpha0.3` |
| 时间戳 | 沿用 `getCurrentTimeString()` 的 `YYYYMMDD_HHMMSS` 格式，同一次批处理统一取一次。 | `20261120_153000` |

频率字段使用独立的小型格式化函数：采用足以回读原 double 数值的短表示，不按 GHz 换算，不固定舍入到整数；指数统一为小写 `e`，去掉正指数的 `+` 和指数前导零。例如 `5.0e9`、`5e+09` 统一写成 `5e9`，`5.0e7` 写成 `5e7`。可使用 `std::to_chars` 的短数值格式，再规范指数文本，不直接拼入带空白的原始配置行。

**不要直接复用 `toCoreString()` 生成整个扫频前缀。**该函数还会写入 `Mono`、角度范围、角步长及提前出现的 `_alpha...`，不符合本次指定格式。只复用各字段的字符串函数，单独组装扫频文件名；不加入配置名、任务编号或其他额外字段。

### 2.2 输出目录与示例

输出目录从当前任务的 `nasFile` 取得，即 `std::filesystem::path(task.nasFile).parent_path()`，不再使用 `configPath` 的父目录。继续遵守现有 NAS 路径解析规则：相对 NAS 文件名以配置文件所在目录为基准，解析后按其 NAS 目录输出；绝对 NAS 路径按指定目录输出。

例如配置位于 `D:\Batch\batch_config.txt`，两个 NAS 分别为 `D:\Models\A\A.nas`、`D:\Models\B\B.nas`，设置 `frequency_range = 5.0e9:6.0e9:5.0e7`、`gauss_points = 7`、`cfie_alpha = 0.3`，则预期生成：

```text
D:\Models\A\A_MLFMA_PEC_CFIE_H_7pts_5e9_6e9_5e7_RCS_SWEEP_alpha0.3_20261120_153000.txt
D:\Models\A\A_MLFMA_PEC_CFIE_V_7pts_5e9_6e9_5e7_RCS_SWEEP_alpha0.3_20261120_153000.txt
D:\Models\B\B_MLFMA_PEC_CFIE_H_7pts_5e9_6e9_5e7_RCS_SWEEP_alpha0.3_20261120_153000.txt
D:\Models\B\B_MLFMA_PEC_CFIE_V_7pts_5e9_6e9_5e7_RCS_SWEEP_alpha0.3_20261120_153000.txt
```

以上时间戳仅为示例。同目录的不同 NAS 由文件名主体区分；不同目录下的同名 NAS 由输出目录区分。

## 3. TXT 内容

采用制表符分隔、首行为表头的 **7 列格式**。发射极化由文件名中的 `H` 或 `V` 标明，TXT 表头及数据行均不再包含 `incident_pol`：

```text
task_id	frequency_GHz	theta_deg	phi_deg	rcs_total_dbsm	rcs_v_dbsm	rcs_h_dbsm
```

| 列号 | 字段 | 含义 |
| --- | --- | --- |
| 1 | `task_id` | 原批次的全局任务编号，从 1 开始；不因拆文件重新编号。 |
| 2 | `frequency_GHz` | 当前数据行实际计算的频率，单位 GHz；写出时将内部 Hz 值除以 $10^9$。 |
| 3 | `theta_deg` | 当前单站扫描极角，单位度。 |
| 4 | `phi_deg` | 当前单站扫描方位角，单位度。 |
| 5 | `rcs_total_dbsm` | 当前发射极化下两个接收通道的总 RCS，单位 dBsm。 |
| 6 | `rcs_v_dbsm` | V 接收通道的 RCS，单位 dBsm。 |
| 7 | `rcs_h_dbsm` | H 接收通道的 RCS，单位 dBsm。 |

读取新范围扫频文件时，从文件名获取发射极化，按上述 7 列读取。频率沿用当前高精度输出，角度和 RCS 沿用小数点后 12 位格式，不增加 NAS 名称列。此列结构调整仅用于 `frequency_range` 的分文件输出；旧版 `frequencies + merge_rcs_output = 1` 仍混合包含 H/V，因此继续使用带 `incident_pol` 的原 8 列格式。

不改变 `generateTasks()` 的任务顺序。当前最外层按 NAS 分组，组内按频率、入射角条目等生成任务；每个任务内部仍先计算 H，再计算 V。拆文件后，H、V 各自文件中的数据都随任务顺序追加，各频点内部仍先遍历 theta、再遍历 phi。

若只有一个 `incident_angles` 条目，每个 NAS、每种极化的数据行数为：

```text
频点数 × theta扫描点数 × phi扫描点数
```

例如 21 个频点、单个扫描角度时，每个文件有 21 行数据及 1 行表头。若配置包含多个入射角条目，现有普通单站会生成多组完整扫描；方案保留这一行为，行数还应乘以入射角条目数，依靠 `task_id` 区分任务，不擅自去重或取消任务。

## 4. 具体修改位置

### 4.1 在配置中保留频段元数据

修改 [`Code/BatchRunner.h`](../Code/BatchRunner.h) 的 `BatchConfig` 和 `BatchConfigParser`：

- 增加一个可选的频段三元组，例如 `std::optional<FrequencyRange> frequencyRange`，保存 `startHz`、`endHz`、`stepHz`。仅在解析 `frequency_range` 时赋值；该可选字段也用于区分新输出模式与旧显式合并模式，无须再增加模式配置键。
- 复用 `parseRange()` 和 `parseFrequencyRange()` 的现有校验及展开规则，在同一解析流程中保留三元组，避免重复实现取点逻辑。
- 保持 `frequencies` 与 `frequency_range` 互斥，以及现有合并模式合法性检查。

**文件名必须使用配置三元组，不使用展开数组的 `front()`、`back()` 或相邻频点之差推算。**当步长不能整除频段时，实际最后频点可能小于配置终点；当只有一个频点时，也无法从数组反推出配置步长。

例如 `frequency_range = 5e9:6e9:3e8` 的实际频点为 `5e9`、`5.3e9`、`5.6e9`、`5.9e9` Hz，但文件名仍为 `..._5e9_6e9_3e8_RCS_SWEEP_...`。文件内部 `frequency_GHz` 才是逐行的实际频率，分别为 `5`、`5.3`、`5.6`、`5.9` GHz。

### 4.2 在批处理层按 NAS 管理 H/V 两个输出流

修改 `BatchRunner::run()`，在输出准备阶段按触发来源分支：

| 条件 | 输出行为 |
| --- | --- |
| 存在 `frequencyRange` 且未启用 Geometry Moving | 采用本文静态方案：按 NAS、发射极化分文件，写入 NAS 目录；使用不含 `incident_pol` 的 7 列格式。 |
| 存在 `frequencyRange` 且启用 Geometry Moving | 使用独立 Geometry 范围汇总：每 NAS H/V 两个 14 列文件，按频率追加完整轨迹。 |
| `frequencies` 且显式 `merge_rcs_output = 1` | 保持原全批次单文件合并行为、原命名和配置目录输出位置，保留含 `incident_pol` 的 8 列格式。 |
| `frequencies` 且未启用旧合并 | 保持原逐任务、逐频点、逐极化输出行为。 |

`mergeRcsOutput` 仅控制静态路径，使用 `(rangeSweep && !useGeometryMLFMAMoving) || legacyMergeRcsOutput`。Geometry 范围汇总单独判断，不向 `cfg.mergedRcs` 写入其外部流。`frequency_range` 即使配了旧键 `merge_rcs_output = 0`，仍进入对应模式的范围汇总；Geometry 配旧合并键 `1` 则明确报冲突。

利用现有任务列表按 NAS 连续排列的特点，**只管理当前 NAS 的 H/V 一对输出流**，无需同时打开所有 NAS 的文件或建立通用文件管理框架：

1. 开始处理某个 NAS 时，按第 2 节生成 H、V 文件路径，各打开一个同目录 `.part`，分别写一次第 3 节的 7 列表头。
2. 依次执行该 NAS 的所有频点任务，把 H、V 结果分别写入这两个流；不能每个频点重新以截断模式打开文件。
3. 该 NAS 全部任务成功且两个流完成检查后，关闭并将两个 `.part` 分别改名为 `.txt`。
4. 切换下一个 NAS；最后一个 NAS 在循环结束时同样完成关闭与发布。

命名函数使用已按任务字段初始化并完成 `finalizeTask()` 的 `RCSExportConfig` 取算法、材质、方程、点数等标签，避免直接读取仍为默认值的配置；这个取标签步骤不构建求解器。NAS 路径与文件名分别使用 `parent_path()`、`stem()` 取得。

### 4.3 在任务内部切换极化输出流

目前 `executeSingleTask()` 接收一个 `std::ostream* mergedRcs`，其内部 H/V 两次计算共用这个指针。**仅在外层按任务选择文件不能实现极化拆分。**

建议把该函数的输出参数改为 `std::ostream* hRcs`、`std::ostream* vRcs` 两个指针：

- 新范围扫频模式：分别传入当前 NAS 的 H、V 输出流。
- 旧显式合并模式：两个参数均传入原来的全批次合并流。
- 普通逐频输出模式：两个参数均传空指针。

同时增加一个默认值为 `true` 的 `includeIncidentPol` 参数，将列格式传入任务：新范围扫频传 `false`，旧显式合并及普通逐频输出保持默认值。在 `RCSExportConfig` 增加 `bool sweepIncludeIncidentPol{true}`，由该参数赋值，使表头生成与数据行写出遵循同一模式判断。普通逐频输出不使用此合并列标志。

两参数必须同时为空或同时非空。在进入求解前，保留设置 `cfg.sweepTaskIndex` 和 `cfg.sweepFrequencyHz`；需要合并写出时先使 `cfg.mergedRcs` 具有有效输出目标，再完成任务配置校验。在现有 H/V 循环中、设置 `cfg.polWave` 后、构建求解器前，每次执行：

```cpp
cfg.mergedRcs = (pol == Polarization::H) ? hRcs : vRcs;
```

后续求解器继续接收 `cfg`。这样每个频点仍只执行原有 H、V 两次极化计算，不额外拆成两套完整的网格读取和预处理流程。

[`Code/RCS.h`](../Code/RCS.h) 的 `computeMonoStatic()` 已通过 `cfg.mergedRcs` 写入目标流，需要调整合并数据行的前缀写出：先写 `task_id`、`frequency_GHz`，频率值为 `cfg.sweepFrequencyHz / 1.0e9`，仅当 `cfg.sweepIncludeIncidentPol` 为 `true` 时追加 `polWave` 列，随后继续写角度及 RCS。这样新范围扫频为 7 列，旧显式合并仍为 8 列；表头与每行的字段数量必须一致。配置、内部频率、文件名标签与运行统计日志继续使用 Hz。普通逐频输出及 MoM、FMM、MLFMA 的 RCS 数值计算保持原有逻辑。

### 4.4 文件完整性与错误处理

- 延续 `.part` → `.txt` 的发布方式。只有当前 NAS 的全部频点及两种发射极化计算成功，且两文件 flush、close 检查通过后，才开始发布该 NAS 的结果。
- 每个任务返回后检查 H、V 两个流，错误信息包含 NAS 路径、全局任务编号、当前频率、失败文件路径及极化，避免错误继续沿用“全批次只有一个 partialPath”的假设。
- NAS 目录不可写、打开失败、写入失败或改名失败时明确报错，不改存到配置目录或其他目录。
- 发布前若某任务失败，当前 NAS 的 H/V 文件均保留为 `.part`，不作为完整 TXT 发布；之前已完成 NAS 的 TXT 保留，未开始 NAS 不创建文件。`.part` 用于检查部分结果，本次不增加自动续算功能。
- 两个文件的改名是两个独立操作，不承诺成对事务。若第一个已改名、第二个改名失败，保留现有文件并准确报告两者状态，不误报整批成功。
- 遇到同名 `.txt` 或 `.part` 时拒绝覆盖并报出冲突路径；不追加 `_2` 等字段，以保持用户指定的文件名格式。重复运行应使用新的批次时间戳。

## 5. 实施清单

| 文件 | 拟修改内容 |
| --- | --- |
| [`Code/BatchRunner.h`](../Code/BatchRunner.h) | 保存频段三元组；区分范围扫频和旧合并；组装新文件名；按 NAS 管理 H/V 流；在极化循环中切换流；新范围扫频写 7 列表头并传入省略极化列的标志；调整 flush、关闭、发布及错误信息。 |
| [`Code/RCSExportConfig.h`](../Code/RCSExportConfig.h) | 增加默认值为 `true` 的 `sweepIncludeIncidentPol`，新范围扫频设置为 `false`，旧显式合并保持 `true`。 |
| [`Code/RCS.h`](../Code/RCS.h) | `computeMonoStatic()` 根据上述标志选择是否写出合并数据行的极化列，使新模式为 7 列、旧显式合并为 8 列。 |
| [`Code/batch_config.txt`](../Code/batch_config.txt) | 实施时更新 `frequency_range` 的输出注释，说明每个 NAS 输出 H/V 两文件，位置在 NAS 目录。 |
| [`docs/RCS与运动目标_TXT输出列说明.md`](RCS与运动目标_TXT输出列说明.md) | 实施时更新范围扫频的文件名、数量和位置，列出不含 `incident_pol` 的 7 列格式；旧显式合并单独保留原 8 列说明。 |
| [`docs/批处理配置优化方案.md`](批处理配置优化方案.md)、[`docs/批处理同目录NAS相对路径方案.md`](批处理同目录NAS相对路径方案.md) | 实施时修正与本方案冲突的“全批次单文件”和“配置目录输出”描述。 |

`RCSExportConfig.h` 中现有的单个 `mergedRcs` 指针足以表示当前极化的目标流，无需再增设输出流指针，仅新增上述列格式标志；现有字段取名函数和普通输出路径函数继续复用。以上为本次实施涉及的位置。

## 6. 验收用例

优先使用小型闭合 PEC 网格、单个 `incident_angles` 条目和单个扫描角度，以便直接核对频点、行数和极化。

| 场景 | 预期结果 |
| --- | --- |
| 一个 NAS，`5e9:6e9:5e7` | 生成 H、V 两个 TXT；各有 21 行数据和一行表头，表头及每行均为 7 列且不含极化列；分别只写入文件名对应发射极化的结果。 |
| 两个同目录 NAS | 生成四个 TXT，均在 NAS 目录；文件名分别包含对应 NAS 主体。 |
| 两个不同目录 NAS，配置置于第三个目录 | 各 NAS 目录分别生成两个 TXT；配置目录不生成本模式的扫频 TXT。 |
| 两个不同目录的同名 NAS | 各自目录分别生成两文件，不混写；各文件 RCS 与对应网格的单独运行一致。 |
| 相对 NAS 文件名，且从其他工作目录启动 | 继续读取配置目录中的 NAS，并在该 NAS 所在目录输出。 |
| `5e9:6e9:3e8`，不能整除终点 | 文件名使用配置终点 `6e9` 和步长 `3e8`，实际数据的最高频率为 `5.9e9`，不额外增加 `6e9`。 |
| `5e9:5e9:5e7`，或步长大于频段宽度 | 仍生成 H/V 两文件，并在文件名保留配置起止和步进三项。 |
| 使用多个扫描角度 | 每文件行数按频点数及角网格点数增加；角度顺序、数值精度及表头与原格式一致。 |
| 多个 `incident_angles` 条目 | 保持原任务数及全局 `task_id`；重复完整扫描按不同任务写入，不漏写、不静默去重。 |
| `frequency_range` 配 `merge_rcs_output = 0` | 仍按 NAS 和发射极化分文件；配置行顺序不影响结果。 |
| 显式 `frequencies`，分别启用和关闭旧合并 | 两种行为均与修改前一致；启用旧合并时仍为含 `incident_pol` 的 8 列，不受新 7 列格式影响。 |
| 文件名包含中文、空格、下划线或多个点的 NAS | 文件主体和输出目录正确，命名字段顺序固定，没有额外的 `Mono` 或重复 `_alpha`。 |
| 目录不可写、结果同名、计算失败、写出失败或发布改名失败 | 明确报出文件和失败原因，不覆盖旧结果，不把未完成计算误报为完整输出。 |

数值回归：以现有 8 列单个合并文件作为基准，按已知的 NAS 任务区间及基准文件的 `incident_pol` 拆出数据，再删除基准数据的极化列；从新文件名读取发射极化并选择对应基准，以剩余 `task_id`、频率和角度逐行对照。新文件只按 7 列读取，不再依赖内部极化列。RCS 三列、频点集合、角度标签及总数据行数应一致。文件路由的简单校验可用模拟输出流完成，完整数值比较只需小网格跑一次，不新增性能优化或额外计算模式。

## 7. 当前交付状态

本方案的代码、配置注释及相关输出说明已按设计更新：范围扫频按 NAS 和发射极化分文件，TXT 删除 `incident_pol`、采用 7 列格式，结果写入 NAS 所在目录。变更集中在批处理输出组织和列格式，现有数值计算流程保持不变。

已使用本机 MSVC 14.51、Windows SDK 10.0.26100.0、C++17 和 OpenMP 完成 x64 优化编译及链接，生成 [MLFMA.exe](../output/frequency_range_output/MLFMA.exe)。MSBuild 的 SDK 元数据发现遇到本机目录访问限制，因此采用直接编译，没有修改工程配置。日志见[完整编译](../output/frequency_range_output/build.log)及[最终重编译与链接](../output/frequency_range_output/rebuild.log)；保留原有编码、OpenMP 及其他编译警告。

新增的[输出检查](../tests/frequency_range_output_validation.cpp)已编译并通过，仅检查配置元数据、人工 RCS 行、7/8/6 列格式、文件名、目录、不覆盖及 `.part` 发布状态；[检查日志](../output/frequency_range_output/validation.log)确认不读取网格、不调用求解器。

遵照本次要求，未运行算例；第 6 节中的完整仿真及数值回归尚未执行。
