# Geometry-MLFMA-Moving 支持 frequency_range 多频计算修改方案

本文记录已实施的 Geometry 范围扫频设计，代码、配置注释、MATLAB 选频入口及相关说明已按下述规则更新。后续章节保留设计和验收要求；本次不运行算例，编译与非求解器检查结果以本次交付记录为准。

已确认输出方式：**同一 NAS、同一发射极化合并全部频点**。每个 NAS 最终生成 H、V 两个 TXT，文件写入该 NAS 所在目录，沿用已删除 `tx_pol` 的 14 列格式。

频率列已统一为 `frequency_GHz`，数值由内部 Hz 除以 $10^9$ 后写出；单频 Geometry 和范围汇总采用相同格式。配置及文件名频率标签仍为 Hz，MATLAB 第五参数仍为 Hz，并兼容读取旧 `frequency_hz` 文件。

## 1. 目标行为与配置示例

允许同时配置：

```ini
nas_files = A.nas;B.nas

# 两种频率写法只启用一种，单位 Hz，顺序为起始:终止:步进。
frequency_range = 5.0e9:6.0e9:5.0e7
# frequencies = 5.0e9,6.0e9

algorithm = 2
integral_equation = 1
cfie_alpha = 0.3
mono_dual = 1
gauss_points = 7

use_geometry_mlfma_moving = 1
moving_path_file = D:\Batch\moving_path_geometry.txt
radar_theta_deg = 90
radar_phi_deg = 0
radar_range_m = 1000

use_fsb_mono = 0
use_fsb_mlfma_moving = 0
use_accurate_mlfma_moving = 0
use_aca_rhs_moving = 0
calderon_v1 = false

# Geometry Moving 仍要求合法扫描配置，但轨迹方向由运动状态和雷达位置决定。
sca_theta = 90:90
sca_phi = 0:0
step = 1
```

该频段展开为 21 个频点。若有 N 个 NAS、F 个频点、轨迹包含 M 帧，则正常单项 `algorithm = 2` 配置下：

- 批处理生成 N × F 个频率任务，保持 NAS → 频率的顺序。
- 每个频率任务计算完整 M 帧，每帧仍由同一套几何及矩阵装配服务 H、V 两次极化求解。
- 最终生成 **2N 个 TXT**；每个文件有 **F × M 行数据及一行表头**。
- 例如两个 NAS、21 个频点、100 帧：共四个 TXT，每个文件 2100 行数据。

继续支持 Geometry Moving 当前允许的 EFIE 和 CFIE，即 `integral_equation = 0` 或 `1`；本例使用 CFIE。仅支持 MLFMA、PEC、单站，其他 Moving 模式、静态 FSB 及 Calderon v1 继续关闭。Geometry Moving 的任务角度继续由现有 `singleTrajectory` 生成，不因多个 `incident_angles` 条目重复计算整条轨迹。

## 2. 实施前阻碍及修改边界

实施前已有范围解析、三元组保存及频点展开。需要解决的阻碍是把“使用范围生成频点”与“静态 RCS 汇总”绑定在一起：

| 位置 | 实施前行为 | 需要调整的原因 |
| --- | --- | --- |
| `BatchConfigParser::parse()` | `mergeRcsOutput = rangeSweep || legacyMergeRcsOutput`，随后执行静态合并模式检查。 | Geometry Moving 被当成普通静态单站汇总任务而拒绝。 |
| `BatchRunner::run()` | 直接以 `frequencyRange.has_value()` 进入 `BatchSweepFiles`。 | 该类创建静态 7 列文件，不能承接 Geometry 的 14 列数据。 |
| `executeSingleTask()` | 有外部 H/V 流时将其写入 `cfg.mergedRcs`。 | Geometry 配置校验明确禁止该静态输出指针。 |
| `runGeometryMLFMAMoving()` | 每个频点自行创建 H/V 文件，写表头、计算轨迹并关闭发布。 | 需要增加向本 NAS 的外部 H/V 流追加数据的路径，避免每个频点另建文件。 |
| `GMP_micro_doppler.m` | 假设整份文件只有一个载频，且整表的 `idx` 和时间连续。 | 合并文件中各频点都包含同一条完整轨迹，必须先选频再检查和处理。 |

**不能只删除 `mergedRcsConflict()` 对 Geometry 的限制。**否则仍会进入静态文件管理及 `cfg.mergedRcs` 校验，甚至产生只有静态表头的错误文件。

本次修改频率模式分流、Geometry 输出流管理和读取入口；保持网格变换、RCS/复回波计算、求解器参数及频点生成算法不变，不增加跨频矩阵复用或跨频相干拼接。

## 3. 配置解析与模式区分

### 3.1 继续复用现有频率解析

保留 `BatchConfig::frequencyRange` 的 `startHz`、`endHz`、`stepHz`，以及已经展开的 `frequencies`。继续执行：

- `frequencies` 与 `frequency_range` 互斥，检查不依赖配置行顺序。
- `0 < start <= end`、`step > 0`、有限数值和最多 100000 个频点的现有约束。
- 非整除终点时不强行补终点；单频范围、大步长及浮点末端容差沿用当前实现。
- 模式由配置键和 Geometry 开关判断，不通过 `frequencies.size() > 1` 推测。范围只有一个频点时，也采用 Geometry 范围汇总规则。

### 3.2 分开判断三种汇总入口

建议仅增加派生判断，不新增用户配置键：

```cpp
const bool hasRange = cfg.frequencyRange.has_value();
const bool geometryRangeSweep = hasRange && cfg.useGeometryMLFMAMoving;
const bool staticRangeSweep = hasRange && !cfg.useGeometryMLFMAMoving;

// mergeRcsOutput 继续表示静态 RCS 输出路径。
cfg.mergeRcsOutput = staticRangeSweep || legacyMergeRcsOutput;
```

| 配置组合 | 计划行为 |
| --- | --- |
| Geometry + `frequency_range` | 新 Geometry 范围汇总：每 NAS 两个 14 列文件。 |
| Geometry + `frequencies` | 保留原逐频点输出：每 NAS、每频点 H/V 两个 14 列文件。 |
| 普通静态单站 + `frequency_range` | 保留已实现的每 NAS H/V 两个 7 列扫频文件及原命名。 |
| 普通静态单站 + `frequencies` + 旧合并开关 | 保留旧显式合并的 8 列格式。 |
| FSB、Accurate Moving、ACA-RHS Moving 等 + `frequency_range` | 本次不扩展这些模式，继续报告不支持的组合。 |

Geometry 范围汇总自动启用，旧键 `merge_rcs_output = 0` 不阻止它。`merge_rcs_output = 1` 仍专指旧静态合并，不能用于 Geometry；如显式写入则报该键与 Geometry 的冲突，提示删除该键或设为 `0`，而不是进入静态 7/8 列路径。

配置末尾分别检查 Geometry 范围模式与静态模式的约束。Geometry 不套用静态合并的“仅 CFIE”限制，保留 EFIE/CFIE 及现有运动模式互斥、雷达参数、轨迹路径等合法性检查。错误在创建结果文件、读取 NAS 之前报告。

## 4. 文件名、目录与数据布局

### 4.1 文件名与目录

新 Geometry 范围汇总继续使用现有 Geometry 文件名前缀，以保留 NAS、算法、材质、积分方程、`Mono`、H/V、积分点数及 Geometry 模式标记；在后部加入配置频段，使用专门的汇总后缀：

```text
<NAS文件名>_<现有Geometry核心字段>_frange<起始频率>_<终止频率>_<步进频率>_GEOMETRY_MOVING_SWEEP_<时间戳>.txt
```

其中 `<现有Geometry核心字段>` 继续由 `RCSExportConfig::toCoreString()` 生成。当前它包含算法、材质、方程、`Mono`、极化、`<点数>pts`、CFIE 时的 `_alpha<系数>`、`_GeometryMLFMAMoving` 和现有扫描配置标签。这里保持 Geometry 的既有命名结构，不套用静态 `RCS_SWEEP` 文件名。

以上述配置、`A.nas` 为例：

```text
A_MLFMA_PEC_CFIE_Mono_H_7pts_alpha0.3_GeometryMLFMAMoving_thetas90_90_phis0_0_step1.0_frange5e9_6e9_5e7_GEOMETRY_MOVING_SWEEP_20261120_153000.txt
A_MLFMA_PEC_CFIE_Mono_V_7pts_alpha0.3_GeometryMLFMAMoving_thetas90_90_phis0_0_step1.0_frange5e9_6e9_5e7_GEOMETRY_MOVING_SWEEP_20261120_153000.txt
```

命名时复用已存在的短频率格式化规则，三段频率均取配置值、单位 Hz，不从实际频点列表推断步长或终点。例如 `5e9:6e9:3e8` 的最后实际频点为 `5.9e9`，文件名仍记录 `frange5e9_6e9_3e8`。

可通过专用的 `batchOutputTag = "_frange..."`、固定的批次时间戳及 `buildFilePath("_GEOMETRY_MOVING_SWEEP")` 组装路径。不能将首个频点的 `_f...Hz_t...` 当作整个合并文件的标记。输出目录始终来自 NAS 的父目录，同一批次各 NAS 的结果分别放回各自目录。

### 4.2 TXT 保持 14 列

首行为表头，字段用制表符分隔，保持当前顺序：

```text
idx	time_s	frequency_GHz	range_m	range_delta_m	theta_deg	phi_deg	rcs_total_dbsm	rcs_v_dbsm	rcs_h_dbsm	Ev_re	Ev_im	Eh_re	Eh_im
```

不恢复 `tx_pol` 或 `incident_pol`，不增加 `task_id`；发射极化继续从文件名识别。第 3 列频率单位为 GHz，例如内部 `5e9 Hz` 写为 `5`。数值精度沿用 `max_digits10`，RCS 和复回波的含义沿用当前 Geometry 输出说明。

文件内部按频率分块，每块是一条完整轨迹：

```text
5.00 GHz：idx = 0, 1, ..., M-1；time_s = 原轨迹时间
5.05 GHz：idx = 0, 1, ..., M-1；time_s = 同一套原轨迹时间
...
6.00 GHz：idx = 0, 1, ..., M-1；time_s = 同一套原轨迹时间
```

`idx` 每个频点从 0 重新开始，`time_s` 也按原轨迹重复，不做跨频全局重编号或时间平移。按 `frequency_GHz` 取出一个块后，仍是一条与原单频输出相同的完整慢时间序列。

## 5. 输出流与求解调用链

### 5.1 批处理层持有当前 NAS 的 Geometry 双流

在 `BatchRunner::run()` 中分别判断 `staticRangeSweep` 和 `geometryRangeSweep`：静态路径继续使用原 `BatchSweepFiles`；Geometry 路径管理当前 NAS 的 H/V 两个 Geometry 输出流。

1. 当前 NAS 的第一个频点开始前，确定两种极化的最终路径及 `.part` 路径，检查冲突，打开两个 `.part`，各写一次 14 列表头。
2. 将 H/V 流传给该 NAS 的每个频率任务；每个任务只追加本频率的全部轨迹帧。
3. 每个任务返回后检查两流及任务状态。
4. 当前 NAS 的全部频点成功后，检查 flush、close，分别改名发布两个 TXT，再切换到下一个 NAS。

只打开当前 NAS 的两个文件，不同时打开所有 NAS 的文件。可以复用现有路径检查和发布逻辑，但不能直接把静态 `BatchSweepFiles` 的 7 列表头和命名用于 Geometry。Geometry 的 14 列表头宜提取为小型写出函数，供内部逐频输出与外部汇总共同使用，避免两处字段不同步。

任务编号和日志继续使用现有全局顺序。若需要统一单频范围的任务编号标记，`numberOutputTasks` 应考虑“存在范围配置”，不能仅依赖静态 `mergeRcsOutput` 或频点数大于 1。

### 5.2 Geometry 流不能写入 cfg.mergedRcs

`executeSingleTask()` 可继续接收 H/V 两个流，但必须按任务类型分流：

- 普通静态任务：按当前逻辑使用 `cfg.mergedRcs`。
- Geometry 范围汇总任务：H/V 流直接传给 Geometry 计算入口，**始终保持 `cfg.mergedRcs == nullptr`**；不写静态前缀，也不套用单频 `_f...Hz_t...` 输出标签。
- Geometry 原逐频任务：两个外部流均为空，保持现有内部创建文件的路径。

因此 `RCSExportConfig::isValid()` 中 Geometry 禁止静态 `mergedRcs` 的检查保留，不通过删除校验来迁就新的输出方式。

### 5.3 Geometry 入口借用外部流

在 `MLFMM.h` 的声明及 `MLFMM.cpp` 的 `runGeometryMLFMAMoving()` 定义中增加可选的外部 H/V 输出流参数，默认均为空，保持原调用兼容。

| 调用方式 | 文件管理职责 |
| --- | --- |
| 外部 H/V 流均为空 | 保持现有逐频输出：函数内部创建、写表头、关闭和发布文件。 |
| 外部 H/V 流均非空 | 只向对应流追加 14 列数据，不重复写表头，不创建额外文件，不关闭或改名借入的流。 |
| 只提供其中一个流 | 进入计算前明确报错。 |

外部双流模式用于批处理的 `bothPolarizations = true`；单次运行维持原来指定一个发射极化的行为。外部流设置与原 Geometry 输出一致的异常及数值精度，写入失败继续带帧编号、时间、频率和极化信息向上传递。

不调用普通静态任务中的 H/V 外层循环两次执行整条 Geometry 轨迹。Geometry 入口继续自行在每帧完成 H/V 两种极化，保留每帧共用装配结果的现有行为。

### 5.4 每个频点使用原始网格与对应波数

保留当前每个频率任务重新读取 NAS、生成 RWG，并创建该频率 `EMSource` 的顺序。`GeometryPose` 必须基于该任务尚未移动的原始几何构造，继续使用原轨迹的首帧位置作为参考原点。

不得把上一个频点已移动至末帧的网格作为下一个频点的初始几何。每个频点使用自己的波长、波数、八叉树、矩阵及双程相位修正；不同频点的复回波不互相拼接为同载频相干信号。本方案不引入跨频缓存或复用求解矩阵。

## 6. MATLAB 读取与多普勒分析

修改 `GMP_micro_doppler.m`，保留现有前四个参数，增加可选的第五个参数用于选择频率，例如：

```matlab
GMP_micro_doppler(movingSweepFile, "V", true, 64, 5.0e9)
```

读取流程调整为：

1. 从文件名读取 H/V 发射极化。新命名保留现有 `_Mono_H_..._GeometryMLFMAMoving_` 或 V 对应片段，继续复用现有解析方式。
2. 读取表格，识别新 `frequency_GHz`（GHz）或旧 `frequency_hz`（Hz）列，取得可用频率列表。
3. 若文件仅含一个频率且未传第五参数，自动使用该频率，保持旧调用兼容。
4. 若文件包含多个频率且未选择频点，报错并列出可选频率；不静默采用第一个频率。
5. 第五参数仍为 `selectedFrequencyHz`，单位 Hz。读取新格式时将所选值除以 $10^9$ 后与 `frequency_GHz` 匹配；读取旧格式时直接与 `frequency_hz` 匹配。使用可回读的实际频率值，找不到或匹配不唯一时明确报错，不将邻近频点混入同一块。用于波数及相位补偿的载频必须恢复为 Hz，即新格式的列值乘以 $10^9$。
6. **筛选之后**才检查 `idx = 0:M-1`、等间隔慢时间、单一载频、复回波及最少窗口样本数，再计算 FFT、STFT 和平移补偿。

保留按列名读取 `Ev/Eh` 及 `range_delta_m` 的方式。窗口长度按单个频点的 M 帧判断，不能用合并文件的 F × M 行数代替。同一轨迹跨频的时间重置不是新的物理慢时间采样。

## 7. 完整性与兼容规则

- 新 Geometry 范围文件先写 `.part`，当前 NAS 全频点及 H/V 均成功后才开始发布 TXT；此前已完成 NAS 的 TXT 保留。
- 遇到已存在的同名 `.txt` 或 `.part`，明确报错、不覆盖；目录不可写时不改存到配置目录。
- 计算或写出失败时，保留当前 NAS 未完成的 `.part`，错误包含 NAS、频率任务、轨迹帧、极化及文件路径；本次不增加自动续算。
- 双文件改名仍是两个独立操作。若 H 已发布而 V 发布失败，报告两种极化 TXT 和 `.part` 的实际状态，不误报整批成功。
- Geometry + `frequencies`、单次 Geometry 运行、静态 7 列范围汇总、旧显式 8 列合并及其他模式继续按各自原规则运行。

## 8. 实施位置与验收

| 文件 | 实施内容 |
| --- | --- |
| [`Code/BatchRunner.h`](../Code/BatchRunner.h) | 解耦范围解析与静态合并判断；加入 Geometry 范围模式检查；管理当前 NAS 的 Geometry H/V 双流、命名及发布；在任务入口中按类型传递流。 |
| [`Code/MLFMM.h`](../Code/MLFMM.h)、[`Code/MLFMM.cpp`](../Code/MLFMM.cpp) | Geometry 入口支持可选外部双流；区分借用流与内部文件的生命周期；继续写当前 14 列。 |
| [`Code/RCS.h`](../Code/RCS.h) | 如提取公共 Geometry 表头函数，仅集中定义现有 14 列，不改变静态格式或数值计算。 |
| [`GMP_Moving/GMP_micro_doppler.m`](../GMP_Moving/GMP_micro_doppler.m) | 增加可选选频参数，先按频率筛选，再做轨迹连续性校验和多普勒处理。 |
| [`Code/batch_config.txt`](../Code/batch_config.txt)及相关输出说明 | 实施时增加 Geometry + `frequency_range` 示例，更新可用组合、文件数量、命名和频率分块说明。 |
| [`tests/frequency_range_output_validation.cpp`](../tests/frequency_range_output_validation.cpp)或独立的输出检查文件 | 增补配置分支、Geometry 14 列外部流、借用流生命周期及频率分块的人工数据检查。 |

验收以以下清单为准；完整仿真及数值回归未运行，编译和非求解器检查结果以本次交付记录为准：

| 用例 | 预期 |
| --- | --- |
| Geometry CFIE + `5e9:6e9:5e7` | 解析成功，21 个频点；每 NAS H/V 两文件，各包含 21 条完整轨迹，无静态 7 列文件。 |
| Geometry EFIE + 相同频段 | 同样成功，文件名无不适用的 CFIE 系数标签。 |
| 两个 NAS 分别位于不同目录 | 共四个文件，各在自身 NAS 目录，不混合不同模型。 |
| 同目录不同 NAS，或不同目录同名 NAS | 文件名和目录正确区分来源。 |
| 非整除终点、单频范围、步长大于频段宽度 | 频点集合与现有展开规则一致，仍使用新汇总模式，命名保留原三元组。 |
| 范围与显式频率同时配置、非法频率、非法模式组合 | 在创建输出文件及读取 NAS 之前报错，配置行顺序不影响结果。 |
| Geometry 配旧合并键 `0`、`1` | 分别正常使用 Geometry 汇总、报告旧静态合并键冲突。 |
| 原 Geometry + `frequencies` | 仍生成 2NF 个独立单频文件，各为当前 14 列格式。 |
| 静态范围与旧显式合并 | 分别保留已有 7 列及 8 列输出，格式和目录不变。 |
| 人工数据连续追加多个频率 | 仅一行表头，两个发射极化分流，每频段 `idx` 从 0 开始，借用流不被 Geometry 函数关闭。 |
| 多频 TXT 未指定 MATLAB 频点 | 明确提示选频；指定有效频率后，只分析该频点的 M 帧。 |
| 文件冲突、写失败、帧计算失败或发布失败 | 不覆盖旧文件，不将未完成频段误报为完整 TXT，准确报告部分发布状态。 |

后续数值回归应把新汇总文件按 `frequency_GHz` 拆开，与原 `frequencies` 按相同频点运行得到的单频 Geometry 文件逐帧对照，比较 14 列中的时间、距离、角度、RCS 和复回波；对照旧文件时先统一 Hz/GHz 单位。不能只比较总 RCS 而忽略复回波相位。

代码、配置注释、MATLAB 选频入口及相关输出说明已按本方案更新。实际实现复用 `BatchSweepFiles` 的双文件生命周期，按任务类型分别生成静态 7 列或 Geometry 14 列表头及对应文件名。Windows 较长的输出路径在文件操作阶段转换为扩展路径，文件名和对外展示的目录保持不变。

已使用 MSVC 14.51、Windows SDK 10.0.26100.0、C++17 和 OpenMP 编译链接成功，更新 [MLFMA.exe](../output/frequency_range_output/MLFMA.exe)。日志见[完整编译](../output/frequency_range_output/geometry_range_build.log)及[最终重编译与链接](../output/frequency_range_output/geometry_range_rebuild.log)。保留现有编码、OpenMP 和其他编译警告，未修改工程配置。

[配置及人工输出检查](../tests/frequency_range_output_validation.cpp)已通过，覆盖 Geometry EFIE/CFIE、频点元数据、14 列频率分块、H/V 分文件、长路径、文件冲突与部分发布状态，并保留静态 7/8/6 列回归检查；见[检查日志](../output/frequency_range_output/geometry_range_validation.log)。MATLAB 入口通过独立 `mlint` 静态检查，见[静态检查日志](../output/frequency_range_output/geometry_matlab_mlint.log)，没有执行 MATLAB 分析或绘图。

未运行任何算例或求解器；完整数值回归尚未执行。
