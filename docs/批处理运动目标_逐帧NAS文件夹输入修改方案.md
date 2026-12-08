# 批处理运动目标：逐帧 NAS 文件夹输入修改方案

状态：**逐帧 NAS 与后续相对路径扩展均已实施并通过 Release x64 编译，运行验证未执行**。本文保留输入契约、接入设计与验收清单，并记录实施范围。逐帧接入的历史编译记录见第 10 节，后续路径构建记录见[统一相对路径说明](批处理路径参数统一支持相对路径修改方案.md)。本轮按用户要求不运行任何测试用例、MATLAB 测试或电磁仿真，下面的验收项目均不表示已经通过。

## 1. 目标与接入方式

在现有 `Geometry-MLFMA-Moving` 中增加“使用逐帧 NAS”的网格输入选项。开启后，用户给出一个文件夹，程序按约定文件名从第一帧计算到最后一帧。各 NAS 已包含对应时刻的几何坐标，程序直接读取，不再对原网格做旋转或位移。

已新增两个配置键：

```ini
use_moving_nas_frames = 0
moving_nas_frames_dir = D:\Simulation\target_frames
```

| 设置 | 含义 |
| --- | --- |
| `use_moving_nas_frames = 0` | 默认值。继续使用原始 NAS 和轨迹变换网格。 |
| `use_moving_nas_frames = 1` | 使用指定文件夹中的逐帧 NAS。要求 `use_geometry_mlfma_moving = 1`。 |
| `moving_nas_frames_dir` | 一个完整运动序列所在的文件夹；新开关开启时必填。 |

这是 Geometry Moving 的**几何输入子模式**，不增加第五种 Moving 求解算法，不把它计入 `movingModeCount`。现有 Accurate、ACA-RHS、FSB Moving 均不接入本选项。

采用以下明确规则：

1. 一个文件夹对应一个目标或完整场景的一条运动序列；本次一个批配置只指定一个帧文件夹。
2. 新模式不要求原始 NAS 文件存在。现有 `nas_files` 可以保留以方便切回原模式，但开启新模式时不解析、不校验、不读取它，也不据此生成额外任务。
3. `moving_path_file` 继续保留，用于时间、目标参考位置、雷达视线、距离和相位计算；它不再驱动 NAS 网格变换。
4. 每个频率任务内部依次完成全部帧，每帧重新读取网格、生成 RWG、构建八叉树及求解器，再计算 H/V 两种发射极化。
5. 结果继续沿用 Geometry 的 14 列格式和现有扫频组织方式。

这里的“逐帧单独计算”指每帧独立建立几何与电磁求解系统。每帧的 H/V 仍共用本帧矩阵，结果按整个序列保存。

## 2. 当前代码依据

以下行号为编写本文时的工作区位置，后续实施以函数名定位为准。

| 位置 | 当前行为 | 对本需求的影响 |
| --- | --- | --- |
| `Code/BatchRunner.h:141`，`BatchConfig::generateTasks()` | 按 NAS、频率等生成任务；Geometry 使用 `singleTrajectory` 避免重复整条轨迹。 | 一个帧序列应继续作为一个目标，不能把所有帧列入 `nas_files`。 |
| `Code/BatchRunner.h:1209`，`executeSingleTask()` | 构建运行配置，并在进入 Geometry 前读取 NAS、生成 RWG。 | 新模式必须绕过这段原始网格预读取。 |
| `Code/MLFMM.cpp:492`，`runGeometryMLFMAMoving()` | 读轨迹、构建观测量、逐帧组装和求解。 | 可复用现有帧循环、H/V 求解及输出。 |
| `Code/MLFMM.cpp:524`、`:565` | 建立 `GeometryPose`，每帧调用 `referencePose.apply()`。 | 新模式跳过这两步，改为读取对应 NAS 和重新生成 RWG。 |
| `Code/MLFMM.cpp:566` | 已在每帧内部构建 `OCTree` 和 `MLFMM`。 | 不需要另写一套逐帧求解器。 |
| `Code/MovingTarget.cpp:182`，`computeGeometryObservations()` | 依据轨迹位置和雷达参数生成距离、视线、极化基和相位修正距离。 | 新模式仍复用，不能只靠帧文件名替代轨迹。 |
| `Code/BatchRunner.h:903`，`BatchSweepFiles` | 管理范围扫频 H/V 输出及 `.part` 发布。 | 保持序列级汇总，补充输入来源标记和序列名。 |
| `Code/RCS.h:114`，`writeGeometryMovingHeader/Row()` | 输出 14 列，结果 `idx` 从 0 开始。 | 无需增加数据列；NAS 文件帧号等于 `idx + 1`。 |

**不能简单地把文件夹中的所有 NAS 填进现有 `nas_files`。**那样现有执行器会对每个帧文件再跑一整条轨迹，并按每个帧文件分别建立扫频结果，失去本需求的帧序列含义。

## 3. 批配置示例

以下为新增配置的用法；逐帧入口与后续相对路径变更均已通过编译，运行行为未经过本轮测试。

```ini
# 原模式的设置可保留。新模式不使用此项，文件可以不存在。
nas_files = target.nas

use_geometry_mlfma_moving = 1
use_moving_nas_frames = 1
moving_nas_frames_dir = .\target_frames
moving_path_file = D:\Simulation\moving_path.txt

# 两种频率写法只启用一种。
frequencies = 2.0e9
# frequency_range = 2.0e9:2.2e9:1.0e8

algorithm = 2
integral_equation = 1
cfie_alpha = 0.3
matrix_solver = 0
mono_dual = 1
gauss_points = 7
omp_threads = 14

radar_theta_deg = 90
radar_phi_deg = 0
radar_range_m = 1000

use_fsb_mono = 0
use_fsb_mlfma_moving = 0
use_accurate_mlfma_moving = 0
use_aca_rhs_moving = 0
calderon_v1 = false
merge_rcs_output = 0

# 保持合法扫描参数；实际逐帧观测方向仍由轨迹和雷达位置决定。
sca_theta = 90:90
sca_phi = 0:0
step = 1
```

`moving_nas_frames_dir` 支持绝对路径及相对于**批配置文件所在目录**的路径，包括 `.\target_frames` 和 `..\shared\target_frames`。它不随程序启动目录变化。`nas_files` 的相对路径现也支持子目录和 `..`，不再限制为同目录文件名。路径按现有配置语法直接填写，可含空格，不使用通配符。

新增目录键在开关关闭时不访问、不扫描。后续统一路径改动已将四种 Moving 共用的 `moving_path_file` 相对路径固定到**批配置文件所在目录**，例如 `paths\moving_path.txt`；示例绝对路径继续可用。所有 Moving 均关闭时不访问未用轨迹。具体约定见[批处理路径参数统一支持相对路径](批处理路径参数统一支持相对路径修改方案.md)；此次路径变更编译通过，未执行测试或仿真。

从新模式切回原模式时，将 `use_moving_nas_frames` 改为 `0`，并确保 `nas_files` 指向可用原始网格即可。

## 4. 文件夹与文件命名契约

### 4.1 直接兼容已有 MATLAB 导出脚本

沿用 `GMP_Moving/GMP_export_nas_frames.m` 的输出，无需修改该脚本：

```text
target_frames/
    target_frame_000001.nas
    target_frame_000002.nas
    target_frame_000003.nas
    ...
    target_frame_001000.nas
    frame_index.txt
```

命名格式为：

```text
<序列前缀>_frame_<从1开始、至少6位的十进制帧号>.nas
```

既有导出器使用 `%06d`：1 写为 `000001`，1000000 写为 `1000000`。不得将“至少六位”误实现为固定只能六位。识别文件名末尾的 `_frame_` 与数字段，前缀可包含中文、点和下划线；`.nas` 扩展名大小写均接受。

解析帧号后，要求数字串与该帧号按 `%06d` 生成的标准形式一致。例如 `frame_1.nas`、`frame_0000001.nas` 不符合本次约定。前缀不能为空；帧号必须大于 0，转换过程须检查整数溢出。

### 4.2 发现、排序与校验

1. 只枚举指定文件夹的直接子文件，不递归进入子目录。
2. 所有 `.nas` 文件必须属于同一前缀、符合上述命名并为普通文件；混入另一组前缀或命名不合规的 NAS 时，在计算前报错，不静默忽略。
3. TXT、日志和 `.part` 等非 NAS 文件不参与序列发现，允许结果写在同一目录。
4. 从文件名解析整数帧号，再按整数排序；不依赖文件系统枚举顺序或字符串排序。
5. 验证序列非空，从 1 开始、无重复、连续到 N。缺帧须指出预期完整路径，例如 `target_frame_000008.nas`。
6. 使用已有轨迹读取器得到有效状态数 M，要求 `N == M`；轨迹第 i 条有效状态对应第 i 帧 NAS。注释行、空行不算状态。
7. 不提供跳帧、自动补帧、从中间起算或遇错继续的行为。帧文件在计算时打不开或内容不合法，按该帧失败处理。

首尾帧和帧数从目录发现，不增加 `start_frame`、`end_frame`、帧数或前缀配置项。

### 4.3 时间与现有 frame_index.txt

`moving_path_file` 仍是正式时间及观测参考位置来源。保留原八列格式：

```text
time_s  x  y  z  qw  qx  qy  qz
```

时间必须严格递增，允许不等间隔；程序不得从文件名推断固定 `dt`。轨迹四元数继续通过既有读取校验，但 NAS 模式不再用其变换网格。

已有导出器会生成 UTF-8、制表符分隔的 `frame_index.txt`：

```text
frame   time_s   nas_file
1       0       target_frame_000001.nas
2       0.01    target_frame_000002.nas
3       0.02    target_frame_000003.nas
```

实现规则：索引存在时，预检查其表头、记录数、连续帧号、各行文件名及时间，与文件名排序结果和轨迹逐项核对；不允许索引自行改变帧顺序。索引文件名只接受本目录中的纯文件名。时间比较允许双精度舍入误差，容差为 `max(1e-12 秒, 32 * epsilon * max(|t_index|, |t_path|))`。索引不存在时仍可计算，以命名和轨迹顺序建立对应。

索引可核对时间，无法证明两份输入的运动位置完全一致；使用者仍需保证 NAS 与轨迹来自同一运动定义。索引只有时间和文件名，不能单独替代现有雷达几何所需的位置数据。NAS 文件中的 `$ Generated frame ...` 注释仅作人工核查，不新增注释解析器。

## 5. 坐标、观测量和相位约定

### 5.1 NAS 是本帧最终几何

已有 MATLAB 导出器与当前 `GeometryPose::apply()` 使用相同约定：

```text
P_frame(i) = R(q_i) * P_initial + position_i - position_1
```

坐标及轨迹位置单位为米。旋转中心为原始 NAS 的坐标原点，四元数是绝对姿态。第一帧的四元数也已经施加，所以第一帧 NAS 不一定等于原始 NAS。

新模式直接读取 `P_frame(i)`，不得再次执行 `GeometryPose::apply()`、减首帧位置、重新居中或使用轨迹四元数旋转。外部程序生成的帧文件也应采用同一坐标约定；把绝对初始位置再次写入网格会造成参考坐标不一致。

### 5.2 保留现有观测几何和相位修正

继续调用 `MovingTarget::computeGeometryObservations()`，保留每帧的入射方向、观察方向、连续 H/V 极化基、`range`、`rangeDelta` 和 `phaseCorrectionDistance`。

保留现有复回波计算：

```text
echoV = Ev * exp(-j * 2 * k * phaseCorrectionDistance)
echoH = Eh * exp(-j * 2 * k * phaseCorrectionDistance)
```

当前代码明确考虑了已平移网格在激励和远场计算中产生的双程平面波相位。更换网格输入方式后，既不能删除上述修正，也不能额外再乘完整的 `exp(-j * 2 * k * rangeDelta)`，否则可能重复计入整体运动相位。

本次沿用现有 Geometry 的电磁模型和结果含义，不引入新的近场雷达模型。数值验收必须比较复场，不能只比较 RCS 幅值。

## 6. 实施位置与设计约束

### 6.1 配置与序列描述

在 `MovingTarget.h/.cpp` 中增加小型序列描述和目录发现函数，复用现有模块，不新增通用文件导入框架。序列描述至少包含解析后的绝对目录、唯一前缀和按帧排序的实际 NAS 路径清单；不缓存各帧完整网格。

在 `BatchConfig` 增加默认关闭的开关、原始目录配置及解析后的序列。`SimTask`、`RCSExportConfig` 接收开关和同一份已解析序列；序列可用只读共享对象传递，避免各频率复制完整文件名清单。目录信息从序列获得，不另存多套可能不一致的运行期路径。

解析配置时先保存 `nas_files` 原始值和行号，读完整份配置、确定开关后再决定是否调用现有 `parseNasFiles()`：

```text
新开关关闭：按原规则解析 nas_files。
新开关开启：解析帧目录，nas_files 原始值不使用。
```

这样可保证配置行顺序无关，并允许保留暂时不存在的旧模式 NAS 路径。未知键处理及其他配置语法不在本次改动范围内。

### 6.2 一条序列仍只生成一组频率任务

新模式以**第一帧实际 NAS 的绝对路径**作为 `nasFile`，由解析阶段生成单元素 `nasFiles`。它是稳定的序列分组标识和实际输入锚点，不代表还要在帧循环外读取第一帧。

这样保留 `generateTasks()` 的主要结构及 `BatchRunner::run()` 中按 `task.nasFile` 分组结束扫频的逻辑。一条序列、F 个频点仍是 F 个任务，每个任务处理 N 帧；不生成 `N × F` 个完整轨迹任务。

Geometry 的 `singleTrajectory` 继续有效，不因多个 `incident_angles` 重复计算全序列。任务传递路径为：

```text
BatchConfig -> SimTask -> RCSExportConfig -> runGeometryMLFMAMoving
```

### 6.3 必须同步的配置构造点

| 文件及入口 | 实施内容 |
| --- | --- |
| `Code/BatchRunner.h`：`BatchConfig`、`SimTask`、`generateTasks()` | 增加并透传输入子模式及序列；新模式只注入第一帧作为稳定任务锚点。 |
| `Code/BatchRunner.h`：`BatchConfigParser::parse()` | 识别两个新键；延迟 `nas_files` 解析；独立解析帧目录；新模式错误带配置键、行号及路径。 |
| `Code/BatchRunner.h:600`：`geometryRangeSweep` 的临时 `RCSExportConfig check` | 同样透传新模式和序列，避免范围扫频漏检或校验失败。 |
| `Code/BatchRunner.h:903`：`BatchSweepFiles` 构造器 | 透传新模式及序列；使用序列前缀建立输出名称。 |
| `Code/BatchRunner.h:1209`：`executeSingleTask()` | 透传新模式及序列；在新模式下绕过原始 NAS/RWG 预读取。 |
| `Code/RCSExportConfig.h`：`isValid()`、`finalizeTask()` | 校验子模式必须依附 Geometry、序列有效；保留现有运动与求解参数约束。 |
| `Code/RCSExportConfig.h`：`toCoreString()` | 新模式增加 `_NasFrames` 输入来源标记。 |
| `Code/MLFMM.cpp`：`runGeometryMLFMAMoving()` | 每帧按输入来源选择变换原网格或读取帧 NAS，然后共用求解路径。 |
| `Code/RunStatistics.h`：`modeName()` | 新模式返回可区分的 `geometry_moving_nas_frames`；原 Geometry 名称保留。 |

`Code/main.cpp` 的现有单算例调用仍要可用；保持 `runGeometryMLFMAMoving()` 原调用签名和旧模式行为。本需求只增加批配置入口，不扩展单算例的用户设置。

### 6.4 计算前校验

在 `BatchRunner::run()` 创建结果 `.part` 之前，完成文件清单、连续性、轨迹有效性、观测量有效性、帧数以及存在时的索引检查。通过后将清单固定给所有频率任务，不在 H/V 或频率循环中重新枚举目录。

配置约束沿用 Geometry 的现状：

- `algorithm = 2`、`mono_dual = 1`、PEC、`integral_equation = 0` 或 `1`。
- 关闭 FSB、Accurate、ACA-RHS Moving、静态 FSB 及 Calderon v1。
- `moving_path_file` 非空且可读；雷达角、雷达距离和频率合法。
- `merge_rcs_output` 缺省或为 `0`；`frequency_range` 仍进入专用 Geometry 汇总。
- `near_ilut` 如启用，继续满足现有 MLFMA + CFIE + GMRES 等条件，并逐帧重建。

新开关为 `1` 而 Geometry 关闭、目录为空或无有效序列时明确报错，不回退成原网格模式。预检查不把所有 NAS 正文读入内存；各帧网格的详细合法性在该帧加载时检查。

### 6.5 帧循环与对象生命周期

帧循环只分流网格准备部分，其余流程共用：

```text
读取轨迹并计算观测量；核对固定帧清单
若使用原模式，建立 referencePose
准备序列级 H/V 输出
for i = 0 ... N-1:
    原模式：referencePose.apply(states[i], ...)
    NAS模式：readNasData(frameFiles[i]) -> GenerateRWG
    构建本帧 OCTree -> MLFMM(AssembleOnly)
    按本帧 RWG 数分配电流向量
    H/V 分别构建 RHS、求解、计算复场、写一行
    销毁本帧 solver 和 OCTree，再释放本帧网格
全部成功后发布结果
```

NAS 模式每帧采用局部 `points/faces/rwgs`，依次构建网格、RWG、树、求解器，作用域结束后逆序销毁。原模式继续使用调用者提供的几何容器，通过引用选择当前 RWG，避免复制带借用指针的网格对象。

必须处理以下细节：

1. `FaceElement` 持有顶点指针，RWG 持有面及顶点指针，八叉树持有 RWG 指针。上一帧树或求解器尚未销毁时，不能替换或重排它们所引用的容器。相关约束已写在 `NASReader.h`、`RWGGenerator.h`。
2. 当前 `MLFMM.cpp:557` 在循环外按初始 RWG 数分配 `current`。改成加载本帧后按当前数量分配，并保持每种发射极化使用零初值，不复用上一帧电流。
3. 每帧复用 `readNasData(..., MeshReadReport&)` 和带报告的 `GenerateRWG()`，不能只替换顶点坐标而保留旧法向、面积、边长或旧 RWG。
4. `requireClosedSurface = integralEqu != EFIE` 保持原规则：CFIE 要求闭合，EFIE 继续接受现有读取器及 RWG 生成器允许的开放网格。
5. 不要求跨帧节点 ID、单元 ID、RWG 顺序或数量相同；每帧独立建立全部依赖。本次不增加逐节点拓扑一致性比较。
6. 包含多个分离物体的 NAS 按完整场景联合求解，不拆开各连通体，以保留目标间耦合。

已有 MATLAB 导出器对整个 NAS 做同一刚体变换。若外部准备多个物体各自运动的帧，应让每个 NAS 包含该时刻参与联合计算的全部物体，并保证轨迹参考位置与现有观测模型一致。

## 7. 输出、日志及失败行为

### 7.1 序列级输出命名

`task.nasFile` 保持第一帧的真实路径；输出名称使用去掉 `_frame_000001` 的序列前缀，例如 `target`，输出目录使用帧文件夹。

在 `executeSingleTask()` 和 `BatchSweepFiles` 构造运行配置时，依据序列统一设置 `baseName` 和 `parentPath`。`nasPath` 仍记录第一帧真实路径，不构造一个不存在的 `target.nas` 来充当输入。帧循环中不得调用 `setNasPath()` 切换输出归属；当前帧真实路径单独用于读取、树诊断及错误信息。

新模式在既有 Geometry 文件名核心字段中加入 `_NasFrames`，例如：

```text
target_<原Geometry核心字段并含NasFrames>_<任务频率标签>_GEOMETRY_MOVING_<时间戳>.txt
target_<原Geometry核心字段并含NasFrames>_frange<起始>_<终止>_<步进>_GEOMETRY_MOVING_SWEEP_<时间戳>.txt
```

上面的尖括号为结构示意。算法、积分方程、H/V、CFIE 系数、积分点数及现有频率标签继续由原命名逻辑生成；旧输入模式名称不增加该标记。

### 7.2 文件数量与数据列

| 频率配置 | 一条序列的输出 | 每个 TXT 的数据行数 |
| --- | --- | --- |
| `frequencies` 含 F 个频点 | 每频率 H/V 两文件，共 `2F` 个。 | N 行。 |
| `frequency_range` 展开为 F 个频点 | 整个序列的 H/V 两文件，共 2 个。 | `F × N` 行，按频率块追加。 |

首行仍为现有表头，14 列依次为：

```text
idx time_s frequency_GHz range_m range_delta_m theta_deg phi_deg
rcs_total_dbsm rcs_v_dbsm rcs_h_dbsm Ev_re Ev_im Eh_re Eh_im
```

实际使用制表符分隔。`idx` 每个频率块从 0 重新开始；`idx = i` 对应文件帧号 `i + 1`。例如两频率、三帧：范围汇总生成 H/V 两个 TXT，每个有 6 行数据，帧索引为 `0,1,2,0,1,2`。

因此现有 `GMP_micro_doppler.m` 的选频及 14 列读取可以复用；本次不修改其列解析或频率单位。

### 7.3 日志与失败发布

日志记录输入来源、绝对帧目录、序列前缀、N 帧、首尾文件，并在每帧记录实际 NAS 路径。错误信息至少包含从 1 开始的文件帧号、结果 `idx`、时间、频率和文件路径；极化求解错误再带 H/V。

扩大帧级错误上下文的覆盖范围，使网格读取、RWG、树、矩阵组装和求解失败均能定位到具体帧。目前仅求解附近的捕获不足以说明新增加载错误。

继续使用 `.part` 和完成后发布流程。中途某帧失败时终止该任务并向上抛出，保留未完成文件；不得跳过该帧后发布“完整序列”。范围汇总只有全部频点完成后才发布，沿用现有拒绝覆盖逻辑；同时补齐逐频点新来源输出的同名 `.part`/`.txt` 存在检查，避免覆盖已有运行结果。

每帧装配计时 `GeometryFrameAssembly` 包含 NAS 读取、RWG、树和矩阵构建；`frames` 仍每帧增加一次，H/V 共用部分不重复计数。无需增加统计文件列。

## 8. 实施清单与待执行验收

实施覆盖以下步骤，验收仍需在后续获准运行时逐项完成：

1. 新增序列描述、目录解析和命名/连续性/索引检查。
2. 加入两个配置键，完成模式校验、延迟 `nas_files` 解析及序列级任务生成。
3. 补齐全部 `RCSExportConfig` 构造点，统一输出前缀和来源标记。
4. 在 Geometry 帧循环替换几何来源，处理局部网格生命周期和电流向量尺寸。
5. 补齐错误、日志及 `.part` 行为，再验证原模式和新模式。
6. 已更新 `Code/batch_config.txt` 默认关闭的设置、输出列说明和 MATLAB 导出使用说明；未改 MATLAB 导出脚本。

### 8.1 轻量逻辑验证

已新增 `tests/moving_nas_frames_validation.cpp`，只编写序列解析、配置透传和合成范围输出的检查源码，不调用电磁求解器，也未执行。后续相对路径扩展同时补充此文件及 `tests/frequency_range_output_validation.cpp` 的解析和合成输出检查；仍不执行测试。以下是待执行的验收清单。

| 场景 | 应有行为 |
| --- | --- |
| 导出器生成三帧，目录枚举顺序打乱 | 固定按 1、2、3 对应轨迹；结果 idx 为 0、1、2。 |
| 帧号跨过 999999 到 1000000 | 接受导出器的变长数字段，按整数顺序排列。 |
| 空目录、从第 2 帧开始、缺中间帧、重复编号 | 计算前报具体错误，不创建结果文件。 |
| 混入另一前缀、`frame_1.nas` 或普通 NAS | 报命名或序列混杂错误；TXT、日志、`.part` 不参与发现。 |
| 轨迹状态数与 NAS 数不同 | 计算前报双方数量。 |
| 索引存在但帧号、文件名、时间或行数不匹配 | 计算前报索引对应行错误；缺少索引时可按约定计算。 |
| 从另一个工作目录启动，帧目录含空格或中文 | 仍按配置目录定位；NASReader 与索引使用一致的路径编码，不产生乱码路径。 |
| 新开关开启，保留不存在的 `nas_files`；调换配置键顺序 | 均只使用帧目录，无原始 NAS 依赖。 |
| 开关关闭，帧目录不存在 | 不访问该目录，按旧 `nas_files` 运行。 |
| 开关开启但 Geometry 关闭，或启用不兼容模式 | 明确报配置冲突，不自动切换算法。 |
| 两频点、三帧，分别使用 frequencies 和 frequency_range | 前者四个结果文件、各三行；后者两个结果文件、各六行。 |
| 新旧输入方式并存、文件命名检查 | 新结果有 `_NasFrames`，旧结果保持原名；已存在结果不被覆盖。 |

### 8.2 小网格数值验证

使用同一个原始 NAS、同一条轨迹，由现有 MATLAB 导出器生成帧文件。分别运行原 Geometry 和 NAS 帧模式，保持频率、雷达参数、积分方程、求积点及求解参数一致。

必须覆盖恒定位姿、首帧非单位四元数、初始位置非零、纯平移、旋转叠加平移、不等间隔时间和多连通体完整场景。比较每帧时间/距离/角度，以及 H/V 两种发射下的 RCS 和 `Ev/Eh` 实虚部。

数值比较使用复场的绝对加相对容差，并结合现有求解残差、离散误差和低幅通道噪声确定阈值；不要求字节完全一致，不仅比较 dB 曲线。在主通道检查相位连续性，排查二次变换、双重整体相位和极化基跳变。

另用每帧节点或 RWG 数不同的合法小网格检查独立重建与内存生命周期；这项只验证程序不依赖跨帧同拓扑，不作为与原刚体变换模式的数值等价测试。

最后注入坏 NAS、CFIE 非闭合网格和中途求解失败，确认错误定位正确、不发布未完成结果。关闭新开关后回归现有静态、原 Geometry 和其他 Moving 配置。

## 9. 工作量边界与性能预期

本次实施范围是配置解析、序列发现、Geometry 网格输入分支及其日志/输出衔接。复用现有 NASReader、RWG、八叉树、求解器和 14 列输出，不增加新依赖，不重写电磁计算公式，也不修改 MATLAB 导出格式。

本次不增加多帧目录列表、任意命名模板、固定 dt 模式、仅索引无轨迹模式、断点续算、跨帧矩阵缓存或跨频相干合成。需要批量计算多个独立序列时，先分别使用配置文件；后续有明确需求再扩展。

逐帧 NAS 模式解决外部预生成几何的接入，不保证计算更快。原 Geometry 只更新网格坐标及相关几何量；新模式额外读取 NAS、重新生成 RWG，同时保留每帧组装与求解。只保留当前帧完整几何及求解系统，不同时缓存全部帧网格；文件清单、轨迹和观测元数据仍随帧数增长，磁盘空间和 I/O 也随帧数增加。

**逐帧 NAS 新增功能及后续相对路径变更均已实施并通过编译。测试源码未执行，数值一致性、电磁结果与运行期行为均未经过本轮实测验证。**

## 10. 逐帧 NAS 接入时的历史编译记录

- 主工程：MSBuild `Build`，`Release | x64`，Windows SDK `10.0.26100.0`；编译及链接成功，0 错误、102 条警告。警告涉及既有源码的编码、未使用变量、整数转换及 OpenMP 子句；未为本功能改动这些无关代码。
- 可执行文件：`x64/Release/MLFMA.exe`。仅生成，未启动。
- 新增检查源码：`tests/moving_nas_frames_validation.cpp` 使用 MSVC `/c` 编译成功，生成 `outputs/build_moving_nas_frames/moving_nas_frames_validation.obj`；未链接为测试程序、未执行。
- 编译日志：`outputs/build_moving_nas_frames/build_release_x64.log`；检查源码编译日志：`outputs/build_moving_nas_frames/validation_compile_only.log`。
- 本机沙箱中的 SDK 自动发现会访问受限用户目录，实际构建通过命令行指定已安装 SDK 及其路径；未修改项目文件的 SDK 设置。

上述记录对应逐帧 NAS 功能接入时的构建。后续相对路径变更另已通过 Release x64 编译，记录见[统一相对路径说明](批处理路径参数统一支持相对路径修改方案.md)。仍未运行任何测试用例、MATLAB 脚本或电磁仿真，也未代替用户启用配置中的新模式。
