# 单站、扫频与运动目标 TXT 输出列说明

各文件使用制表符分隔。下文的列号从 1 开始，`idx` 等数据索引按程序实际写出的起始值说明。

频率列统一使用 `frequency_GHz`，写出值为内部 Hz 值除以 $10^9$，例如 `300000000 Hz` 写为 `0.3 GHz`。配置、文件名中的频率标签及运行统计日志的 `frequency_hz` 仍使用 Hz。此更改适用于新生成的静态扫频与 Geometry Moving TXT，旧文件不自动改写。

## 1. 静态单站 `…_RCS_<时间戳>.txt`

普通静态单站的首行即数据，每行对应一个扫角点。MoM、FMM 和 MLFMA 的普通单站输出使用相同的 6 列。

| 列 | 字段 | 单位 | 含义 |
|---:|---|---|---|
| 1 | `theta_deg` | ° | 单站观测方向的极角 θ，按 `sca_theta` 输出。θ 的零点在 +Z。 |
| 2 | `phi_deg` | ° | 单站观测方向的方位角 φ，按 `sca_phi` 输出。从 +X 朝 +Y 为正。 |
| 3 | `idx` | — | 扫角点的一维编号，从 0 开始。每个 θ 内按 φ 顺序编号。 |
| 4 | `rcs_total_dbsm` | dBsm | 当前发射极化下，V、H 两个接收通道的总 RCS。 |
| 5 | `rcs_v_dbsm` | dBsm | V 接收通道的 RCS。 |
| 6 | `rcs_h_dbsm` | dBsm | H 接收通道的 RCS。 |

发射极化由文件名中的 `_Mono_H_` 或 `_Mono_V_` 标明。V、H 接收方向分别采用程序的球坐标极化基 `vTh`、`vPh`。例如 `_Mono_H_` 文件的第 5 列是 H 发射、V 接收的交叉极化 RCS，第 6 列是 H 发射、H 接收的同极化 RCS。V 发射时，第 5 列为同极化，第 6 列为交叉极化。

若启用 `use_fsb_mono`，静态单站另用 `…_RCS_FSB_<时间戳>.txt`。首行即数据，7 列依次为 `theta_deg`、`phi_deg`、`it`、`ip`、`rcs_total_dbsm`、`rcs_v_dbsm`、`rcs_h_dbsm`。`it`、`ip` 分别为从 0 开始的 θ、φ 网格索引。

## 2. 批处理扫频

### 范围扫频：按 NAS 和发射极化分文件

使用 `frequency_range` 时，每个 NAS 的 H、V 发射极化分别汇总全部频点，写入该 NAS 所在目录的两个 TXT。适用于普通静态单站 MLFMA-CFIE。N 个不同 NAS 共生成 2N 个扫频 TXT，文件名为：

```text
<NAS文件名>_<算法>_<目标材质>_<积分方程>_<极化>_<点数>pts_<起始频率>_<终止频率>_<步进频率>_RCS_SWEEP_alpha<系数>_<时间戳>.txt
```

NAS 文件名不含 `.nas` 扩展名，频率字段单位为 Hz，使用配置中的起止和步进值。时间戳格式为 `YYYYMMDD_HHMMSS`，同批次统一取值。例如：

```text
A_MLFMA_PEC_CFIE_H_7pts_5e9_6e9_5e7_RCS_SWEEP_alpha0.3_20261120_153000.txt
A_MLFMA_PEC_CFIE_V_7pts_5e9_6e9_5e7_RCS_SWEEP_alpha0.3_20261120_153000.txt
```

首行为表头，数据为以下 7 列；TXT 内不再写入 `incident_pol`，发射极化从文件名的 `H` 或 `V` 字段读取。

| 列 | 字段 | 单位 | 含义 |
|---:|---|---|---|
| 1 | `task_id` | — | 原批次的全局任务编号，从 1 开始，不因拆文件重新编号。 |
| 2 | `frequency_GHz` | GHz | 当前数据行实际计算的频率，等于内部 Hz 值除以 $10^9$。 |
| 3 | `theta_deg` | ° | 单站观测方向的极角 θ。 |
| 4 | `phi_deg` | ° | 单站观测方向的方位角 φ。 |
| 5 | `rcs_total_dbsm` | dBsm | 当前发射极化下两个接收通道的总 RCS。 |
| 6 | `rcs_v_dbsm` | dBsm | V 接收通道的 RCS。 |
| 7 | `rcs_h_dbsm` | dBsm | H 接收通道的 RCS。 |

画固定角度的扫频曲线时，先选择文件名对应的发射极化，再按第 3、4 列选定角度，以第 2 列为横轴，第 5、6 或 7 列为纵轴。文件内按原任务及频点顺序追加，每个频点先遍历 theta、再遍历 phi。文件名中的终止频率是配置终点；若步长不能整除频段，实际最高频率以第 2 列为准。

运行中先写同目录 `.part`；当前 NAS 的全部频点和两种发射极化成功后，分别关闭并改名为 `.txt`。未完成的 `.part` 不代表完整结果。具体命名和错误处理见[分文件输出方案](批处理扫频按NAS及极化分文件输出修改方案.md)。

### 旧显式合并 `<配置名>_RCS_SWEEP_alpha<系数>_<时间戳>.txt`

使用 `frequencies` 并显式设置 `merge_rcs_output = 1` 时，符合合并条件的普通静态单站 MLFMA-CFIE 继续采用原全批次单文件输出，位置仍为批处理配置所在目录。文件内混合包含 H、V 发射极化，因此保留以下原 8 列，首行为表头。

| 列 | 字段 | 单位 | 含义 |
|---:|---|---|---|
| 1 | `task_id` | — | 批处理任务编号，从 1 开始。同一任务下的两个发射极化及其各扫角点共用该编号。 |
| 2 | `frequency_GHz` | GHz | 当前任务的仿真频率，等于内部 Hz 值除以 $10^9$。 |
| 3 | `incident_pol` | — | 发射极化，取 `H` 或 `V`。同一任务先写 H 的全部角度，再写 V 的全部角度。 |
| 4 | `theta_deg` | ° | 单站观测方向的极角 θ。 |
| 5 | `phi_deg` | ° | 单站观测方向的方位角 φ。 |
| 6 | `rcs_total_dbsm` | dBsm | 总 RCS。 |
| 7 | `rcs_v_dbsm` | dBsm | V 接收通道的 RCS。 |
| 8 | `rcs_h_dbsm` | dBsm | H 接收通道的 RCS。 |

画固定角度的扫频曲线时，按第 3–5 列选定发射极化和角度，以第 2 列为横轴，再选第 6、7 或 8 列为纵轴。

### 逐频点输出 `…_f<频率>Hz_t<任务编号>_RCS_<时间戳>.txt`

使用 `frequencies` 时默认逐任务、逐发射极化写文件。普通静态单站沿用第 1 节的 6 列，旧版按频点写出的普通单站扫频文件也使用这 6 列。多频点批次从文件名的 `_f…Hz` 读取频率，从 `_t…` 读取任务编号，从 `_Mono_H_` 或 `_Mono_V_` 读取发射极化。配置显式启用 `merge_rcs_output = 1` 时，符合合并条件的任务使用上面的旧显式合并 8 列格式。

## 3. 运动目标 TXT

### 3.1 Geometry-MLFMA-Moving 单频与范围汇总

`use_geometry_mlfma_moving` 开启时写出此格式。首行为表头，之后每行对应轨迹的一帧，共 14 列。发射极化由文件名中的 `_Mono_H_` 或 `_Mono_V_` 标明，TXT 内不再写入 `tx_pol`。单次运行使用设置的发射极化；批处理按频率配置区分以下输出方式：

#### 输出文件数量与组织方式

Geometry 的逐帧 NAS 输入由 `use_moving_nas_frames = 1` 和 `moving_nas_frames_dir` 启用，默认关闭。开启后，一个文件夹作为一条序列，忽略 `nas_files`，不要求原始 NAS 存在；`moving_path_file` 仍提供时间、参考位置和相干相位所需信息。直接读取每帧 NAS，不再变换网格，14 列和复回波含义不变。

这一模式的结果写在帧目录，文件名使用序列前缀而非首帧的完整文件名，并在 `_GeometryMLFMAMoving` 后加入 `_NasFrames`。`frequencies` 含 F 个频点时生成 2F 个文件，每个有 M 帧；`frequency_range` 生成 H/V 两个文件，每个有 F×M 行数据。数据 `idx = i` 对应 `<前缀>_frame_<i+1按%06d格式>.nas`；每个频率块重新从 0 编号。以下按 NAS 说明的旧模式命名保持原样。

例如帧目录 `D:\Models\A_frames` 包含 `A_frame_000001.nas` 至 `A_frame_000100.nas`，CFIE 的范围汇总文件名包含 `A_MLFMA_PEC_CFIE_Mono_H_7pts_alpha0.3_GeometryMLFMAMoving_NasFrames_`，V 发射同理；文件保存于 `D:\Models\A_frames`。完整输入约定见[逐帧 NAS 文件夹输入方案](批处理运动目标_逐帧NAS文件夹输入修改方案.md)。本轮 Release x64 编译通过；未执行新增功能的测试或电磁仿真。

- `frequencies`：每个 NAS、每个频点分别生成 H/V 两文件，后缀为 `_GEOMETRY_MOVING_<时间戳>.txt`；N 个 NAS、F 个频点共 2NF 个文件。
- `frequency_range`：每个 NAS 的 H/V 分别合并全部频点，共 2N 个文件。文件位于 NAS 所在目录，格式为 `<NAS名>_<现有Geometry核心字段>_frange<起始>_<终止>_<步进>_GEOMETRY_MOVING_SWEEP_<时间戳>.txt`。频段字段单位为 Hz，采用配置起止和步进值。

例如 `frequency_range = 5.0e9:6.0e9:5.0e7` 产生 21 个频点。若同时计算两个 NAS，每条轨迹有 100 帧，则生成 **4 个结果 TXT，每个文件有 2100 行数据及一行表头**。即使范围只产生一个频点，也仍按 NAS、H/V 生成两个范围汇总文件。`merge_rcs_output = 1` 仍仅用于旧静态合并，不能与 Geometry 搭配。

#### frequency_range 文件名与保存位置

完整文件名结构如下，方括号表示可选字段，不是文件名中的实际字符：

```text
<NAS名>_<算法>_<材质>_<积分方程>_Mono_<H或V>_<点数>pts[_alpha<系数>]_GeometryMLFMAMoving_thetas<起始θ>_<终止θ>_phis<起始φ>_<终止φ>_step<角步长>_frange<起始频率>_<终止频率>_<步进频率>_GEOMETRY_MOVING_SWEEP_<时间戳>.txt
```

- `<NAS名>` 是去掉最后一个 `.nas` 扩展名的文件名主体；不同 NAS 的结果不会混写。
- 当前支持 MLFMA、PEC、单站 EFIE/CFIE。只有 CFIE 文件名含 `_alpha<系数>`，EFIE 不含此字段。
- `_Mono_H_` 和 `_Mono_V_` 标明发射极化；文件中仍同时包含 V、H 两个接收通道的 RCS 和复回波。
- `thetas`、`phis`、`step` 沿用现有扫描配置标签；Geometry Moving 的实际观测角度以每行第 6、7 列为准，这些标签不表示轨迹角度范围。
- `frange` 后三个数值均以 Hz 表示，使用配置的起始、终止、步进值。例如 `5.0e9:6.0e9:5.0e7` 写成 `frange5e9_6e9_5e7`。步长不能整除频段时，文件名仍保留配置终点，实际频率看第 3 列 `frequency_GHz`（GHz）。
- 时间戳格式为 `YYYYMMDD_HHMMSS`，同一批处理统一取值。结果位于各自 NAS 所在文件夹，配置文件或程序启动目录不决定这些结果文件的位置。

例如 NAS 为 `D:\Models\A\A.nas`，设置 CFIE、7 个高斯积分点、`cfie_alpha = 0.3`、`sca_theta = 90:90`、`sca_phi = 0:0`、`step = 1` 和上述 21 点频段时，文件为：

```text
D:\Models\A\A_MLFMA_PEC_CFIE_Mono_H_7pts_alpha0.3_GeometryMLFMAMoving_thetas90_90_phis0_0_step1.0_frange5e9_6e9_5e7_GEOMETRY_MOVING_SWEEP_20261120_153000.txt
D:\Models\A\A_MLFMA_PEC_CFIE_Mono_V_7pts_alpha0.3_GeometryMLFMAMoving_thetas90_90_phis0_0_step1.0_frange5e9_6e9_5e7_GEOMETRY_MOVING_SWEEP_20261120_153000.txt
```

若另一个 NAS 为 `D:\Models\B\B.nas`，其 H/V 结果写入 `D:\Models\B`，文件名以 `B_` 开头。以上时间戳仅为示例。

#### 表头与 14 列数据

首行表头与下表字段顺序一致，实际使用制表符分隔：

```text
idx	time_s	frequency_GHz	range_m	range_delta_m	theta_deg	phi_deg	rcs_total_dbsm	rcs_v_dbsm	rcs_h_dbsm	Ev_re	Ev_im	Eh_re	Eh_im
```

范围汇总不增加 `task_id`、`tx_pol` 或 `incident_pol` 列；所有数值沿用 `max_digits10` 精度输出。

| 列 | 字段 | 单位 | 含义 |
|---:|---|---|---|
| 1 | `idx` | — | 轨迹帧编号，从 0 开始。 |
| 2 | `time_s` | s | 当前帧的慢时间，取自轨迹文件。 |
| 3 | `frequency_GHz` | GHz | 当前轨迹块的载频；单频文件中固定，范围汇总文件中用于区分频率块。乘以 $10^9$ 得到 Hz。 |
| 4 | `range_m` | m | 当前帧的目标参考点（NAS 模型原点）到雷达的单程距离 $R(t)$。 |
| 5 | `range_delta_m` | m | 相对第一帧的单程距离变化 $R(t)-R(t_0)$。首帧为 0，正值表示比首帧更远。 |
| 6 | `theta_deg` | ° | 目标参考点指向雷达的视线在全局坐标系下的极角 θ。 |
| 7 | `phi_deg` | ° | 同一视线在全局坐标系下的方位角 φ。 |
| 8 | `rcs_total_dbsm` | dBsm | 总 RCS。 |
| 9 | `rcs_v_dbsm` | dBsm | V 接收通道的 RCS。 |
| 10 | `rcs_h_dbsm` | dBsm | H 接收通道的 RCS。 |
| 11 | `Ev_re` | m（归一化） | V 接收通道相干复回波的实部。 |
| 12 | `Ev_im` | m（归一化） | V 接收通道相干复回波的虚部。 |
| 13 | `Eh_re` | m（归一化） | H 接收通道相干复回波的实部。 |
| 14 | `Eh_im` | m（归一化） | H 接收通道相干复回波的虚部。 |

#### 文件内的频率块与完成状态

范围汇总按频率升序追加数据，每个频率块都是一条完整轨迹。每块的 `idx` 从 0 重新开始，`time_s` 重复原轨迹时间，不跨频延长时间轴。若每条轨迹有 M 帧，每个文件有 F×M 行数据和一行表头；单个频率块有 M 行。以下仅展示前三列的排列，实际每行仍有完整 14 列：

```text
idx  time_s  frequency_GHz
0    t0      5
1    t1      5
...  ...     ...
M-1  tLast   5
0    t0      5.05
1    t1      5.05
...  ...     ...
M-1  tLast   5.05
```

读取时先用 `frequency_GHz` 筛选频率块，再按 `idx`、`time_s` 处理该频点的轨迹。不能只按 `idx` 跨频合并，也不能把多个频率块当作连续延长的慢时间序列。

运行中先在 NAS 同目录写同名 `.part`；只有当前 NAS 的全部频点和两种极化均成功后，才关闭并分别改名为 `.txt`。未完成的 `.part` 不代表完整结果，已存在的同名 `.txt` 或 `.part` 不会被覆盖。H/V 两文件分别发布，若发布阶段出错，应以日志记录的实际文件状态为准。

#### 复回波与 MATLAB 选频读取

V/H 极化基随全局视线连续旋转。第 11–14 列采用单位入射场的远场归一化，保留相对首帧的双程距离相位，省略传播幅度衰减。处理多普勒时，以第 2 列为时间，通过 `Ev_re + 1j*Ev_im` 或 `Eh_re + 1j*Eh_im` 重建接收通道。需要去除整体平移相位时，将复回波乘以 $\exp(+j\,2k\Delta R)$，其中 $k=2\pi f/c$，$\Delta R$ 取第 5 列 `range_delta_m`。[MATLAB 多普勒脚本](../GMP_Moving/GMP_micro_doppler.m)从文件名识别发射极化。

多频文件必须先选取一个载频，再进行连续帧、慢时间和多普勒分析。例如从所选发射极化文件中读取 5 GHz 的 V 接收通道：

```matlab
GMP_micro_doppler(file, "V", true, 64, 5e9)
```

第二参数选择接收极化；发射极化由所选文件名决定。第五参数继续使用 Hz，故选择文件中 `frequency_GHz = 5` 的块时仍传 `5e9`，单频文件可省略。脚本识别新 `frequency_GHz` 列与旧 `frequency_hz` 列，按列单位匹配选频，并在物理相位补偿前转换为 Hz。多频文件省略第五参数或指定不存在的频率时，会报错并列出可选频率；不会静默选择邻近频点。窗口长度 `64` 针对筛选后该频点的轨迹帧数，而不是整个汇总文件的行数。完整规则见[Geometry 范围汇总方案](Geometry-MLFMA-Moving支持frequency_range多频计算修改方案.md)。

源码入口见 [静态单站写出](../Code/RCS.h#L398)、[扫频表头](../Code/BatchRunner.h#L830)、[范围文件管理与命名](../Code/BatchRunner.h#L836)、[Geometry Moving 表头及数据行](../Code/RCS.h#L112)、[Geometry Moving 计算入口](../Code/MLFMM.cpp#L434)、[Accurate](../Code/RCS.h#L866)、[ACA-RHS](../Code/RCS.h#L964) 和 [FSB Moving](../Code/RCS.h#L1108)。
