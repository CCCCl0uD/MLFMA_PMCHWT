# 传统运动目标 RCS 与微动多普勒代码修改方案

## 1. 计算方式

新增 `use_geometry_mlfma_moving` 模式。MATLAB 输出等间隔刚体位姿，C++ 在每个时刻实际旋转和平移 NAS 网格，在变换后的几何上重建 MLFMA 并求解电流。每帧计算单站 RCS，同时输出带统一相位参考的复回波。MATLAB 从复回波计算多普勒谱和微动多普勒时频图。

第一版覆盖固定位置单站雷达、自由空间、PEC 刚体、EFIE/CFIE 和单载频相干慢时间仿真。每个时刻用静态频域散射方程求解，适用于目标速度远小于光速且一次散射期间姿态变化很小的情况。整个网格可做平移、振动、转动及其组合。机身与转子等部件若有相对运动，需要从 MATLAB 分别提供各部件位姿，在 C++ 中变换各自的面元，然后把同一时刻的整场几何交给一次全耦合 MLFMA 求解。

当前 [Accurate 分支](../Code/RCS.h#L795) 对每个 `thetaBodyDeg/phiBodyDeg` 求解一次，共用同一个网格和求解器。ACA-RHS 和 FSB 分支也基于固定几何。它们导出的复场采用体坐标极化投影，`range` 作为记录列写出。评估新模式时，复场对照必须统一坐标、收发极化和距离相位参考。

## 2. MATLAB 轨迹和采样

复用 [GMP_orbit_translate.m](../GMP_Moving/GMP_orbit_translate.m) 生成自旋加平移轨迹，或用 [GMP_orbit_spin_translate.m](../GMP_Moving/GMP_orbit_spin_translate.m) 生成公转、平移和自旋的组合轨迹。文件每行八列，按时间顺序写出，`#` 开头的行用于注释。

```text
# time_s x y z qw qx qy qz
0      0       0 0  1 0 0 0
0.001 -0.001   0 0  1 0 0 0
```

- `x y z` 是 NAS 模型原点在全局坐标系中的位置，单位为 m。`qw qx qy qz` 是从体坐标转到全局坐标的四元数。当前脚本的 `bodyPoints` 用来检查代表点的轨迹，旋转中心由 NAS 的坐标原点确定。若 CAD 坐标原点与物理转轴原点不同，准备算例时先将 NAS 坐标平移到约定的体坐标原点，再让 MATLAB 输出该原点的运动。
- 复用 `MovingTarget::readMovingPathFile` 和 `quaternionToMatrix`。读入时在归一化前检查八列均为有限值、四元数范数非零。新模式检查时间严格递增；单帧可作静态验收，MATLAB 计算 FFT/STFT 时再校验 `diff(t)` 等间隔。轨迹脚本的时间和位姿建议统一用 `%.17g` 写出，尤其是缩小 `dt` 后。
- 先用轨迹估计整个目标的最大径向速度。对体坐标点 `p`，速度为 `ċ + ω × (Qp)`。当视线缓慢变化时，`||ċ|| + ||ω|| ρmax` 可作速度上界，`ρmax` 是网格点到转轴的最大垂距。公转中心的速度计入 `ċ`，组合自旋取实际总角速度。采样下限是 `PRF > 2 fD,max`，其中 `fD,max ≈ 2 vr,max / λ`。保留采样裕量，再用 `dt/2` 比较主要谱线和时频包络。即使后处理要去除整体平移，采样也应覆盖含整体平移的原始频移。
- 以 `2 GHz`、半径 `2 m`、角速度 `10 rad/s` 的散射点为例，平行于转动平面的视线下，最大微动频移约 `267 Hz`。当前脚本的 `dt = 0.05 s` 只有 `20 Hz` 采样率，这个算例可从 `dt = 0.001 s` 起步。复杂模型应按轨迹和网格的实际速度重新定步长。以目标最大展宽 `D` 估算 `2D²/λ` 的远场距离，用整段轨迹上雷达到目标参考点的最小距离检查远场条件。按需要调整 `radar_range_m`，使最小距离也远大于 `D`。

径向平移验收可在 `GMP_orbit_translate.m` 中配置 `omega = 0`、`targetOriginGlobal0 = [0 0 0]`、`velocityGlobal = [-1 0 0]`、`dt = 0.001`、`timeLength = 2`，并将 `outFile` 设为 `fullfile(fileparts(mfilename('fullpath')), 'moving_path_geometry.txt')`。构造 `data = [t pos q]` 后，数据行可用下面的格式写出。

```matlab
fprintf(fid, '%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n', data.');
```

## 3. 每帧几何更新与代码接入

记初始轨迹位置为固定求解原点 `O = c(t₀)`，`Q(t)` 为四元数旋转矩阵，`p` 为参考 NAS 顶点。物理位置是 `xg(t) = Q(t)p + c(t)`，求解器使用 `x(t) = Q(t)p + c(t) − O`。坐标轴始终与全局坐标轴平行，目标在求解网格中同时发生平移和旋转。固定原点移到初始位置能减少大地坐标量级对网格差分的影响。

NAS 读取及 `GenerateRWG` 每个任务做一次。保存一份参考顶点、三角形中心、三角形法向和 RWG 边中心的数值副本。每帧从参考值更新工作网格的 `Point` 坐标、`FaceElement::triangleCenter`、`FaceElement::externalNormalVector` 和 `RWGBase::edgeCenterCenter`。法向只乘 `Q(t)`，中心按顶点公式变换。刚体变换保留三角形面积、边长、顶点连通关系和 RWG 编号，可直接复用。点、面、RWG 容器的存储地址在帧循环期间必须稳定，现有面和 RWG 持有指向这些容器元素的指针。

| 位置 | 修改方案 |
|---|---|
| [RCSExportConfig.h](../Code/RCSExportConfig.h#L24) | 增加默认关闭的 `useGeometryMLFMAMoving`，加入四种 Moving 模式的互斥校验与 `toCoreString()`。开启时校验 MLFMA、PEC、单站、EFIE/CFIE、正有限载频、轨迹路径，且要求关闭静态 FSB、Calderon 和静态 `mergedRcs` 输出。独立 Geometry 范围汇总不使用该静态指针。增加 `radarThetaDeg`、`radarPhiDeg` 与默认 `1000.0` 的 `radarRangeM`。角度必须有限，`theta` 在 `[0°,180°]` 内，`phi` 在 `[0°,360°]` 内，`360°` 按 `0°` 处理。距离必须为正有限值。|
| [BatchRunner.h](../Code/BatchRunner.h#L667) | 将模式开关和雷达角度、距离从解析器传到 `BatchConfig`、`SimTask` 与 `RCSExportConfig`。新模式要求填写 `radar_theta_deg` 和 `radar_phi_deg`。生成任务时每个网格和载频对应一次轨迹计算，绕过入射扫角展开。读 NAS、生成 RWG 后，在当前静态八叉树和极化循环前分派运动任务。|
| [main.cpp](../Code/main.cpp#L109) | 在单任务配置中设置模式开关、雷达角度及所需的雷达距离。读网格并生成 RWG 后、构造外层 `OCTree` 前调用同一个运动入口，使用 `cfg.polWave` 指定发射极化。|
| [MovingTarget.h/.cpp](../Code/MovingTarget.cpp#L46) | 放置位姿施加与慢时间输入校验，复用现有路径读取、四元数和方向转换。任务开始时把配置角度和距离换算成固定雷达点；每帧由该点和目标位置计算 `d(t)` 与全局 LOS，报告整段轨迹最小距离供远场验收。|
| [MLFMM.h/.cpp](../Code/MLFMM.cpp#L17) | 增加共享入口 `runGeometryMLFMAMoving(...)` 和默认保持现有构造行为的 `AssembleOnly` 选项。当前构造函数在组装后会自动进入静态/Moving RCS 分派。帧内用 `AssembleOnly`，构造八叉树并组装当帧 `Z_near`、`Vsmi/Vfmj`、转移因子、插值和工作区，然后显式求解当帧的 `ZI = V`。|
| [Vm.h](../Code/Vm.h#L132) 与 [RCS.h](../Code/RCS.h#L81) | 在变换后的 RWG 上复用 `RHS::computeV_E` 或 `RHS::computeV_C`（使用现有 `alpha`），再调用 `calculateRCS`。提取一个接受 V/H 基向量的投影入口，角度版 `projectRCSGridValue` 可转调它。统一使用现有 RCS 归一化。|

运动入口的循环顺序如下。相同频率和几何下，H/V 两次发射共享当帧的 MLFMA 组装。初版每次求解从零电流起步。八叉树和 MLFMA 每帧构造、每帧销毁，因为 `MLFMM` 持有八叉树节点、RWG 和波源对象的引用。

```text
读取轨迹，通过雷达角度和参考距离确定固定雷达点
检查位姿与 LOS，准备参考几何，打开慢时间输出
for 每个轨迹时刻 t
    用 Q(t)、c(t)−O 更新工作网格与 RWG 的坐标缓存
    建立全局姿态的 OCTree，构造 AssembleOnly 的 MLFMM
    计算全局入射/观察方向和雷达 V/H 基向量
    for 每种发射极化（批处理 H、V；单任务取 cfg.polWave）
        填 RHS，求 ZI = V，检查收敛
        计算复远场并投影到雷达 V/H，计算 RCS 和慢时间复回波
        输出当前样本
    销毁当帧求解器和八叉树
发布完整输出
```

在 `matrix_solver` 增加默认关闭的严格收敛检查参数，供新模式使用。当前非 Calderon 路径取得 GMRES/CGS 的 `bool`，失败只写日志。新模式在迭代失败、残差超限或复场非有限时，以帧号、时刻和发射极化终止当前任务，防止错误样本变成时频图中的条纹。可复用 `matrix_solver` 内部的 `ax` 与 `SolverVectorOps` 检查 `||V−ZI|| ≤ max(tol_abs, tol_rel ||V||)`。批处理的新模式将失败传播给 `main` 的异常出口。输出建议借用批处理扫频的 `.part` 写入方式，固定每任务文件时间戳，写满、关闭并检查流状态后发布 `.txt`。单次求解、帧组装和总耗时分别记录，便于与 Accurate、ACA-RHS、FSB 测时。

### 批处理配置示例

新模式直接填写 `radar_theta_deg` 和 `radar_phi_deg`。`theta` 从全局 `+Z` 轴量起，`phi` 从 `+X` 轴朝 `+Y` 轴量起，单位均为度。`theta = 90°`、`phi = 0°` 表示全局 `+X` 方向，配合沿 `−X` 匀速运动验证频移符号。两角确定方向，雷达到全局原点的距离由 `radar_range_m` 给出，省略时取 `1000 m`。下面的配置等价于原算例的雷达点 `(1000,0,0) m`。`nas_files`、高斯积分和线程取所选算例的配置。

```ini
algorithm = 2
integral_equation = 1
mono_dual = mono
frequencies = 2.0e9
use_geometry_mlfma_moving = 1
use_accurate_mlfma_moving = 0
use_aca_rhs_moving = 0
use_fsb_mlfma_moving = 0
use_fsb_mono = 0
calderon_v1 = 0
merge_rcs_output = 0
moving_path_file = D:\MyCode\PMCHWT_MLFMA\MLFMA\GMP_Moving\moving_path_geometry.txt
radar_theta_deg = 90
radar_phi_deg = 0
# radar_range_m = 1000
```

## 4. 单站极化和回波相位

### 方向与极化参考

任务开始时将配置角度从度转为弧度，用 `uR = (sinθ cosφ, sinθ sinφ, cosθ)` 算出从全局原点指向雷达的单位向量，再取 `rR = radar_range_m * uR`。每帧中心距离为 `d(t) = ||rR−c(t)||`，`n(t) = (rR−c(t))/d(t)` 为从当帧目标中心指向雷达的 LOS。首帧目标恰好处在全局原点时，`n(t₀) = uR` 且 `d(t₀) = radar_range_m`。求解时全局入射传播方向为 `−n(t)`，远场观察方向为 `+n(t)`，当帧的角度由 `n(t)` 得出。[EMSource::initPW](../Code/EMSource.cpp#L34) 的 `vW` 已经是所给观察角的反向单位向量。如直接传笛卡尔极化向量，RHS 的 `hInc = (−n) × eInc` 与现有单位场约定一致。

首帧用 `EMSource` 的 `vTh/vPh` 定义雷达 V/H。此方案假定雷达随 LOS 转动、相邻时刻采用最小旋转传递极化基。将上一步 LOS 转到当前 LOS 的最小旋转施加给 `eV`，重投影并归一化后取 `eH = eV × n`。这使激励与接收共用一组连续的全局极化基，经过球坐标极点时也能保持相位连续。首帧在极点用工程约定的 `phi = 0`。若相邻样本 LOS 近乎反向，应缩小轨迹步长。实际雷达有已知极化轴或天线指向时，用其姿态定义 `eV/eH` 并在对照算例中使用同一约定。

### 固定求解原点的相位换算

沿用代码的 `e^{+jωt}` 约定。对一个快照，`Vm.h` 在积分点 `x` 上用 `exp(−j k kinc·x)`，[RCS.h](../Code/RCS.h#L101) 的远场因子是 `exp(+j k n·x)`。单站 `kinc = −n`，因此把网格从中心平移 `δ = c(t) − O`，RHS 与远场积分分别贡献 `exp(+j k n·δ)`，合成双程因子 `exp(+j 2k n·δ)`。以上约定与工程的外传格林函数 `exp(−jkR)` 一致。`k = 2πf₀/c₀` 取 `wave.k1()` 的实部。

令 `F_O` 为当前网格上算出的归一化复远场分量，`F_c` 为以当帧目标参考点为相位中心时的同一分量，`d₀ = d(t₀)`、`n₀ = n(t₀)`。用于微动多普勒的复基带回波 `s` 在固定参考距离 `d₀` 下定义为

$$
\begin{aligned}
F_O(t) &= F_c(t)\exp\bigl(+j2k\,\mathbf n(t)\!\cdot\!\boldsymbol\delta(t)\bigr),\\
s(t) &= F_c(t)\exp\bigl(-j2k[d(t)-d_0]\bigr)\\
     &= F_O(t)\exp\bigl(-j2k[d(t)-d_0+\mathbf n(t)\!\cdot\!\boldsymbol\delta(t)]\bigr).
\end{aligned}
$$

代码直接用 `F_O` 的换算式。括号内的修正距离等于 `n(t)·(rR−O) − d₀`，也等于 `−0.5*d₀*||n(t)−n₀||²`，实现采用后式减少大数相消。沿同一 LOS 匀速平移时，这个修正为零，频移由已移动网格上的两次积分给出。任意变化的 LOS 也只对 `F_O` 乘一次上述修正。消除整体平移时再用 `s_comp = s * exp(+j 2k [d(t)−d₀])`，得到中心参考的复场。可稳定计算 `d(t)−d₀ = (δ·δ−2(rR−O)·δ)/(d(t)+d₀)` 并直接导出，供 MATLAB 使用。

`Ev` 和 `Eh` 分别是 V、H 接收通道按上式得到的复回波 `s`，以单位入射场归一化，省略共同常数相位与传播幅度衰减。若要观察距离变化对接收幅值的影响，可按所选模型在 MATLAB 将 `s` 乘相对电场幅度 `(d₀/d)²`，对应单站双程的功率 `d⁻⁴`。RCS 仍由远场振幅计算，沿用 `σtotal = (|F_V|²+|F_H|²)/(4π)` 与对应分量定义，再取 `10 log10(σ)`，单位 dBsm。

## 5. 输出与 MATLAB 后处理

每个任务的每种发射极化写一个 `*_GEOMETRY_MOVING_*.txt`，一帧一行，制表符分隔，共 14 列。启用新模式时，复回波是微动多普勒的输入，随 RCS 一起写出。`frequency_GHz` 和接收通道由文件内容识别，频率数值为内部 Hz 值除以 $10^9$；配置及文件名的频率仍为 Hz。发射极化从文件名中的 `_Mono_H_` 或 `_Mono_V_` 识别，不再重复写入 `tx_pol` 列；数值用 `max_digits10` 输出。若一个接收极化精确为零，其 RCS dBsm 可写 `-Inf`，对应复回波写 `0 + j0`。

上述逐频文件适用于 `frequencies`。使用 `frequency_range` 时，同一 NAS、同一发射极化的全部频点合并为一个 `..._frange<起始>_<终止>_<步进>_GEOMETRY_MOVING_SWEEP_<时间戳>.txt`，每 NAS 两文件，写入 NAS 所在目录。列格式保持 14 列，每个频点的 `idx` 从 0 重新开始，时间仍为原轨迹时间。原 MATLAB 入口的第五参数继续以 Hz 选择载频，例如 `GMP_micro_doppler(file, "V", true, 64, 5e9)` 读取新文件的 `frequency_GHz = 5` 频率块；脚本也兼容旧 `frequency_hz` 文件。多频文件必须先选频，不能直接拼接做 FFT/STFT。[Geometry 范围汇总方案](Geometry-MLFMA-Moving支持frequency_range多频计算修改方案.md)

```text
idx  time_s  frequency_GHz  range_m  range_delta_m  theta_deg  phi_deg  rcs_total_dbsm  rcs_v_dbsm  rcs_h_dbsm  Ev_re  Ev_im Eh_re  Eh_im
```

以 V 发射、V 接收的文件为例。HH 通道用 H 发射文件中的 `Eh_re/Eh_im`，HV、VH 通过相应文件的另一接收列读出。对相干复通道做整段 FFT 检查主多普勒，对时变频移用双边居中的 STFT。下例的 `spectrogram` 和 `hann` 使用 MATLAB Signal Processing Toolbox。时窗样本数从 `64` 起步，按 `L/Fs` 的时间跨度和约 `Fs/L` 的频率分辨尺度调整，补零用于加密频率显示网格。[MathWorks `spectrogram` 文档](https://www.mathworks.com/help/signal/ref/spectrogram.html)

```matlab
T = readtable(vTxFile, 'FileType', 'text', 'Delimiter', char(9));
selectedFrequencyHz = 5e9; % Replace with an actual carrier from this file.
T = T(T.frequency_GHz == selectedFrequencyHz / 1e9, :);
assert(~isempty(T), 'The selected carrier is not in this file.');
t = T.time_s;
s = complex(T.Ev_re, T.Ev_im);
L = 64;
assert(numel(t) >= L && isequal(T.idx, (0:height(T)-1).'));
assert(all(isfinite(t)) && all(isfinite(s)) && all(isfinite(T.range_delta_m)));
dt = median(diff(t));
assert(dt > 0 && max(abs(diff(t) - dt)) <= 1e-6*dt, ...
    'STFT requires uniform slow-time samples.');
Fs = 1/dt;
f0GHz = T.frequency_GHz(1);
assert(isfinite(f0GHz) && f0GHz > 0 && all(T.frequency_GHz == f0GHz));
f0 = f0GHz * 1e9; % Wave number and phase compensation require Hz.
k = 2*pi*f0/299792458;
sMicro = s .* exp(1j*2*k*T.range_delta_m);

[S, f, tau] = spectrogram(sMicro, hann(L, 'periodic'), 48, 256, Fs, 'centered');
P = abs(S).^2;
imagesc(t(1) + tau, f, 10*log10(max(P/max(max(P(:)), realmin), 1e-8)));
axis xy;
xlabel('Slow time (s)');
ylabel('Micro-Doppler frequency (Hz)');
colorbar;
```

用 `s` 代入同一 STFT 可查看包含整体平移的谱。以 `fD = −2 ḋ/λ` 验证符号，靠近为正、远离为负。旋转时可从 MATLAB 代表点的轨迹计算 `−(2/λ) d/dt[||rR−xg,p(t)||−d(t)]`，作为去平移图中的几何频移参考曲线。全波回波是各散射贡献的相干叠加，RCS 暗点处相位导数容易失稳，验收以时频谱和幅值显著的样本为主。微动导致回波频率调制及其时频分析可参见原始研究。[Chen 等，Analysis of micro-Doppler signatures](https://cs.gmu.edu/~fli/papers/ANALYSIS%20OF%20MICRO-DOPPLER%20SIGNATURES.pdf)

## 6. 验收顺序

| 算例 | 验收方法 |
|---|---|
| 恒定位姿和四元数 | 用恒等姿态及固定位置跑至少一个 STFT 窗长。同方向、同极化下与静态 MLFMA 比较线性 RCS 和复远场。雷达归一化回波相位随时间恒定，谱峰位于零频。用 `q` 和 `−q` 输入同一姿态，结果应一致。|
| 雷达角度换算 | `theta = 90°`、`phi = 0°`、默认距离 `1000 m` 时，验证内部雷达点约为 `(1000,0,0) m`。将 `phi` 改为 `90°`，验证雷达点转向 `+Y`。比较坐标允许浮点舍入误差。|
| 沿 LOS 匀速平移 | `2 GHz`、雷达 `theta = 90°`、`phi = 0°`，目标从全局原点以 `v = (−1,0,0) m/s` 出发。RCS 应恒定，`s` 谱峰约为 `−13.34 Hz`，去平移后回到零频。若谱峰出现在约两倍频移处，应核查相位补偿是否被重复计入。|
| 横向运动 | MATLAB 用解析点回波 `exp(−j2k[d(t)−d₀])` 验证随时间变化的 LOS 相位换算。全波模型可用经静态验证的 PEC 球，在同一发射和接收基下检查复回波相位，重点检查过切点时的频移换符号。|
| 固定中心旋转 | 用非轴对称 PEC 体或偏心散射体绕已知轴转动。先用解析散射点核验微动包络，再用全波谱检查周期性、主要谱线与极化响应。用 `dt/2` 复跑并比较包络，必要时收紧求解容差，排查 MLFMA 分箱变化或迭代误差造成的相位跳点。|
| 平移叠加旋转 | 两张谱图都用同一条相干复通道。原始谱包含整体多普勒和微动，乘中心距离补偿后检查整体平移分量消除，同时核对 RCS 时间序列、行数和帧号。|
| 兼容性与失败路径 | 关闭开关运行原有静态、Accurate、ACA-RHS 和 FSB 算例。开启新模式后验证两种发射极化共用帧组装。用超界雷达角、非正雷达距离、重复时间、非法四元数或强制迭代不收敛触发失败，确认 MATLAB 只读取完整文件。|

首轮先跑恒定位姿、匀速平移和少帧旋转，再用完整采样率、多个旋转周期完成谱图验收。对于整目标刚体运动，新模式每帧重建并求解，成本随样本数增长。以首批有效帧的组装与求解耗时乘以总帧数，可估算长轨迹运行时间。
