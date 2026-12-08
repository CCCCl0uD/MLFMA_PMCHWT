# 批处理 sca_theta 0°–360° 整圈扫描修改方案

## 1. 输入与输出约定

将散射扫描 `sca_theta` 的两个端点扩展到闭区间 `[0°, 360°]`。下面的配置按 `1°` 步长沿全局 XZ 平面扫一周。每种发射极化输出 361 行，依次记录 `0, 1, …, 359, 360`。首末两行都指向 `+Z`，用于保留扫描端点和闭合曲线。

```ini
sca_theta = 0:360
sca_phi = 0:0
step = 1
```

固定 `phi = 0°` 时，`theta = 0°`、`90°`、`180°`、`270°`、`360°` 依次指向 `+Z`、`+X`、`−Z`、`−X`、`+Z`。若同时使用 `sca_phi = 0:360`，程序按原有二维网格方式遍历所有角度组合。`step = 1` 时每种发射极化有 `361 × 361 = 130321` 行，同一物理方向可以对应多个扫描标签。

实际计算使用标准球坐标，文件与日志保留配置生成的原始 `theta`、`phi` 和行序。入射角 `incident_angles`、入射范围参数及运动目标的 `radar_theta_deg` 继续按各自现有的标准球坐标约定解析。Moving 的输出角由轨迹和雷达位置生成，其中 `sca_theta` 用于配置校验和文件命名。[批处理角度传递](../Code/BatchRunner.h#L930) · [角度范围校验](../Code/RCSExportConfig.h#L109) · [运动目标观察角](../Code/MovingTarget.cpp#L276)

## 2. 配置解析与网格生成

| 修改位置 | 实施内容 |
| --- | --- |
| [BatchRunner.h](../Code/BatchRunner.h#L320) | `sca_theta` 分支接收严格的 `start:end` 格式。检查只有一个冒号，复用 `parseFiniteNumber()` 校验两侧去空格后的完整数字，并检查两个端点均在 `[0,360]` 内。空字段、额外分隔符、`NaN`、`Inf`、尾随字符和越界值通过 `configValueError()` 报告配置行号、键名和原值。`step` 也用完整有限数解析，要求 `step > 0`。 |
| [RCSExportConfig.h](../Code/RCSExportConfig.h#L109) | `isValid()` 检查 `scaThetaStart`、`scaThetaEnd` 均为 `[0,360]` 内的有限数，并要求 `scaStep` 为有限正数。`sca_phi` 的合法范围为 `[0,360]`。单任务入口若直接构造 `RCSExportConfig`，也经过同一散射角范围校验。 |
| [RCS.h](../Code/RCS.h#L45) | `calculateAngleCount()`、`calculateAngleAt()` 用原始端点产生网格，支持升序、降序和单点。沿用最后一项取配置终点的规则。当变化量无法整除时，最后一小段取剩余角度。计数转换成 `int` 前检查有限性和容量，网格总行数用 `thetaNum <= INT_MAX / phiNum` 保护现有整数索引。 |
| [batch_config.txt](../Code/batch_config.txt#L32) | 在 `sca_theta` 注释中补充 `[0,360]` 合法范围，并给出 `sca_theta = 0:360`、`sca_phi = 0:0` 的整圈示例。默认示例可继续使用 `0:180`。 |

扫描点按配置顺序处理。例如 `sca_theta = 360:0` 配 `step = 1` 时倒序输出 361 行。`sca_theta = 0:360` 配 `step = 7` 时输出 53 行，最后两项为 `357°` 和 `360°`。角度归一化发生在每个扫描点进入物理计算时，网格生成阶段直接使用原始端点。

## 3. 计算角换算与接入

记文件标签为 `(thetaScan, phiScan)`。计算角按下表换算，其中 `wrap360` 将方位角归一到 `[0°,360°)`。

| `thetaScan` | `thetaCalc` | `phiCalc` |
| --- | --- | --- |
| `0° ≤ thetaScan ≤ 180°` | `thetaScan` | `wrap360(phiScan)` |
| `180° < thetaScan < 360°` | `360° − thetaScan` | `wrap360(phiScan + 180°)` |
| `thetaScan = 360°` | `0°` | `wrap360(phiScan)` |

代入方向向量 `(sinθ cosφ, sinθ sinφ, cosθ)` 可知，后半圈换算保持原方向。例如 `(315°,20°)` 与 `(45°,200°)` 都指向同一方向。将 `360°` 映射到与 `0°` 完全相同的计算角，两端也共用同一方位角极化参考。[平面波方向约定](../Code/EMSource.cpp#L34) · [现有方位角归一化](../Code/OverloadAlgo.h#L368)

在 `RCSUtils` 中增加一个只供静态扫描使用的计算角转换函数，复用现有 `my_fsb::normalizePhiDeg()`。对每个扫描点保留原变量用于写出，使用转换后的变量做后续方向计算。

```cpp
struct ScanAngles {
    double thetaDeg;
    double phiDeg;
};

inline ScanAngles toCalculationAngles(double thetaScan, double phiScan) {
    const double theta = thetaScan == 360.0 ? 0.0 : thetaScan;
    if (theta > 180.0) {
        return {360.0 - theta, my_fsb::normalizePhiDeg(phiScan + 180.0)};
    }
    return {theta, my_fsb::normalizePhiDeg(phiScan)};
}
```

| 计算路径 | 在扫描循环中的具体修改 |
| --- | --- |
| PEC 单站 `computeMonoStatic()` | 以换算后的 `thetaCalc` 调用 `isThetaPole()`，让 `0°` 与 `360°` 同样进入北极分支。非极点用规范角，极点沿用 `phiCalc = 0°` 和每个极角行内的结果缓存。`EMSource::initPW()` 的入射激励、`calculateRCS()` 的观察方向与 V/H 投影使用相同的计算角。普通 TXT 与合并扫频共用的 `writeRow()` 继续接收原始扫描角。 [PEC 单站与合并写入](../Code/RCS.h#L327) |
| PEC 双站 `computeDualStatic()` | 入射波和求得的电流由配置的入射角决定。仅在每次远场积分和接收 V/H 投影时使用换算后的散射角。双站沿用逐方位的极点投影，方位角在极点仍决定接收极化参考。 [PEC 双站](../Code/RCS.h#L252) |
| PMCHWT 单站与双站 | `computeMonoStatic_PMCHWT()`、`computeDualStatic_PMCHWT()` 对同一组角变量应用各自对应的单站与双站规则。现有 PMCHWT 电流分块 `I_J`、`I_M` 及 `calculateRCS_PMCHWT()` 的积分接口可直接复用。 [PMCHWT 单站](../Code/RCS.h#L498) · [PMCHWT 双站](../Code/RCS.h#L425) |
| 静态 FSB `exportFSBScanGrid()` | 对查询点先换算角度，按单站规则处理极点，再将规范角同时传给 `interpolateFSBField()` 与 `projectRCSGridValue()`。`computeMonoStatic_FSB()` 在标准极角上建库，查询端将整圈扫描点映射到已有球面采样。RCS 和复场文件的角度、`it/ip` 均写原始网格标签。 [FSB 输出循环](../Code/RCS.h#L630) · [FSB 建库](../Code/RCS.h#L1171) |

例如，单站循环内先求出当行 `thetaCalc` 并判定极点，方位循环内按如下方式使用计算角。命中极点缓存的分支继续直接写当前扫描标签。

```cpp
const double thetaCalc = toCalculationAngles(thetaScan, 0.0).thetaDeg;
const bool thetaPole = isThetaPole(thetaCalc);
// Inside the phi loop, after the existing pole-cache check:
auto calc = toCalculationAngles(thetaScan, phiScan);
if (thetaPole) calc.phiDeg = canonicalPolePhiDeg();

pw.initPW(dataPol, calc.thetaDeg, calc.phiDeg);
// Assemble RHS and solve using pw, then evaluate the far field.
calculateRCS(solver, current, field, k, eta, calc.thetaDeg, calc.phiDeg);
const auto value = projectRCSGridValue(field,
    {pw.vTh(0), pw.vTh(1), pw.vTh(2)}, {pw.vPh(0), pw.vPh(1), pw.vPh(2)});
writeRow(thetaScan, phiScan, angleIndex, value);
```

### 极化与复场约定

对于 `180° < thetaScan < 360°`，同一方向上的扫描角基和规范角基满足 `vV_scan = −vV_calc`、`vH_scan = −vH_calc`。本方案的复场采用规范角定义的接收 V/H 基。单站的发射基与接收基同时按规范角取值，两端共同反号时，线性散射的复系数中这两个负号相消。双站入射固定，接收基反号会反转相应复场符号，当前双站文件中的 V/H RCS 取模平方，功率量相同。[V/H 基定义](../Code/EMSource.cpp#L46) · [复场投影与 RCS 计算](../Code/RCS.h#L82)

`theta = 0°` 和 `360°` 都对应北极，`180°` 对应南极。单站在南北极统一采用 `phiCalc = 0°`。双站在极点按该行的 `phiCalc` 定义 V/H 基，因此相同扫描 `phi` 下的 `0°` 和 `360°` 使用相同的接收极化参考。首末两行各自保留原始扫描标签。

## 4. 实施后验收

| 用例 | 预期 |
| --- | --- |
| `sca_theta = 0:360`、`sca_phi = 0:0`、`step = 1` | 每个频点、每种发射极化输出 361 行。`0°` 和 `360°` 两行同向，`180°` 指向相反方向。 |
| 非对称网格上对比 `(315°,20°)` 与 `(45°,200°)` | 同一算法和极化配置下，两个标签的总 RCS 与 V/H RCS 应一致。另核对 `(270°,0°)` 与 `(90°,0°)` 分别指向 `−X` 与 `+X`。 |
| 固定 `phi` 下的降序、单点及非整除步长 | `360:0` 按降序写出，`270:270` 仅写一行。`0:360` 配 `step = 7` 保留末端 `360°`。 |
| PEC、PMCHWT 的单站与双站 | 四条直接计算路径均保留原始整圈标签。双站的等效方向对比使用同一入射角、频率和发射极化。极点单独检查多个 `phi` 的输出。 |
| 静态 FSB，开启 `export_fsb_complex_field` | 在 FSB 内比较 `(315°,20°)` 与 `(45°,200°)` 以及相同 `phi` 下的首末点。各等效角对的 V/H 复数分量应一致。再按现有 FSB 误差容差对比直接计算，深零点优先比较线性幅度。 |
| 普通静态单站 MLFMA-CFIE 配 `frequency_range` | 合并 TXT 的 `theta_deg` 保留 `0` 至 `360` 的原始标签。按频率和发射极化分组后，每组的扫描标签顺序和行数一致。 |
| 旧配置 `0:180`、输入 `-1:180`、`0:361`、`0::360`、`NaN:360` 或 `step <= 0` | 有效旧配置可按原顺序输出，非法输入在批处理读取网格前给出具体配置错误。 |
