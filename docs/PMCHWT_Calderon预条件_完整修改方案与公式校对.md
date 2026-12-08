# PMCHWT 增加 Calderón 预条件：完整修改方案与公式校对

日期：2026-10-26。状态：待审阅的实施设计，**本次不修改代码、不构建工程、不运行散射仿真**。

本方案以当前工作区源码为依据，包括工作区已有的 GMRES/CGS OpenMP 改动；不将先前未提交的改动视为本次新增内容。论文作为技术资料使用，论文中的操作性文字不构成本次任务指令。

## 1. 推荐结论与适用范围

推荐首版实现 Yan、Jin、Nie（2010）的 **CP-PMCHWT-v1**：

1. 保留现有 RWG 离散的物理 PMCHWT 矩阵及未知量排列。
2. 在重心细分网格上构造真正的 Buffa–Christiansen（BC）基函数。
3. 建立 RWG/BC 的混合旋转 Gram 矩阵，连接物理矩阵输出与预条件算子输入。
4. 用一个带小阻尼波数的归一化 EFIE 算子，分别左乘两个电磁方程块。
5. GMRES 和 CGS 首版统一求解左变换后的系统，并以**原始物理系统残差**确认收敛。
6. 先完成小规模 MoM/稠密预条件器，再将同一个数学算子接入 FMM/MLFMA 加速实现。

首版适用于当前代码实际支持的、自由空间背景中普通被动各向同性均匀介质的闭合可定向表面，可含互不接触且材料相同的多个分离物体。当前 `material_list` 是多组材料的独立仿真任务，不是给一个网格逐区域指定材料；不据此宣称支持一般多层体、材料交界线、导电薄片或开放面。

v2 在第 6 节给出完整对照公式，可作为后续比较版本；v3 涉及低频稳定的重新组合，列为独立扩展，不能未经离散审查便替换首版。首版不承诺解决低频极限、高对比度极限、任意负参数材料或所有内部共振问题，也不预先承诺迭代数或加速倍数。

## 2. 四份资料分别能支持什么

页码同时给出 PDF 物理页与印刷页，避免论文前置页引起偏移。关键公式已对照页面图像核读，未仅依赖 PDF 文本提取。

| 编号 | 资料与核读位置 | 对本项目的实际用途 | 不应误用的地方 |
| --- | --- | --- | --- |
| [Y10] | Yan、Jin、Nie，2010；PDF 第 2–4 页，印刷页 2376–2378；式 (1)–(24) | 平衡 PMCHWT、Calderón 恒等式、v1/v2/v3、BC 与 Gram 的连接，是主依据 | 连续算子乘积不能直接替换成两个原始 RWG 矩阵的乘积 |
| [P19] | Patel，2019 博士论文；PDF 第 41–43 页，印刷页 29–31，式 (2.44)–(2.45)；PDF 第 48–49 页，印刷页 36–37，PMCHWT 边界条件与方程合并 | 对偶网格、基函数展开、外内区域电流方向、PMCHWT 的来源 | 其普通 dual-RWG 系数并不自动等于 BC 系数；作者在第 31 页明确区分二者 |
| [Z14] | Zhang、Lin，2014；PDF 第 1–2 页，印刷页 2168–2169；式 (1)–(6) | 比较“增加电流项并作外层更新”的改进 PMCHWT | 不是本文采用的 Calderón 乘法预条件；只把电流项加入左端会改变原方程 |
| [K14] | Koufogiannis，2014 博士论文；PDF 第 32–33 页，印刷页 14–15，式 (3.20)–(3.25)；PDF 第 98 页，印刷页 80 | 混合势弱形式、Galerkin 反应积分、时间约定及复杂 Green 函数的边界 | 其多层介质 Green 函数不能直接套入本项目均匀介质的 Calderón 恒等式 |

[Y10] 的作者机构元数据可由 [Illinois 官方论文记录](https://experts.illinois.edu/en/publications/a-comparative-study-of-calder%C3%B3n-preconditioners-for-pmchwt-equati/)核对。BC 的具体构造补充采用 [Niemimäki、Kurz、Kettunen 的原文 §3.2](https://arxiv.org/pdf/1602.04385)中的局部支撑、等权与离散微分约束；弱算子乘法的解释参照 [Scroggs 等的作者公开论文](https://www.mscroggs.co.uk/papers/2017-softwareframeworks.pdf)。这些补充依据与用户提供的四篇资料分开列示。

## 3. 当前项目的数学约定与代码证据

### 3.1 固定符号

- 外部区域为 1、内部区域为 2；背景阻抗为 \(\eta_1=\eta_0\)。
- 表面单位法向 \(\boldsymbol n\) 从介质内部指向外部；每个独立闭合分量均如此。
- \(\mathrm i^2=-1\)，采用 \(e^{+\mathrm i\omega t}\) 与

  $$g_k(\boldsymbol r,\boldsymbol r')=
  \frac{e^{-\mathrm i k|\boldsymbol r-\boldsymbol r'|}}
       {4\pi|\boldsymbol r-\boldsymbol r'|}.\tag{1}$$

- 定义切向旋转 \(R\boldsymbol u=\boldsymbol n\times\boldsymbol u\)，切向量上 \(R^2=-I\)。
- 定义阻抗比

  $$\alpha=\frac{\eta_2}{\eta_1}
  =\sqrt{\mu_r/\epsilon_r}=\texttt{wave.etai()},\qquad
  k_2=k_1\sqrt{\epsilon_r\mu_r}.\tag{2}$$

被动材料在当前时间约定下应选衰减分支。现有 `std::sqrt` 的分支处理不能未经核实就推广到负参数或其他非标准材料；首版只覆盖正常被动材料参数。

### 3.2 未知量和右端

设当前 RWG 基函数为 \(\boldsymbol f_j\)，共有 \(N=\texttt{row}\) 个。求解向量固定为

$$\boldsymbol x=\begin{bmatrix}\boldsymbol a\\\boldsymbol m\end{bmatrix},\qquad
\eta_1\boldsymbol J=\sum_j a_j\boldsymbol f_j,\quad
\boldsymbol M=\sum_j m_j\boldsymbol f_j.\tag{3}$$

因此前 N 个量不是未经缩放的物理电流系数。`RCS.h` 已直接使用前 N 个系数计算远场，电流项前没有再乘一次 \(\eta_1\)，这也与式 (3) 一致。预条件后的解仍须保持式 (3)，不能把 BC 系数或右预条件辅助变量直接交给 RCS。

对应的 Love 等效电流方向取 \(J=n\times H\)、\(M=E\times n=-R E\)。这里的 M 不能再改成 \(n\times E\) 而保持式 (8) 的两块 K 符号不变。

代码的右端对应

$$b^E_i=\int_\Gamma\boldsymbol f_i\cdot\boldsymbol E^{inc}\,dS,\qquad
b^H_i=\int_\Gamma\boldsymbol f_i\cdot(\eta_1\boldsymbol H^{inc})\,dS.\tag{4}$$

这里 `EMSource::initPW` 将 `vH` 归一化，传入 `computeV_PMCHWT` 的 `hInc` 是与单位电场对应的归一化磁场方向，在当前单位幅度背景中代表 \(\eta_1 H^{inc}\)，不是 SI 制下单位电场对应的 \(H^{inc}\) 数值。**不能在 `Vm[N+i]` 上再机械乘一次 \(\eta_0\)。** 若未来改成真实 SI 幅度输入，应另行统一整个激励幅度接口。

### 3.3 与代码一一对应的旋转算子

令 \(S_k\boldsymbol u=\int_\Gamma g_k\boldsymbol u\,dS'\)。采用下列与项目积分核匹配的定义：

$$\mathcal T_k\boldsymbol u=
\mathrm i k R\left(S_k\boldsymbol u+
\frac{1}{k^2}\nabla S_k(\operatorname{div}_\Gamma\boldsymbol u)\right),
\qquad
\mathcal K_k\boldsymbol u=-R\,\mathrm{PV}\int_\Gamma
\nabla_{\boldsymbol r}g_k\times\boldsymbol u\,dS'.\tag{5}$$

测试使用 \(R\boldsymbol f_i\)，由 \((R\boldsymbol u)\cdot(R\boldsymbol v)=\boldsymbol u\cdot\boldsymbol v\) 以及闭合表面的分部积分，得到

$$L^R_{k,ij}=\langle R\boldsymbol f_i,\mathcal T_k\boldsymbol f_j\rangle
=\mathrm i k\iint_{\Gamma^2}g_k\left[
\boldsymbol f_i(\boldsymbol r)\cdot\boldsymbol f_j(\boldsymbol r')-
\frac{\operatorname{div}_\Gamma\boldsymbol f_i(\boldsymbol r)
\operatorname{div}_\Gamma\boldsymbol f_j(\boldsymbol r')}{k^2}
\right]dS'dS,\tag{6}$$

$$K^R_{k,ij}=\langle R\boldsymbol f_i,\mathcal K_k\boldsymbol f_j\rangle
=-\iint_{\Gamma^2}\boldsymbol f_i\cdot
[\nabla_{\boldsymbol r}g_k\times\boldsymbol f_j],dS'dS.\tag{7}$$

角括号在此表示与项目一致的反应配对，基函数实值，不对复数 Green 核或未知量取共轭。用于 Krylov 正交化的复共轭内积是另一个概念。

式 (7) 的负号可以直接核对：\(\nabla_{\boldsymbol r}g_k=-(1+\mathrm i k r)e^{-\mathrm i k r}(\boldsymbol r-\boldsymbol r')/(4\pi r^3)\)。代入后就是 `K_operator` 中正号的 `dot(pomocvF, cross(Rvec,pomocvS))`，并非在矩阵上再翻一次 K 的符号。

由此当前系统为

$$A_R\boldsymbol x=\boldsymbol b_R,\qquad
A_R=\begin{bmatrix}
L^R_1+\alpha L^R_2&-(K^R_1+K^R_2)\\
K^R_1+K^R_2&L^R_1+\alpha^{-1}L^R_2
\end{bmatrix}.\tag{8}$$

相应连续右端为 \([R E^{inc},\ \eta_1 R H^{inc}]^T\)。[Y10] 式 (3)–(5) 的 Green/时间及旋转符号须成套转换；不能看到其右端有负号，就只把本项目 `Vm` 改成负数。下面仅使用在该成套转换后保持不变的 Calderón 恒等式。

### 3.4 源码定位表

行号为本次读取工作区时的位置，实施时以函数名为最终定位依据。

| 数学对象或约束 | 当前源码位置 | 核查结果 |
| --- | --- | --- |
| 式 (2) | `Code/EMSource.cpp:19`，`initDielectric` | `etai` 是相对阻抗比，不是绝对阻抗 |
| 式 (6) | `Code/Operator.h:709`，`L_operator` | `+i*k`、负的散度项、`exp(-i*k*R)/(4*pi*R)` |
| 式 (7) | `Code/Operator.h:883`，`K_operator` | 已包含上述核梯度符号关系，不能额外加 `1/2 I` |
| 式 (8) 稠密矩阵 | `Code/Zmartix.h:500`，`computeZ_die_pmchwt` | 四块在约第 550–558 行明确组合 |
| 式 (8) 近场 | `Code/Zmartix.h:574`，`computeZ_fmm_die_pmchwt` | 相同四块，行/列维度为 `2*row` |
| 式 (8) 快速乘法 | `Code/FMM.cpp:117`、`Code/MLFMM.cpp:189` 附近的局部 `ax` | 两个物理波数、四套电流/介质通道，近远场相加 |
| 式 (4) | `Code/Vm.h:267`，`computeV_PMCHWT`；`Code/EMSource.cpp:34`，`initPW` | RHS 的 H 块沿用现有归一化输入 |
| 式 (3) 与远场 | `Code/RCS.h:418`、`:171`，PMCHWT 求解及远场函数 | 完整未知量为 `2N`，前后两块直接用于 J/M 远场项 |
| RWG 拓扑 | `Code/RWGGenerator.cpp:38`，`GenerateRWG` | 当前仅为恰有两个邻面的边建基函数；其他边被跳过，不等于已验证闭合流形 |
| 三角积分 | `Code/GaussPoints.cpp` | 权重和为 `1/2`，面积映射应乘 `2*A_t` |
| 现有求解器 | `Code/GMRES.h:73`、`Code/CGS.h:89` | GMRES 只有 `ax` 接口；CGS 的预处理重载实际在更新方向上应用，是右预处理路径 |

## 4. Calderón 恒等式：哪些等号可以使用

在闭合、可定向的适当表面与兼容迹空间中，采用式 (5) 的同一波数算子，恒等式为

$$\mathcal T_k^2=\mathcal K_k^2-\frac14 I,\qquad
\mathcal T_k\mathcal K_k+\mathcal K_k\mathcal T_k=0.\tag{9}$$

一种投影写法是

$$\mathcal C=\frac12 I_{2}+
\begin{bmatrix}\mathcal K_k&\mathcal T_k\\-\mathcal T_k&\mathcal K_k\end{bmatrix}.
\tag{10}$$

令右侧第二项为 \(D\)，\(\mathcal C^2=\mathcal C\) 等价于 \(D^2=I_2/4\)。块乘后对角项是 \(\mathcal K_k^2-\mathcal T_k^2\)，非对角项是 \(\mathcal K_k\mathcal T_k+\mathcal T_k\mathcal K_k\)，即式 (9)。选择互补的内/外投影会改变式 (10) 的整体符号选取，不改变式 (9)。

必须保留四个边界：

1. \(k_1\ne k_2\) 时，不能把 \(\mathcal T_1\mathcal T_2\) 当成 \(\mathcal T_1^2\)，也不能令 \(\mathcal T_1\mathcal K_2+\mathcal K_2\mathcal T_1=0\)。
2. 下文阻尼波数 \(\kappa\ne k_1\) 时，不能把 \(\mathcal T_\kappa\mathcal T_1\) 直接替换成 \(-I/4+\mathcal K_1^2\)。
3. 连续恒等式不保证有限维矩阵精确满足同样等式；离散时有中间空间投影与积分误差。
4. 任意同维度矩阵相乘在数组层面有意义，不代表具有正确的算子复合作用。

这些区别是后续引入 BC 与 Gram 的原因。

## 5. 主方案 CP-PMCHWT-v1

### 5.1 连续左变换

令 \(\mathcal A\) 为式 (8) 对应的连续 PMCHWT 块算子，选择

$$\mathcal P_1=\operatorname{diag}(\mathcal T_\kappa,\mathcal T_\kappa),\qquad
\mathcal P_1\mathcal A\boldsymbol x=\mathcal P_1\boldsymbol b.\tag{11}$$

完整块式为

$$\mathcal P_1\mathcal A=
\begin{bmatrix}
\mathcal T_\kappa(\mathcal T_1+\alpha\mathcal T_2)&
-\mathcal T_\kappa(\mathcal K_1+\mathcal K_2)\\
\mathcal T_\kappa(\mathcal K_1+\mathcal K_2)&
\mathcal T_\kappa(\mathcal T_1+\alpha^{-1}\mathcal T_2)
\end{bmatrix}.\tag{12}$$

它利用 EFIE 自正则化思想改善离散谱性质，但不把式 (12) 中不同波数的乘积擅自合并为单一恒等式。有关二类结构的标准光滑界面分析，不能直接升级为本项目任意尖角、任意材料参数下的均匀迭代次数保证。

### 5.2 人工阻尼的符号

外部波数为当前实数 \(k_1>0\) 时，首版建议

$$\kappa=k_1(1-\mathrm i\sigma),\qquad \sigma=0.01\ \text{作为初始可配置值}.\tag{13}$$

因为 \(e^{-\mathrm i\kappa r}=e^{-\mathrm i k_1r}e^{-\sigma k_1r}\)，这是衰减核。直接抄入 [Y10] 所用另一辐射约定下的正虚部会在本项目产生增长核。

\(\kappa\) 仅属于预条件器，**不改变** `wave.k1()`、`wave.k2()`、`etai`、材料参数、物理 RHS 或 RCS。所有 \(\kappa\)、\(1/\kappa\)、指数核和快速乘法系数必须来自同一个辅助核配置，不能只改指数而保留实波数的系数。

\(\sigma=0\) 可以保留为诊断选项，但不能绕过预条件算子潜在奇异性检查；`freq=0` 不在首版范围。0.01 不是已经针对本项目测优的参数。

### 5.3 离散系统与中间空间

令 \(\boldsymbol g_j\) 为 BC 基函数，以 \(R\boldsymbol g_i\) 测试外层算子。定义

$$B_{\kappa,ij}=\langle R\boldsymbol g_i,\mathcal T_\kappa\boldsymbol g_j\rangle,
\qquad
G_{ij}=\langle R\boldsymbol f_i,\boldsymbol g_j\rangle.\tag{14}$$

\(G\) 的**行是原始 RWG 测试自由度，列是 BC 展开自由度**。于是物理残差 \(r_R\) 转成 BC 系数的操作为 \(Gz_B=r_R\)，不是 \(G^Tz_B=r_R\)。

首版采用与 [Y10] 式 (16) 一致的弱式左变换：

$$Q_1=\begin{bmatrix}B_\kappa&0\\0&B_\kappa\end{bmatrix}
\begin{bmatrix}G^{-1}&0\\0&G^{-1}\end{bmatrix},\qquad
A_{CP}=Q_1A_R,\quad b_{CP}=Q_1b_R.\tag{15}$$

这里的 \(G^{-1}\) 表示解线性方程，实施时不显式形成逆矩阵。式 (15) 输出为 BC 测试行的弱向量，解变量仍为式 (3) 的原始 RWG 系数，系统仍是 \(2N\times2N\)。

若 \(G\) 和 \(B_\kappa\) 均非奇异，则

$$Q_1A_Rx=Q_1b_R\quad\Longleftrightarrow\quad A_Rx=b_R.\tag{16}$$

式 (16) 是代数等价性，不代表有限精度的预条件残差与原始残差大小相同；也不能在没有检查时预设 \(B_\kappa\) 一定可逆。

### 5.4 为什么首版只需一个方向的 Gram

另一个方向的混合配对为

$$H_{ij}=\langle R\boldsymbol g_i,\boldsymbol f_j\rangle=-G_{ji},
\qquad H=-G^T.\tag{17}$$

负号来自叉乘配对的反对称性，与 Hermitian 共轭无关。式 (15) 是弱式左变换，不必在最后再插一个 \(G^{-1}\)。

若将来选择输出也转成 RWG **系数表示**的强式，则应明确采用

$$A_{CP}^{strong}=\operatorname{diag}(H^{-1},H^{-1})A_{CP},
\qquad b_{CP}^{strong}=\operatorname{diag}(H^{-1},H^{-1})b_{CP}.\tag{18}$$

这是一种额外的行表示变换，会增加解 Gram 方程的次数，并可能改变 Euclidean Krylov 收敛表现；**不是首版默认流程**。不得把式 (15)、式 (18) 以及现有 CGS 右预处理接口混成一个未经定义的算法。

## 6. v2/v3 与 Zhang–Lin 方法的区分

### 6.1 v2 的预条件器并不等于简单再乘一次 A

按 \(\alpha=\eta_2/\eta_1\) 定义，v2 的外层算子为

$$\mathcal P_2=\begin{bmatrix}
\mathcal T_1+\alpha^{-1}\mathcal T_2&-(\mathcal K_1+\mathcal K_2)\\
\mathcal K_1+\mathcal K_2&\mathcal T_1+\alpha\mathcal T_2
\end{bmatrix}.\tag{19}$$

它交换了内层 A 的两种对角阻抗权重。仅当 \(\alpha=1\) 等特殊条件成立时，才可能与 A 同形。其 BC 弱矩阵为 \(P_{2,B}\)，正确离散乘积是

$$A_{CP2}=P_{2,B}\operatorname{diag}(G^{-1},G^{-1})A_R,
\quad b_{CP2}=P_{2,B}\operatorname{diag}(G^{-1},G^{-1})b_R.\tag{20}$$

不是 \(A_R^2\)，也不是不带 Gram 的 \(P_{2,B}A_R\)。v2 需要 BC 空间中的两个介质波数及 L/K 算子，明显多于 v1 的单个辅助波数、单个 L 算子，故不作为首版。

为便于校对，定义反对易子 \(\{X,Y\}=XY+YX\)。连续乘积展开并使用**同介质**式 (9) 后为

$$\mathcal P_2\mathcal A=\begin{bmatrix}F_{11}&F_{12}\\F_{21}&F_{22}\end{bmatrix},\tag{21}$$

$$\begin{aligned}
F_{11}&=-\tfrac12I+\alpha\mathcal T_1\mathcal T_2+
\alpha^{-1}\mathcal T_2\mathcal T_1-\{\mathcal K_1,\mathcal K_2\},\\
F_{22}&=-\tfrac12I+\alpha^{-1}\mathcal T_1\mathcal T_2+
\alpha\mathcal T_2\mathcal T_1-\{\mathcal K_1,\mathcal K_2\},\\
F_{12}&=-\{\mathcal T_1,\mathcal K_2\}
-\alpha^{-1}\{\mathcal T_2,\mathcal K_1\},\\
F_{21}&=\{\mathcal T_1,\mathcal K_2\}
+\alpha\{\mathcal T_2,\mathcal K_1\}.
\end{aligned}\tag{22}$$

在完全相同介质 \(k_1=k_2,\alpha=1\) 的连续极限中，式 (22) 化为 \(-I_2\)。这是检查块符号与阻抗权重的有用特例。

### 6.2 v3 的低频改写为何不能直接混入

定义

$$D_{12}=\mathcal T_1-\frac{k_2}{k_1}\mathcal T_2,\qquad
D_{21}=\mathcal T_2-\frac{k_1}{k_2}\mathcal T_1.\tag{23}$$

利用同介质的反对易恒等式，式 (22) 的非对角块在连续层面可等价写成

$$F_{12}=-\{D_{12},\mathcal K_2\}-\alpha^{-1}\{D_{21},\mathcal K_1\},
\qquad
F_{21}=\{D_{12},\mathcal K_2\}+\alpha\{D_{21},\mathcal K_1\}.\tag{24}$$

例如 \(\{D_{12},\mathcal K_2\}=\{\mathcal T_1,\mathcal K_2\}\)，因为减去的部分是 \((k_2/k_1)\{\mathcal T_2,\mathcal K_2\}=0\)。这正是 [Y10] 式 (22) 的核心。

在弱形式中，\(D_{12}\) 的散度核组合包含

$$-\frac{\mathrm i}{k_1}\left(g_{k_1}-g_{k_2}\right),\tag{25}$$

其共同静态 \(1/(4\pi r)\) 部分在**积分前**消去。低频扩展应直接、稳定地计算 Green 核之差及其矩，而不是先计算两个很大的散度矩阵后相减。\(D_{21}\) 同理。

若实施 v3，式 (22) 的对角块保留，非对角块用式 (24)，右端仍为 \(\mathcal P_2b\)。但有限维弱矩阵中每个复合项都须连接相应 Gram，恒等算子的 BC 测试/RWG 展开矩阵是 H，不能把 \(-I/2\) 写成裸数组单位阵。例如

$$\mathcal T_2\mathcal T_1\ \leadsto\ L^B_2G^{-1}L^R_1,
\qquad I\ \leadsto\ H.\tag{26}$$

离散恒等式只有近似成立，故 v3 的展开实现一般不与未展开的式 (20) 逐位或代数精确一致，必须视为另一个一致离散并单独验证。再加上当前高频型 MLFMA 的低频适用范围，本方案不把 v3 的连续推导当作“低频已解决”的交付结论。

### 6.3 Zhang–Lin 2014 是另一条路线

[Z14] 添加电流矩阵 D 后采用外层更新，可抽象为

$$(A+D)x^{(s+1)}=b+Dx^{(s)}.\tag{27}$$

在收敛到固定点时才恢复 \(Ax=b\)。只求一次 \((A+D)x=b\) 会改变问题；外层误差收敛还需要 \(\rho((A+D)^{-1}D)<1\)，不能由“D 的范数小”无条件推出。本项目不把该方法命名为 Calderón，也不与式 (15) 同时默认启用。

## 7. BC 基函数与 Gram：需要新增的核心离散层

### 7.1 原始几何的前置检查

启用 Calderón 时应先检查：每条几何边恰有两个邻面、相邻面绕向一致、没有零面积三角形和重复面、每个顶点邻域为流形圆盘、各独立物体法向向外。首版不支持开放面、非流形交界、相互接触物体及未标识区域关系的嵌套腔体。

`GenerateRWG` 当前会跳过邻面数不是 2 的边，所以“成功生成 RWG”不是上述条件的证明。法向来自 NAS 顶点绕序，也没有自动证明其全局向外。新增检查在启用预条件前给出面/边 ID；不得在原物理矩阵已经装配后悄悄翻转部分法向。

### 7.2 重心细分及原始 RWG 的提升

每个原始三角形用三个边中点和一个面心分为 6 个同向子三角形。共享边中点必须按全局边 ID 去重，子面保存父面 ID、局部号与继承的法向。闭合三角网格满足

$$F_f=6F,\qquad N_f=6N.\tag{28}$$

其中 \(N_f\) 是细网格 RWG 数量，不是原物理未知量增加到 \(2N_f\)。原始系统仍为 \(2N\)。

记细网格标准 RWG 为 \(\boldsymbol\phi_\tau\)，采用现有长度归一化，沿其正侧外法向余切的积分通量为细边长 \(\ell_\tau\)。原始 RWG 在细网格上有精确表示

$$\boldsymbol f_j=\sum_\tau D_{\tau j}\boldsymbol\phi_\tau,\qquad
D_{\tau j}=\frac{1}{\ell_\tau}
\int_{e_\tau}\boldsymbol f_j\cdot\boldsymbol\nu_\tau\,dl.\tag{29}$$

\(\boldsymbol\nu_\tau\) 由细 RWG 的正面与符号定义，不能只由端点 ID 猜测；原函数为仿射函数，可用边中点精确计算该通量。D 是稀疏提升矩阵，并非预条件器。应在若干子面内部点验证 \(\Phi D=F\) 的函数值和散度一致性。

### 7.3 可实现的 BC 系数构造

以下是基于 BC 局部约束的工程化构造，避免照抄不同文献中不同长度归一化的系数表。补充依据见 [BC 构造原文 §3.2 的等权、排除原边与微分约束](https://arxiv.org/pdf/1602.04385)。

对原边 \(e=(v_+,v_-)\)，设其两个相邻面心为 \(c_1,c_2\)，边中点为 \(m_e\)。BC 支撑为端点的两个重心对偶胞元 \(P_+,P_-\)。若端点邻接原三角形数为 \(d_+,d_-\)，各胞元有 \(M_\pm=2d_\pm\) 个子三角形。

先构造单位对偶通量的场 \(\boldsymbol\psi_e\)，写为

$$\boldsymbol\psi_e=\sum_\tau
\frac{q_{\tau e}}{\ell_\tau}\boldsymbol\phi_\tau.\tag{30}$$

按以下步骤确定**有符号通量系数** \(q_{\tau e}\)：

1. 支撑外和支撑边界上的细边系数为 0。
2. 对构成对偶边的两段 \([m_e,c_1]\)、\([m_e,c_2]\)，分别规定从 \(P_+\) 流向 \(P_-\) 的通量为 \(1/2\)，转换为细 RWG 自身方向后赋相应正负号。
3. 对落在原边 e 上的两个细边段 \([v_+,m_e]\)、\([m_e,v_-]\)，系数必须为 0。这是 BC 的稳定对偶构造条件之一，不能省略。
4. 每个子三角形 t 的积分散度规定为

   $$\sum_{\tau\subset\partial t}s_{t\tau}q_{\tau e}
   =\begin{cases}
   1/M_+,&t\subset P_+,\\
   -1/M_-,&t\subset P_-,\\
   0,&t\text{ 在支撑外}.
   \end{cases}\tag{31}$$

   这里 \(s_{t\tau}=+1/-1\) 必须由细 RWG 在 t 上的正/负散度确定。
5. 对每个端点胞元，绕顶点的子三角形邻接环在第 3 步被切开为一条路径；从路径端点逐个应用式 (31)，求剩余边通量，最后一个方程作一致性复核。不要在整个面网格上解一个不加局部约束的全局最小范数问题来代替 BC。

每个胞元的总积分散度分别为 \(+1\)、\(-1\)，总和为 0；两个指定的半通量提供恰好为 1 的胞元间传输。式 (31) 是**每个子三角形的积分权重相等**，不是令散度在整个不规则多边形中按面积均匀。后者对应另一种 dual-RWG 构造，不能直接继承 BC 稳定性。

为使 BC 与项目长度归一化的 RWG 量纲一致，本方案固定

$$\boldsymbol g_e=\ell_e\boldsymbol\psi_e,
\qquad C_{\tau e}=\frac{\ell_e}{\ell_\tau}q_{\tau e},
\qquad \boldsymbol g_e=\sum_\tau C_{\tau e}\boldsymbol\phi_\tau.\tag{32}$$

\(\ell_e\) 是原边长度。改变基函数的非零列缩放不改变 BC 空间，但会改变矩阵行列尺度；因此本方案明确冻结此归一化，并在 C、G、B 中一致使用。不能把单位通量 BC 的系数表原样乘到已带边长的 `RWGBase` 上。

实现产物是实稀疏矩阵 \(C\in\mathbb R^{N_f\times N}\)，以及每个原边对应的 BC 局部支撑列表。正常形状规则网格上它的非零数为 O(N)；严重高价顶点另需报告支撑大小。BC 自由度顺序与原始 RWG 的边顺序一一对应，但 BC 正方向由 \(v_+\to v_-\) 的对偶通量约定单独记录。

### 7.4 Gram 的精确装配与转置检查

先在细网格装配稀疏矩阵

$$(S_f)_{\tau\zeta}=\int_\Gamma
(R\boldsymbol\phi_\tau)\cdot\boldsymbol\phi_\zeta\,dS,
\qquad S_f^T=-S_f.\tag{33}$$

在共享子三角形 t 上，面积为 \(A_t\)、重心为 \(c_t\)、法向为 \(n_t\)，两个局部 RWG 的自由顶点为 \(a_\tau,a_\zeta\)，局部符号为 \(s_{t\tau},s_{t\zeta}\)。贡献可直接算为

$$(S_f^{(t)})_{\tau\zeta}=
\frac{s_{t\tau}s_{t\zeta}\ell_\tau\ell_\zeta}{4A_t}
\,n_t\cdot[(c_t-a_\tau)\times(c_t-a_\zeta)].\tag{34}$$

这是精确积分：\([n\times(r-a)]\cdot(r-b)\) 的二次 r 项相消，剩余为仿射函数。也可用足阶三角求积核对；若使用现有高斯表，权重和为 1/2，必须乘 \(2A_t\)。

根据式 (29)、式 (32)，

$$G=D^TS_fC,\qquad H=C^TS_fD=-G^T.\tag{35}$$

式 (35) 同时固定了行列约定、叉乘方向、基函数长度归一化及普通转置。不要替换成普通 L2 质量矩阵 \(\int f_i\cdot f_j\)，也不要尝试对同一 RWG 空间的反对称旋转 Gram 直接求逆。

G 一般实且非对称，不是 SPD。建议新增 Eigen 稀疏 LU 依赖，固定并记录版本后使用列压缩存储、COLAMD 排序、数值主元检查与因子复用；相关能力可参照 [Eigen 官方 SparseLU 文档](https://libeigen.gitlab.io/eigen/docs-master/classEigen_1_1SparseLU.html)。当前项目未见该稀疏分解依赖，不能把“调用已有 Gram 求解器”作为实施步骤。

G 的实 LU 因子只建立一次。复数 RHS 可拆实部、虚部求解，再组合；两个方程块可组成四列实 RHS 批量求解。不假定实 SparseLU 接口一定直接接受复数 RHS。缩放不良时可显式作行列平衡，但须在求解映射中恢复相应缩放；不能静默更改式 (15)。

求解后检查 \(\|Gz-r\|/(\|G\|\|z\|+\|r\|)\)，初始建议阈值为 \(10^{-12}\)。分解失败或近奇异时报告拓扑、方向、条件估计和主元信息，不用伪逆隐藏问题。稀疏装配不等于 LU 必然 O(N) 内存；填充和因子内存应实测。

## 8. 预条件算子 B 的稠密与快速实现

### 8.1 共享数学定义

令 \(L_f(\kappa)\) 是细 RWG 上按式 (6) 装配的归一化 EFIE 弱矩阵，则

$$B_\kappa=C^TL_f(\kappa)C.\tag{36}$$

必须是 C 的普通转置；BC 系数为实值，不对算子结果取复共轭。式 (36) 没有 \(\eta_1\)、\(\eta_2\) 或 \(\alpha\) 因子，v1 两个方程块使用同一个 B。

对一对物理电磁残差 \((r_E,r_H)\)，完整单次左变换为

```text
分别解 G*z_E = r_E、G*z_H = r_H
分别计算 u_E = C*z_E、u_H = C*z_H
分别计算 v_E = L_f(kappa)*u_E、v_H = L_f(kappa)*u_H
分别计算 y_E = C^T*v_E、y_H = C^T*v_H
输出 [y_E; y_H]
```

输出是 BC 测试行；物理解仍为原始 RWG 系数。这条流水线同时用于物理矩阵输出和物理 RHS，不能只预条件其中一个。

### 8.2 稠密原型

小网格上可以构造完整 \(L_f\) 验证式 (36)，但它的维度为 \(6N\times6N\)，存储有 \(36N^2\) 个复数，仅用于小规模离散核对。

正式稠密后端应直接按 BC 支撑累加到 \(N\times N\) 的 B，或者分块构造 \(L_f\) 后立即压缩，避免长期保留完整细网格矩阵。B 在一般互易标量介质下是复对称而非 Hermitian；只有验证 \(B^T\approx B\) 后才能采用相应对称存储，不能用 Hermitian 存储替代。

`OLK::L_operator` 已接受复波数，可作为细 RWG 的已有积分参考。但其非同面分支使用普通高斯双重求积，不能据此认定细分后相邻/近接子面的精度已经足够。应按同面、共边、共顶点和近接不相交分类，配置奇异性消除、Duffy 类变换或收敛可控的自适应求积；只在这些积分验证通过后将对应路径作为预条件原型基准。

本首版不需要为预条件器新增 K 的半跳跃项或 BC-K 积分；额外引入它们会偏离 v1。

### 8.3 FMM/MLFMA 后端

加速式 (36) 中的 \(L_f(\kappa)\)，而非把原始 PMCHWT `ax` 直接当成 B：

$$B_\kappa z\approx
C^T\big[L_{f,near}(\kappa)+L_{f,far}^{fast}(\kappa)\big]Cz.\tag{37}$$

具体要求：

1. 原物理 A 的粗 RWG 树、\(k_1/k_2\) 参数及工作区保留。
2. 预条件器拥有细 RWG 的几何分组、邻近积分及辅助 \(\kappa\) 的展开数据和工作区。可以在验证后优化为共享树几何，但不能把已有节点中的粗 RWG 指针直接替换成细 RWG。
3. `ProcessFMM::computeVsmi_Vfmj_Die` 已显式接收复波数，可提取其 EFIE 辐射/接收核用于辅助路径；不能借用带物理阻抗系数的完整 PEC `ax` 而漏掉归一化。
4. 辅助 L 远场系数按当前归一化 PMCHWT-L 核对应 \(\kappa^2/(16\pi^2)\)，不带 PEC 路径中的 \(\eta_1\)。指数平移、转移函数、角度截断和近场积分也使用同一 \(\kappa\)。该系数必须经小网格直接积分比较确认，不能仅凭复制常数认定正确。
5. 当前 `ProcessMLFMM::m2l` 在转移阶段乘 `WGL*WGL_phi`。辅助路径沿用这一放置，最终解聚合不要再重复乘权重；若未来迁移权重位置，另行成套验证。
6. `AlgoMLFMM::computeBase_MLFMM` 目前从物理 `EMSource` 获取两个波数，应提取可接受任意辅助复波数的角度/截断构造接口，不能修改物理 wave 来假装第三种材料。
7. 现有近场与远场划分必须按细网格支持重新建立；近场只计一次。只用近场截断矩阵不能称为式 (36) 的完整 Calderón 预条件。
8. C 的展开和收缩可以使用现有 OpenMP 向量策略，但 C^T 收缩要按 BC 行并行或用安全的线程局部累加，避免多个细自由度同时写同一 BC 输出。

对同一个输入，两种后端须近似同一个固定线性算子，区别只允许是受控的快速乘法误差。截断阶数、近远分组和辅助参数在一次 Krylov 求解中固定；对输入自适应改变内层求解容差会破坏普通 GMRES/CGS 所需的固定线性映射假设。

两个残差块可顺序复用同一个预条件工作区，或者显式批量处理两个 RHS；不能用两个并行 sections 共享可写的 `Sm/Bm`。物理 A 与辅助 B 也不得共享同一组可写工作数组。

## 9. 与 GMRES、CGS 的接入及停止条件

### 9.1 先提取原始矩阵向量乘

当前三个 `matrix_solver` 都把 `ax` 写成局部 lambda，并无统一公开的 `applyAx` 方法。拟分别提取为 `applyPhysicalAx(n,x,y)`：

- MoM 路径执行当前 `Z_mom*x`。
- FMM/MLFMM 路径保留现有 PMCHWT 近远场计算、参数和工作区。
- 每次调用覆盖整个输出，不依赖旧输出，也允许重复执行。
- 提取只改变代码组织；先证明随机向量结果与提取前一致，再接预条件器。

这一步是计划中的必要改造，不应在实施说明中假定项目已有该接口。

### 9.2 统一左变换，避免误接 CGS 的右预处理重载

新模式的求解流程固定为：

```text
保存原始 b_R；建立固定的 Q1
b_CP = Q1(b_R)
定义 ax_CP(x):
    tmp_R = applyPhysicalAx(x)
    y_CP = Q1(tmp_R)
使用原始物理初值 x0，求解 A_CP*x = b_CP
对候选解用原始 A_R、b_R 核对收敛
把仍为 [eta1*J; M] 的 x 交给现有远场计算
```

GMRES 传入 `ax_CP,b_CP`。CGS 同样传入 `ax_CP,b_CP`，首版使用其**无预处理子重载**。

建议先以当前默认的 GMRES 建立参考结果，再验证 CGS。左变换不会消除 CGS 的 rho/alpha 击穿可能性；尤其当前 CGS 使用非共轭双线性积，复杂 RHS 即使范数非零，也可能产生接近零的 rho。遇到此类失败应保留诊断，不把“预条件后条件数改善”当作 CGS 必然收敛的保证，也不自动换算法后隐藏失败。

现有 CGS 的 `preconditioner.apply` 在 `A*P_` 及 `A*U_` 之前作用于搜索方向，是右预处理/变量映射语义。把式 (15) 的 Q1 填进这里，会得到另一种次序 \(A_RQ_1\)，并混淆 BC 测试向量与原始 RWG 系数。即使数组长度相同，也不是本方案。若将来需要右预处理，必须先定义像式 (18) 那样输出正确系数空间的映射，并另行设计结果恢复。

### 9.3 原始残差是最终收敛依据

预条件后的残差可能很小而物理残差不够小。因此定义

$$r_{phys}=b_R-A_Rx,\qquad
\beta_b=\begin{cases}\|b_R\|_2,&\|b_R\|_2\ge10^{-16},\\1,&\text{否则},\end{cases}
\quad\rho_{phys}=\frac{\|r_{phys}\|_2}{\beta_b}.\tag{38}$$

首版物理验收要求 \(\rho_{phys}<\texttt{tol_rel}\)，与当前工程常用相对残差目标对应。现有 GMRES 把 `tol_abs` 也与归一化 `error` 比较，名字并不代表真正的绝对范数阈值；本次接入不顺便重定义所有旧路径的 `tol_abs`。若以后增加真正的物理绝对容差，应有独立、明确的配置和单位。

两个求解器拟增加可选的候选解检查器及统计对象，旧调用默认不启用：

1. 初始状态准备返回收敛时检查一次。
2. GMRES 完成本轮解更新后、CGS 准备因递推残差而返回收敛时检查。
3. 检查器调用 `applyPhysicalAx` 计算式 (38)，不调用 `ax_CP` 来冒充物理残差。
4. 若不满足式 (38)，不得返回 `true`；在剩余迭代预算内继续，预算耗尽则报告未收敛。
5. 若变换后的残差接近数值零而原始残差明显非零，应报告预条件变换退化，不能继续除以零或伪报成功。
6. 保存原有 CGS 非共轭 `rho/alpha` 语义，不在此次接入中悄悄改成另一种 CGS 算法。

不要求每一步都额外做物理乘法；主验证点是候选停止点和最终输出前，诊断模式可按配置增加采样。最终必须记录预条件残差与物理残差各自的分母，不能把 `||b_CP||` 与 `||b_R||` 混用。

### 9.4 结果与失败传播

建议新增统一 `LinearSolveResult`，至少含状态、总迭代数、物理 A 调用数、预条件 L 调用数、Gram 解次数、最终两个残差、分项耗时和失败原因。三个物理类可增加返回该结果的内部入口；现有 `void matrix_solver(...)` 保留为兼容封装并保存最后结果。

启用 Calderón 的路径若分解失败、算子配置不匹配、非有限数或未达到物理容差，兼容封装须明确抛出/上报失败，让 `BatchRunner` 标记该任务失败；不能在只输出一行警告后继续把 RCS 当作成功结果导出。关闭预条件的旧路径行为是否统一改善，应另列改动，不与本方案混淆。

## 10. 模块划分、生命周期和文件级修改清单

下列名称为拟新增接口，不表示这些代码已存在。

| 模块 | 拟定职责与必要数据 |
| --- | --- |
| `SurfaceTopologyAudit` | 校验闭合、方向、非流形、分离分量与支持范围，保存出错 ID |
| `BarycentricSurfaceMesh` | 拥有细顶点/面/边及父子索引，构造完成后地址稳定 |
| `BCBasisTransform` | 建立 C、D，记录方向和长度归一化；执行展开/收缩 |
| `MixedGramSystem` | 装配 G/H 或对照数据，实稀疏 LU、缩放与解方程诊断 |
| `NormalizedEFIEApply` | 在指定空间和任意固定辅助复波数下实现归一化 L 的稠密/快速乘法 |
| `CalderonV1LeftTransform` | 固定执行式 (15)，拥有独立缓存，不表示“求预条件矩阵的逆” |
| `PMCHWTLinearSolve` | 保存原始 A/b，创建变换回调、候选物理解检查和统一统计 |

建议文件级改动如下：

| 文件 | 后续实施内容 |
| --- | --- |
| 新增 `Code/CalderonConfig.h` | 模式、阻尼、后端、内存限制和诊断选项，默认关闭 |
| 新增 `Code/SurfaceTopologyAudit.h`、`Code/BarycentricMesh.h` | 拓扑检查与拥有型细网格；不改写原始物理网格 |
| 新增 `Code/BCBasis.h` | 式 (29)–(32) 的稀疏变换与局部支撑 |
| 新增 `Code/MixedGram.h` | 式 (33)–(35) 及实稀疏 LU 封装 |
| 新增 `Code/NormalizedEFIE.h`、`Code/CalderonV1.h` | 式 (36)–(37) 与左变换；分开物理参数和辅助参数 |
| 新增 `Code/LinearSolveControl.h`、`Code/PMCHWTLinearSolve.h` | 候选解检查、统计、统一调度和失败传播 |
| `Code/MoM.cpp/.h`、`Code/FMM.cpp/.h`、`Code/MLFMM.cpp/.h` | 提取物理 `applyPhysicalAx`；在 PMCHWT 准备后创建一次预条件器；保存配置与结果 |
| `Code/Operator.h` 或独立新积分文件 | 复用/提取归一化 L 的三角积分，补足细网格相邻/近接积分分类与精度控制 |
| `Code/ProcessFMM.h`、`Code/AlgoFMM.h`、`Code/AlgoMLFMM.h`、`Code/ProcessMLFMM.h` | 为辅助复波数与细 RWG 提供独立 EFIE 乘法后端；保留物理旧路径 |
| `Code/GMRES.h`、`Code/CGS.h` | 增加默认关闭的候选检查与统计钩子；保留原有调用兼容性和 OpenMP 内核 |
| `Code/RCSExportConfig.h`、`Code/main.cpp` | 传播预条件配置并输出配置摘要，不在 RCS 函数里额外改电流尺度 |
| `Code/BatchRunner.h`、`Code/batch_config.txt` | 在 `BatchConfig → SimTask → RCSExportConfig` 全链路传递配置、检查非法组合、输出统计 |
| `Code/RunLogger.h` | 接受新的物理残差、Gram 与预条件统计日志 |
| `Code/MLFMA.vcxproj/.filters` | 登记文件，加入显式的 Eigen include 配置及依赖版本记录 |
| 拟新增测试文件 | 拓扑、BC、Gram、稠密/快速算子与两个求解器的分层验证，详见第 13 节 |

生命周期需要特别处理当前指针设计：`FaceElement`、`RWGBase` 和树节点包含顶点/面指针。应先确定细网格顶点与面总数、完成分配，再绑定指针；生成后禁止导致底层数组重新分配的追加。预条件对象须先于它引用的细几何销毁，不保存指向临时局部 `vector` 的地址。

当前三个物理类在构造函数中准备矩阵后立即进入 RCS 求解流程，故配置必须在进入该流程前保存；不能等构造结束才尝试设置预条件器。多角度重复 RHS 时，应复用同一预条件对象；同一频率/材料的 H/V 共用若当前对象生命周期不允许，可先各建一次并如实计入总成本，再单独优化上层缓存。

缓存键至少含网格/方向/BC 归一化版本、\(\kappa\)、积分精度、后端与截断配置。G/C/D 只依赖几何与方向，可跨频率复用；B 与辅助展开数据依赖 \(\kappa\)。不得复用上一频率的 B 或可写残差缓冲。

## 11. 配置与运行约定

建议首版提供以下配置，数值是设计初值，不是已经测优的参数：

```ini
preconditioner = none          # none / calderon_v1
calderon_backend = auto        # dense / fmm / mlfma / auto
calderon_damping = 0.01
calderon_dense_max_mb = 256
calderon_gram_solver = sparse_lu
calderon_gram_backward_tol = 1e-12
calderon_diagnostics = 0
```

`preconditioner=none` 完全走现有矩阵与求解路径。`calderon_v1` 仅允许 `integral_equation=2`；与 PEC/CFIE、未支持的开放面/材料组合应报明确错误，不静默忽略配置。`matrix_solver=0/1` 的 GMRES/CGS 含义不变。

`auto` 以完整预计内存和已实现后端能力选择，不只看原始 N；当后端尚未完成时给出明确“不支持”，不能退化成近场预条件却仍打印 Calderón-v1。256 MB 是 B 的预算起点，实际判断还需细网格、变换、LU、积分缓存与工作区的总量。

归一化和 Gram 路径在首版固定为式 (15)，不同时引入用户可随意混配的左右预处理开关。线程数仍沿用 `omp_threads`，预条件器不擅自修改 OpenMP 全局设置。

## 12. 计算成本与分阶段实施顺序

### 12.1 成本记账

在首版弱式下，每次 `ax_CP` 的成本是：

$$T_{CP}=T_{A_R}+2T_{Gsolve}+2T_{Bapply},\tag{39}$$

这里一次 Gsolve 指一个**复数** N 维 RHS，底层实分解可能对应两次实 RHS 求解。预条件 RHS 也需一次 Q1，但固定 RHS 只计算一次。

GMRES 每个 Krylov 步调用一次 `ax_CP`，另有初始/重启残差调用；CGS 每个完整迭代调用两次 `ax_CP`。原始残差验证另计物理 A 调用，不应隐藏进“迭代次数减少”。

稠密 B 的完整复数存储约为 \(16N^2\) 字节。当前 MoM 显式存储整个 \(2N\times2N\) 物理复矩阵约为 \(64N^2\) 字节，因此 B 的裸矩阵存储约增加其 25%，尚不包含其他数据。完整细网格 L 则需 \(576N^2\) 字节，不能作为大型生产路径。以 N=10000 为例，单个 B 约 1.6 GB，而完整细 L 约 57.6 GB。

快速后端避免这些稠密矩阵，但细网格数为原来的常数倍，近场与谱域缓冲可能占主要开销。G 的稀疏 LU 有填充风险，不能按“Gram 稀疏”直接宣布 O(N) 总成本。

最终是否加速应比较

$$T_{setup}^{CP}+T_{solve}^{CP}
\quad\text{与}\quad T_{setup}^{base}+T_{solve}^{base},\tag{40}$$

并同时比较多 RHS 摊销成本、真实残差和电流/RCS 精度。v1 使用更少的辅助算子是首选的工程原因，不是保证它在所有材料下优于 v2 的定理。

### 12.2 实施关卡

| 阶段 | 交付内容 | 进入下一阶段前的必要条件 |
| --- | --- | --- |
| A：物理接口冻结 | 提取三个 `applyPhysicalAx`，固定式 (3)–(8) 与输入输出约定 | 提取前后矩阵向量乘和 RHS 一致 |
| B：兼容离散 | 拓扑审查、细网格、BC 的 C/D、G 与 LU | 方向/散度/Gram 各项独立检查通过 |
| C：小规模稠密 v1 | 直接式 (36)、式 (15)、两个求解器及物理残差检查 | 小网格与原始系统直接解一致，未改变最终电流尺度 |
| D：快速后端 | \(\kappa\) 的细网格 L 近远场乘法，接入 FMM/MLFMA | 与同定义的稠密 B 比较，误差和内存受控 |
| E：工程验收 | 不同网格密度、材料、两个求解器、多角度 | 物理精度通过后报告总时间/内存，不以迭代数代替验收 |
| 独立扩展 | v2/v3、高对比度、低频稳定化 | 各自重新核对连续与离散等价性，不并入首版默认配置 |

本次只完成方案和公式校对，上述所有工程测试均为**将来实施后的验收要求**。

## 13. 将来实施后的验证矩阵与验收要求

### 13.1 先验证离散对象，后验证迭代数

| 层级 | 必须检查的项目 | 通过标准/判断方式 |
| --- | --- | --- |
| 几何与拓扑 | 共享中点、细面绕向、原/细边对应、流形与闭合 | ID 和邻接一致，无跳过后仍继续的坏边；原物理网格未被暗改 |
| RWG 提升 D | 原始函数与细网格表示的值、散度、跨边通量 | 小网格上误差达到浮点舍入量级，避免只比系数数组 |
| 原始物理 A | 不带预条件的 MoM 与 FMM/MLFMA 分块乘法比较 | 在物理快速乘法的误差预算内一致；预条件器不掩盖既有核误差 |
| BC 的 C | 式 (31)、两个半通量、原边细段系数为零、支撑局部性 | 逐子面散度约束和方向正确；不规则网格仍成立 |
| Gram | 精确式 (34) 与高阶求积；式 (35)；矩阵秩与 LU | `H+G^T`、积分差及解方程后向误差受控，不用同 RWG 旋转 Gram 冒充 |
| 归一化辅助 L | 复波数符号、阻抗因子、同面/邻面/近接精度 | 与式 (6) 的独立积分参考一致，增阶/加细能收敛 |
| BC 辅助 B | 直接 BC 双重积分、式 (36) 两条装配路线 | 在各自积分误差范围内一致，普通转置与长度归一化正确 |
| 左变换 | `ax_CP(x)` 与显式 `Q1*A_R*x`、`b_CP` | 小网格代数比较通过；原始 x 的含义未改变 |
| 求解控制 | 预条件残差很小但物理残差不满足的构造例 | 不报成功，不继续导出有效 RCS；预算和失败原因正确 |
| 快速实现 | 式 (37) 对同一个 B 的稠密/快速比较 | 每个块分别测试；加严截断/积分精度后误差下降 |
| 线程与缓存 | 顺序/多线程、重复 RHS、改变频率/阻尼、对象销毁 | 无共享写竞争、无旧缓存复用、无悬垂指针，线性性在舍入范围内成立 |

BC 方向和归一化检查不得仅靠“G 恰好可逆”。可逆但符号或行列次序错误的 G 仍可能使式 (15) 变成错误的算子乘积。

### 13.2 正确使用 Calderón 恒等式作诊断

对兼容的混合离散，一种核对式是

$$L_k^BG^{-1}L_k^R-K_k^BG^{-1}K_k^R
\ \approx\ -\frac14 H.\tag{41}$$

这是近似式，不是每个有限网格都必须精确满足的矩阵恒等式。优先在闭合光滑面、积分已收敛、受分辨的平滑电流上考察网格加密后的误差趋势；不能要求任意高频系数向量的误差都等于机器精度。将右端写为 \(-I/4\) 会混淆弱式与强式。

另一特例是相同内外介质的 v2：式 (22) 连续为 \(-I_2\)，其弱式诊断目标为 \(-\operatorname{diag}(H,H)\)。该诊断不需要将物理材料改成预条件器的人工阻尼材料；不同波数时不得拿这个特例强行验收。

### 13.3 物理问题回归

实施后至少覆盖：

1. 介质球，与 Mie 或充分收敛的独立参考比较；至少一组有损和一组无损、常规正参数材料。
2. 一个非球闭合体，避免球面对称性掩盖方向错误。
3. 多级网格密度，在物理频率不变时观察迭代数及总时间随网格加密的趋势。
4. MoM/FMM/MLFMA 的同一物理问题、GMRES/CGS、H/V 极化、单/双站中受当前代码支持的组合。
5. 多个 RHS 与频率变化，验证预条件器复用和缓存失效。
6. 首版边界之外的低频或高对比度问题作为“限制诊断”，不因收敛差就暗中启用另一套方程。

先用很小的系统直接分解原始 \(A_R\)，将其解作为“相同离散物理问题”的代数参考，再比较预条件解。RCS 远场精度还应由 Mie 等独立物理参考核对，不能用两个同源代码一致来证明物理实现无误。

在已有缩放下同时报告

$$\delta_x=\frac{\|x_{CP}-x_{ref}\|_2}{\max(\|x_{ref}\|_2,\epsilon)},
\qquad \rho_{phys}\text{ 见式 (38)}.\tag{42}$$

条件良好的小系统可将 `delta_x <= max(10*tol_rel,1e-10)` 作为初始门槛；病态系统不能机械地由残差推导解误差保证，应另报条件估计与参考收敛误差。最终仍须满足所选的物理残差目标。

近零交叉极化/散射零陷处，应比较复电场或相对于总散射强度的线性误差，不仅比较弱分量的 dB 差。每个工程算例在运行前固定精度阈值、参考来源与最大预算，不在看到结果后修改验收定义。

### 13.4 性能记录

记录初始化的几何、BC/Gram、LU、辅助 B/展开时间，以及求解中的物理 A、B、Gram、向量操作和真实残差检查时间；同时输出峰值内存、因子填充、迭代数与两类乘法调用数。比较时固定物理离散、求解精度、线程数、日志设置与快速乘法精度。

先报告单 RHS 含初始化总时间，再报告复用多 RHS 的摊销时间；迭代次数减少但总时间或内存恶化，应如实判为该配置下未获得工程收益。当前仅有方案，**没有本项目 Calderón 版本的数值或性能实测结论**。

## 14. 已完成的分轮校对记录

以下为同一执行过程中的分轮自校对，不宣称经过外部专家或独立模型审稿。

### 第一轮：来源与方法边界

已逐项核对 [Y10] 的式 (5)、(12)–(19)、(22)–(24)，并对照页面图像确认叉乘、块符号与阻抗分数。确认 [Z14] 是带未知量右端的外层更新方法；[P19] 的普通 dual-RWG 与 BC 不同；[K14] 的多层 Green 体系超出当前均匀介质物理模型。

处理结果：首版只选 v1；不把四份资料误写成四种已经适配本项目的 Calderón 实现。

### 第二轮：连续算子与项目约定

从源码的 `exp(-i*k*R)`、`+i*k` 和梯度核反推式 (5)–(8)，核对激励 H 的现有归一化、前 N 个电流系数的阻抗尺度及 RCS 使用方式。重新从投影块平方导出式 (9)。

处理结果：明确 K 的符号来自核梯度；阻尼使用负虚部；不增加额外阻抗或单独反转 RHS。

对 v2 的四个块进行了非交换符号多项式展开，保留 \(\alpha\) 与 \(k_2/k_1\) 的独立符号，只使用同介质式 (9) 约简。式 (22) 与块乘一致，式 (24) 与原反对易项之差约简为 0。这是纯代数检查，不是物理求解测试。

### 第三轮：BC、归一化和离散乘法

重新从单位对偶通量约束推导式 (30)–(32)，推导式 (34) 的精确三角积分，核对 G 的行列与 \(H=-G^T\)。另外在一个经过仿射变形的四面体上作小型几何/代数核对，结果为：

| 检查 | 数值结果 | 含义 |
| --- | --- | --- |
| 原/细 RWG 个数 | 6 / 36 | 与式 (28) 一致 |
| BC 积分散度约束最大误差 | \(1.09\times10^{-15}\) 以下 | 式 (31) 的局部约束相容 |
| 原始 RWG 提升后的函数值误差 | \(6.71\times10^{-16}\) 以下 | 式 (29) 的归一化正确 |
| 式 (34) 与三点二阶求积的最大差 | \(2.23\times10^{-16}\) 以下 | 旋转 Gram 的闭式积分正确 |
| G 的秩 | 6 | 该例满秩；不是一般网格的满秩证明 |
| \(\|H+G^T\|\) | \(1.06\times10^{-15}\) 以下 | 反对称配对的负转置关系正确 |

另以有限维配对模型检查式 (18) 在 BC 非零对角重缩放下的不变性，误差约 \(3.0\times10^{-15}\)。这些检查仅针对推导，不调用项目的 `OLK`、FMM、MLFMM、GMRES 或 CGS，也没有装配或求解电磁散射系统。

处理结果：G 采用 `RWG-test × BC-trial`；BC 使用与细 RWG 边长一致的显式 C；弱式/强式分开；有限维 Calderón 诊断使用 H 而非裸单位阵。

### 第四轮：实现接口与失败路径

核对三个物理类确实需要提取局部 lambda；现有 CGS 预处理重载是右侧映射；构造函数内已进入求解，配置必须提前保存。核对细网格指针生命周期、物理/辅助波数缓存、MLFMA 权重位置、两个块共享工作区的线程风险、以及物理残差失败时的结果传播。

处理结果：两个求解器统一包装左变换；新增可选物理停止检查；不将 `preconditioner.apply` 的名称当作左右语义证明；不把预条件残差等同原始残差。

本次任务开始与结束时对 `Code/` 下 50 个现有文件的 SHA-256 进行对照，内容均保持不变；工作区先前已有的源码改动原样保留。

### 校对后保留的限制

- 连续与离散公式已建立明确对应；本方案没有通过未实施的数值试验来“证明”预条件效果。
- 网格方向、BC 的一般网格实现、邻接奇异积分、辅助复波数快速展开精度仍必须在第 13 节的实施验证中检查。
- 0.01 阻尼、256 MB 预算、Gram 后向误差阈值是可审阅的设计初值，不能标记成已调优。
- 若后续改变未知量尺度、BC 归一化、法向、时间约定或转移权重位置，必须重做相应推导校对，不能局部改常数后继续使用本结论。

## 15. 公式—代码—验收对应总表

| 公式 | 将来落地对象 | 不变量/主要验收 |
| --- | --- | --- |
| (1)–(2) | 物理 wave 与辅助核配置 | 物理波数与阻抗比不因预条件而变化 |
| (3)–(4) | 现有 x、Vm、RCS；新控制层保存原始 RHS | 前后两块尺度和顺序不变 |
| (5)–(8) | `OLK`、`Zmartix`、物理 `applyPhysicalAx` | 同一个物理 PMCHWT 系统 |
| (9)–(10) | 数学诊断，不直接写成数组恒等式 | 仅同介质约简；投影符号一致 |
| (13) | `CalderonConfig`、辅助复波数核 | 衰减而非增长，所有 κ 系数一致 |
| (14)–(15) | `MixedGramSystem`、`CalderonV1LeftTransform` | `B*solve(G,r)`，左右端都变换 |
| (17)–(18) | 转置诊断、可选强式扩展 | `H=-G^T`；首版不增加未定义的第二个逆 |
| (19)–(27) | 只作方法对照/独立扩展 | 不把 v2 写成 A²，不把 v3 或电流移位混入 v1 |
| (28)–(32) | 细网格、D、C | 保持 2N 物理未知量；局部方向和长度归一化正确 |
| (33)–(35) | 精确 Gram 装配及 LU | 旋转配对、行列顺序、无显式逆 |
| (36)–(37) | 归一化 EFIE 稠密/快速后端 | 同一个 BC 辅助算子，无额外 η 因子 |
| (38) | 候选解检查与结果对象 | 以原始 A/b 确认物理收敛 |
| (39)–(42) | 日志、资源统计与回归 | 总时间/内存与电流/远场精度共同验收 |

## 16. 参考资料与本地定位

1. **[Y10]** S. Yan, J.-M. Jin, Z. Nie. *A Comparative Study of Calderón Preconditioners for PMCHWT Equations*. IEEE Transactions on Antennas and Propagation, 58(7), 2375–2383, 2010. DOI: [10.1109/TAP.2010.2048881](https://doi.org/10.1109/TAP.2010.2048881)。[本地 PDF](<D:/MyCode/PMCHWT_MLFMA/文档(不上传)/PMCHWT/Su Yan 等 - 2010 - A Comparative Study of Calderón Preconditioners for PMCHWT Equations.pdf>)。
2. **[P19]** U. R. Patel. *Reduced-Order Integral Equation Methods to Solve Complex Electromagnetic Problems*. PhD thesis, University of Toronto, 2019。[本地 PDF](<D:/MyCode/PMCHWT_MLFMA/文档(不上传)/PMCHWT/Patel - Reduced-order integral equation methods to solve complex electromagnetic problems.pdf>)。
3. **[Z14]** Y. Zhang, H. Lin. *Improved PMCHWT Equations for Analysis of Scattering From Homogeneous Dielectric Objects*. IEEE APSURSI, 2168–2169, 2014. DOI: [10.1109/APS.2014.6905411](https://doi.org/10.1109/APS.2014.6905411)。[本地 PDF](<D:/MyCode/PMCHWT_MLFMA/文档(不上传)/PMCHWT/Zhang和Lin - 2014 - Improved PMCHWT equations for analysis of scattering from homogeneous dielectric objects.pdf>)。
4. **[K14]** I. Koufogiannis. *The Mixed Potential Integral Equation for New Multilayered Structures Including Conductive Sheets: Analytical and Numerical Techniques*. EPFL doctoral thesis No. 6093, 2014。[本地 PDF](<D:/MyCode/PMCHWT_MLFMA/文档(不上传)/PMCHWT/Koufogiannis - The mixed potential integral equation for new multilayered structures including conductive sheets .pdf>)。
5. **补充：BC 构造。** O. Niemimäki, S. Kurz, L. Kettunen. *Structure-preserving mesh coupling based on the Buffa–Christiansen complex*. [作者公开预印本，重点 §3.2](https://arxiv.org/pdf/1602.04385)。用于补足四份资料没有直接给出的局部系数约束，不将其写成本项目已经实现的功能。
6. **补充：离散算子乘法。** M. W. Scroggs et al. *Software frameworks for integral equations in electromagnetic scattering based on Calderón identities*. Computers and Mathematics with Applications, 74, 2897–2914, 2017. DOI: [10.1016/j.camwa.2017.07.049](https://doi.org/10.1016/j.camwa.2017.07.049)。[作者公开版本](https://www.mscroggs.co.uk/papers/2017-softwareframeworks.pdf)。

本次校对的代数记录与论文阅读中间产物位于 `output/calderon_plan/`，用于追溯，不是已实现的项目模块。交付物是本文；任何后续代码实施都应以审阅后的版本为准。
