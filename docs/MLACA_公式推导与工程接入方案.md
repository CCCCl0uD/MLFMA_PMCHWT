# MLACA 公式推导与 PMCHWT/MLFMA 工程接入方案

**可行性结论**　现有工程具备按 RWG 对计算阻抗元、划分近远相互作用、向 GMRES/CGS 传入矩阵向量乘回调的条件。首阶段建议在静态 PEC-CFIE 的 MoM 路径接入单层 ACA 与 U 型 MLACA，对照同一网格的稠密 MoM。随后接入现有 $2N$ 维 PMCHWT，再分别验证镜像降维和压缩块 LU。首阶段的交付目标是可比较的阻抗矩阵压缩和迭代求解，论文的镜像直接求解对应后两阶段。

**阅读口径**　主源为 Walton C. Gibson 的提交稿 *Efficient Solution of Electromagnetic Scattering Problems With Planar Symmetry Using Single and Multilevel Adaptive Cross Approximation*。以下用附件的 PDF 物理页码，PDF 第 4 页起为正文，正文页码比物理页码小 3。编号（1）至（9）沿用原稿。原稿图示转为可实现的递推、工程取舍和验收门槛均单独标明。工程定位基于工作区当前文件，Git 基线为 `9a357cc`，包含已有未提交修改。 [原始附件](<D:/CEM/ACA/MLACA/AP2608-2811_Proof_hi.pdf>)

| 附件位置 | 本文采用的内容 |
| --- | --- |
| PDF 第 5–6 页，§II-A，图 2、式（1）至（4） | 镜像 RWG、算子符号、两个解耦子系统 |
| PDF 第 6–7 页，§II-B 至 II-D，图 3–4、式（5）至（6） | ACA、QR/SVD、U/V 型 MLACA、分块 LU |
| PDF 第 7 页，§III，式（7）至（8） | 镜像分组和组合块的按行、按列取样 |
| PDF 第 8–10 页，§IV–V，式（9）、表 I–VIII、图 5 | 原论文的内存、耗时与 RCS 对照口径 |

## 1. 单层 ACA 与 QR/SVD 重压缩

原稿式（5）对一个 $m\times n$ 的非对角阻抗子块作 SVD，式（6）给出秩 $k$ 近似。$U_k,V_k$ 是截断后的奇异向量，${}^*$ 表示共轭转置。本文用 $V_f$ 表示已经具有右因子形状的数组。

$$
\begin{aligned}
Z &= U\Sigma V^*, &&\text{(5)}\\
Z &\approx Z_uZ_v=U_fV_f,\quad
U_f=U_k\Sigma_k,\quad V_f=V_k^*,
&&\text{(6)}
\end{aligned}
$$

$U_f$ 为 $m\times k$，$V_f$ 为 $k\times n$。因子共存 $k(m+n)$ 个复数，稠密块存 $mn$ 个。ACA 通过枢轴行和列构造因子，约取 $O(k(m+n))$ 个原矩阵元，另有扣除已有秩项的代价。做矩阵向量乘时直接计算 $U_f(V_f x)$。

**补充推导，部分选主元 ACA。** 设已取 $p$ 个秩一项，残差为 $R_p=Z-\sum_{a=1}^{p}u_av_a$。固定候选行 $i$，从尚未选用的列中取 $j=\arg\max_j |R_p(i,j)|$。对非零主元 $\delta=R_p(i,j)$，计算

$$
u_{p+1}=R_p(:,j),\qquad v_{p+1}=R_p(i,:)/\delta,\qquad
R_{p+1}=R_p-u_{p+1}v_{p+1}.
$$

由于 $u_{p+1}(i)=\delta$ 且 $v_{p+1}(j)=1$，该步消去所选行和列。下一候选行由残差列的未用元素选出。复数外积按普通乘法累加。增量范数 $\|u_{p+1}\|_2\|v_{p+1}\|_2$ 可用于停止估计，真实块误差须用独立条目或小块稠密基准测量。若首选行恰为零，块仍可能含非零行，工程实现须在 ACA 内区分该情况和零块。

**补充推导，QR/SVD。** 对 ACA 的非正交因子做薄 QR，$U_f=Q_uR_u,\ V_f^*=Q_vR_v$。在小核心上作 SVD 并截断，有

$$
R_uR_v^*=P\Sigma W^*,\qquad
Z\approx (Q_uP_{:r}\Sigma_r)(W_{:r}^*Q_v^*).
$$

小核心通常为 $k\times k$。U 型把奇异值留在左因子，V 型按对偶关系留在右因子。原稿 §II-B 给出经验关系 $\tau_{\mathrm{SVD}}\approx10\tau_{\mathrm{ACA}}$，未在该节给出完整的枢轴停止准则。工程可用被截断奇异值的 Frobenius 能量控制重压缩，并记录 ACA 与 SVD 的实际误差。对已显式持有的小中间矩阵，直接截断 SVD 也是作者前作采用过的路径。 [Gibson 2020，§IV–V](https://lucernhammer.tripointindustries.com/serenity/08952869.pdf)

## 2. MLACA 蝶形递推

**原稿 §II-C、图 3–4。** 先将各顶层 ACA 组继续递归二分到 $2^L$ 个空间子组。蝶形利用源组尺寸增大、测试组尺寸缩小的互补划分，使可压缩块的有效秩有机会维持在较低水平。这里的深度 $L$ 是一个矩阵块内部的二叉深度，独立于工程的八叉树层级。用 $L=2$ 说明时，四个条带是 $m\times(n/4)$ 的块列或 $(m/4)\times n$ 的块行，实际子组可以不等长。

### 2.1 U 型

**将原稿图 3 写成递推。** 令 $I_{\ell,i}$ 为第 $\ell$ 步的第 $i$ 个测试组，$J_{\ell,j}$ 为第 $j$ 个源组。测试组从整组逐步二分，源组从最细组逐步两两合并。第 $\ell$ 步有 $2^\ell$ 个测试组、$2^{L-\ell}$ 个源组，$\ell=0,\ldots,L$。每步的每个子块秩单独记录为 $r_{\ell,i,j}$。

$$
\begin{aligned}
Z(:,J_{0,j})&\approx U_{0,0,j}V_{0,0,j},\\
A_{0,u}^{(1)}&=[\,U_{0,0,0}\;\cdots\;U_{0,0,2^L-1}\,],\\
B_{0,u}^{(1)}&=\operatorname{diag}_{j}(V_{0,0,j}),\qquad
Z\approx A_{0,u}^{(1)}B_{0,u}^{(1)}.
\end{aligned}
$$

第 $\ell\ge1$ 步，令 $p=\lfloor i/2\rfloor$。$\left.\vphantom{U}U\right|_{I_{\ell,i}}$ 表示取父测试组中对应子组的行片段。将相邻源组的列拼接后，在当前测试组上压缩

$$
M_{\ell,i,j}=
\big[\,\left.U_{\ell-1,p,2j}\right|_{I_{\ell,i}}\quad
      \left.U_{\ell-1,p,2j+1}\right|_{I_{\ell,i}}\,\big]
\approx U_{\ell,i,j}V_{\ell,i,j}.
$$

若两个旧秩为 $r_a,r_b$，$M$ 的形状为 $|I_{\ell,i}|\times(r_a+r_b)$，新右因子为 $r_{\ell,i,j}\times(r_a+r_b)$。每层存右因子，末层保留左右因子。第 0 步从原阻抗块采样，后续各步直接使用上一层因子。以 $L=2$ 为例，三个压缩步骤依次为「1 个测试组 × 4 个源组」「2 × 2」「4 × 1」。末层的“单块行和列”对应各递归末节点所处理的子块。 [Gibson 2020，§III、图 1](https://lucernhammer.tripointindustries.com/serenity/08952869.pdf)

**矩阵向量乘推导。** 先将输入按源子组收集，逐层在秩坐标里传递，末层按测试子组写回。

$$
\begin{aligned}
q_{0,0,j}&=V_{0,0,j}x[J_{0,j}],\\
q_{\ell,i,j}&=V_{\ell,i,j}
\begin{bmatrix}q_{\ell-1,\lfloor i/2\rfloor,2j}\\
q_{\ell-1,\lfloor i/2\rfloor,2j+1}\end{bmatrix},
\\
y[I_{L,i}]&=U_{L,i,0}q_{L,i,0}.
\end{aligned}
$$

同一父测试组的输入中间量由两个子测试组共享。这里直接对因子链求乘积，块应用不需要重建 $Z$。单个 U 型块的因子存储与一次应用的量级均可用下式估算，另计索引和工作区。全局复杂度取决于块划分和实测秩。

$$
S_u=
\sum_j r_{0,0,j}|J_{0,j}|+
\sum_{\ell=1}^{L}\sum_{i,j}
r_{\ell,i,j}
\big(r_{\ell-1,\lfloor i/2\rfloor,2j}+r_{\ell-1,\lfloor i/2\rfloor,2j+1}\big)
+\sum_i |I_{L,i}|r_{L,i,0}.
$$

### 2.2 V 型

**原稿图 4 及其对偶推导。** 将第 0 步改为压缩块行，$Z(I_{0,i},:)\approx U_iV_i$。此处 $I_{0,i}$ 是 V 型的细测试组。

$$
A_{0,v}^{(1)}=\operatorname{diag}_i(U_i),\qquad
B_{0,v}^{(1)}=\begin{bmatrix}V_0\\ \vdots\\ V_{2^L-1}\end{bmatrix},
\qquad Z\approx A_{0,v}^{(1)}B_{0,v}^{(1)}.
$$

接着合并相邻块行，按源组切分块列，保存每步左因子并继续压缩右因子。实现上可以用同一个 U 型构建过程压缩 $Z^{\mathsf T}$，交换行列索引及取样方向。应用 $Zx$ 时将因子普通转置、反序应用，两个子节点回传到同一父中间量时相加。这里的普通转置与 §1 中 QR/SVD 的共轭转置含义不同。若 LU 的下三角用 V 型、上三角用 U 型，更新中的内积 $B_{0,v}^{(1)}A_{0,u}^{(1)}$ 可由一次 GEMM 计算，外侧仍需乘对应的块对角因子。 [Gibson 2020，§IV-C、式（8）至（10）](https://lucernhammer.tripointindustries.com/serenity/08952869.pdf)

## 3. 平面镜像降维与按需填块

原稿 §II-A 以 $r,s,l$ 表示右侧、镜像面、左侧，块下标按测试位置、源位置书写。$J,M$ 为电流、磁流系数，$E,H$ 为测试后的激励。定义

$$
Z_{ab}=
\begin{bmatrix}L^E_{ab}&K^E_{ab}\\K^H_{ab}&L^H_{ab}\end{bmatrix},\qquad
X_a=\begin{bmatrix}J_a\\M_a\end{bmatrix},\quad
b_a=\begin{bmatrix}E_a\\H_a\end{bmatrix}.
$$

原稿式（1）即

$$
\begin{bmatrix}
Z_{rr}&Z_{rs}&Z_{rl}\\
Z_{sr}&Z_{ss}&Z_{sl}\\
Z_{lr}&Z_{ls}&Z_{ll}
\end{bmatrix}
\begin{bmatrix}X_r\\X_s\\X_l\end{bmatrix}
=\begin{bmatrix}b_r\\b_s\\b_l\end{bmatrix}. \qquad\text{(1)}
$$

按图 2 的 RWG 定向，左右两边同序配对，镜面上的跨缝 RWG 的正负三角形在反射后交换。原稿式（2）、（3）分别适用于相应的 $L^E,L^H$ 和 $K^E,K^H$。

$$
\begin{aligned}
L_{ll}=L_{rr},\quad L_{lr}=L_{rl},\quad
L_{ls}=-L_{rs},\quad L_{sl}=-L_{sr}, &&\text{(2)}\\
K_{ll}=-K_{rr},\quad K_{lr}=-K_{rl},\quad
K_{ls}=K_{rs},\quad K_{sl}=K_{sr}. &&\text{(3)}
\end{aligned}
$$

**符号来源。** 设平面为 $\hat n\cdot x=d$，反射 $x'=Qx+2d\hat n$，$Q=I-2\hat n\hat n^{\mathsf T}$。点积在 $Q$ 下保持，而 $(Qa)\times(Qb)=-Q(a\times b)$。对于镜像一致的材料和网格，$L$ 的同型双线性项保持符号，$K$ 的叉积项在两端同时反射时反号。再乘由 RWG 正负三角形交换产生的基函数方向符号，就得到涉及 $s$ 的关系。对符合式（4）定向的镜面组，同时反射两端可得 $K_{ss}=-K_{ss}=0$。CFIE 中 $\hat n\times K$ 和 $\hat n\times L$ 分别对应式（2）和式（3）的变换关系，PEC-CFIE 的电流与测试组合继承同型块的镜像关系。

定义 $J_\pm=(J_r\pm J_l)/2$、$M_\pm=(M_r\pm M_l)/2$。把右、左两组电方程作差、作和，磁方程作和、作差，再分别带入面上的电、磁方程。原稿式（4）可分写为

$$
\begin{bmatrix}
2(L^E_{rr}-L^E_{rl})&2(K^E_{rr}+K^E_{rl})&2L^E_{rs}\\
2(K^H_{rr}-K^H_{rl})&2(L^H_{rr}+L^H_{rl})&2K^H_{rs}\\
2L^E_{sr}&2K^E_{sr}&L^E_{ss}
\end{bmatrix}
\begin{bmatrix}J_-\\M_+\\J_s\end{bmatrix}
=\begin{bmatrix}E_r-E_l\\H_r+H_l\\E_s\end{bmatrix},
\qquad\text{(4a)}
$$

$$
\begin{bmatrix}
2(L^E_{rr}+L^E_{rl})&2(K^E_{rr}-K^E_{rl})&2K^E_{rs}\\
2(K^H_{rr}+K^H_{rl})&2(L^H_{rr}-L^H_{rl})&2L^H_{rs}\\
2K^H_{sr}&2L^H_{sr}&L^H_{ss}
\end{bmatrix}
\begin{bmatrix}J_+\\M_-\\M_s\end{bmatrix}
=\begin{bmatrix}E_r+E_l\\H_r-H_l\\H_s\end{bmatrix}.
\qquad\text{(4b)}
$$

例如 $L^E_{rr}(J_r-J_l)-L^E_{rl}(J_r-J_l)=2(L^E_{rr}-L^E_{rl})J_-$，而差分电方程中 $K^E$ 项取 $M_r+M_l$。据此得到各个系数 2。恢复时 $J_r=J_++J_-$、$J_l=J_+-J_-$、$M_r=M_++M_-$、$M_l=M_+-M_-$。一般入射方向应计算两组激励并求解两个子系统。

PEC-CFIE 只有电流未知量。用 $C_{ab}$ 表示 CFIE 块、$b_a^C$ 表示其激励，按同一约定得到差分系统和求和系统。

$$
\begin{bmatrix}2(C_{rr}-C_{rl})&2C_{rs}\\2C_{sr}&C_{ss}\end{bmatrix}
\begin{bmatrix}J_-\\J_s\end{bmatrix}
=\begin{bmatrix}b_r^C-b_l^C\\b_s^C\end{bmatrix},
\qquad
2(C_{rr}+C_{rl})J_+=b_r^C+b_l^C.
$$

该简化可先用于 PEC 镜像用例，再验证 PMCHWT 的 J/M 异号和两个镜面组。

**式（7）、（8）的程序形式。** 对右测试组 $t$、右源组 $g$ 与其左镜像 $\bar g$，令 $D=\operatorname{diag}(+I_J,-I_M)$，则式（7）中四个正负号由该源列是 J 或 M 决定。式（8）的求和或求差记号包含此列类型规则，整体因子 2 对应式（4）的归一化。

$$
Z_{t,g}^{(-)}=2\big(Z_{t,g}-Z_{t,\bar g}D\big),\qquad
Z_{t,g}^{(+)}=2\big(Z_{t,g}+Z_{t,\bar g}D\big).
\qquad\text{(7)、(8)}
$$

这两式可直接作为 ACA 的取样规则。右源及其镜像源用同一局部排序和同一二叉子组边界，取样时对两个原块取同一个局部行或列，再合成一个残差输入。涉及镜面组的块按式（4）直接取样。右/面分组独立，PMCHWT 的右侧 J/M 同组，面上的 J/M 分别归入两个子系统。用一次 ACA/MLACA 压缩合成后的块可直接控制其误差，尤其是在两项接近相消时。

## 4. 压缩块 LU 与论文数据口径

原稿 §II-D 的分解步骤引用 Gibson 2020 的 Algorithm 1。用 $\mathcal L,\mathcal U$ 表示三角因子，以免与积分算子 $L$ 混淆。第 $b$ 个块对角的更新和后续块行、块列的计算可写成

$$
\begin{aligned}
D_b &= Z_{bb}-\sum_{p<b}\mathcal L_{bp}\mathcal U_{pb},
&D_b&=\mathcal L_{bb}\mathcal U_{bb},\\
\mathcal L_{ib} &=
\big(Z_{ib}-\sum_{p<b}\mathcal L_{ip}\mathcal U_{pb}\big)\mathcal U_{bb}^{-1},
&i&>b,\\
\mathcal U_{bj} &=
\mathcal L_{bb}^{-1}\big(Z_{bj}-\sum_{p<b}\mathcal L_{bp}\mathcal U_{pj}\big),
&j&>b.
\end{aligned}
$$

上式为省略置换的记号。实际用带主元的块内稠密 LU 时，要按分解接口把置换同步用于相关块和 RHS，并用三角求解实现右除、左除。逐块重建待更新的非对角临时矩阵，更新后压缩对应的 $\mathcal L_{ib}$ 或 $\mathcal U_{bj}$ 并释放临时块。乘积优先在秩坐标内运算，例如 $(U_aV_a)(U_bV_b)=U_a(V_aU_b)V_b$。随后对每个 RHS 做块前代和回代。全流程须有固定的组顺序和完整 Schur 更新，不直接套用 MLFMA 的远亲列表作为 LU 因子结构。 [Gibson 2020，Algorithm 1–2、§IV](https://lucernhammer.tripointindustries.com/serenity/08952869.pdf)

原稿表 III–IV 报告的镜像内存平均降幅约为 $62\%$（$Z$）与 $65\%$（LU）。以 $a=8\lambda,L=4$ 为例，表中 $Z$ 从 15 GB 降至 5.7 GB，LU 从 23 GB 降至 8.0 GB，表 V–VI 的填充时间为 398→498 s，分解时间为 657→337 s。镜像内存按较大的单个子系统统计，耗时累计两个子系统。两套因子若同时驻留，峰值口径会改变。附件图 5 的 RCS 对照对象采用单层 ACA（§IV-D），可作为镜像处理准确性的证据。原稿 §II-C 的最细组约 250 是经验描述，§IV 表 II 的顶层目标值对应的实际分组应另测。

原稿式（9）印为 $100[1-(M_{\rm symm}-M_{\rm full})/M_{\rm full}]$，代入 5.7 与 15 会得到 $162\%$。与表格相符的降幅定义为

$$
\mathrm{Reduction}(\%)=
100\,\frac{M_{\rm full}-M_{\rm symm}}{M_{\rm full}}.
$$

## 5. 当前工程的接入位置

| 工程位置 | 已有能力与计划 |
| --- | --- |
| `Code/main.cpp:142–246`、`Code/BatchRunner.h:544–666`、`Code/RCSExportConfig.h` | 已有单任务、批处理、三种算法分派和输出命名。首阶段建议在 `algorithm=0` 的 MoM 路径加一个可选的 `mlaca_levels`，$-1$ 为稠密，$0$ 为 ACA，正整数为 MLACA 深度上限。需要一个独立的 `mlaca_tol`，保持当前默认稠密行为。输出标签区分稠密、ACA 和实际请求的深度。 |
| `Code/Zmartix.h:167,500`、`Code/EFIE.cpp:6`、`Code/MFIE.cpp:6`、`Code/Operator.h:709,883` | 从现有稠密装配的内层共享真实阻抗元计算。CFIE 复用两种已有单元积分，PMCHWT 后续共享一个 RWG 对的四项装配；行列采样直接循环调用相应取元逻辑。 |
| `Code/OCTree.h`、`Code/OCTree.cpp:244,309,385,428` | 叶节点按 RWG 边中心分箱，上层已有聚合后的 `rwgIndices`。用叶层自身和 `nearNeighbors` 放稠密块，用各层 `distantRelatives` 提供有向远块候选。八叉树负责矩阵块覆盖，MLACA 二叉分组在候选块内完成。 |
| `Code/ACARHS.h:37`、`Code/RCS.h:1004` | 现有 ACA 针对运动单站 RHS。可参考其按行、按列取样与外积方向，阻抗块压缩需要独立的零块语义、秩和重压缩策略。它目前从第 0 行起步、按秩上限预留容量、逐秩打印并在零秩时抛异常，这些行为不适合直接用于批量阻抗子块。 |
| `Code/MoM.cpp:9,83,89,126–182`、`Code/GMRES.h:73`、`Code/CGS.h:74` | 由 `MoM` 持有稠密矩阵或压缩矩阵。在同一 `matrix_solver` 入口切换矩阵向量乘，沿用 `ax(n,x,w)`、GMRES/CGS 及现有 $n$ 约定。`computeMem()` 统计因子、索引与工作区，压缩模式下显式稠密导出只用于小规模验证。 |
| `Code/Vm.h:267`、`Code/RCS.h:249,325,418,498` | 继续沿用 RHS 装配和静态双站/单站 RCS。单次 `MoM` 构造后，同频同材质的单站多角度共用一个压缩算子。当前批处理 H、V 各构造一次求解器，首阶段保留这个调度，性能报告按其实际填充次数计。 |
| `Code/MLFMM.cpp:186–367` | 现有乘法累加球面波远场与 `Z_near`。首阶段把 MLFMA 作为单独对照。以后若试混合路线，先定义一份近场/MLACA/MLFMA 的互斥块覆盖，再计入各自贡献。 |

工程 CFIE 的取样须与稠密装配使用同一表达式

$$
Z_{ij}^{\rm CFIE}
=\alpha Z_{ij}^{E}+(1-\alpha)\eta_1 Z_{ij}^{M},
\qquad \alpha=0.2\ \text{（当前工程）}.
$$

工程 PMCHWT 对每对 RWG 用 `OLK::L_operator`、`OLK::K_operator` 分别计算 $k_1,k_2$ 对应的 $L_1,L_2,K_1,K_2$，再组装

$$
Z_{ij}^{2\times2}=
\begin{bmatrix}
L_1+\eta_iL_2&-(K_1+K_2)\\
K_1+K_2&L_1+\eta_i^{-1}L_2
\end{bmatrix},\qquad \eta_i=\texttt{wave.etai()}.
$$

上式沿用工程的缩放和负号，$Z^{12}$ 与 $Z^{21}$ 在镜像公式中分别对应 $K^E$ 和 $K^H$。内部几何分组可以把同一 RWG 的 J/M 一起排序和切分，输入、输出索引仍映射到外部的 `[J_0,…,J_{N-1},M_0,…,M_{N-1}]`。RHS 与 RCS 都依赖该约定。

## 6. 最小实施顺序

### A. 静态 PEC-CFIE，稠密 → ACA → U 型 MLACA

#### A1. 文件、函数和入口顺序

下表中带“拟增”的名称是实施接口。阶段 A 通过现有 `algorithm=0`、`integral_equation=1` 接入。配置文件使用 `mlaca_levels`、`mlaca_tol`，C++ 字段使用 `mlacaLevels`、`mlacaTol`。深度 `-1` 为稠密默认值，`0` 为单层 ACA，正整数是 U 型 MLACA 的请求深度上限。

| 文件 | 函数与职责 |
| --- | --- |
| `Code/main.cpp:9,142,178,214,226` | `createRCSExportConfig` 只组装字段。由 `main` 在介质、角度、压缩选项均已赋值后走一次配置入口，再执行网格读取、RWG 生成和八叉树构建，最后走原有 `MoM` 分支。原先配置构造内的校验与分派前分散的求解器检查归并到入口。 |
| `Code/BatchRunner.h:32,70,107,170,545`、`Code/batch_config.txt` | `BatchConfigParser::parse` 读取两个字段，`BatchConfig::generateTasks` 传给 `SimTask`。`BatchRunner::executeSingleTask` 在读 NAS 之前填好共用配置并校验一次，再生成 RWG 和八叉树。进入现有 H/V 循环时只填由程序枚举的极化字段并构造 `EMSource`、`MoM`。 |
| `Code/RCSExportConfig.h:99,149,192` | 拟增两个字段和两处入口共用的 `finalizeTask(algorithm, equation, solver)`，收拢原始编号校验、枚举映射和现有 `isValid()` 的一次调用。检查编号后再写入算法、方程及对应材料类型，防止非法方程被三元表达式映射成 CFIE。用 `toCoreString()` 区分 ACA、MLACA 请求深度和稠密输出。 |
| `Code/Zmartix.h:167` | 拟增 `Zmartix::computeZ_pec_cfie_entry(field, source, wave, gausspoint, alpha)`。把 `computeZ_pec_cfie` 内层现有的 `EFIE::computeEFIE_Zij`、`MFIE::computeMFIE_Zij` 和 §5 加权式移入该函数。稠密装配、压缩模式的近块装配和远块取样都调用它，测试 RWG 始终是行，源 RWG 始终是列。 |
| `Code/MLACAMatrix.h`、`Code/MLACAMatrix.cpp`（拟增） | `MLACAMatrix::build` 接收树、RWG、积分上下文和已校验选项，一次枚举块、按块构建并保存数据。`MLACAMatrix::apply(x,w)` 按全局 RWG ID 应用全部块。文件内部只将重复使用的 ACA 内核和复数重压缩内核独立出来，块枚举、密集块填充和输出散加留在所属流程。 |
| `Code/MoM.h`、`Code/MoM.cpp:9,83,89,147,156` | 由 `MoM` 持有压缩算子。`MoM::MoM` 的 CFIE 分支按已校验的模式只构建一个算子，稠密调用 `computeZ_pec_cfie`，ACA/MLACA 调用 `MLACAMatrix::build`。`matrix_solver` 的现有 `ax` 回调使用已选模式调用稠密乘法或 `apply`。`computeMem()` 按实际持有的表示统计因子、索引与保留的工作区。 |
| `Code/OCTree.cpp:244,309,385,428`、`Code/RCS.h:249,325`、`Code/Vm.h:253` | 复用现有树和静态单/双站计算接口。调用顺序为 `MoM::mom_Dual_Pec_Cfie` 或 `mom_Mono_Pec_Cfie` → `RCSUtils::computeDualStatic` 或 `computeMonoStatic` → `RHS::computeV_C` → `MoM::matrix_solver` → `MGMRES::mgmres` 或 `MCGS::CGS::solve` → 各次 `ax`。求出电流后沿用 `RCSUtils::calculateRCS`。 |
| `Code/MLFMA.vcxproj`、`Code/MLFMA.vcxproj.filters` | 实施时登记压缩矩阵的源文件和头文件。先完成纯 C++17 的 ACA 路径，再为 U 型选定一个能在 VS x64 上运行的复数薄 QR/SVD 后端。候选为 Eigen 的 `HouseholderQR` 与 `JacobiSVD`，或工程已有可链接的 LAPACK。 |

单任务与批任务执行相同主序列：**汇总配置 → 校验一次 → `readNasData` → `RWGGenerator::GenerateRWG` → `OCTree` → `MoM` 构建算子 → RHS/迭代/RCS**。CFIE 继续由 `GenerateRWG` 检查闭合网格。批处理中两种极化共用一棵树，按当前调度分别构造 MoM，性能统计计入两次填充。一个 MoM 对象内，单站各角度只更新激励并重复调用同一算子。

压缩启用时，在同一个入口检查深度、有限正容差和静态 PEC-CFIE/MoM 组合，稠密模式沿用原有任务选项。批处理解析阶段只负责读出数值，校验放在具体任务入口。构建、乘法和求解器分派直接使用已校验的模式、对象和索引，`MoM::matrix_solver` 只按求解器编号分派一次。现有通用 GMRES/CGS 接口检查和数值停止条件照常执行。批处理保留已有任务级错误出口，块内的零秩、压缩无收益按算法结果处理。新增低概率防御需先征得用户同意。

#### A2. 八叉树块覆盖如何做到恰好一次

定义 $d=\texttt{maxLevel\_}$，$I(a)$ 为节点 `a.rwgIndices` 中的全局 `rwgid` 集合。每个 RWG 按边中心归入一个叶盒，上层列表是后代叶盒的并集。对同层 Morton 整数网格，近关系定义为三轴索引差的最大值不超过 1，包含自身。当前 `buildNearNeighbors()` 只存其余近盒。`buildDistantRelatives()` 遍历目标盒父盒的 $3\times3\times3$ 邻域（含父盒自身），收集当前层已占用的子盒，再用 `isNear()` 剔除当前近盒。现有同层盒中心距离是盒边长的整数倍，`1.74 * cubeLength` 在该网格上分隔偏移 1 和 2。

**实际枚举从现有表出发。** `MLACAMatrix::build` 先遍历 `octreeNodes_[d]`。对每个目标叶 `t`，给 `(t,t)` 及每个 `(t,s)`、`s ∈ t.nearNeighbors` 建一个稠密块，域为 $I(t)\times I(s)$。随后按层从 2 到 $d$ 遍历目标盒 `t`，为 `t.distantRelatives` 中每个源盒 `s` 建一个相同形式的远块候选。这份表即完整覆盖。块标签用 `(level, target.mortonCode, source.mortonCode)`，不同层的 Morton 码可相同。每个目标盒的表都独立遍历，因此 `(t,s)` 与 `(s,t)` 分别贡献各自的行列，CFIE 取值无需假定转置关系。远块失去压缩收益时，在该候选的同一行列域内存成稠密块。其后代不再单独贡献这一部分相互作用。

**逐条证明。** 对任意全局有序元素 $(i,j)$，找到其目标叶、源叶并逐层取祖先。第 0 层是同一根，第 1 层最多相差 1 格。某层任一轴相差至少 2 格，其子盒在同一轴至少相差 3 格，因而分离会持续到叶层。

1. 若叶层仍近，则祖先始终近，$(i,j)$ 只属于该叶对的近块。
2. 若叶层远，必有最早的分离层 $\ell\in[2,d]$。此时父盒相同或相邻，当前盒不近，正好满足 $\ell$ 层远亲条件，$(i,j)$ 属于这对祖先盒的远块。
3. 更粗的盒对仍近，更细的盒对已经有远父盒，均不满足远亲条件。叶层也不满足近块条件。由此每个有序 $(i,j)$ 只归入一个块。

例如在深度 3、同一轴的叶索引 `0, 1, 2, 4` 上，`0→1` 由叶近块处理，`0→2` 首次在第 3 层分离，`0→4` 首次在第 2 层分离。最后一对虽然在叶层也远，仍只由第 2 层块贡献。空盒未分配 RWG，现有稀疏列表自然跳过。使用 `distantRelatives` 的块所有权后，乘法只遍历构建好的块表。阶段 A 的 MoM 压缩路径无需调用 `computeZ_fmm_pec_cfie`、`dRVecId` 或 MLFMA 转移流程。

**覆盖验收。** 在小树验证中，遍历最终块表，把每个块的 $I(t)\times I(s)$ 展开到计数矩阵 `count[i][j]`，逐项要求等于 1，同时核对 $\sum_{\rm blocks}|I(t)|\,|I(s)|=N^2$。总数相等仍可能出现漏项与重项抵消，逐项计数是验收依据。至少包含同叶多 RWG、叶近邻、叶级首次分离、上层首次分离及稀疏空盒。现有 `OCTree::verifyNeighborsAndDR()` 检查逐层列表，逐元素覆盖计数只放在小算例验证中。

#### A3. 同一块表上的 ACA 和 U 型 MLACA

1. **公共取样。** 块内索引 `a,b` 分别映射到 `rwgs[rowIds[a]]` 与 `rwgs[colIds[b]]`，然后调用 `computeZ_pec_cfie_entry`。近块一次填满。远块以枢轴行、列为单位请求条目，列扫描可复用当前枢轴行已经取过的交点。统计实际积分取元次数，与块在矩阵乘法中贡献的次数分开。
2. **单层 ACA。** 对每个远候选块，在本地行列顺序上按 §1 构造 $U_f,V_f$。记录选中行列和枢轴，按秩追加因子。候选残差行无有效枢轴时继续从未试行找主元，避免将首行恰零的非零块当成零块。确认零秩时保留该块的行列范围，乘法贡献为零。使用增量范数估计停止并记录终止原因。如果达到存储收益边界 $k(m+n)\ge mn$，或达到秩上限仍未达到停止条件，该块直接填成原始稠密表示。最终存储比较计入块索引和元数据。单层首先验证基础 ACA，便于单独定位枢轴和采样问题。
3. **U 型 MLACA。** 保留同一批远候选块。块内按 `edgeCenterCenter` 最长轴确定性中位数二分，坐标相同用 `rwgid` 定序。只重排该块的行列 ID，不改全局 RWG 顺序。有效深度按两侧可形成的非空子组和子组规模限制，未形成有效二分的块直接走单层 ACA。第 0 步按源细组访问原阻抗条目，用同一个 ACA 内核求初始因子，再做 §1 的薄 QR/SVD。后续按 §2.1 将相邻左因子合并并按测试组切行，在已持有的窄中间矩阵上直接做截断 SVD。保持奇异值在左因子，存各层右因子及末层左因子，按实际秩记录偏移。若因子链无收益，舍弃它并在同一块域尝试一次单层 ACA，单层仍无收益则按步骤 2 存为稠密块。对照时记录各块有效深度、终止原因和实际因子字节数。
4. **统一乘法。** 每次 `apply` 在入口清零整条输出一次。每个块按 `colIds` 收集输入，稠密块直接乘，ACA 块先 $V_f x$ 后乘 $U_f$，U 型按 §2.1 逐层推进并复用两层秩坐标工作区。输出按 `rowIds` 加到全局向量。不同层的不同块可以共享目标 RWG，但它们负责的源区间不同。首版串行散加，验证通过后再考虑按输出行的并行划分。

#### A4. 按顺序对照稠密 MoM

使用同一闭合粗球或粗立方体、同一频率与高斯积分规则，冻结 `rwgid` 顺序、CFIE 权重和角度。小规模验证集中在拟建的 `tests/mlaca_validation.cpp` 或现有验证程序中，直接调用 `computeZ_pec_cfie`、压缩构建和乘法接口。生产配置维持稠密、ACA、U 型三种选择，全稠密分块对照是验证步骤。

| 验证顺序 | 怎么对照 | 出现偏差时先查 |
| --- | --- | --- |
| 1. 取元 | 保留改造前稠密 CFIE 的小样本条目，分别选对角、近邻和远块位置。改造后对照共享取元及稠密装配相同位置的复数实部和虚部。 | 测试/源次序、EFIE/MFIE 的奇异积分路径、$\alpha$ 与 $\eta_1$。 |
| 2. 覆盖和全稠密分块 | 小树上先核对 `count[i][j]`。在验证程序中将原块表的每个数据块替换为同索引的稠密参考切片，调用同一个 `apply` 与完整稠密 $Zx$ 比。用各源叶的代表性单位向量定位列归属，再用固定种子的复随机向量覆盖多块累加。小矩阵可扫全部单位向量。只允许浮点累加顺序产生的差异。 | 块所有权、跨层重叠、近邻自块、全局 ID、输入收集和输出散加。 |
| 3. 单层 ACA | 用同一块表，近块保持稠密，远块按 ACA 构建。小算例逐块比较 $U_fV_f$ 与稠密参考切片，再用第 2 步的相同向量测全局 $e_{Ax}$。零参考块报绝对误差。 | 行列残差、枢轴、普通复数乘法、秩和停止原因。 |
| 4. U 型 MLACA | 使用同一批远候选，至少验证 $L=1,2$，对照第 3 步和原稠密切片。取一个有不等子组和不等秩的块，分别检查重建与因子链乘法。另做一组小型复矩阵的无截断分解验证，隔离索引错误和压缩误差。 | 子组切分、跨层相邻因子的配对、局部行范围、秩偏移与散加。 |
| 5. 求解和远场 | 各模式使用相同 RHS、零初值、迭代上限、重启长度和求解容差。先用 GMRES 做一次双站和短单站扫描，再用 CGS 确认同一回调。记录收敛标志、迭代次数和 $e_{\rm orig}$。比较 RWG 复电流、`calculateRCS` 的复散射场和 dB 曲线。 | 用稠密 $Z$ 重算原算子残差，配合压缩算子残差区分算子误差和求解误差。 |

分别以 `mlaca_levels=-1,0,1,2` 跑稠密、ACA 和两种深度。压缩容差可先试 $10^{-4}$，按 §7 的实测 $e_{Ax}$、$e_{\rm orig}$ 和复远场偏差扫描，比较实际误差接近的结果。建树与阻抗算子构建分别计时，另记录常驻和峰值内存、远块积分取元次数、应用时间与求解总时间。若粗网格的远块过小，粗网格用于确认覆盖和精度，另选实际产生了有效深度至少为 1 的远块模型评估压缩收益。

### B. 扩展到无镜像 PMCHWT

阶段 B 复用 A1 的 MoM 入口及配置项。使用 `algorithm=0`、`integral_equation=2` 和现有的一组介质参数，按 `mlaca_levels=-1,0,1,2` 选择稠密、ACA 或 U 型 MLACA。首批验收用闭合单介质界面，先验证 $2N$ 的索引和阻抗采样，再比较压缩误差。

#### B1. 全局 $2N$ 索引与块内 J/M 排列

令 $N=\texttt{rwgs.size()}$。现有 `MoM::row` 仍表示 $N$，迭代器接收的维数为 $2N$。对全局 `rwgid=i`，求解向量的 J 系数位于 `x[i]`，M 系数位于 `x[N+i]`。`RHS::computeV_PMCHWT` 将电激励写入 `Vm[i]`、磁激励写入 `Vm[N+i]`。矩阵行依次对应电、磁测试方程。RCS 继续以 `I_J=I_solve`、`I_M=I_solve+N` 读取两个连续半区。

对一个有向几何块，取测试 RWG 顺序 $I=(i_0,\ldots,i_{m-1})$、源 RWG 顺序 $S=(j_0,\ldots,j_{n-1})$。块内将同一个 RWG 的 J/M 相邻存放，构成 $2m\times2n$ 的耦合块。局部行 $u=2p+a$、局部列 $v=2q+b$，其中分量 $a,b\in\{0,1\}$。映射只在块的边界使用。

$$
\mathrm{rowIds}[2p+a]=i_p+aN,\qquad
\mathrm{colIds}[2q+b]=j_q+bN,\qquad
B_{uv}=Z_{\mathrm{rowIds}[u],\,\mathrm{colIds}[v]}.
$$

例如 $N=5$，测试组 `[4,1]`、源组 `[2,0,3]` 对应 `rowIds=[4,9,1,6]`、`colIds=[2,7,0,5,3,8]`。此时 `B[1][4]=Z[9][3]` 是 M 行、J 列的 $(4,3)$ 元素，`B[2][3]=Z[1][5]` 是 J 行、M 列的 $(1,0)$ 元素。全局 `rwgs`、RHS 和解向量保持原顺序。

#### B2. 四个子块的按需取样

在 `Code/Zmartix.h:500,541` 拟增共享的 `Zmartix::computeZ_die_pmchwt_pair(field, source, wave, gausspoint)`，每次处理一个有序 RWG 对 $(i,j)$，返回该对的四个复数。复用现有 `OLK::L_operator`、`OLK::K_operator` 各对 $k_1,k_2$ 积分一次。$\eta_i=\texttt{wave.etai()}$ 是现有相对阻抗。行列始终分别对应测试、源 RWG。下表是稠密写入和采样的共同约定。

| 分量 | 全局条目 | 对同一有序 RWG 对的取值 |
| --- | --- | --- |
| JJ | `Z[i][j]` | $z_{11}=L_1+\eta_iL_2$ |
| JM | `Z[i][N+j]` | $z_{12}=-(K_1+K_2)$ |
| MJ | `Z[N+i][j]` | $z_{21}=K_1+K_2$ |
| MM | `Z[N+i][N+j]` | $z_{22}=L_1+L_2/\eta_i$ |

JM 与 MJ 对同一 $(i,j)$ 复用 $K_1+K_2$ 并取相反符号。`(j,i)` 是另一个有序 RWG 对，其取值由自己的积分得到。对角、共三角形等情形继续由现有 `Operator.h` 的积分分支处理。稠密装配及压缩路径的稠密近块对每个 $(i,j)$ 调用一次配对函数并写四项。

对远块，阶段 A 的 ACA 内核继续在**标量行和列**上选主元。将其取样边界统一为两种操作，CFIE 的实现沿用标量循环，PMCHWT 的实现按 J/M 对遍历。取样逻辑放在 `MLACAMatrix::build` 的对应分支，使用局部回调交给同一个 ACA 内核。

- **取行 $u=2p+a$。** 固定测试 RWG $i_p$，遍历请求范围内的源 RWG $j_q$。每个几何对积分一次。J 行在位置 `2q,2q+1` 写入 $(z_{11},z_{12})$，M 行写入 $(z_{21},z_{22})$。
- **取列 $v=2q+b$。** 固定源 RWG $j_q$，遍历当前测试 RWG $i_p$。J 列在位置 `2p,2p+1` 写入 $(z_{11},z_{21})$，M 列写入 $(z_{12},z_{22})$。
- **U 型第 0 步。** 按源细组请求部分行及其对应列，位置以当前子块的局部顺序解释。每个子组都携带完整 J/M 对，仍使用上述两种切片。后续步骤直接对已构建的左因子按测试组切行并拼接，复用 §2.1 的重压缩，采样范围停在第 0 步。

因此，一次取行的配对函数调用数等于该行覆盖的源 RWG 数，一次取列等于测试 RWG 数。先在稠密、近块和完整采样切片间共享配对函数，再统计远块实际配对积分次数。若 A 的内核复用枢轴交点，复用对象须为原始条目，秩项扣除由 ACA 统一进行。

#### B3. 复用阶段 A 的近远块划分和乘法

1. **一次几何划分。** `OCTree` 仍接收 $N$ 个 RWG，分箱波长取现有 `EMSource::wavelength()`，即外部波长。按 A2 枚举有向的叶近块与首次分离层远块，原标签 `(level, target.mortonCode, source.mortonCode)` 继续标识块。将每个几何块的测试、源 ID 各自按 B1 扩成两个分量，形成一个同时包含 JJ/JM/MJ/MM 的块。几何对唯一归属，因此它的四个全局条目也各归属一次。小算例要求 $2N\times2N$ 的覆盖计数逐项为 1，且 $\sum_{\rm blocks}4|I||S|=(2N)^2$。
2. **近块和远块共用表示。** 近块保存精确 $2m\times2n$ 条目。远块按 A3 用同一 ACA 或 U 型 MLACA。先按几何 RWG 二分并保留既定顺序，再将每个子组展开成 J/M 对，蝶形的物理行列切分以整对为边界。有效深度由几何组规模决定。存储比较使用实测复秩 $r$，单层因子数为 $r(2m+2n)$，对应稠密数为 $4mn$，再计入各自的索引和元数据。压缩无收益时按 A3 在同一块域换表示，所有权保持不变。
3. **应用算子。** `MLACAMatrix::apply` 将全局 $2N$ 输出清零一次。对每个块按 `colIds` 收集输入，用已有块乘计算局部结果，再按 `rowIds` 散加。J 半区累计 $Z_{JJ}x_J+Z_{JM}x_M$，M 半区累计 $Z_{MJ}x_J+Z_{MM}x_M$。CFIE 和 PMCHWT 使用同一个块应用流程，块形状由已构建的索引和因子给出。

#### B4. 文件、函数和调用顺序

| 文件 | 函数与职责 |
| --- | --- |
| `Code/main.cpp:142,170,214,226`、`Code/BatchRunner.h:107,172,545`、`Code/RCSExportConfig.h:99,149` | 沿用 A1 的参数传递和共用任务入口 `finalizeTask`。允许静态 MoM 的 PMCHWT 压缩分支，把任务频率和已填入配置的 `epsilonR/muR` 一并校验。PMCHWT 需正且有限的频率、有限且非零的复介质参数。校验置于初始化波源和读网格之前。批任务的 H/V 使用同一组已校验材料参数和同一棵树。 |
| `Code/EMSource.cpp:19`、`Code/Operator.h:709,883`、`Code/Zmartix.h:500` | `EMSource::initDielectric` 生成 $k_1,k_2,\eta_i,\eta_1,\eta_2$。由 B2 的拟增配对函数共享四项装配，原 `computeZ_die_pmchwt` 写稠密矩阵，压缩构建按局部行列取样。 |
| `Code/OCTree.cpp:244,309,385,428`、`Code/MLACAMatrix.h`、`Code/MLACAMatrix.cpp` | 复用 A 的 `MLACAMatrix::build/apply` 和有向块表。PMCHWT 专有逻辑集中在局部 J/M 索引展开和行列采样。 |
| `Code/MoM.cpp:45,83,89,165,174`、`Code/MoM.h` | `MoM::MoM` 在现有 `integralEquType_ == 2` 分支只构建一种算子。稠密模式走 `computeZ_die_pmchwt`，压缩模式走 `MLACAMatrix::build`。`matrix_solver` 用原回调接口把 $2N$ 维乘法交给 GMRES/CGS，`computeMem` 沿用 A 的统计路径。 |
| `Code/Vm.h:267`、`Code/RCS.h:171,418,498` | `mom_Dual_Die_Pmchwt` 或 `mom_Mono_Die_Pmchwt` 调用现有静态 RCS 流程。其 RHS 回调以外部 $k_1$ 调用 `RHS::computeV_PMCHWT`，静态 RCS 函数随后以 `totalRow=2*solver.row` 调用 `matrix_solver`。解出电流后按 B1 分离 J/M，交给 `calculateRCS_PMCHWT`，继续传入现有的 $k_1,k_2,\eta_1,\eta_2$。 |

执行顺序为 **任务配置校验一次 → 初始化介质参数及积分上下文 → `readNasData` → `GenerateRWG` → `OCTree` → `MoM` 构建算子 → PMCHWT RHS → `matrix_solver(2N,...)` → J/M 远场**。批处理按现有调度为 H、V 分别构造求解器，单站多角度共用该求解器的算子。

参数校验留在 A1 共用入口，网格闭合由现有 `GenerateRWG` 处理。内部按已建立的 RWG、索引、维数和因子执行，零秩及稠密回退沿用 A3 的常规算法状态。保留现有任务级错误出口，积分、采样、块乘和迭代内部避免重复判空和嵌套 `try/catch`。配对函数服务稠密与压缩两条路径，单次索引展开及取样循环留在 `build`。额外的低概率防御须先征得用户同意。

#### B5. 与稠密 PMCHWT 的对照

沿用 A4 的验证程序。首轮选可完整装配的闭合粗介质球，固定网格、RWG 顺序、频率、高斯积分、复介电常数和磁导率。至少包含无耗与有耗各一组，并选一组 $\eta_i\ne 1$、交叉项非零的样本，以区分两个对角权重和交叉项符号。

| 验证顺序 | 对照方法与通过条件 |
| --- | --- |
| 1. 原稠密值与按需切片 | 改造前先留存 `computeZ_die_pmchwt` 的小矩阵或代表性条目，涵盖对角、共三角形、远块和反向 RWG 对。改造后逐项核对四个象限的复数实虚部，再用一个行列 ID 非顺序的矩形块验证 B2 的 J 行、M 行、J 列、M 列以及 U 型第 0 步的部分切片。 |
| 2. 索引与精确分块 | 用 B3 的 $(2N)^2$ 覆盖计数查重漏。按 `rowIds/colIds` 从稠密参考切出精确块，通过同一个 `apply` 乘。分别用 `e_j`、`e_{N+j}` 检查 J 源列和 M 源列，再用固定种子复向量核对四项累加。仅允许浮点累加顺序误差。 |
| 3. ACA 与 U 型 | 固定几何块表，先对照 ACA，再对照 $L=1,2$。小算例重建远块，按局部奇偶行列取四个分量的切片，分别报告块误差，并报告全局 $e_{Ax}$。使用 J-only、M-only 和混合复向量，分别检查输出的 J、M 半区。参考为零的切片报告绝对误差。 |
| 4. 迭代与 RCS | 固定 RHS、零初值和迭代参数，使用同一求解器分别求解稠密、ACA、U 型。比较 J/M 复电流及其相位，用稠密 $Z$ 重算 $r=b-Z\widehat x$，报告全局 $e_{\rm orig}$ 和 $r_J,r_M$ 各自的范数。用同一组入射和观察角对比双站与短单站扫描的两极化复远场及 dB 曲线，记录收敛标志和迭代次数。 |
| 5. 规模回归 | 用 `Cube_0d5m_Die_1e9.nas` 扫描频率、损耗或压缩容差时，每次对照固定一组物理输入。在相近实测误差下比较稠密、ACA、U 型的秩、内存、填充和乘法时间，并记录实际有效深度与配对积分调用数。全稠密参考限于可承受的规模。 |

验收沿用 §7 的误差口径，J 和 M 两半分别核对，避免只看总残差或总 RCS。更换介质或频率后重新构建阻抗算子，重新测秩与容差。现有八叉树仍按外部波长分箱，介质内部波数变化造成的压缩难度由实测结果体现。

### C. 加镜像，先验证代数，再接半模型输入

1. 首个镜像用例选用由同一半边网格反射生成的闭合球或立方体。在完整 NAS/RWG 上建立平面两侧配对和方向表，一次核对镜像顶点、三角形支撑、单元外法向与材料、镜面接缝和双射。反射生成左三角形时调整绕序以保持外法向。若程序生成的左 RWG 等于论文约定基函数的 $\sigma_i=\pm1$ 倍，先把原矩阵块、RHS 和解统一变换到论文定向，或在取样与回填映射中一致地应用该符号。用支撑三角形及正负方向判定，边中心用于分组。
2. 对完整小矩阵验证式（2）–（4），再用组合取样器验证两个子系统的压缩。使用右侧树的同一排列派生镜像组。镜像模式下需同时评估 $(t,g)$ 与 $(t,\bar g)$ 的几何分离，任一原子块含近场耦合时，将该组合块按近块处理或细分覆盖。恢复完整 `[J,M]` 后复用 RCS，测试斜入射使两子系统均非零。
3. 完整模型通过后，再处理论文的半模型输入。用已有 NAS 读取，先在几何层构建镜像并沿平面拼接，之后生成完整 RWG 或构建镜面接缝 RWG。当前 CFIE/PMCHWT 的 `GenerateRWG` 要求闭合表面，半模型直接进入该路径会触发边界校验。面上独立面片、材料结点和非流形接边需要另定义支持域，首个镜像用例限于可配对的闭合单界面。

### D. 复现论文的压缩直接求解

在迭代压缩与镜像各自达标后，另验证 §4 的块 LU，先小型稠密分解对照，再对非对角 $Z,\mathcal L,\mathcal U$ 启用压缩。纳入 V 型、块内主元、面板临时内存和前回代。以相同频率下的 RHS 数量比较 $T_{\rm build}+\sum T_{\rm Krylov}$ 和 $T_{\rm build}+T_{\rm LU}+\sum T_{\rm triangular}$，再判断直接法对批量角度是否划算。

### 输入校验和错误边界

- **入口一次。** 按 A1 在完整配置汇总后调用共用任务入口。当前单任务的两次配置校验合并，批处理的共用校验移出 H/V 循环。原始编号先校验再映射，算法内部直接使用已校验配置。
- **几何一次。** NAS/RWG 输入继续由已有读取及生成入口验证。镜像模式新增的网格配对只在映射构建时校验一次。构建后热循环直接按已建立的索引、块形状、指针和秩偏移执行。单元积分原有奇异项处理与求解器数值收敛判据照常使用。
- **错误沿已有边界处理。** 批处理沿用 `executeSingleTask` 的任务级错误出口，压缩、取元、块乘、求解循环内部不增加重复判空和 `try/catch`。低概率额外防御若在实施中被提出，先说明具体触发条件和代价，征得用户同意后再加入。当前方案没有把它们列入实施范围。

## 7. 验证与验收

| 顺序 | 对照与观察量 |
| --- | --- |
| 1. 算法代数 | 按 A2、A4 验证小八叉树的有序块覆盖，以及矩形块、不等子组、不等秩、零首行和零块。比较 ACA 重建、QR/SVD、$L=1,2$ 的因子链乘法与显式乘法。V 型普通转置方向在直接求解阶段单独检查。 |
| 2. PEC-CFIE | 先在可装入稠密 MoM 的闭合粗球对齐取元、近块、单层 ACA、MLACA，再在现有 `4_Sphere_1e9.nas` 或 `almond_3e9_17716.nas` 上测压缩。以相同积分阶、极化、角度和求解容差比较。全量稠密基准只在可承受的网格上运行。 |
| 3. PMCHWT | 按 B5 先验证四个象限的取样、$2N$ 索引和精确分块，再比较 ACA/U 型乘法、J/M 电流、原算子残差及单/双站 RCS。 |
| 4. 镜像与 LU | 对精确镜像网格，先比较未压缩的镜像变换和全矩阵，检查两个子系统之间的耦合范数。再比较压缩后的解和远场。LU 阶段另外比较同一矩阵、多 RHS 的后向残差及峰值内存。 |

对非零参考量，统一报告块误差 $e_B=\|B-\widehat B\|_F/\|B\|_F$、乘法误差 $e_{Ax}=\|Zx-\widehat Zx\|_2/\|Zx\|_2$、原算子残差 $e_{\rm orig}=\|b-Z\widehat x\|_2/\|b\|_2$。同时记录压缩算子残差，以分离 Krylov 误差和压缩误差。复远场优先按整条角度曲线归一化比较，RCS 的 dB 差在非零陷区统计，避免零陷将相对误差放大。可先将 $e_{Ax}\le10^{-3}$、$e_{\rm orig}\le10^{-3}$ 设为小算例的试验门槛。工程当前静态求解调用传入的相对容差为 $10^{-4}$，试验门槛须结合稠密基线实际残差和应用的 RCS 精度要求校准。

性能以相同网格和相近实际误差比较。分别统计填充时间、常驻与峰值内存、单次矩阵向量乘时间、总迭代次数与整轮 RCS 时间。至少扫描 ACA 和 $L=1,2$，记录各层实际秩和稠密块占比。多层方案的采用条件是达到误差门槛，且相对单层 ACA 在目标规模上实现可复现的内存或总时间收益。

本次已对照原稿公式页面，并用小型复矩阵核对 U/V 型因子应用、QR/SVD 因子乘积和镜像降维恢复，并检查了合成 Morton 网格的有向近远块覆盖。数值算例验证、运行时内存和加速比属于实施后的测量项。本文只新增方案文档。
