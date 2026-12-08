# MLFMA-CFIE 中的块 Jacobi 与近场 ILUT 预处理详解

本文以当前项目的 PEC 散射、RWG 离散和 GMRES 求解流程为背景，说明两种预处理技术的原理、构造方法、参数选择及工程接入。代码位置核对日期为 2026-11-20。

文中的参数组合用于设计对比试验。本文给出数学推导和可核验的算例，运行时间、迭代次数及加速比需要在具体模型上测量。

## 1. 两种技术共同解决什么问题

离散后的散射问题写成

$$
A x=b,
$$

其中 $A$ 是复数阻抗矩阵，$x$ 是 RWG 电流展开系数，$b$ 是入射场激励。

对于本文的 CFIE，可按程序的权重约定表示为

$$
A=\alpha A_{\mathrm E}+(1-\alpha)\eta_1 A_{\mathrm M}.
$$

MLFMA 将矩阵乘法组织为

$$
A v=A_{\mathrm{near}}v+A_{\mathrm{far}}v.
$$

近场部分显式存储，远场部分通过聚合、转移和解聚合计算。当前代码中的 **Z_near_id** 和 **Z_near** 分别保存每一行的列号与复数系数。CFIE 近场装配已经包含 $\alpha$ 和波阻抗权重。[近场存储定义](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.h:71)、[CFIE 近场装配](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/Zmartix.h:414)

预处理器构造一个便于求解的矩阵 $P$，使求解 $Pz=v$ 的成本较低，并让预处理后的系统更适合 Krylov 迭代。例如，右预处理写成

$$
AP^{-1}y=b,\qquad x=P^{-1}y.
$$

这里的 $P^{-1}v$ 表示一次求解操作，实际实现通常保存分解因子并进行回代。

两种方法的区别体现在 $P$ 的构造。

| 方法 | 预处理矩阵的来源 | 主要保留的耦合 |
| --- | --- | --- |
| 块 Jacobi | 对角位置上的一组局部子矩阵 | 每个块内部的耦合 |
| 近场 ILUT | 整个近场稀疏矩阵的不完全 LU 分解 | 近场图中的耦合，以及筛选后留下的消元填充 |

预处理后，每次完整矩阵乘法仍由原来的 MLFMA 算子完成，近场和远场相互作用都参与原方程求解。预处理主要改变求解路径。

## 2. 块 Jacobi 的数学原理

### 2.1 将未知量分为互不重叠的块

把全部 $N$ 个 RWG 未知量划分为 $B$ 个集合

$$
S_1,S_2,\ldots,S_B,
$$

满足每个未知量恰好属于一个集合。设 $R_b$ 为从全局向量提取第 $b$ 块未知量的选择矩阵，则

$$
\sum_{b=1}^{B}R_b^{T}R_b=I.
$$

从近场矩阵中提取块

$$
B_b=R_b A_{\mathrm{near}}R_b^{T}.
$$

把未知量按块重排后，块 Jacobi 矩阵具有如下结构。

$$
P_{\mathrm{BJ}}=
\begin{bmatrix}
B_1&0&\cdots&0\\
0&B_2&\cdots&0\\
\vdots&\vdots&\ddots&\vdots\\
0&0&\cdots&B_B
\end{bmatrix}.
$$

它的逆作用可以写成

$$
P_{\mathrm{BJ}}^{-1}v
=
\sum_{b=1}^{B}R_b^{T}B_b^{-1}R_bv.
$$

这给出了直接的实现方式：各块提取自己的右端项，独立完成一次局部求解，然后将结果写回全局位置。PETSc 的块 Jacobi 定义也允许为每个块配置独立的局部求解器。[PETSc 块 Jacobi 文档](https://petsc.org/release/manualpages/PC/PCBJACOBI/)

### 2.2 在 MLFMA 中如何选块

对当前项目，最直接的起点是每个最细层非空盒子对应一个块。该盒子的 **rwgIndices** 提供全局未知量列表。

这种分法的优点是分组数据已经存在，而且同一最细层盒子内部的耦合属于显式近场，可直接提取完整局部块。

还可以采用以下分组。

| 分组方式 | 作用与代价 |
| --- | --- |
| 最细层每盒一块 | 局部矩阵较小，建立和应用较便宜，适合作为基线 |
| 相邻子盒合并为父层块 | 覆盖更多局部耦合，局部分解和存储成本增加 |
| 按空间连续性重新分块 | 可控制最大块规模，需要额外维护索引映射 |
| 按整架飞机分块 | 可覆盖单机内部耦合，但大规模单机的稠密块分解成本可能很高 |

FEKO 文档中也列出了基于 MLFMM 盒子的 **Block-Jacobi one-level-up** 选项。[FEKO 预处理器说明](https://2022.help.altair.com/2022.1.1/feko/html/topics/feko/user_guide/cadfeko/mlfmm_preconditioner_feko_c-cadfeko.htm)

分组跨越更多盒子时，需要明确块内条目的来源。如果某些块内相互作用在原 MLFMA 中被划为远场，则直接从 $A_{\mathrm{near}}$ 提取会得到近场截断块。若希望局部块等于完整的 $R_bAR_b^T$，需补算相应条目，并记录额外装配成本。

### 2.3 为什么块内求解可能改善收敛

同一局部区域的电流未知量通常耦合较强。局部矩阵的分解能同时处理这些未知量之间的关系。

对于右预处理，有恒等式

$$
AP^{-1}=I+(A-P)P^{-1}.
$$

当预处理后的剩余误差项更适合 Krylov 方法时，GMRES 可以用更少的步数达到给定容差。效果取决于块划分、频率和模型耦合，具体迭代次数需要实测。CFIE 矩阵通常是复数非对称矩阵，其收敛行为也受非正规性影响，不能只用一个条件数估算迭代次数。

### 2.4 一个可以手工核验的例子

考虑下面的实数示意矩阵。实数例子便于演算，项目实现使用复数矩阵。

$$
A=
\begin{bmatrix}
4&1&0.2&0\\
1&3&0&0.1\\
0.2&0&4&1\\
0&0.1&1&3
\end{bmatrix}.
$$

取两个块 $S_1=\{1,2\}$ 和 $S_2=\{3,4\}$，则

$$
P_{\mathrm{BJ}}=
\begin{bmatrix}
4&1&0&0\\
1&3&0&0\\
0&0&4&1\\
0&0&1&3
\end{bmatrix}.
$$

每个局部块为

$$
B=
\begin{bmatrix}4&1\\1&3\end{bmatrix},
\qquad
B^{-1}=\frac{1}{11}
\begin{bmatrix}3&-1\\-1&4\end{bmatrix}.
$$

对 $v=[1,2,3,4]^T$ 应用一次预处理，得到

$$
z=P_{\mathrm{BJ}}^{-1}v
=
\frac{1}{11}[1,7,5,13]^T.
$$

这个 $z$ 是预处理器对向量 $v$ 的作用结果。最终电流 $x$ 仍由 GMRES 配合完整矩阵 $A$ 求得。

### 2.5 实际构造与应用

建立阶段可以按如下步骤实现。

1. 从每个盒子取得全局 RWG 编号列表。
2. 建立该块的“全局编号到局部编号”映射。
3. 从近场行中抽取列号属于本块的元素，填入复数稠密矩阵。
4. 对局部矩阵进行带主元选取的通用 LU 分解。
5. 保存块编号列表、LU 因子和置换信息。

设某个局部分解满足

$$
\Pi_b B_b=L_bU_b,
$$

其中 $\Pi_b$ 是行置换。应用时依次求解

$$
L_bw_b=\Pi_bv_b,\qquad U_bz_b=w_b.
$$

各块独立，适合在块之间并行。CFIE 的局部块应按一般复数非对称矩阵处理。

示意伪代码如下。

~~~text
build:
    for each block:
        collect global RWG IDs
        extract the local complex matrix
        compute pivoted LU
        retain IDs, factors, and pivot information

apply(v, z):
    for each block in parallel:
        gather v_block
        solve the stored LU system
        scatter the result into z
~~~

### 2.6 时间和内存成本

设第 $b$ 块有 $n_b$ 个未知量。采用稠密局部分解时，主要成本为

$$
T_{\mathrm{setup}}\sim O\!\left(\sum_b n_b^3\right),
$$

$$
T_{\mathrm{apply}}\sim O\!\left(\sum_b n_b^2\right),
\qquad
M_{\mathrm{factor}}\sim O\!\left(\sum_b n_b^2\right).
$$

若各块大小约为 $q$，总未知量为 $N$，则可写成

$$
T_{\mathrm{setup}}\sim O(Nq^2),\quad
T_{\mathrm{apply}}\sim O(Nq),\quad
M_{\mathrm{factor}}\sim O(Nq).
$$

例如，取 $N=16384$，仅计算每个复数双精度元素占 16 字节的稠密因子有效载荷。

| 每块未知量 $q$ | 块数 | 因子数值存储 |
| ---: | ---: | ---: |
| 32 | 512 | 8 MiB |
| 64 | 256 | 16 MiB |
| 128 | 128 | 32 MiB |

此表是存储量推算，未计入编号、主元、容器及工作空间。块大小翻倍时，均匀分块模型中的建立成本约增加到 4 倍，应用成本和因子存储约增加到 2 倍。

### 2.7 适合和受限的场景

块 Jacobi 适合优先验证预处理接口、利用已有盒子分组，以及对块间并行效率要求较高的场景。

当影响收敛的强耦合大量跨越块边界时，局部块预处理可能改善有限。可以用更大空间块进行对比，并同时观察建立成本、内存和总求解时间。

## 3. 近场 ILUT 的数学原理

### 3.1 近场 ILUT 近似什么

近场 ILUT 从整个近场稀疏矩阵出发，构造

$$
A_{\mathrm{near}}\approx LU.
$$

$L$ 是下三角因子，$U$ 是上三角因子。ILUT 通过阈值策略控制因子的稀疏程度，使分解和应用成本适合迭代求解。

在暂不考虑重排序与缩放的记号下，取

$$
P_{\mathrm{ILUT}}=LU.
$$

应用一次预处理，就是求解

$$
Lw=v,\qquad Uz=w.
$$

对于完整系统，有

$$
AP^{-1}
=
I+
\left(A_{\mathrm{near}}-LU\right)P^{-1}
+
A_{\mathrm{far}}P^{-1}.
$$

这说明预处理效果同时受到不完全分解误差和远场耦合影响。减小阈值通常会保留更多消元信息，近似质量还受填充上限、排序和主元影响，最终效果应通过原方程残差和总时间衡量。

### 3.2 “双阈值”分别控制什么

ILUT 的两个基本控制量是数值丢弃阈值和保留量上限。Saad 的原始工作以这两种策略组合控制不完全分解。[Saad，ILUT 原始论文](https://doi.org/10.1002/nla.1680010405)

**数值阈值 $\tau$**

消元中出现幅值很小的候选量时，根据相对尺度丢弃这些量。例如，对于行系数筛选，可以用如下形式说明其含义。

$$
|w_j|<\tau\sigma_i,
$$

其中 $\sigma_i$ 是第 $i$ 行的尺度。一种常见定义是原始行非零元素幅值的平均值。

$$
\sigma_i=
\frac{1}{m_i}
\sum_{j:a_{ij}\ne0}|a_{ij}|.
$$

复数元素使用模长参与比较。不同实现可使用行平均模长、行二范数等尺度，并对下三角消元乘子采用单独的丢弃规则。上式用于说明行系数的相对筛选，具体零行、乘子及对角线处理按选定实现执行。

**保留量上限 $p$**

在一行消元完成后，分别从 $L$ 部分和 $U$ 的非对角部分保留幅值最大的若干项，对角项单独保留。这个限制直接控制因子增长。

一般而言，较小的 $\tau$ 和较大的保留量有利于获得更精细的因子，也会增加资源消耗；对最终 GMRES 时间的影响需要结合应用成本测量。

Eigen 的 IncompleteLUT 类说明介绍了这两种筛选，并使用 **fillfactor** 相对于原矩阵非零量控制填充。查阅时，类说明采用行平均模长的表述，而对应开发版源码对上三角候选使用原始行二范数缩放，对消元乘子单独比较阈值。实际接入应固定库版本，并核对该版本的行尺度、乘子丢弃与填充定义，记录实际因子非零量。[Eigen IncompleteLUT 文档](https://libeigen.gitlab.io/eigen/docs-nightly/classEigen_1_1IncompleteLUT.html)、[对应源码](https://libeigen.gitlab.io/eigen/docs-nightly/IncompleteLUT_8h_source.html)

### 3.3 ILU(0)、ILU(k) 和 ILUT 的关系

| 名称 | 填充的主要控制依据 |
| --- | --- |
| ILU(0) | 因子沿用给定的非零模式 |
| ILU(k) | 根据图上的填充层次保留元素 |
| ILUT | 结合数值阈值与保留量控制元素 |

这三者的参数含义需要分别解释。例如，ILU(k) 中的 $k=2$ 表示图填充层次，ILUT 的 fillfactor 为 2 表示某种实现中的相对填充控制。

FEKO 的 CG 卡说明也区分了 MLFMM 的 ILU **level-of-fill** 与 FEM 相关的 ILUT 阈值。本文讨论的是在自研 MLFMA 中对近场矩阵构造通用 ILUT，FEKO 界面的选项应按对应版本的文档解释。[FEKO CG 卡参数说明](https://2022.help.altair.com/2022/feko/topics/feko/user_guide/appendix/editfeko_cards/control/card_cg_feko_r.htm)

### 3.4 为什么消元会产生填充

考虑示意矩阵

$$
A_{\mathrm{near}}=
\begin{bmatrix}
4&1&1\\
1&4&0\\
1&0&4
\end{bmatrix}.
$$

消去第 1 列后，第 2 行第 3 列产生

$$
a_{23}^{(1)}
=
a_{23}
-
\frac{a_{21}}{a_{11}}a_{13}
=
0-\frac14
=
-\frac14.
$$

原来为零的位置出现了消元填充。

ILU(0) 根据给定模式限制这个条目。ILUT 可以根据它的数值大小与保留量决定是否留下它。若该条目对近场逆作用较重要，保留它可能提高预处理质量。

这也解释了 ILUT 相比简单空间分块的潜力：消元能够在近场图上建立新的代数联系，信息传播范围取决于排序、填充和丢弃规则。

### 3.5 构造过程

一个适合本项目的流程如下。

~~~text
build:
    copy the explicit CFIE near-field matrix
    validate dimensions, indices, and diagonal entries
    sort each sparse row and merge repeated column entries
    choose optional scaling and ordering
    perform incomplete LU elimination
    drop small candidates according to the implementation's rules
    limit retained entries in each row
    store factors and all ordering/scaling information

apply(v, z):
    transform v using the saved ordering/scaling
    solve the lower triangular system
    solve the upper triangular system
    transform the result back to physical unknown ordering
~~~

建立阶段应检测分解状态、零主元和异常数值。当前 CFIE 矩阵是复数矩阵，具体实现需要支持复数双精度的一般稀疏系统。

对于很小的主元，可评估重排序、缩放、调整填充或仅对预处理副本作对角移位。采用移位时，原始矩阵乘法仍使用原来的 $A$，并以原方程残差验收。

### 3.6 重排序和缩放如何参与应用

为了说明变换的一致性，设 $Q$ 为固定的重排序矩阵，$D_r$、$D_c$ 为可逆对角缩放矩阵。

$$
\widehat A_{\mathrm{near}}
=
D_r Q A_{\mathrm{near}}Q^T D_c
\approx LU.
$$

由此得到的物理编号下预处理器近似为

$$
P=
Q^T D_r^{-1}LU D_c^{-1}Q.
$$

其逆作用为

$$
P^{-1}v
=
Q^T D_c U^{-1}L^{-1}D_rQv.
$$

实现时依次进行右端项变换、前代、回代和结果恢复。这组公式假设分解中没有另外引入置换；具体库如包含额外主元置换，应使用其完整求解接口。

### 3.7 参数怎样开始选

下面给出建议的首轮试验范围，用于寻找本模型的合适配置。

| 参数 | 可比较的起点 | 主要影响 |
| --- | --- | --- |
| droptol / $\tau$ | $10^{-2}$、$10^{-3}$、$10^{-4}$ | 数值丢弃强度 |
| fillfactor 接口 | 2、5、10 | 因子填充和内存 |
| 排序 | 当前编号与一种选定重排序比较 | 消元顺序和主元表现 |
| 缩放 | 原始矩阵与明确记录的均衡化方案比较 | 不同行列的数值尺度 |

可以先比较 $\tau=10^{-3}$、fillfactor 为 5 的配置，再根据真实残差、分解状态、内存和总时间调整。这些数值是工程试验起点。

应记录实际因子填充比

$$
\rho=
\frac{\operatorname{nnz}(L)+\operatorname{nnz}(U)}
{\operatorname{nnz}(A_{\mathrm{near}})}.
$$

当 $L$ 的单位对角线采用隐式存储时，应统一统计口径。不同库对 fillfactor 的解释可能不同，实际 $\rho$ 更适合做跨配置比较。

还应把两个容差分别记录。

- $\tau$ 控制 ILUT 分解过程中保留哪些信息。
- GMRES 的 tol_rel 控制线性系统求解何时达到收敛判据。

### 3.8 内存与应用成本

记近场非零量为 $s$，两组三角因子的存储非零量为 $f$。

$$
M_{\mathrm{factor}}\sim O(f),
\qquad
T_{\mathrm{apply}}\sim O(f).
$$

建立成本取决于动态填充、行交集、排序和丢弃操作，通常需要实际计时。

以复数双精度数值和 32 位列号为例，每个显式因子条目的基本有效载荷约为 $16+4=20$ 字节，还需要行指针、置换、工作空间和容器开销。原始近场矩阵也继续占用存储。

三角回代具有数据依赖。并行实现可利用消元层次、子域分解或并行稀疏库，但加速效果依赖具体实现。块 Jacobi 的块间并行通常更容易组织。

## 4. 两种方法怎样比较

| 比较项 | 块 Jacobi | 近场 ILUT |
| --- | --- | --- |
| 构造对象 | 一组局部对角块 | 整个近场稀疏矩阵 |
| 直接利用的耦合 | 块内部 | 近场图上的耦合 |
| 消元填充 | 保存在各稠密块中 | 动态产生并受阈值控制 |
| 主要调节量 | 分组方式、最大块大小 | 丢弃阈值、填充、排序和缩放 |
| 建立开销 | 由局部块规模决定 | 由近场模式及动态填充决定 |
| 应用开销 | 多个小块的局部求解 | 两次稀疏三角求解 |
| 并行组织 | 块间容易并行 | 需要处理三角依赖 |
| 常见受限因素 | 跨块耦合 | 丢弃误差、主元问题及近场覆盖范围 |

在同一个模型上，ILUT 可能减少更多迭代，但较少的迭代次数不保证较短的总时间。应按

$
T_{\mathrm{total}}
=
T_{\mathrm{assemble}}
+
T_{\mathrm{setup}}
+
\sum_{k=1}^{n_{\mathrm{iter}}}
\left(
T_{\mathrm{MLFMA},k}
+
T_{\mathrm{apply},k}
+
T_{\mathrm{orth},k}
\right)
+
T_{\mathrm{extra}}
$

统计完整线性系统的求解成本。正交化成本来自 GMRES 的 Krylov 基处理，$T_{\mathrm{extra}}$ 包括初始残差、重启及最终残差复核、右预处理解恢复和其他一次性工作。远场结果计算等后处理开销可另列。

## 5. 怎样接到当前 GMRES

### 5.1 左预处理

左预处理系统为

$$
P^{-1}Ax=P^{-1}b.
$$

可以把原来的矩阵乘法包装为

~~~text
leftProduct(x):
    temporary = A(x)
    return applyPreconditioner(temporary)

leftRhs = applyPreconditioner(b)
solve leftProduct(x) = leftRhs
~~~

当前项目的 Calderón 路径已经使用了“先计算完整 Ax，再应用预处理”的回调组织方式，可参考其数据流。[已有左预处理调用](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:414)

左预处理 GMRES 通常监视的量类似

$$
\frac{\|P^{-1}(b-Ax)\|_2}{\|P^{-1}b\|_2}.
$$

最终验收还应计算原方程残差

$$
r=b-Ax.
$$

### 5.2 固定右预处理

对于零初值，可以求解

$$
AP^{-1}y=b,
\qquad
x=P^{-1}y.
$$

相应的数据流为

~~~text
rightProduct(y):
    temporary = applyPreconditioner(y)
    return A(temporary)

start y at zero
solve rightProduct(y) = b
x = applyPreconditioner(y)
~~~

GMRES 内部此时更新的是辅助未知量 $y$。电流、远场和 RCS 计算使用恢复后的 $x$。

对于非零物理初值 $x_0$，可用修正形式。

$$
r_0=b-Ax_0,
$$

$$
AP^{-1}y=r_0,\qquad y_0=0,
$$

$$
x=x_0+P^{-1}y.
$$

如果内层 GMRES 相对于 $\|r_0\|$ 归一化，而最终目标相对于 $\|b\|$ 归一化，则容差需要相应换算，或以最终原方程残差明确验收。

固定的块 LU 或 ILUT 因子可以配合普通 GMRES。预处理作用随迭代发生变化时，应评估 FGMRES 等允许可变预处理的算法。

### 5.3 原方程残差的验收

建议将原方程验收写为

$$
\|b-Ax\|_2
\le
\max\left(
\varepsilon_{\mathrm{abs}},
\varepsilon_{\mathrm{rel}}\|b\|_2
\right).
$$

同时输出相对残差，便于不同配置比较。

$$
r_{\mathrm{rel}}
=
\frac{\|b-Ax\|_2}{\|b\|_2}.
$$

当右端项很小时，应明确绝对容差和归一化分母的处理规则。

本文中的 $A$ 是程序实际使用的完整 MLFMA 算子。网格离散误差和多极近似误差还需要通过额外精度对比评估。

## 6. 当前代码的具体接入位置

### 6.1 近场数据需要怎样整理

当前存储为两组平行的逐行数组。

~~~cpp
std::vector<std::vector<int>> Z_near_id;
std::vector<std::vector<std::complex<double>>> Z_near;
~~~

第 $i$ 行的第 $k$ 个值对应关系为

$$
j=\text{Z\_near\_id}[i][k],
\qquad
A_{\mathrm{near}}(i,j)=\text{Z\_near}[i][k].
$$

构造预处理器时可建立独立的因子矩阵副本。原始近场数据参与每次完整 Ax 的计算。[原始近场矩阵乘法](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:245)

近场装配会依次遍历近邻盒子和自身盒子，行内列号通常没有排序。对 ILUT 输入，可整理为所选库要求的规范稀疏格式，通常包括列号排序、合并重复条目、合法索引及对角线检查。

块 Jacobi 则需要保存盒子内全局 RWG 编号到局部块编号的映射，按实际 rwgid 列表提取与回写。

### 6.2 预处理器何时建立

在 CFIE 近场装配完成之后、进入各入射方向求解之前，建立一次预处理器较自然。当前入口先装配近场，再进入相应 RCS 流程。[CFIE 装配与求解顺序](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:74)

同一个 $A$ 下的不同入射方向和极化只改变右端项，具备复用数值因子的条件。若上层流程重新创建求解器，复用还需要在对象生命周期和缓存中实现。

以下变化通常要求重建数值因子。

- 频率、几何或材料发生变化。
- CFIE 组合系数发生变化。
- 近场分区、求积设置或矩阵条目发生变化。
- 块分组或 ILUT 参数发生变化。

拓扑和排序信息可在确认稀疏结构相同、且所选库支持时复用。

### 6.3 接口与生命周期

可围绕两个职责设计接口。

~~~text
build(nearField, groupingOrOptions)
apply(inputVector, outputVector)
~~~

因子对象拥有自己的编号映射、分解和置换。应用时的临时向量由各个求解过程分别管理。并发处理多个右端项时，要同时核对库的求解工作空间是否支持共享。

当前 CFIE 求解入口直接将原始 Ax 交给 GMRES。现有 Calderón 分支为 PMCHWT 提供专门预处理，块 Jacobi 和 ILUT 需要单独接入。[当前迭代入口](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:389)

### 6.4 需要明确的维数和容差细节

对 PEC-CFIE，未知量维数为 $N$。当前一处近场调用旁的注释写有 2N，但实际 CFIE 近场分配按 N 行执行。以实际装配和求解维数为准。[CFIE 行分配](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/Zmartix.h:414)

扩展至 PMCHWT 时，块通常要同时包含同一区域的电流与磁流未知量，以覆盖局部电磁流耦合。

当前标准静态 RCS 调用中的参数为重启维数 mr=50、tol_rel=$10^{-4}$、tol_abs=$10^{-8}$。[当前参数](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/RCS.h:315)

还需注意当前 GMRES 实现的以下行为。

1. error 按 $\|r\|/\|rhs\|$ 归一化。
2. 该 error 同时与 tol_rel、tol_abs 比较，所以当前 tol_abs 参与的是归一化残差判断。
3. mr 是每次重启的 Krylov 子空间维数。
4. itr_max 限制总 Arnoldi 步数。
5. 普通路径的原方程残差复核受 requireConvergence 控制，其默认值为 false。

接入预处理器时，可将第 5.3 节的原方程残差作为独立验收条件，明确相对与绝对容差的含义。[GMRES 归一化比较](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:94)、[迭代计数](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:113)、[原方程残差复核](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:398)

## 7. 结合无人机与编队模型怎样评估

### 7.1 建议的实施顺序

先采用最细层盒子块 Jacobi，验证分组、LU 应用和原方程残差。随后比较父层分组，评估块规模增加带来的收益。

再在相同近场矩阵上测试 ILUT，例如比较以下三组起点。

| 方案 | droptol | fillfactor |
| --- | ---: | ---: |
| 较轻的因子 | $10^{-2}$ | 2 |
| 中等因子 | $10^{-3}$ | 5 |
| 较精细的因子 | $10^{-4}$ | 10 |

这些组合只定义对比试验，不预先指定性能优劣。实际因子内存、分解稳定性和总时间决定采用哪一组。

### 7.2 对多架编队的影响

当飞机间距较大、架间耦合主要由远场处理时，近场预处理器主要改善各机及其局部区域的求解。若困难模式来自较长尺度的相互作用，局部方法可能出现收益平台。

当多个目标距离较近，近场矩阵可能包含更多跨目标条目。ILUT 能利用这些显式条目，实际效果取决于排序和保留量。

因此，单机上的迭代改善比例需要在 3 架、6 架、10 架模型上重新测量。

### 7.3 建议记录的指标

评估输入采用已通过闭合曲面检查的网格，固定频率、材料、CFIE 系数、入射条件、MLFMA 精度及 GMRES 容差。

| 指标 | 作用 |
| --- | --- |
| 原始近场非零量 | 确认相同输入规模 |
| 建立预处理器时间 | 衡量一次性成本 |
| 实际块大小或因子填充比 | 解释内存增长 |
| 因子内存与总峰值内存 | 检查可承受规模 |
| 总 Arnoldi 步数与重启次数 | 观察迭代行为 |
| 一次 apply 的成本 | 判断预处理开销 |
| 完整求解总时间 | 衡量最终效率 |
| 原方程相对与绝对残差 | 检查求解精度 |
| 复远场或 RCS 差异 | 核验工程输出 |

对于零陷附近的 RCS，可结合复远场或线性功率误差评价，避免只用极小值附近的 dB 差异作结论。

同一矩阵有多个右端项时，统计

$$
T_{\mathrm{all}}
=
T_{\mathrm{assemble}}
+
T_{\mathrm{setup}}
+
\sum_{q=1}^{Q}T_{\mathrm{solve},q}.
$$

预处理器的建立成本可由多个右端项共同分摊，这对扫角和双极化 RCS 计算尤其值得测量。

## 8. 选择建议

如果目标是以较小开发量建立可靠的预处理流程，最细层盒子块 Jacobi 是合适的起点。重点核对编号映射、局部分解和应用结果。

如果块 Jacobi 的跨块耦合限制较明显，同时可接受更多建立成本和因子存储，可测试近场 ILUT。重点核对稀疏输入、丢弃参数、主元状态以及原方程残差。

两种方案最终都应按“达到同一原方程精度所需的总时间与峰值内存”进行比较。

## 9. 参考资料与代码定位

- [Saad，ILUT 原始论文，1994，DOI 10.1002/nla.1680010405](https://doi.org/10.1002/nla.1680010405)
- [作者公开的 ILUT 技术报告](https://www-users.cse.umn.edu/~saad/PDF/umsi-92-38.pdf)
- [Eigen IncompleteLUT 官方说明](https://libeigen.gitlab.io/eigen/docs-nightly/classEigen_1_1IncompleteLUT.html)
- [PETSc 块 Jacobi 官方说明](https://petsc.org/release/manualpages/PC/PCBJACOBI/)
- [FEKO 2022.1.1 的 MLFMM 预处理器说明](https://2022.help.altair.com/2022.1.1/feko/html/topics/feko/user_guide/cadfeko/mlfmm_preconditioner_feko_c-cadfeko.htm)
- [FEKO CG 卡中的 ILU 与 ILUT 参数说明](https://2022.help.altair.com/2022/feko/topics/feko/user_guide/appendix/editfeko_cards/control/card_cg_feko_r.htm)
- [当前 MLFMA 求解器](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:389)
- [当前近场矩阵装配](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/Zmartix.h:414)
- [当前 GMRES 实现](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:73)
