# 文章中的 Maehly 近似方法

本文整理文章采用的 **Maehly 有理近似（Maehly rational approximation）**：在少量 Chebyshev 频率节点上计算感应电流，将其转换为 Chebyshev 展开系数，再构造分子、分母均以 Chebyshev 多项式表示的有理函数，以恢复频带内的电流响应。

内容依据工程中的两份论文源码：

- [TAP 长文](D:/Latex_templates/Fast_Wideband_Electromagnetic_Scattering_Computation_for_Moving_Multi_Targets_Using_the_Maehly_ACA_MoM_Algorithm/TAP_LaTeX_Template.tex:109)：第 III-A、III-B、III-C 节给出节点选择、系数推导和算法流程。
- [AWPL 精简版](D:/Latex_templates/Fast_Wideband_Electromagnetic_Scattering_Computation_for_Moving_Multi_Targets_Using_the_Maehly_ACA_MoM_Algorithm/AWPL_Maehly_ACA_MoM.tex)：第 II-C 节给出节点映射和最终有理近似形式。

下文保留文章的方法思路，对原文中不一致的变量和公式作了明确标注与数学整理。系数匹配过程中的补充推导属于本文档的解释，不代表论文已经提供了全部实现参数。

## 1. 近似对象与符号

文章的频域矩量法（Method of Moments，MoM）方程为

$$
\mathbf Z_t(k)\mathbf I_t(k)=\mathbf V_t(k),
$$

其中 $k$ 为波数，$t$ 表示目标运动构型对应的离散时刻，$\mathbf Z_t$、$\mathbf I_t$ 和 $\mathbf V_t$ 分别为阻抗矩阵、感应电流系数向量和激励向量。Maehly 近似作用于求解得到的复电流频率响应。

为展开系数推导，先固定一个时刻 $t$ 和一个电流分量 $s$，定义标量函数

$$
g(x)=I_s(k(x),t).
$$

以下暂时省略系数对 $s,t$ 的依赖，最后再恢复完整下标。

| 符号 | 含义 |
| --- | --- |
| $[k_a,k_b]$ | 待重构的物理波数区间 |
| $x\in[-1,1]$ | 归一化波数 |
| $n$ | 实际求解电流的 Chebyshev 节点数量 |
| $T_\ell(x)$ | 第 $\ell$ 阶第一类 Chebyshev 多项式 |
| $c_\ell$ | 电流的 Chebyshev 展开系数，通常为复数 |
| $L,M$ | 有理近似的分子阶数和分母阶数 |
| $a_\ell,b_j$ | 分子系数和分母系数，取 $b_0=1$ |
| $N,N_t,m$ | 空间未知量数、离散时刻数、激励矩阵的 ACA 数值秩 |

## 2. 波数归一化与频率节点

将物理波数区间映射到 Chebyshev 多项式的标准区间：

$$
x=\frac{2k-(k_a+k_b)}{k_b-k_a},
\qquad
k(x)=\frac{k_b-k_a}{2}x+\frac{k_a+k_b}{2}.
$$

取 $T_n(x)$ 的 $n$ 个零点作为归一化采样节点：

$$
x_i=\cos\theta_i,
\qquad
\theta_i=\frac{(i-\tfrac12)\pi}{n},
\qquad i=1,2,\ldots,n.
$$

对应的物理波数为

$$
k_i=\frac{k_b-k_a}{2}x_i+\frac{k_a+k_b}{2}.
$$

在每个 $k_i$ 处求解电流，得到当前分量与时刻的样本

$$
g_i=I_s(k_i,t).
$$

这一步对应 TAP 长文中的 `kfanwei`、`kjihe`、`kquzhi` 三个公式标签，以及 AWPL 版的 `eq:cheb_root`、`eq:cheb_map`。

## 3. 构造 Chebyshev 展开

第一类 Chebyshev 多项式满足

$$
T_0(x)=1,\qquad T_1(x)=x,
$$

$$
T_{\ell+1}(x)=2xT_\ell(x)-T_{\ell-1}(x),
\qquad \ell\geq1,
$$

且 $T_\ell(\cos\theta)=\cos(\ell\theta)$。

采用常数项取半的系数约定，由 $n$ 个样本计算

$$
c_\ell=\frac{2}{n}\sum_{i=1}^{n}g_i T_\ell(x_i)
=\frac{2}{n}\sum_{i=1}^{n}g_i\cos(\ell\theta_i),
\qquad \ell=0,1,\ldots,n-1.
$$

相应的有限展开为

$$
g_n(x)=\frac{c_0}{2}+\sum_{\ell=1}^{n-1}c_\ell T_\ell(x).
$$

这里 $c_0$ 也按 $2/n$ 计算，因此重构时使用 $c_0/2$。该约定将贯穿后续分子、分母系数公式。由离散样本得到的 $c_\ell$ 是有限插值展开的系数，不能直接视作未知连续响应的精确无限级数系数。

对应 TAP 长文的 `t0`、`ik`、`cl`。原文称本节为 “Minimax Approximation Technique”；其展示的步骤是 Chebyshev 节点采样及展开，未给出严格最小最大误差最优性的证明。

## 4. Maehly 有理近似

文章以如下有理函数近似电流响应：

$$
g(x)\approx R_{L,M}(x)=\frac{P_L(x)}{Q_M(x)},
$$

$$
P_L(x)=\sum_{\ell=0}^{L}a_\ell T_\ell(x),
\qquad
Q_M(x)=1+\sum_{j=1}^{M}b_jT_j(x).
$$

其中 $b_0=1$ 固定分子与分母的共同尺度。$M=0$ 时，这一表达式退化为多项式近似。

系数通过匹配乘积 $Q_M(x)g(x)$ 的 Chebyshev 系数确定：用其低阶系数构造 $P_L(x)$，并令随后 $M$ 个系数为零。对于一般响应，这并不意味着 $P_L-Q_Mg$ 在所有 $x$ 上恒等于零，也不保证有理函数严格穿过所有原始样本。

对应 TAP 长文的 `321`、`322`、`323`。

## 5. 分母系数的求解

使用 Chebyshev 多项式乘积恒等式

$$
T_p(x)T_q(x)=\frac12\left[T_{p+q}(x)+T_{|p-q|}(x)\right].
$$

在上述常数项取半的约定下，将乘积表示为

$$
Q_M(x)g(x)=d_0+\sum_{\ell=1}^{\infty}d_\ell T_\ell(x),
$$

其系数为

$$
d_0=\frac{c_0}{2}+\frac12\sum_{j=1}^{M}b_jc_j,
$$

$$
d_\ell=c_\ell+\frac12\sum_{j=1}^{M}
b_j\left(c_{\ell+j}+c_{|\ell-j|}\right),
\qquad \ell\geq1.
$$

以上可理解为无限展开的形式推导；实际计算时，对已获得的有限系数序列应用相同乘积关系，超出截断阶数的系数如何处理须明确约定。

由于分子阶数为 $L$，令

$$
d_{L+r}=0,\qquad r=1,2,\ldots,M,
$$

得到 $M$ 个分母未知数的线性系统：

$$
\sum_{j=1}^{M}
\left(c_{L+r+j}+c_{|L+r-j|}\right)b_j
=-2c_{L+r},
\qquad r=1,2,\ldots,M.
$$

即

$$
\mathbf A\mathbf b=\mathbf y,
\qquad
A_{rj}=c_{L+r+j}+c_{|L+r-j|},
\qquad
y_r=-2c_{L+r}.
$$

当 $L\geq M-1$ 时，下标 $L+r-j$ 非负，可写为原文公式 (19) 的矩阵形式：

$$
\begin{bmatrix}
c_{L+2}+c_L & c_{L+3}+c_{L-1} & \cdots & c_{L+M+1}+c_{L-M+1}\\
c_{L+3}+c_{L+1} & c_{L+4}+c_L & \cdots & c_{L+M+2}+c_{L-M+2}\\
\vdots & \vdots & \ddots & \vdots\\
c_{L+M+1}+c_{L+M-1} & c_{L+M+2}+c_{L+M-2} & \cdots & c_{L+2M}+c_L
\end{bmatrix}
\begin{bmatrix}b_1\\b_2\\\vdots\\b_M\end{bmatrix}
=-2\begin{bmatrix}c_{L+1}\\c_{L+2}\\\vdots\\c_{L+M}\end{bmatrix}.
$$

这一系统最高用到 $c_{L+2M}$。如果要求所有这些系数均直接来自第 3 节的 $n$ 点展开，一个充分条件是

$$
n-1\geq L+2M.
$$

这是上述系数构造的充分采样条件，不是所有 Maehly 实现通用的最少采样数。也可以明确以有限截断展开为输入，将截断阶数之外的系数设为零；此时求得的是该截断展开对应的有理近似，截断影响需要单独验证。两份源码均未说明各算例实际采用的 $L,M$ 或超阶系数处理方式。

对应 TAP 长文的 `324` 和 `326`。

## 6. 分子系数与最终重构

求得 $b_1,\ldots,b_M$ 后，取乘积的 $0$ 至 $L$ 阶系数：

$$
a_0=\frac{c_0}{2}+\frac12\sum_{j=1}^{M}b_jc_j,
$$

$$
a_\ell=c_\ell+\frac12\sum_{j=1}^{M}
b_j\left(c_{\ell+j}+c_{|\ell-j|}\right),
\qquad \ell=1,2,\ldots,L.
$$

例如，$L=2,M=1$ 时，分母方程为

$$
(c_4+c_2)b_1=-2c_3,
$$

只要 $c_4+c_2\neq0$，就有

$$
b_1=-\frac{2c_3}{c_4+c_2},
$$

$$
a_0=\frac{c_0}{2}+\frac12b_1c_1,
\qquad
a_1=c_1+\frac12b_1(c_2+c_0),
\qquad
a_2=c_2+\frac12b_1(c_3+c_1).
$$

该例仅用于说明系数计算，不代表文章算例采用这一阶数组合。

恢复时刻和电流分量下标，最终表达式为

$$
I_s(k,t)\approx
\frac{\displaystyle\sum_{\ell=0}^{L}a_{s,\ell}(t)T_\ell(x(k))}
{\displaystyle1+\sum_{j=1}^{M}b_{s,j}(t)T_j(x(k))},
\qquad k\in[k_a,k_b].
$$

对每个时刻和各个电流分量进行重构，即可获得电流向量 $\mathbf I(k,t)$，再由电流计算散射场和雷达散射截面（Radar Cross Section，RCS）。文章采用的是复电流重构；应保留电流的幅度和相位，再计算 RCS。

逐分量形式将文章的电流向量记号展开为标量有理函数。原文未说明不同电流分量是否使用公共分母，因此本文档不预设公共分母模型。

对应 TAP 长文的 `325`、`final`，以及 AWPL 版的 `eq:maehly`。

## 7. 与 ACA-MoM 的衔接

文章将自适应交叉近似（Adaptive Cross Approximation，ACA）与 Maehly 近似用于不同计算环节：

| 环节 | 文章中的作用 |
| --- | --- |
| Chebyshev 节点选择 | 确定需实际进行电磁求解的 $n$ 个频率节点 |
| Dual-ACA-MoM | 压缩多目标阻抗矩阵中的可压缩相互作用块 |
| MT-ACA-MoM | 利用多时刻激励矩阵的低秩结构减少线性系统求解次数 |
| Maehly 近似 | 由节点上的复电流重构频带内其他波数处的响应 |

在选定频率 $k_i$ 处，文中采用

$$
\mathbf V(k_i)\approx\mathbf C(k_i)\mathbf D(k_i),
\qquad
\mathbf C\in\mathbb C^{N\times m},
\quad
\mathbf D\in\mathbb C^{m\times N_t}.
$$

若这些时刻在一致的坐标表示下共享同一阻抗算子，可先求解

$$
\mathbf Z(k_i)\mathbf I'(k_i)=\mathbf C(k_i),
$$

再用

$$
\mathbf I(k_i)\approx\mathbf I'(k_i)\mathbf D(k_i)
$$

恢复该频率的多时刻电流。文章同时指出，相对位置改变会导致互耦阻抗块需要更新；当 $\mathbf Z_t(k_i)$ 随时刻改变时，上述共享算子的恢复式需要相应的分组或更新处理。

对每个已恢复的离散时刻，沿波数方向应用第 2 至第 6 节的 Maehly 过程。最终得到按“波数、时刻”排列的数据；有理函数的连续自变量是归一化波数 $x(k)$，时间在本文公式中作为构型参数。

```text
输入：波数区间、Chebyshev 节点数 n、有理阶数 L/M、离散时刻集合

1. 生成 x_i，并映射为物理波数 k_i。
2. 在各 k_i 上通过论文的 ACA-MoM 流程获得多时刻复电流。
3. 对每个时刻 t、每个电流分量 s：
   a. 由 I_s(k_i,t) 计算 Chebyshev 系数 c_l。
   b. 组装并求解 A b = y，得到分母系数。
   c. 由低阶乘积系数计算分子系数。
   d. 在目标波数网格上求值 P_L(x)/Q_M(x)。
4. 由重构电流计算散射场与 RCS。
输出：目标频率网格、离散时刻上的电流与散射响应。
```

## 8. 原文公式的整理说明

以下差异按 TAP 源码的公式标签定位，便于对照；未修改论文源码。

| 原文位置 | 原文问题 | 本文档采用的写法 |
| --- | --- | --- |
| `kfanwei`、`kjihe` | 物理波数和归一化波数均写为 $k$ 或 $k_i$ | 分别使用 $k,k_i$ 与 $x,x_i$ |
| `t0` | 给定递推范围从 2 开始，未覆盖由 $T_0,T_1$ 计算 $T_2$ | 使用 $\ell\geq1$ |
| `ik` | 求和从 1 开始却减去 $c_0/2$，与后续展开的常数项约定不一致 | 使用 $c_0/2+\sum_{\ell=1}^{n-1}c_\ell T_\ell$ |
| `cl` | 系数 $c_\ell$ 的求和项写成 $T_i(k_i)$，未体现系数阶数 $\ell$ | 使用 $T_\ell(x_i)$ |
| `323` 前的乘积恒等式 | 第二项下标写成 $\lvert p+q\rvert$ | 使用 $\lvert p-q\rvert$ |
| `322`、`323` | 将一般近似关系写为全函数残差恒等于零 | 用有限阶 Chebyshev 系数匹配解释 |
| `325` | 相较前一式 `324`，额外出现 $b_i c_0/4$，且 $c_{i-j}$ 未处理负下标 | 按第 5、6 节一致的乘积系数计算，不另加该项 |
| `326`，即公式 (19) | 系数矩阵直接使用 $c_{L+r-j}$ | 给出带绝对值的通式，并说明原矩阵适用的阶数条件 |
| `threeA` 后的说明 | 将 $\mathbf I'\mathbf D$ 描述为 Chebyshev 时间展开 | 该式是低秩矩阵乘法恢复，Maehly 过程另沿波数进行 |
| `final`，即公式 (25) | $\tilde{k}(t)$ 容易混淆波数与时间依赖，系数下标不明确 | 使用 $x(k)$ 和 $a_{s,\ell}(t),b_{s,j}(t)$ |

## 9. 实现时需明确的参数

两份源码没有完整给出各算例的有理阶数、阶数选择规则、系数截断策略、重构误差阈值及分母接近零时的处理。文章中的频率采样数量不能单独确定这些参数。

实现时可补充以下数值检查：在未参与系数构造的频率点直接求解并比较复电流或散射场；检查分母系统的条件数；检查目标频带内 $Q_M(x)$ 是否接近零。若误差未满足要求，可增加节点、调整阶数或划分频带。这些是基于上述公式的实现建议，并非原文已经报告的验证流程。

本文给出的重构区间为 $[k_a,k_b]$。论文将部分步骤称为 “extrapolation”，但没有提供频带外预测误差的保证。

## 10. 论文引用的 Maehly 相关文献

以下书目信息取自工程 [Bibliography.bib](D:/Latex_templates/Fast_Wideband_Electromagnetic_Scattering_Computation_for_Moving_Multi_Targets_Using_the_Maehly_ACA_MoM_Algorithm/Bibliography.bib:482)，用于追溯论文的引用来源；本文档未另行核验这些文献全文。

1. Yu-Xi Zhu, Min Zhao, Zi He, and Da-Zhi Ding. “A Concise Maehly Approximation Implementation for Perturbated-MoM to Predict RCS of Uncertain Geometrical Targets.” *IEEE Antennas and Wireless Propagation Letters*, 23(7), 2026–2030, 2024. BibTeX key: `10472568`.
2. Ran Bao, Anqi Wang, and Zhixiang Huang. “Fast Frequency Sweep Analysis of a Dielectric Rough Surface by Maehly Approximation.” *IEEE Journal on Multiscale and Multiphysics Computational Techniques*, 2, 224–227, 2017. BibTeX key: `8240582`.
