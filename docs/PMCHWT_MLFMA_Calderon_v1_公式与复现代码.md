# PMCHWT–MLFMA 的 Calderón 预条件公式与复现代码

采用 Yan、Jin、Nie（2010）的 **CP-PMCHWT-v1**。现有 MLFMA 施加物理 PMCHWT，单波数辅助 MLFMA 施加细网格 EFIE，Buffa–Christiansen（BC）展开和混合 Gram 连接两者。按 **稠密复合 → 近场对照 → 多层远场 → 散射求解** 验收。现有多层远场在审核探针中尚未达到拟定精度，详见 §7。

首版范围为自由空间背景、普通各向同性均匀介质的闭合单界面、静态单站或双站。用现有 GMRES/CGS 求解。Yan 等在式（6）–（8）采用曲面 CRWG，此处按工程的平面三角形 RWG 作 Galerkin 离散。附件仅作为技术资料。以下为 C++ 实施清单。

## 1. 六篇附件的定位

| 资料 | 原文位置与本方案用途 |
| --- | --- |
| Yan、Jin、Nie，2010 | PDF 第 2–4 页，印刷 2376–2378，式（12）–（17）给出同波数恒等式、阻尼 EFIE 左乘及 RWG/BC 混合 Gram。式（16）是本方案的直接依据。v2/v3 的外层块和低频处理另有定义。 [论文](https://doi.org/10.1109/TAP.2010.2048881) |
| Cools、Andriulli、Michielssen，2011 | PDF 第 4–5 页，印刷 4582–4583，§III，尤其式（43）–（46），给出完整 PMCHWT 外算子与两组稳定迹空间的复合。用来交叉核对 Gram 行列、测试旋转和离散复合。 [论文](https://doi.org/10.1109/TAP.2011.2165465) |
| Tanaka、Niino、Nishimura，2024 | PDF 第 3–4 页，印刷 2580–2581，§II-C，式（16）–（27）区分 CMP、变量回代及 Krylov–Calderón（KCP）。其后 CBFM 将问题投影到宏基空间。本方案采用普通 RWG 物理解与 v1 的左乘。 [论文](https://doi.org/10.1109/TAP.2024.3362379) |
| Chen，2023 | PDF 第 4 页，印刷 8865，§III-B 把 MLFMA 用于介质模态问题中的矩阵向量乘。用于核对“保持积分方程及离散，仅替换乘法后端”的工程边界。 [论文](https://doi.org/10.1109/TAP.2023.3313310) |
| Gong 等，2026 | PDF 第 2–4 页，印刷 2198–2200，§II-A/B，给出 PMCHWT 的近远相互作用与频率导数处理。FDM/AWE 属于扫频近似，单频 Calderón 仍在当前频点分别构建物理算子和辅助算子。 [论文](https://doi.org/10.1109/TAP.2025.3632909) |
| Lv、Gong、Zhang、Hong，2014 | PDF 第 2–4 页，印刷 612–614，§II–III，讨论基于 PMCHWT 表面电流的频率/角度外推。支持把复电流和 RCS 分别用于验收。外推公式用于宽带、多角度应用。 [本地论文](<D:/CEM/PMCHWT/Efficient_Two-Dimensional_Extrapolation_Technique_of_Scattering_Problems_Involving_Dielectric_Objects_using_PMCHWT_Formulation.pdf>) |

## 2. 连续算子到项目中的弱矩阵

项目使用 $g_k(r)=e^{-{\rm i}kr}/(4\pi r)$。令 $R u=\hat n\times u$，$f_i$ 为原网格 RWG，$L_k$、$K_k$ 分别是旋转切向算子 $\mathcal T_k,\mathcal K_k$ 经 $R f_i$ 测试的弱矩阵。对 $L_k$，闭合面分部积分将梯度项变成负的散度乘积。

$$
(L_k)_{ij}={\rm i}k\iint g_k
\left(f_i\cdot f_j-\frac{(\operatorname{div}_\Gamma f_i)
(\operatorname{div}_\Gamma f_j)}{k^2}\right)dS'\,dS,\qquad
(K_k)_{ij}=-\iint f_i\cdot(\nabla_{\boldsymbol r}g_k\times f_j)dS'\,dS.
$$

这两项由 `OLK::L_operator`、`OLK::K_operator` 给出。项目的 `wave.etai()` 为 $\alpha=\eta_2/\eta_1$。设 $N$ 为原网格 RWG 数，则

$$
A_R=\begin{bmatrix}
L_{k_1}+\alpha L_{k_2}&-(K_{k_1}+K_{k_2})\\
K_{k_1}+K_{k_2}&L_{k_1}+\alpha^{-1}L_{k_2}
\end{bmatrix},\qquad
x=\begin{bmatrix}x_{\eta_1 J}\\x_M\end{bmatrix},\quad
A_Rx=b_R.
$$

`MoM::row` 和 `MLFMM::row` 都是 $N$。迭代向量长度为 $2N$。现有 `RHS::computeV_PMCHWT` 接收按 `initPW` 归一化的入射磁场，直接生成两段 RHS。远场继续使用 `I_solve` 与 `I_solve+N`。这两个接口的缩放与物理矩阵一起保留。

同波数的 Calderón 投影满足 $(I/2+D_k)^2=I/2+D_k$，其中 $D_k$ 取对角 $\mathcal K_k$、非对角 $\mathcal T_k,-\mathcal T_k$。展开 $D_k^2=I/4$ 得

$$
\mathcal T_k^2=\mathcal K_k^2-I/4,\qquad
\mathcal K_k\mathcal T_k+\mathcal T_k\mathcal K_k=0.
$$

取 $\operatorname{diag}(\mathcal T_\kappa,\mathcal T_\kappa)$ 左乘平衡后的连续 PMCHWT。离散时保留 $\mathcal T_\kappa\mathcal T_{k_j}$ 等混合波数乘积。按工程核符号取 $\kappa=k_1(1-0.01{\rm i})$，使辅助核含衰减因子 $e^{-0.01k_1r}$。物理矩阵使用原 $k_1,k_2,\alpha$。

令 $g_j^{BC}$ 为 BC 函数，$\widetilde f_a$ 为细网格 RWG，$N_f$ 为细网格 RWG 数。约定

$$
g_j^{BC}=\sum_{a=1}^{N_f}\widetilde f_a C_{aj},\qquad
G_{ij}=\int_\Gamma (R f_i)\cdot g_j^{BC}\,dS,\qquad
B_\kappa=C^{\mathsf T} L_\kappa^{\mathrm{fine}} C.
$$

$C$ 为 $N_f\times N$ 的实稀疏矩阵。$G$ 为 $N\times N$，行是原网格旋转 RWG 测试，列是 BC 展开。先解 $Gz=r_R$，再乘 $B_\kappa z$。于是

$$
Q=\operatorname{diag}(B_\kappa G^{-1},B_\kappa G^{-1}),\qquad
(QA_R)x=Qb_R.
$$

每个方程半区依次执行 $G^{-1}$、$C$、$L_\kappa^{\mathrm{fine}}$ 和 $C^{\mathsf T}$。转置来自实值 BC 的弱测试展开。固定 Gram 因子供所有 RHS 复用。$Q$ 非奇异时两系统同解，验收用原方程残差。

## 3. 在任务初始化中生成细网格、$C$ 和 $G$

全部实现使用 C++17。特殊函数沿用工程已有的 Boost 1.88.0，OpenMP 沿用现有编译器配置。任务继续通过 `readNasData` 和 `RWGGenerator::GenerateRWG` 获得原网格。启用预条件时，`CalderonGeometry` 直接从这些内存数据生成细网格、BC 展开矩阵 $C$ 和混合 Gram $G$，随后完成一次 Gram 分解。第 5 节给出完整的 C++ 清单。

每个粗三角形用三个共享边中点和一个面心细分为六片，子面继承粗面绕向。对原边 $e=(v_+,v_-)$，BC 函数支撑在端点的两个对偶胞元上。两段从原边中点连到相邻粗面面心的细边，各承载由 $v_+$ 胞元流向 $v_-$ 胞元的 $1/2$ 通量。位于原边上的两条细边通量为零。胞元内各子三角形的积分散度分别为 $\pm1/M_\pm$，$M_\pm$ 为对应子面数。零通量细边将每个胞元的邻接环切成路径，沿路径逐面平衡通量。 [Niemimäki、Kurz、Kettunen，§3.2，假设 3.1–3.3 与式（3.6b）](https://arxiv.org/pdf/1602.04385)

直接使用 `GenerateRWG` 产生的细 RWG 正负面。粗边方向由 `commonEdgeVertex1` 指向 `commonEdgeVertex2`，分别对应 $v_+$ 和 $v_-$。以细 RWG 正面向外的积分通量记 $q_{\tau e}$，细边长度为 $\ell_\tau$，则 $C_{\tau e}=\ell_e q_{\tau e}/\ell_\tau$。$C$ 的行按细网格 `rwgid`，列按粗网格 `rwgid`。在每个细面上，原始和细网格 RWG 都形如 $a(r-r_0)$，因此旋转配对的二次项相消。用细面重心处的 $(\hat n\times f_i)\cdot\widetilde f_\tau$ 乘细面面积，再乘 $C_{\tau e}$，即可逐面精确装配 $G_{ie}$。

细网格的点向量先定长，再建立面中的点指针。面向量填完后才生成细 RWG。几何对象在原网格生成成功后构造一次，批处理 H/V 在循环外共享该对象。

## 4. 让 MLFMA 传递实际复波数

`Code/AlgoMLFMM.h::computeTransferFactorMatrix` 当前用 `std::abs(kR)` 同时决定阶数和 Hankel 的参数。阶数是整数，可以按模值估计。转移函数必须保留 $\kappa R$ 或物理 $k_2R$ 的复值。否则 `m2m/l2l` 中的复指数、近场复 Green 核与远场转移不一致。这项修正同样适用于关闭预条件的有耗 MLFMA 基线。

在 `Code/Bessel.h` 的 `namespace ComplexBessel` 替换复参数批量函数，从衰减的第二类 Hankel 种子递推。工程取 $\mathbf R=\mathbf c_t-\mathbf c_s$，局部位移差为 $\boldsymbol\delta=(\mathbf r-\mathbf c_t)-(\mathbf r'-\mathbf c_s)$，角积分相位为 $e^{-{\rm i}k\hat s\cdot\boldsymbol\delta}$，转移保留 $(-{\rm i})^\ell$。由 $h_0^{(2)}(kR)={\rm i}e^{-{\rm i}kR}/(kR)$，Green 核的角积分比例为 $-{\rm i}k/(16\pi^2)$，乘 EFIE 的 ${\rm i}k$ 得 $k^2/(16\pi^2)$。 [NIST DLMF §10.49](https://dlmf.nist.gov/10.49) · [§10.51](https://dlmf.nist.gov/10.51)

```cpp
inline void spherical_hankel_2_array(
    int order, const std::complex<double>& z,
    std::vector<std::complex<double>>& h)
{
    using C = std::complex<double>;
    const C i(0.0, 1.0);
    const C inv = 1.0 / z;
    const C seed = std::exp(-i * z) * inv;
    h.resize(order + 1);
    h[0] = i * seed;
    if (order == 0) return;
    h[1] = seed * (i * inv - 1.0);
    for (int l = 1; l < order; ++l)
        h[l + 1] = (2.0 * l + 1.0) * inv * h[l] - h[l - 1];
}
```

在 `computeTransferFactorMatrix` 中先保留逐平移阶数上限，隔离复参数改动。用下方调用替换原 Hankel 调用，截断阶与角网格按 §7 单独校准。

```cpp
if (kR.imag() == 0.0)
    Bessel::spherical_hankel_2_array(L, std::abs(kR), h2_array);
else
    ComplexBessel::spherical_hankel_2_array(L, kR, h2_array);
```

同一函数在 `totalVec` 确定后、开启进度线程前写 `if (totalVec == 0) continue;`。细网格的小算例可以整层没有远亲，已有空转移表即可表示这种情形，进度计算也就不会除以零。

在 `computeBase_MLFMM` 中把形参 `const EMSource& wave` 换成 `double kAbs1, double kAbs2`，把两处 `buildAngularGrid(wave.k1_abs(), ...)` 和 `buildAngularGrid(wave.k2_abs(), ...)` 分别改用 `kAbs1`、`kAbs2`。当前唯一调用点在 `MLFMM::MLFMM`，传入 `wave.k1_abs(), wave.k2_abs()`。下面的辅助算子传入 `std::abs(kappa), 0.0`，仅建一套角度网格。其聚合、转移、插值位移相位和近场积分使用同一个复 $\kappa$。

## 5. C++ 辅助算子

拟建 `Code/CalderonV1.h`。在 VS 项目登记该头文件即可。$G$ 为实非对称矩阵，下面用标准容器进行行缩放、按列选主元和稀疏 LU。列索引集合只记录尚未选为主元的活动行，用于定位主元和需要更新的行。实因子直接对复右端前代、回代，两个方程半区使用同一份因子。几何对象在任务层构建，供 H/V 共用。辅助算子在每个 MLFMM 对象内构建一次，供所有入射角及 RHS 复用。记录 LU 的填充和峰值内存，原始 $G$ 的稀疏度只决定输入规模。

令 $D$ 为行最大绝对值的倒数对角阵，$P$ 为主元行置换，则分解 $PDG=LU$，求解时先对右端应用同样的 $PD$。固定因子对应线性映射 $G^{-1}$，两个外层 Krylov 求解器沿用 §6.2 的同一个左乘回调。

```cpp
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <array>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include "AlgoMLFMM.h"
#include "Operator.h"
#include "ProcessFMM.h"
#include "ProcessMLFMM.h"
#include "RWGGenerator.h"

class CalderonGramLU {
public:
    using Cx = std::complex<double>;
    using Rows = std::vector<std::map<int, double>>;

private:
    Rows lu_;
    std::vector<int> pivots_;
    std::vector<double> scales_;

public:
    void factor(Rows rows)
    {
        lu_ = std::move(rows);
        const int n = static_cast<int>(lu_.size());
        pivots_.resize(n);
        scales_.resize(n);
        std::vector<std::set<int>> active(n);
        for (int r = 0; r < n; ++r) {
            double scale = 0.0;
            for (const auto& [col, value] : lu_[r])
                scale = std::max(scale, std::abs(value));
            if (!(scale > 0.0))
                throw std::runtime_error("Calderon: zero Gram row");
            scales_[r] = scale;
            auto& row = lu_[r];
            for (auto it = row.begin(); it != row.end(); ) {
                it->second /= scale;
                if (it->second == 0.0) {
                    it = row.erase(it);
                } else {
                    active[it->first].insert(r);
                    ++it;
                }
            }
        }
        const double tol = 64.0 * std::numeric_limits<double>::epsilon();
        for (int k = 0; k < n; ++k) {
            int p = -1;
            double largest = 0.0;
            for (const int r : active[k]) {
                const double v = std::abs(lu_[r].find(k)->second);
                if (v > largest) {
                    p = r;
                    largest = v;
                }
            }
            if (!(largest > tol))
                throw std::runtime_error("Calderon: singular or ill-scaled Gram pivot");
            pivots_[k] = p;
            const auto& pivot = lu_[p];
            const auto diagonal = pivot.find(k);
            for (auto it = diagonal; it != pivot.end(); ++it)
                active[it->first].erase(p);
            for (const int r : active[k]) {
                auto& row = lu_[r];
                auto lower = row.find(k);
                const double multiplier = lower->second /= diagonal->second;
                for (auto it = std::next(diagonal); it != pivot.end(); ++it) {
                    const int j = it->first;
                    auto [entry, inserted] = row.try_emplace(j, 0.0);
                    entry->second -= multiplier * it->second;
                    if (entry->second == 0.0) {
                        row.erase(entry);
                        active[j].erase(r);
                    } else if (inserted) {
                        active[j].insert(r);
                    }
                }
            }
            active[k].clear();
        }
    }

    void solve(const Cx* rhs, Cx* z) const
    {
        const int n = static_cast<int>(pivots_.size());
        for (int k = 0; k < n; ++k) {
            const int r = pivots_[k];
            Cx value = rhs[r] / scales_[r];
            const auto stop = lu_[r].lower_bound(k);
            for (auto it = lu_[r].begin(); it != stop; ++it)
                value -= it->second * z[it->first];
            z[k] = value;
        }
        for (int k = n - 1; k >= 0; --k) {
            const auto& row = lu_[pivots_[k]];
            const auto diagonal = row.find(k);
            for (auto it = std::next(diagonal); it != row.end(); ++it)
                z[k] -= it->second * z[it->first];
            z[k] /= diagonal->second;
        }
    }
};

class CalderonGeometry {
public:
    using Cx = CalderonGramLU::Cx;
    using Rows = CalderonGramLU::Rows;

    std::vector<Point> finePoints;
    std::vector<FaceElement> fineFaces;
    std::vector<RWGBase> fineRwgs;
    Rows C;
    CalderonGramLU gramLU;
    const int n;

    CalderonGeometry(const CalderonGeometry&) = delete;
    CalderonGeometry& operator=(const CalderonGeometry&) = delete;

    CalderonGeometry(const std::vector<Point>& points,
                     const std::vector<FaceElement>& faces,
                     const std::vector<RWGBase>& rwgs)
        : n(static_cast<int>(rwgs.size()))
    {
        using Edge = std::pair<int, int>;
        const auto key = [](int a, int b) -> Edge {
            return {std::min(a, b), std::max(a, b)};
        };
        const auto crossPoint = [](const Point& a, const Point& b) -> Point {
            return {0, a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z,
                       a.x * b.y - a.y * b.x};
        };
        const auto dotPoint = [](const Point& a, const Point& b) {
            return a.x * b.x + a.y * b.y + a.z * b.z;
        };

        const int nv = static_cast<int>(points.size());
        const int nt = static_cast<int>(faces.size());
        const Point& origin = points.front();
        double volume6 = 0.0;
        for (const auto& f : faces)
            volume6 += dotPoint(*f.vertex1 - origin,
                crossPoint(*f.vertex2 - origin, *f.vertex3 - origin));
        if (!(volume6 > 0.0))
            throw std::invalid_argument("Calderon: outward winding required");

        finePoints.resize(points.size() + rwgs.size() + faces.size());
        for (int i = 0; i < nv; ++i) finePoints[i] = points[i];
        std::map<Edge, int> midpoint;
        for (const auto& e : rwgs) {
            const int a = static_cast<int>(e.commonEdgeVertex1 - points.data());
            const int b = static_cast<int>(e.commonEdgeVertex2 - points.data());
            const int m = nv + e.rwgid;
            finePoints[m] = (points[a] + points[b]) / 2.0;
            midpoint.emplace(key(a, b), m);
        }
        for (int t = 0; t < nt; ++t)
            finePoints[nv + n + t] = faces[t].triangleCenter;
        for (std::size_t i = 0; i < finePoints.size(); ++i)
            finePoints[i].id = static_cast<int>(i) + 1;

        fineFaces.reserve(6 * faces.size());
        std::vector<int> owner;
        owner.reserve(6 * faces.size());
        std::vector<int> cellSize(nv, 0);
        const auto addFace = [&](int v, int a, int b) {
            FaceElement f{};
            f.faceId = static_cast<int>(fineFaces.size()) + 1;
            f.vertex1 = &finePoints[v];
            f.vertex2 = &finePoints[a];
            f.vertex3 = &finePoints[b];
            const Point normal = crossPoint(*f.vertex2 - *f.vertex1,
                                            *f.vertex3 - *f.vertex1);
            const double area2 = std::hypot(normal.x, normal.y, normal.z);
            if (!(area2 > 0.0) || !std::isfinite(area2))
                throw std::runtime_error("Calderon: degenerate refined triangle");
            f.triangularArea = area2 / 2.0;
            f.externalNormalVector = normal / area2;
            f.triangleCenter = (*f.vertex1 + *f.vertex2 + *f.vertex3) / 3.0;
            fineFaces.push_back(f);
            owner.push_back(v);
            ++cellSize[v];
        };
        for (int t = 0; t < nt; ++t) {
            const auto& f = faces[t];
            const int vertices[] = {
                static_cast<int>(f.vertex1 - points.data()),
                static_cast<int>(f.vertex2 - points.data()),
                static_cast<int>(f.vertex3 - points.data())
            };
            const int center = nv + n + t;
            for (int k = 0; k < 3; ++k) {
                const int v = vertices[k];
                addFace(v, midpoint.at(key(v, vertices[(k + 1) % 3])), center);
                addFace(v, center, midpoint.at(key(v, vertices[(k + 2) % 3])));
            }
        }

        RWGOptions options;
        options.requireClosedSurface = true;
        RWGGenerationReport report;
        if (!RWGGenerator::GenerateRWG(fineFaces, finePoints, fineRwgs, options, report))
            throw std::runtime_error("Calderon: refined RWG generation failed: " + report.error);

        std::map<Edge, int> fineEdge;
        std::vector<std::array<int, 2>> adjacent(fineRwgs.size());
        std::vector<std::vector<std::pair<int, int>>> inside(fineFaces.size());
        for (const auto& f : fineRwgs) {
            const int e = f.rwgid;
            fineEdge.emplace(key(f.commonEdgeVertex1->id - 1,
                                 f.commonEdgeVertex2->id - 1), e);
            const int t = f.positiveFace->faceId - 1;
            const int u = f.negativeFace->faceId - 1;
            adjacent[e] = {t, u};
            if (owner[t] == owner[u]) {
                inside[t].emplace_back(u, e);
                inside[u].emplace_back(t, e);
            }
        }

        C.resize(fineRwgs.size());
        for (const auto& e : rwgs) {
            const int col = e.rwgid;
            const int a = static_cast<int>(e.commonEdgeVertex1 - points.data());
            const int b = static_cast<int>(e.commonEdgeVertex2 - points.data());
            const int mid = nv + col;
            std::map<int, double> fixedOut;
            const auto writeFlux = [&](int edge, double q) {
                if (q != 0.0)
                    C[edge].emplace(col, q * e.edgeLength / fineRwgs[edge].edgeLength);
            };
            for (const auto* parent : {e.positiveFace, e.negativeFace}) {
                const int center = nv + n + static_cast<int>(parent - faces.data());
                const int edge = fineEdge.at(key(mid, center));
                const auto [t, u] = adjacent[edge];
                const double q = owner[t] == a ? 0.5 : -0.5;
                writeFlux(edge, q);
                fixedOut[t] += q;
                fixedOut[u] -= q;
            }
            for (const int v : {a, b}) {
                const int cut = fineEdge.at(key(v, mid));
                int t = adjacent[cut][0];
                int previous = cut;
                const double target = (v == a ? 1.0 : -1.0) / cellSize[v];
                double incoming = 0.0;
                for (int step = 0; step < cellSize[v]; ++step) {
                    int next = -1, edge = -1;
                    for (const auto& [u, k] : inside[t])
                        if (k != previous && k != cut) {
                            next = u;
                            edge = k;
                            break;
                        }
                    const auto known = fixedOut.find(t);
                    const double outward = known == fixedOut.end() ? 0.0 : known->second;
                    const double q = target + incoming - outward;
                    if (step + 1 == cellSize[v]) {
                        if (edge >= 0 || std::abs(q) > 1e-12)
                            throw std::runtime_error("Calderon: BC flux does not close");
                        break;
                    }
                    if (edge < 0)
                        throw std::runtime_error("Calderon: incomplete BC vertex ring");
                    writeFlux(edge, adjacent[edge][0] == t ? q : -q);
                    incoming = q;
                    t = next;
                    previous = edge;
                }
            }
        }

        struct LocalBasis {
            int id;
            const Point* free;
            double scale;
        };
        const auto faceBasis = [](const std::vector<FaceElement>& mesh,
                                  const std::vector<RWGBase>& bases) {
            std::vector<std::vector<LocalBasis>> local(mesh.size());
            for (const auto& e : bases) {
                local[e.positiveFace - mesh.data()].push_back(
                    {e.rwgid, e.freeVertexPositive,
                     e.edgeLength / (2.0 * e.positiveFace->triangularArea)});
                local[e.negativeFace - mesh.data()].push_back(
                    {e.rwgid, e.freeVertexNegative,
                     -e.edgeLength / (2.0 * e.negativeFace->triangularArea)});
            }
            return local;
        };
        const auto coarseBasis = faceBasis(faces, rwgs);
        const auto fineBasis = faceBasis(fineFaces, fineRwgs);
        Rows G(n);
        for (std::size_t t = 0; t < fineFaces.size(); ++t) {
            const auto& f = fineFaces[t];
            for (const auto& i : coarseBasis[t / 6]) {
                const Point rotated = crossPoint(f.externalNormalVector,
                                                (f.triangleCenter - *i.free) * i.scale);
                for (const auto& a : fineBasis[t]) {
                    const double mass = f.triangularArea * a.scale *
                        dotPoint(rotated, f.triangleCenter - *a.free);
                    for (const auto& [j, coeff] : C[a.id])
                        G[i.id][j] += mass * coeff;
                }
            }
        }
        gramLU.factor(std::move(G));
    }
};

class CalderonV1 {
    using Cx = CalderonGeometry::Cx;
    using Vec = std::vector<Cx>;
    using Angles = std::vector<std::vector<double>>;
    using Waves = std::vector<std::vector<kp_Point>>;
    using Work = std::vector<std::vector<std::vector<Complex3D>>>;

    const CalderonGeometry& geo_;
    const Cx kappa_;
    OCTree tree_;
    int rows_, span_;
    Angles phi_, weights_;
    std::vector<double> phiWeights_;
    Waves kp_;
    std::vector<std::vector<InterpData>> interp_;
    std::vector<std::vector<std::vector<Cx>>> transfer_;
    std::vector<std::vector<Complex3D>> source_, test_;
    Work outgoing_, incoming_;
    std::vector<std::vector<std::pair<int, Cx>>> near_;
    Vec bc_, fineX_, fineY_;

    void applyFine(const Cx* x, Cx* y)
    {
        const int depth = tree_.maxLevel_;
        const auto& levels = tree_.octreeNodes_;
        const auto& leaves = levels[depth];
        ProcessMLFMM::clearSmBm(outgoing_, incoming_);
        ProcessMLFMM::mexp(outgoing_, leaves, source_, kp_[0], x, 0, depth);
        ProcessMLFMM::m2m(outgoing_, levels, kp_, interp_, depth, span_, kappa_);
        ProcessMLFMM::m2l(outgoing_, incoming_, levels, transfer_, kp_,
                         weights_, phiWeights_, phi_, depth, span_);
        ProcessMLFMM::l2l(incoming_, levels, kp_, phi_, interp_, depth, span_, kappa_);
        const Cx scale = kappa_ * kappa_ / (16.0 * Pi * Pi);
        const int leafCount = static_cast<int>(leaves.size());
#pragma omp parallel for schedule(dynamic)
        for (int t = 0; t < leafCount; ++t) {
            const auto& local = incoming_[depth - 2][t];
            for (const auto* f : leaves[t]->rwgIndices) {
                const int r = f->rwgid;
                Cx far{};
                for (std::size_t k = 0; k < local.size(); ++k)
                    far += dot(test_[r][k], local[k]);
                Cx value = scale * far;
                for (const auto& entry : near_[r])
                    value += entry.second * x[entry.first];
                y[r] = value;
            }
        }
    }

public:
    CalderonV1(const CalderonGeometry& geo, const EMSource& wave,
               const gaussPoints& gp, const std::string& nas)
        : geo_(geo), kappa_(wave.k1() * Cx(1.0, -0.01)),
          tree_(geo.fineRwgs, wave.wavelength(), nas),
          bc_(geo.n), fineX_(geo.fineRwgs.size()), fineY_(geo.fineRwgs.size())
    {
        const int depth = tree_.maxLevel_;
        const auto& levels = tree_.octreeNodes_;
        std::vector<int> orders, unusedOrders;
        Angles theta, unusedWeights, unusedTheta, unusedPhi;
        std::vector<double> unusedPhiWeights;
        Waves unusedKp;
        AlgoMLFMM::computeBase_MLFMM(
            levels, std::abs(kappa_), 0.0, 0, depth,
            static_cast<int>(geo.fineRwgs.size()), orders, unusedOrders, rows_, span_,
            weights_, unusedWeights, phiWeights_, unusedPhiWeights,
            theta, unusedTheta, phi_, unusedPhi, kp_, unusedKp);
        AlgoMLFMM::computeTransferFactorMatrix(
            transfer_, tree_.octreeNodesDRvec_, kp_, orders, depth, kappa_);
        AlgoMLFMM::computeInterpolationMatrix(interp_, kp_, theta, phi_, depth);
        const auto& leaves = levels[depth];
        ProcessFMM::computeVsmi_Vfmj_Die(
            source_, test_, leaves, kp_[0], kappa_, rows_, gp, 1.0, false);

        outgoing_.resize(span_);
        incoming_.resize(span_);
        for (int level = 2; level <= depth; ++level) {
            const auto nodes = levels[level].size();
            const auto samples = kp_[depth - level].size();
            outgoing_[level - 2].assign(nodes, std::vector<Complex3D>(samples));
            incoming_[level - 2].assign(nodes, std::vector<Complex3D>(samples));
        }
        near_.resize(rows_);
        const int leafCount = static_cast<int>(leaves.size());
#pragma omp parallel for schedule(dynamic)
        for (int t = 0; t < leafCount; ++t) {
            const auto* target = leaves[t];
            for (const auto* f : target->rwgIndices) {
                auto& entries = near_[f->rwgid];
                const auto fill = [&](const OCTree::Node* source) {
                    for (const auto* g : source->rwgIndices) {
                        Cx value{};
                        OLK::L_operator(f, g, kappa_, gp, value);
                        entries.emplace_back(g->rwgid, value);
                    }
                };
                fill(target);
                for (const auto* s : target->nearNeighbors) fill(s);
            }
        }
    }

    void apply(const Cx* input, Cx* output)
    {
        const int n = geo_.n;
        for (int channel = 0; channel < 2; ++channel) {
            const auto* r = input + channel * n;
            auto* q = output + channel * n;
            geo_.gramLU.solve(r, bc_.data());
            std::fill(fineX_.begin(), fineX_.end(), Cx{});
            for (int a = 0; a < rows_; ++a)
                for (const auto& [j, coeff] : geo_.C[a])
                    fineX_[a] += coeff * bc_[j];
            applyFine(fineX_.data(), fineY_.data());
            std::fill(q, q + n, Cx{});
            for (int a = 0; a < rows_; ++a)
                for (const auto& [j, coeff] : geo_.C[a])
                    q[j] += coeff * fineY_[a];
        }
    }
};
```

近块包括本叶和近邻，远块沿用各层远亲。两半区串行复用一套辅助工作区。

## 6. 接入主程序、批处理和 Krylov

### 6.1 任务入口与配置

配置项只加 `calderon_v1`，默认关闭，辅助阻尼固定为本文复现值 0.01。已有方案中拟建的共用入口可直接扩充。当前代码尚无该入口时，在 `Code/RCSExportConfig.h` 增加 `<cmath>` 并加入以下成员，供单任务和批任务共同调用。另在 `toCoreString()` 拼接 `_CalderonV1` 区分运行结果。

```cpp
bool useCalderonV1{false};

void finalizeTask(int algorithm, int equation, int solver, double frequency)
{
    if (algorithm < 0 || algorithm > 2 || equation < 0 || equation > 2 ||
        solver < 0 || solver > 1)
        throw std::invalid_argument("Invalid algorithm, equation or solver");
    selectAlgo = static_cast<selectAlgorithm>(algorithm);
    integralEqu = static_cast<IntegralEquation>(equation);
    material = equation == 2 ? materialType::Die : materialType::PEC;
    if (!isValid())
        throw std::invalid_argument("Invalid RCS task parameters");
    if (useCalderonV1) {
        const auto passive = [](const std::complex<double>& z) {
            return std::isfinite(z.real()) && std::isfinite(z.imag()) &&
                   z.real() > 0.0 && z.imag() <= 0.0;
        };
        if (algorithm != 2 || equation != 2 || useFSBMono ||
            !(frequency > 0.0) || !std::isfinite(frequency) ||
            !passive(epsilonR) || !passive(muR))
            throw std::invalid_argument(
                "Calderon v1 requires static MLFMA PMCHWT and passive material");
    }
}
```

`finalizeTask` 在配置完整、构造 `EMSource` 前调用一次。`isValid()` 已拒绝 PMCHWT 的三种运动模式，Calderón 分支只增加自身适用域检查。

| 位置 | 接法 |
| --- | --- |
| `Code/main.cpp:9,142,178,219,246` | `createRCSExportConfig` 仅组装通用字段，移除其算法编号检查、方程默认映射及内部 `validate()`。在 `main` 填完介质参数和功能开关后调用 `cfg.finalizeTask(selectAlgorithm, selectIntegralEqu, selectMatrixSolver, freq)`，替代现有的第二次 `cfg.validate()` 和后置求解器编号检查。介质 `wave.initDielectric` 移至校验成功之后。 |
| `Code/BatchRunner.h:32,70,107,170,545` | `SimTask`、`BatchConfig` 各加 `bool useCalderonV1{false};`。`parse` 增加 `else if (key == "calderon_v1") cfg.useCalderonV1 = parseBool(value);`。`generateTasks` 将字段复制给任务。`executeSingleTask` 将公用配置赋值移到读网格前，调用 `cfg.finalizeTask(task.selectAlgorithm, task.selectIntegralEqu, task.selectMatrixSolver, task.freq)`。H/V 循环只赋派生极化并构建对应波源和求解器。 |
| `Code/main.cpp`、`Code/BatchRunner.h::executeSingleTask` | 原网格 RWG 成功生成后执行下面的几何构建片段，位置在批任务 H/V 循环外。向现有 `MLFMM` 构造调用的末尾加 `cpData`。两个任务入口都使用同一顺序。 |
| `Code/MLFMM.h`、`Code/MLFMM.cpp:15,103,186` | 在头文件包含 `CalderonV1.h` 与 `<optional>`。加私有成员 `std::optional<CalderonV1> calderon_;`。构造参数末尾加 `const CalderonGeometry* cpData = nullptr`，定义处省略默认值。在介质分支 `initDIEWorkspace()` 后、启动任一 RCS 计算前执行 `if (cpData) calderon_.emplace(*cpData, wave, gausspoint, cfg.nasPath);`。 |
| `Code/MLFMA.vcxproj`、`Code/MLFMA.vcxproj.filters` | 登记 `CalderonV1.h`，使用项目已有的 Boost include 配置。 |

```cpp
std::optional<CalderonGeometry> cpGeometry;
const CalderonGeometry* cpData = nullptr;
if (cfg.useCalderonV1) {
    if (rwgReport.components.size() != 1)
        throw std::invalid_argument("Calderon v1 expects one closed interface");
    cpData = &cpGeometry.emplace(points, faces, rwgBases);
}
```

`rwgReport` 来自原网格生成。`cpGeometry` 须比 MLFMM 对象存活更久。错误交给任务级出口，乘法直接使用已构建数据。额外低概率防御先征得用户同意。

### 6.2 现有 `MLFMM::matrix_solver` 的具体接法

先修正默认 GMRES 的 Arnoldi 闭合处理。当前 `Code/GMRES.h:139–167` 在 $h_{k+1,k}$ 为零时退出，当前 Hessenberg 列尚未完成 Givens 旋转。对 $A=\bigl[\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\bigr]$、$b=(1,0)^{\mathsf T}$、零初值，现行顺序返回零解，调整后得到 $(0,1)^{\mathsf T}$。保留原 Givens 和残差重算代码，把原来的提前退出及下一向量归一化移到当前列 Givens 和内层收敛判断之后。

```cpp
if (h_next <= eps * rnorm) break;
auto* next_column = v.data() + static_cast<std::size_t>(k + 1) * n;
SolverVectorOps::for_each(n, [&](int i) { next_column[i] = w[i] / h_next; });
```

保留第 186 行起现有的局部 `ax` 定义，含 PEC/PMCHWT 分支和全部近远场计算。将 `ax` 定义结束后至函数末尾的求解器分派替换为以下代码。仅在一次 RHS 的求解入口选择模式，预条件回调内部始终直接执行 $QA_R$。GMRES 和 CGS 都使用普通的 `ax` 重载。

```cpp
using Cx = std::complex<double>;
const auto solve = [&](const auto& product, const Cx* b,
                       double absTol, double relTol) {
    if (matrixSolverType_ == 0)
        return MGMRES::mgmres(n, x, b, itr_max, mr, absTol, relTol, product);
    return MCGS::CGS::solve(n, x, b, itr_max, relTol, product);
};

if (!calderon_) {
    if (!solve(ax, rhs, tol_abs, tol_rel))
        std::cerr << "Krylov solver did not converge (MLFMM)\n";
    return;
}

std::vector<Cx> bLeft(n), raw(n);
auto& cp = *calderon_;
cp.apply(rhs, bLeft.data());
const auto leftProduct = [&](int dim, const Cx* in, Cx* out) {
    ax(dim, in, raw.data());
    cp.apply(raw.data(), out);
};
const bool leftConverged = solve(leftProduct, bLeft.data(), 0.0, 0.1 * tol_rel);

ax(n, x, raw.data());
for (int i = 0; i < n; ++i) raw[i] = rhs[i] - raw[i];
const double residual = SolverVectorOps::norm2(n, raw.data());
const double rhsNorm = SolverVectorOps::norm2(n, rhs);
const double bound = std::max(tol_abs, tol_rel * rhsNorm);
std::cout << "Calderon: transformed converged=" << leftConverged
          << ", original MLFMA residual=" << residual
          << ", physical tolerance=" << bound << '\n';
if (!(residual <= bound))
    throw std::runtime_error("Calderon: original PMCHWT residual exceeds tolerance");
```

内层 $0.1\,\mathrm{tol}_{rel}$ 是起始设置。由 $r_{\rm left}=Qr$，当 $Q$ 可逆且 $b\ne0$ 时，$\|r\|/\|b\|\le\kappa_2(Q)\,\|r_{\rm left}\|/\|Qb\|$。以原方程阈值接受解。现有 GMRES 两个阈值均比较归一化残差，左系统的 `absTol` 传零。CGS 走普通乘法接口。

由于预条件失败会从 `matrix_solver` 抛到任务层，`Code/RCS.h` 的 `computeDualStatic_PMCHWT` 和 `computeMonoStatic_PMCHWT` 中将对应的两组数组改用 RAII。保留原数组变量名和后续 J/M 拆分，移除这两个函数中配套的 `delete[]`。

```cpp
std::vector<std::complex<double>> solveStorage(totalRow), rhsStorage(totalRow);
auto* I_solve = solveStorage.data();
auto* Vec_R = rhsStorage.data();
```

完整调用顺序为 **任务配置一次校验 → 物理 NAS/RWG → 内存重心细分、BC、Gram 构建及分解 → 物理八叉树 → `MLFMM` 构建原 PMCHWT → `CalderonV1` 构建细树及辅助表 → `computeV_PMCHWT` → `matrix_solver` → 原残差确认 → `calculateRCS_PMCHWT`**。输出的仍是原网格的 $2N$ 个物理求解系数。

## 7. 稠密参照、验收和运行

在小闭合粗介质球上用下方片段装配稠密 $L_\kappa^{\mathrm{fine}}$，按 $C^{\mathsf T}L_\kappa^{\mathrm{fine}}C$ 作用于探针。物理矩阵直接调用 `Zmartix::computeZ_die_pmchwt`，维数仍传入原网格 RWG 数。用此基准隔离细网格积分、映射、快速乘法与 Krylov 的误差。

```cpp
// 变量 geo、wave、gp 来自同一小算例。由现有任务入口建立。
// 验证文件包含 <random>、<iostream> 和 "SolverVectorOps.h"。
using Cx = std::complex<double>;
const Cx kappa = wave.k1() * Cx(1.0, -0.01);
const auto& fine = geo.fineRwgs;
const int nf = static_cast<int>(fine.size());
std::vector<std::vector<Cx>> L(nf, std::vector<Cx>(nf));
for (int i = 0; i < nf; ++i) {
    for (int j = 0; j < nf; ++j)
        OLK::L_operator(&fine[i], &fine[j], kappa, gp, L[i][j]);
}
const int n = geo.n;
std::mt19937 engine(23);
std::uniform_real_distribution<double> uniform(-1.0, 1.0);
std::vector<Cx> r(2 * n), exact(2 * n), fast(2 * n), z(n), lifted(nf);
for (auto& value : r) value = Cx(uniform(engine), uniform(engine));
for (int c = 0; c < 2; ++c) {
    geo.gramLU.solve(r.data() + c * n, z.data());
    std::fill(lifted.begin(), lifted.end(), Cx{});
    for (int i = 0; i < nf; ++i)
        for (const auto& [j, value] : geo.C[i]) lifted[i] += value * z[j];
    for (int i = 0; i < nf; ++i) {
        Cx result{};
        for (int j = 0; j < nf; ++j) result += L[i][j] * lifted[j];
        for (const auto& [j, value] : geo.C[i]) exact[c * n + j] += value * result;
    }
}
CalderonV1 check(geo, wave, gp, nasPath);
check.apply(r.data(), fast.data());
for (int i = 0; i < 2 * n; ++i) fast[i] -= exact[i];
std::cout << "Q product error = "
          << SolverVectorOps::norm2(2 * n, fast.data())
             / SolverVectorOps::norm2(2 * n, exact.data()) << '\n';
```

### 验收顺序

1. **稠密闭环。** 先查 BC 通量、三点求积得到的 $G$ 和 $\|Gz-r\|$。以小网格的稠密 $A_R$、稠密 $L_\kappa^{\mathrm{fine}}$ 构造 $b=A_Rx_*$，用 $QA_R$、$Qb$ 求回 $x_*$，再核对原方程残差。审核中的有耗球面试件 $N=48$，相对原残差为 $1.40\times10^{-8}$，复电流误差为 $2.22\times10^{-8}$。另以 §6.2 的二阶算例验收 GMRES。
2. **快速算子。** 对实 $k_1$、有耗 $k_2$ 和阻尼 $\kappa$ 测单位及复混合探针，分别比较稠密与快速 $A_R$、细网格 $L_\kappa$ 及复合 $Q$。必须覆盖叶近、叶远和上层远亲。按相互作用首次分离层单独统计远场误差，避免近场主导整体范数。保持角点权重一致，分开扫转移阶数和角采样，再检验组合。以 $10^{-4}$ 为原方程相对残差目标时，可将 $10^{-5}$ 作为物理算子乘法的起始误差预算，最终在小网格用实际解核对。
3. **散射与成本。** 快速乘法通过后再比较稠密 MoM、MLFMA 和 MLFMA+v1 的电流、复远场、RCS、迭代和耗时。开关预条件的两条 MLFMA 路径使用同一物理核，分别报告 Gram LU 填充、峰值内存和多 RHS 总耗时。

对实际解 $x$，稠密参照的残差满足 $r_d=r_f+(A_f-A_d)x$，其中 $A_f$ 为快速物理算子，$r_f=b-A_fx$。运行时的残差只能检查 $r_f$。小网格验收时直接算 $r_d$，用差项区分算子近似和迭代误差。

### 多层远场实测

在单位球的 128 个粗面上做重心细分，得到 1152 个细 RWG。用 7 点三角求积、$\kappa=k_1(1-0.01\mathrm i)$，以细 RWG 列 $0,384,576,1151$ 为探针。表中为四列远场条目汇总的相对二范数误差，参照由 `OLK::L_operator` 直接积分。各项都使用复 Hankel。原上限指 `min(L_level, ceil(abs(kR)))`。

| 外部波长 / 半径 | 树深 | 原上限 | 全层放开至 `L_level` | 只放开叶层，两个角方向各加倍采样 |
| --- | ---: | ---: | ---: | ---: |
| 1.50 | 2 | $6.14\times10^{-3}$ | $4.84\times10^{-5}$ | 未测 |
| 0.80 | 3 | $4.62\times10^{-3}$ | $4.17\times10^{1}$ | $3.17\times10^{-4}$ |
| 0.48 | 4 | $2.38\times10^{-2}$ | $4.39\times10^{1}$ | $2.51\times10^{-3}$ |

全层放开在深树上放大了误差。仅放开叶层并加密角采样有所改善，仍需按层隔离转移与插值误差。当前清单保留原上限作为可复现起点。深树用例先通过第 2 步，再进入散射验收。

第 2 步通过后，以原 NAS 网格和下列配置做散射验收。

```ini
algorithm = 2
integral_equation = 2
matrix_solver = 0
epsilon_r = 3.0,-0.1
mu_r = 1.0,0.0
calderon_v1 = true
```

运行 `MLFMA.exe batch <配置文件>`。相同设置下将 `calderon_v1` 置为 `false` 得到未预条件 MLFMA，设 `algorithm = 0` 且关闭开关得到稠密参照。同一任务的 H/V 复用已构建的 BC 展开和 Gram 因子。现有批处理按频点创建任务，每个任务独立构建几何、物理核和辅助核。工作区现有 `computeMem()` 仅统计原 MLFMA 数据，首轮使用进程峰值内存衡量两套数据的实际开销。

**审核范围**　C++ 清单已做内存编译与探针测试。此前四面体、八面体纯近场对照的相对误差约为 $3.6\times10^{-16}$、$2.4\times10^{-16}$。本轮验证覆盖稠密复合和多层远场探针，尚无 VS 全工程构建或实际散射验收结果。

