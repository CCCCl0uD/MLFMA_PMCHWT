# MLFMA-CFIE 近场 ILUT 接入方案与可行性审核

核对日期：2026-11-23。核对对象：**当前工作树**，包含已有未提交改动，不能直接按旧提交的行号实施。

实施状态：现已按本文 CFIE 限定范围接入代码，仅完成编译验证，未运行算例。实际变更与构建结果见[实施与编译验证记录](MLFMA_CFIE_近场ILUT实施与编译验证.md)。下文保留前期设计基线；“拟新增”和“未修改代码”等表述描述方案编写阶段，实际实现以当前源码及实施记录为准。

本文是实施前设计。此次只修订本 Markdown，未修改任何项目源码、工程配置或运行配置。用户提供的《MLFMA_BlockJacobi_近场ILUT详解.md》作为背景资料使用；其中的建议不视为本轮实施授权。

**适用范围限定：仅对采用 CFIE 的 MLFMA 启用近场 ILUT，并沿用本方案的 GMRES 右预处理接入方式。** 启用条件为 `algorithm=2`、`integral_equation=1`、`matrix_solver=0`，预处理矩阵维度固定为 `N×N`，其中 `N=row`。EFIE、PMCHWT 不属于本方案的接入范围。

## 1. 审核结论与建议范围

**结论：CFIE 的 MLFMA 近场 ILUT 接入在架构及数学上可行，可进入实现阶段；工程集成和实际加速效果仍需后续验收。** 推荐使用本机已经存在的 **Eigen 3.4.0 `IncompleteLUT<std::complex<double>, int>`**，对 CFIE 显式近场稀疏矩阵副本分解，在 `MLFMM::matrix_solver` 中包装固定右预处理算子。**无需修改公共 `GMRES.h`，无需改近远场装配及乘法算法。**

建议实现范围如下。

| 项目 | 本方案的行为 |
| --- | --- |
| 开关 | 默认关闭；开启时只允许 MLFMA + CFIE + GMRES |
| PEC CFIE | 对 CFIE 的完整 `N×N` 近场构造 ILUT，`N=row` |
| EFIE、PMCHWT | 开启 ILUT 时明确报配置错误；关闭时维持原路径 |
| Calderón | 与近场 ILUT 互斥，禁止未经验证的叠加 |
| CGS、FMM、MoM | 开启 ILUT 时明确报配置错误；关闭时维持原路径 |
| CFIE 静态、扫角、FSB、Accurate Moving、ACA-RHS | 复用其所属 `MLFMM` 对象中的一份因子 |
| CFIE Geometry Moving | 每帧重新构造，且在 `AssembleOnly` 返回前完成分解；同帧 H/V 共用 |
| 多频 | 每个新矩阵重新分解，不跨频缓存 |
| 失败 | 数据错误、分解异常、极小主元或原方程残差不达标均报错，不能静默忽略开关 |

本方案不要求先实现块 Jacobi。已有近场条目足够启动 ILUT。第一版不增加自研 ILUT 算法、不引入跨任务缓存，也不自动尝试多组参数或在迭代中更换预处理器。

## 2. 已核实的代码事实

### 2.1 矩阵及未知量

| 源码位置 | 当前事实 | 接入要求 |
| --- | --- | --- |
| [MLFMM.h:71](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.h:71) | `Z_near_id` 与 `Z_near` 是逐行嵌套 vector | 不能当作已经排序的 CSR 直接交给 Eigen |
| [Zmartix.h:414](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/Zmartix.h:414) | PEC CFIE 近场为 `row=N` 行 | `MLFMM.cpp` 中 PEC 的“2N×2N”注释不准确，以实际代码为准 |
| [Zmartix.h:453](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/Zmartix.h:453) | 行条目按邻盒及自身盒遍历，列号不保证递增 | 转换时排序、合并重复列；按列号寻找对角线 |
| [Zmartix.h:464](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/Zmartix.h:464) | CFIE 条目已含 `alpha` 和 `(1-alpha)*eta1` | 直接复制，不能再次乘权重 |
| [MLFMM.cpp:203](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMM.cpp:203) | 全部 MLFMA 求解共用 `matrix_solver` | 仅在已建立 CFIE 因子时进入新增分支，并检查方程类型与 `n=row` |

保留原 `Z_near`、`Z_near_id`：完整矩阵乘法每次仍然使用它们。创建 Eigen 副本只用于分解，不能 `std::move` 原近场存储，也不能把远场项从迭代算子中删掉。

### 2.2 本机 Eigen 与公共 GMRES 的限制

本机存在 `D:/eigen-3.4.0`，其 `Macros.h` 确认版本为 3.4.0。工程 [MLFMA.vcxproj:74](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/MLFMA.vcxproj:74) 当前只显式加入 Boost，尚未声明 Eigen include 路径，因此“本机有库”不等于“主工程已能编译此方案”。

对本机 `Eigen/src/IterativeLinearSolvers/IncompleteLUT.h` 的核对结果：内部有 AMD 对称置换，没有数值主元选取；`solve()` 自动处理置换和两次三角求解。上三角筛选使用原行二范数，下三角乘子单独与阈值比较。`fillfactor` 控制根据平均非零量推算的保留量，既不是每行固定项数，也不是实际填充比的保证。官方类文档也说明其双阈值策略及不做主元选取的限制。[Eigen 官方说明](https://libeigen.gitlab.io/eigen/docs-3.4/classEigen_1_1IncompleteLUT.html)

必须保留以下两个区别：

1. 本地 3.4.0 在消元对角**恰为零**时会内部替换为 `sqrt(droptol)*rownorm`。本方案不额外修改原矩阵，但不能声称 Eigen 完全没有对角修补。
2. `info()==Eigen::Success` 不是有限因子及健康主元的充分条件。下面用限定版本的薄派生类，只读扫描受保护的 `m_lu`；不修改 Eigen 源文件，不调用不存在的 `matrixL()`、`matrixU()` 接口。

当前 [GMRES.h:94](/D:/MyCode/PMCHWT_MLFMA/MLFMA/Code/GMRES.h:94)、156、197 行把 `tol_abs` 也与**归一化残差**比较。因此新增包装调用传 `tol_abs=0`，把物理容差换算为内部相对容差。既绕过该既有问题，也避免本次方案影响 MoM/FMM 的公共求解行为。`itr_max` 当前表示 Arnoldi 总步数，不是重启轮数。当前 happy breakdown 检测位于 Givens 旋转及残差更新之后，不需要为 ILUT 重写这部分。

## 3. 涉及的文件与改动范围

下表全部是**未来实施清单**，本轮没有对这些文件执行修改。

| 文件 | 拟修改内容 | 必要性 |
| --- | --- | --- |
| 新增 `Code/NearFieldILUT.h` | Eigen 包装、稀疏副本转换、因子检查、固定右预处理 GMRES 包装 | 必须 |
| `Code/MLFMM.h` | include、新增 `optional<NearFieldILUT>`、初始化函数声明 | 必须 |
| `Code/MLFMM.cpp` | 仅在 CFIE 构造分支建立因子、统一求解入口的 CFIE 条件分支、日志、内存统计说明 | 必须 |
| `Code/RCSExportConfig.h` | 三个参数及交叉条件校验；`finalizeTask` 调用校验 | 必须 |
| `Code/BatchRunner.h` | 三个参数经过解析、任务生成、校验副本及执行配置的完整传递 | 必须 |
| `Code/main.cpp` | 单次运行配置示例，放在 `finalizeTask` 前 | 必须 |
| `Code/batch_config.txt` | 默认关闭及参数说明 | 必须 |
| `Code/MLFMA.vcxproj` | 固定 Eigen 根目录属性与 include、新头文件登记 | 必须 |
| `Code/MLFMA.vcxproj.filters` | 新头文件登记到已有“头文件”分组 | 工程维护 |
| 拟新增 `tests/near_ilut_validation.cpp`、运行脚本及说明 | 数学、转换、配置及异常回归；参见第 8 节 | 实施时必须 |

无需修改的算法文件：`GMRES.h`、`SolverVectorOps.h`、`CGS.h`、`Zmartix.h`、`AlgoMLFMM.h`、`ProcessMLFMM.h`、`FMM.cpp`、`MoM.cpp`、运动几何及 ACA 分解算法。`RCS.h` 只需核对调用覆盖，不需要逐处接入。

不复用 `CalderonGramLU`：它服务于既有 Calderón 流程的实数 Gram 矩阵完整分解，不是这里需要的一般复数近场 ILUT。

## 4. 右预处理数据流与收敛判据

设 CFIE 原矩阵为 `A=A_CFIE=A_near+A_far`，维度为 `N×N`，`N=row`；近场分解给出固定的 `P≈A_near`。`P^-1*v` 表示调用因子求解，不显式求逆。

保留调用者提供的物理初值 `x0`，定义：

\[
r_0=b-Ax_0,\quad \beta=\|r_0\|_2,\quad
t=\max(\mathrm{tol}_{abs},\mathrm{tol}_{rel}\|b\|_2).
\]

若 `beta<=t`，直接接受初值。否则令 `q=r0/beta`，零初值求解

\[
(AP^{-1})y=q,\qquad x=x_0+\beta P^{-1}y.
\]

内部 GMRES 使用 `tol_abs=0`、`tol_rel=(t/beta)/||q||`。这样内部相对残差对应原方程的目标 `t`，不会误用 `||r0||` 替代 `||b||` 定义用户容差。右预处理输出 `y` 不是物理电流，必须进行最后的 `P^-1` 恢复。

最终重新调用**原完整** `ax` 检查 `||b-Ax||<=t`。ILUT 开启时无论 `requireConvergence` 原值是什么，都必须检查；内部 GMRES 的 bool 只作为诊断。内部使用严格 `<`，外部使用 `<=`，最终以物理残差为准。未通过时抛异常，不能继续导出“成功”RCS。

一次求解内因子及参数固定，符合普通右预处理 GMRES 的固定线性算子要求。若以后要在迭代中调整因子，应另行设计 FGMRES，不能直接复用此包装。

## 5. 拟新增的核心代码

以下是拟落地代码片段。第 5.1 和 5.2 节拼接为同一个新头文件 `Code/NearFieldILUT.h`。其余片段按说明嵌入现有文件，不是整文件替换。

### 5.1 `NearFieldILUT`：矩阵副本及因子检查

<!-- snippet:NearFieldILUT -->

```cpp
#pragma once
#include <Eigen/Sparse>
#include <Eigen/IterativeLinearSolvers>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

static_assert(EIGEN_WORLD_VERSION == 3 && EIGEN_MAJOR_VERSION == 4 &&
              EIGEN_MINOR_VERSION == 0, "Use reviewed Eigen 3.4.0");

class NearFieldILUT {
public:
    using Complex = std::complex<double>;
    using Rows = std::vector<std::vector<Complex>>;
    using Indices = std::vector<std::vector<int>>;

private:
    using Sparse = Eigen::SparseMatrix<Complex, Eigen::RowMajor, int>;
    using Vector = Eigen::Matrix<Complex, Eigen::Dynamic, 1>;
    class CheckedFactor : public Eigen::IncompleteLUT<Complex, int> {
    public:
        const FactorType& factors() const { return m_lu; }
    };
    int n_;
    CheckedFactor factor_;
    Eigen::Index nearNnz_ = 0, factorNnz_ = 0;
    double minPivotRatio_ = 1.0;

    static bool finite(Complex v) {
        return std::isfinite(v.real()) && std::isfinite(v.imag());
    }

public:
    NearFieldILUT(int n, const Rows& values, const Indices& ids,
                  double drop = 1.0e-3, int fill = 5) : n_(n) {
        if (n <= 0 || values.size() != static_cast<std::size_t>(n) ||
            ids.size() != static_cast<std::size_t>(n))
            throw std::invalid_argument("ILUT: invalid near-field dimensions");
        if (!std::isfinite(drop) || drop <= 0 || drop >= 1 || fill < 1)
            throw std::invalid_argument("ILUT: invalid drop/fill parameters");

        const auto limit = (std::min<std::uint64_t>)(
            static_cast<std::uint64_t>((std::numeric_limits<int>::max)()),
            static_cast<std::uint64_t>((std::numeric_limits<Eigen::Index>::max)()));
        std::uint64_t entries = 0;
        for (int i = 0; i < n; ++i) {
            if (values[i].size() != ids[i].size())
                throw std::invalid_argument("ILUT: mismatched near-field row");
            // AMD builds A+A^T; reserve a conservative index margin.
            if (ids[i].size() > limit / 2 - entries)
                throw std::length_error("ILUT: sparse index capacity exceeded");
            entries += ids[i].size();
        }

        Sparse near(n, n);
        near.reserve(static_cast<Eigen::Index>(entries));
        std::vector<std::pair<int, Complex>> row;
        for (int i = 0; i < n; ++i) {
            row.clear();
            row.reserve(ids[i].size());
            for (std::size_t k = 0; k < ids[i].size(); ++k) {
                const int j = ids[i][k];
                if (j < 0 || j >= n || !finite(values[i][k]))
                    throw std::invalid_argument("ILUT: invalid near-field entry");
                row.emplace_back(j, values[i][k]);
            }
            std::sort(row.begin(), row.end(),
                [](const auto& a, const auto& b) { return a.first < b.first; });
            near.startVec(i);
            Complex diagonal{};
            double squaredNorm = 0;
            for (std::size_t k = 0; k < row.size();) {
                const int j = row[k].first;
                Complex value{};
                do { value += row[k++].second; }
                while (k < row.size() && row[k].first == j);
                if (!finite(value))
                    throw std::runtime_error("ILUT: duplicate sum is non-finite");
                squaredNorm += std::norm(value);
                if (j == i) diagonal = value;
                if (value != Complex{}) near.insertBack(i, j) = value;
            }
            if (!std::isfinite(squaredNorm) || !(squaredNorm > 0) || diagonal == Complex{})
                throw std::runtime_error("ILUT: missing/zero diagonal or invalid row scale");
        }
        near.finalize();
        near.makeCompressed();
        nearNnz_ = near.nonZeros();
        const auto s = static_cast<std::uint64_t>(nearNnz_);
        const auto dimension = static_cast<std::uint64_t>(n);
        const auto fillProduct = s * static_cast<std::uint64_t>(fill);
        if (fillProduct > static_cast<std::uint64_t>((std::numeric_limits<Eigen::Index>::max)()))
            throw std::length_error("ILUT: fill calculation overflows Eigen::Index");
        const auto fillIn = (std::min)(dimension, fillProduct / dimension + 1);
        if (dimension * (2 * (fillIn / 2) + 1) > limit)
            throw std::length_error("ILUT: factor index capacity exceeded");

        factor_.setDroptol(drop);
        factor_.setFillfactor(fill);
        factor_.compute(near);
        if (factor_.info() != Eigen::Success)
            throw std::runtime_error("ILUT: factorization failed");
        const auto& lu = factor_.factors();
        factorNnz_ = lu.nonZeros();
        for (int i = 0; i < n; ++i) {
            double pivot = 0, upperScale = 0;
            for (CheckedFactor::FactorType::InnerIterator it(lu, i); it; ++it) {
                if (!finite(it.value()))
                    throw std::runtime_error("ILUT: non-finite factor entry");
                if (it.col() >= i) upperScale = (std::max)(upperScale, std::abs(it.value()));
                if (it.col() == i) pivot = std::abs(it.value());
            }
            if (!(upperScale > 0) || !(pivot > 1.0e-12 * upperScale))
                throw std::runtime_error("ILUT: small or invalid U pivot");
            minPivotRatio_ = (std::min)(minPivotRatio_, pivot / upperScale);
        }
    }

    // Both buffers have n_ entries and do not overlap.
    void apply(const Complex* input, Complex* output) const {
        if (!input || !output || input == output)
            throw std::invalid_argument("ILUT: invalid apply buffers");
        const Eigen::Map<const Vector> rhs(input, n_);
        if (!rhs.allFinite()) throw std::runtime_error("ILUT: non-finite input");
        Eigen::Map<Vector> result(output, n_);
        result = factor_.solve(rhs); // Includes AMD permutations.
        if (!result.allFinite()) throw std::runtime_error("ILUT: non-finite output");
    }
    int size() const { return n_; }
    Eigen::Index inputNonZeros() const { return nearNnz_; }
    Eigen::Index factorNonZeros() const { return factorNnz_; }
    double minPivotRatio() const { return minPivotRatio_; }
    std::uint64_t factorPayloadBytes() const {
        return static_cast<std::uint64_t>(factorNnz_) * (sizeof(Complex) + sizeof(int)) +
            (static_cast<std::uint64_t>(n_) + 1) * sizeof(int) +
            2ULL * static_cast<std::uint64_t>(n_) * sizeof(int);
    }
};
```

该版本逐行排序并合并条目，避免再创建一份全矩阵 triplets。`inputNonZeros()` 是合并及去零后的计数；`factorNonZeros()` 包含 U 对角，L 单位对角隐式存储。内存方法计入因子值、索引、行指针及两份置换的基本有效载荷，不包含容量余量。可将 `minPivotRatio()` 也写入 setup 日志；它是 U 对角相对同一行 U 部分最大模的最小比值，不混用 L 乘子尺度，也不是条件数。

### 5.2 同头文件追加：固定右预处理 GMRES

<!-- snippet:RightILUTGMRES -->

```cpp
#include "GMRES.h"

template<class Ax>
void solveRightILUTGMRES(
    int n, std::complex<double>* x, const std::complex<double>* rhs,
    int itrMax, int mr, double tolAbs, double tolRel,
    const NearFieldILUT& pre, Ax ax, bool verbose = true)
{
    using C = std::complex<double>;
    if (n <= 0 || !x || !rhs || x == rhs || pre.size() != n ||
        itrMax <= 0 || mr <= 0 || !std::isfinite(tolAbs) ||
        !std::isfinite(tolRel) || tolAbs < 0 || tolRel < 0 ||
        (tolAbs == 0 && tolRel == 0))
        throw std::invalid_argument("ILUT: invalid GMRES arguments");
    mr = (std::min)({mr, n, itrMax});
    if ((1LL + mr) * mr > (std::numeric_limits<int>::max)())
        throw std::invalid_argument("ILUT: restart dimension is too large");
    if (static_cast<std::size_t>(n) > std::vector<C>().max_size() /
        (static_cast<std::size_t>(mr) + 1))
        throw std::length_error("ILUT: Krylov storage capacity exceeded");

    const auto checkFinite = [n](const C* p) {
        for (int i = 0; i < n; ++i)
            if (!std::isfinite(p[i].real()) || !std::isfinite(p[i].imag()))
                throw std::runtime_error("ILUT: non-finite vector");
    };
    using V = Eigen::Matrix<C, Eigen::Dynamic, 1>;
    const auto stableNorm = [n](const C* p) {
        return Eigen::Map<const V>(p, n).stableNorm();
    };
    checkFinite(x);
    checkFinite(rhs);
    std::vector<C> work(n), r(n), y(n, C{}), z(n), candidate(n);
    ax(n, x, work.data());
    checkFinite(work.data());
    for (int i = 0; i < n; ++i) r[i] = rhs[i] - work[i];
    checkFinite(r.data());
    const double beta = stableNorm(r.data());
    const double bnorm = stableNorm(rhs);
    const double target = (std::max)(tolAbs, tolRel * bnorm);
    if (!std::isfinite(beta) || !std::isfinite(bnorm) ||
        !std::isfinite(target))
        throw std::runtime_error("ILUT: invalid residual scale");
    if (beta <= target) return;
    if (target <= 0)
        throw std::invalid_argument("ILUT: use positive absolute tolerance for zero RHS");

    for (int i = 0; i < n; ++i) r[i] /= beta;
    const double qnorm = stableNorm(r.data());
    const double innerRel = (target / beta) / qnorm;
    if (!std::isfinite(innerRel) || innerRel <= 0)
        throw std::runtime_error("ILUT: internal tolerance is not representable");
    const auto rightProduct = [&](int dim, const C* in, C* out) {
        if (dim != n) throw std::invalid_argument("ILUT: operator dimension mismatch");
        pre.apply(in, z.data());
        ax(dim, z.data(), out);
        checkFinite(out);
    };
    const bool innerOK = MGMRES::mgmres(
        n, y.data(), r.data(), itrMax, mr, 0.0, innerRel,
        rightProduct, verbose);

    pre.apply(y.data(), z.data());
    for (int i = 0; i < n; ++i) candidate[i] = x[i] + beta * z[i];
    checkFinite(candidate.data());
    ax(n, candidate.data(), work.data());
    checkFinite(work.data());
    for (int i = 0; i < n; ++i) r[i] = rhs[i] - work[i];
    checkFinite(r.data());
    const double physical = stableNorm(r.data());
    if (verbose)
        std::cout << "ILUT: inner converged=" << innerOK
                  << ", physical residual=" << physical
                  << ", target=" << target << '\n';
    if (!std::isfinite(physical) || physical > target)
        throw std::runtime_error("ILUT: original MLFMA residual exceeds tolerance");
    SolverVectorOps::copy(n, candidate.data(), x);
}
```

`x` 与 `rhs` 应为独立、互不重叠的长度 `n` 数组，与当前调用约定一致。包装函数验证完全相同的指针，但不尝试推断任意部分重叠。失败前保留调用者的原始 `x`；候选解通过物理残差后才写回。

物理范数使用包装层自己的 `stableNorm()`，避免直接平方累加在 `1e-200` 等极小 RHS 上下溢并误接受初值。内部 RHS 归一化后再调用原 GMRES。若目标容差乘积已下溢为零且初值并非精确解，明确报错；不把无法表示的容差解释为已经收敛。

此方案只增加 O(n) 级工作向量；不另存 O(n·mr) 的预处理 Krylov 基。回调使用独立工作向量 `z`，不能输入输出别名，不能同时递归或并发调用同一个 `MLFMM` 对象。现有 `ax` 也会改写 `Sm/Bm` 工作区，本就不支持此类并发。

## 6. 现有代码的具体接入方式

### 6.1 配置：三个字段与校验

在 `RCSExportConfig`、`BatchConfig`、`SimTask` 中分别增加以下同名字段，默认值保持一致：

```cpp
bool useNearILUT = false;
double ilutDropTol = 1.0e-3;
int ilutFillFactor = 5;
```

在 `RCSExportConfig` 中新增方法，并在 `finalizeTask` 中现有合法枚举检查后调用 `validateNearILUT(matrixSolver)`：

```cpp
void validateNearILUT(int matrixSolver) const {
    if (!useNearILUT) return;
    if (selectAlgo != selectAlgorithm::MLFMA || integralEqu != IntegralEquation::CFIE ||
        matrixSolver != 0 || useCalderonV1)
        throw std::invalid_argument("Near ILUT requires MLFMA + CFIE + GMRES and calderon_v1=0");
    if (!std::isfinite(ilutDropTol) || ilutDropTol <= 0.0 ||
        ilutDropTol >= 1.0 || ilutFillFactor < 1)
        throw std::invalid_argument("Near ILUT requires 0<droptol<1 and fillfactor>=1");
}
```

不把 ILUT 设计成新的 `matrix_solver=2`：预处理与迭代算法是两个不同设置。开启 ILUT 时，EFIE 和 PMCHWT 都应在此明确拒绝；开关关闭时直接返回，不改变它们的原求解路径。

### 6.2 批处理解析与完整传递

在 `BatchConfigParser::parse` 中既有 `else if` 分支附近追加：

```cpp
else if (key == "near_ilut") {
    cfg.useNearILUT = parseSelection(value, key, lineNo, {0, 1},
        "expected 0 (disabled) or 1 (enabled)") != 0;
}
else if (key == "ilut_droptol") {
    if (!parseFiniteNumber(value, cfg.ilutDropTol) ||
        cfg.ilutDropTol <= 0.0 || cfg.ilutDropTol >= 1.0)
        throw configValueError(key, value, lineNo, "expected 0<droptol<1");
}
else if (key == "ilut_fillfactor") {
    if (value.empty() || std::any_of(value.begin(), value.end(),
        [](char c) { return c < '0' || c > '9'; }))
        throw configValueError(key, value, lineNo, "expected a positive integer");
    std::size_t used = 0;
    try {
        cfg.ilutFillFactor = std::stoi(value, &used);
    } catch (const std::logic_error&) {
        throw configValueError(key, value, lineNo, "fillfactor exceeds integer range");
    }
    if (used != value.size() || cfg.ilutFillFactor < 1)
        throw configValueError(key, value, lineNo, "expected a positive integer");
}
```

使用严格 `0/1`，避免旧 `parseBool` 将拼写错误当成 false。在整个文件读完之后、创建任何输出文件之前，增加组合检查：

```cpp
if (cfg.useNearILUT && (cfg.selectIntegralEqu != 1 ||
    cfg.selectMatrixSolver != 0 || cfg.useCalderonV1 ||
    std::any_of(cfg.selectAlgorithms.begin(), cfg.selectAlgorithms.end(),
        [](int a) { return a != 2; })))
    throw std::invalid_argument(
        "near_ilut requires algorithm=2, integral_equation=1, matrix_solver=0, calderon_v1=0");
```

以下传递位置都要补齐，不能只写解析分支：

| 位置（当前行号） | 拟新增的赋值 |
| --- | --- |
| `BatchConfig::generateTasks`，159 附近 | `task.useNearILUT=useNearILUT; task.ilutDropTol=ilutDropTol; task.ilutFillFactor=ilutFillFactor;` |
| Geometry `frequency_range` 提前校验副本，564 附近 | `check.useNearILUT=cfg.useNearILUT; check.ilutDropTol=cfg.ilutDropTol; check.ilutFillFactor=cfg.ilutFillFactor;` |
| `BatchSweepFiles` 构造配置，870 附近 | 从 `task` 复制三个字段至 `cfg`，放在 `finalizeTask` 之前 |
| `executeSingleTask`，1166 附近 | 同样从 `task` 复制三个字段至 `cfg`，放在 `finalizeTask` 之前 |

单次运行在 `main.cpp` 的 `cfg.finalizeTask` 前增加示例：

```cpp
cfg.useNearILUT = false; // enable explicitly after validation
cfg.ilutDropTol = 1.0e-3;
cfg.ilutFillFactor = 5;
```

开启前须将单次运行的既有设置明确选为 `cfg.selectAlgo=selectAlgorithm::MLFMA`、`cfg.integralEqu=IntegralEquation::CFIE`、`selectMatrixSolver=0`。例如当前单次示例若仍选择 PMCHWT，直接把 `useNearILUT` 改为 true 应触发上述校验，不能自动改换方程或静默忽略开关。

`batch_config.txt` 拟新增三个 ILUT 参数，默认仍关闭；算法、方程与求解器使用文件中已有的对应设置。CFIE 对照试验的相关配置如下，更新既有同名项，避免重复；启用预处理时将 `near_ilut` 改为 1：

```ini
algorithm=2
integral_equation=1
matrix_solver=0
near_ilut=0
ilut_droptol=1e-3
ilut_fillfactor=5
```

参数是试验起点，不是所有模型的最优值。第一版建议只暴露这三个设置；排序沿用固定版本内置 AMD，主元相对阈值固定为 `1e-12`。不加入没有实现的 `natural_ordering`、`diagonal_shift` 或 `fallback` 配置。

### 6.3 `MLFMM.h` 与构造时建立

增加 include 和私有成员：

```cpp
#include "NearFieldILUT.h"

// In MLFMM private:
std::optional<NearFieldILUT> nearIlut_;
void initNearILUT(const RCSExportConfig& cfg);
```

`MLFMM.cpp` 构造函数主体最前方调用 `cfg.validateNearILUT(selectMatrixSolver)`；这也保护未先调用 `finalizeTask` 的直接构造路径。

仅在 `integralEquType_==1` 的 **CFIE 装配分支**内，把 `initNearILUT(cfg)` 放在 `initPECWorkspace()` 之后，且**必须在 `RunMode::AssembleOnly` 早退之前**。新增调用点只有这一处；EFIE 与 PMCHWT 装配分支不添加调用：

```cpp
// CFIE branch only, at current lines 77-78:
initPECWorkspace();
initNearILUT(cfg);
if (runMode == RunMode::AssembleOnly) return;
```

拟新增初始化函数：

```cpp
void MLFMM::initNearILUT(const RCSExportConfig& cfg) {
    if (!cfg.useNearILUT) return;
    cfg.validateNearILUT(matrixSolverType_);
    if (integralEquType_ != static_cast<int>(IntegralEquation::CFIE) || calderon_)
        throw std::invalid_argument("Near ILUT requires the CFIE branch without Calderon");
    if (row <= 0)
        throw std::length_error("Near ILUT requires a positive CFIE dimension");
    const auto start = std::chrono::steady_clock::now();
    nearIlut_.emplace(row, Z_near, Z_near_id, cfg.ilutDropTol, cfg.ilutFillFactor);
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();
    std::cout << "Near ILUT: Eigen=3.4.0, n=" << nearIlut_->size()
              << ", droptol=" << cfg.ilutDropTol
              << ", fillfactor=" << cfg.ilutFillFactor
              << ", nnz_near=" << nearIlut_->inputNonZeros()
              << ", nnz_LU=" << nearIlut_->factorNonZeros()
              << ", min_pivot_ratio=" << nearIlut_->minPivotRatio()
              << ", factor_payload_bytes=" << nearIlut_->factorPayloadBytes()
              << ", setup_seconds=" << seconds << '\n';
}
```

因子维度直接使用 CFIE 的 `row`，不包含其他方程的维度选择。原近场公共成员在构造后不能被外部改写再继续使用旧因子；若未来支持矩阵更新，必须显式重建。

### 6.4 统一求解入口

在 `MLFMM::matrix_solver` 的原 `ax` lambda 定义结束后、当前 `solve` lambda 和 Calderón 分支之前插入：

```cpp
if (nearIlut_) {
    if (integralEquType_ != static_cast<int>(IntegralEquation::CFIE) ||
        matrixSolverType_ != 0 || calderon_ || n != row)
        throw std::logic_error("Near ILUT requires CFIE + GMRES with n=row");
    solveRightILUTGMRES(n, x, rhs, itr_max, mr, tol_abs, tol_rel, *nearIlut_, ax);
    return;
}
```

其余原分支保持现状。普通无 ILUT 路径的既有容差问题不在本次方案内修复；以后可单独审查公共 GMRES，不应把本次预处理功能悄悄扩为全项目求解器改写。

### 6.5 工程依赖与内存日志

在 `.vcxproj` 的 `UserMacros` 属性组内声明可覆盖的 `EigenRoot`。本机示例：

```xml
<PropertyGroup Label="UserMacros">
  <EigenRoot Condition="'$(EigenRoot)'==''">D:\eigen-3.4.0</EigenRoot>
</PropertyGroup>
```

四个配置当前已有 `IncludePath`；分别将其改为包含 `$(EigenRoot)`，保留其余路径，例如：

```xml
<IncludePath>$(EigenRoot);D:\boost_1_88_0;$(IncludePath)</IncludePath>
```

在 `ClInclude` 项中加入 `<ClInclude Include="NearFieldILUT.h" />`，`.filters` 加入同名项并归入现有“头文件”。Eigen 是头文件依赖，无须添加 `.lib`。推荐用 x64 Release 做规模测试；Win32 即使编译通过，也不适合较大的近场分解。

当前 `computeMem()` 只统计部分容器，甚至没有计入 `Z_near_id`。实施时可在 `memZ_near` 处补入其 `memory2D<int>`，并在返回值中加 `nearIlut_->factorPayloadBytes()`。输出须注明**部分有效载荷估算**，不能称作进程峰值内存；GMRES 工作区、Eigen 临时矩阵及分解时峰值另行测量。

默认不改现有 RCS 列格式和文件命名协议。开启参数必须写入运行日志，对照实验使用分开的输出位置或批任务标记；不要仅凭同名结果文件推断其预处理配置。

## 7. 可行性审核

### 7.1 审核结果与待验证事项

| 审核项 | 结论 | 证据及剩余条件 |
| --- | --- | --- |
| 输入矩阵可获得 | 通过 | 现有近场显式存储，且乘法与预处理使用相同物理编号 |
| 数学接入 | 通过 | `AP^-1` 包装 + 初始残差校正 + 物理解恢复，保留完整 A |
| 非零初值 | 通过设计审核 | 只对 `r0` 求修正，不能直接把现有 `x` 当 `y` |
| 现有公共 GMRES 兼容性 | 通过设计审核 | 不改签名和实现，包装中换算容差；仍保留其数值击穿限制 |
| CFIE 权重及维度 | 通过静态核对 | 直接复制已加权近场，不再乘 alpha、eta；`n=N=row` |
| 复杂度与存储 | 有条件通过 | 不构造全稠密矩阵；分解填充及临时峰值必须实测 |
| Eigen 依赖 | 有条件通过 | 本机有 3.4.0，工程尚需配置；只读因子访问绑定该版本 |
| 多 RHS 复用 | 通过设计审核 | 以 `MLFMM` 实例为边界，不每 RHS 分解 |
| CFIE 范围约束 | 通过设计审核 | 配置与成员分支均限定 CFIE；EFIE、PMCHWT 开启时拒绝，关闭时维持原路径 |
| 运行加速 | 待测 | 不承诺迭代次数或总时间下降 |

### 7.2 生命周期核对

下表所有启用 ILUT 的场景均以 **MLFMA + CFIE + GMRES** 为前提；运动模式本身不会放宽方程限制。

| 场景及入口 | 正确行为 |
| --- | --- |
| 普通双站，`RCS.h:341` | 一次 RHS 求解后扫描观测角，不为每个观测角建立因子 |
| 普通单站扫角，`RCS.h:452` | 同对象内多个入射 RHS 共用因子 |
| Accurate Moving，`RCS.h:927` | 体坐标矩阵固定时共用；只改变 RHS 不重建 |
| ACA-RHS，`RCS.h:1035、1050` | 每个模态 RHS 共用，不能对低秩 RHS 自己做 ILUT |
| FSB / FSB Moving，`RCS.h:1169、1292` | 采样 RHS 共用；插值误差与求解误差分别核验 |
| Geometry Moving，`MLFMM.cpp:485、491、514` | 每帧一个新对象和一份因子，同帧 H/V 共用 |
| 批处理 H/V，`BatchRunner.h:1250、1270` | 当前每个极化分别建对象，因此会分别分解；本方案不宣称跨极化共享 |
| 不同批任务入射角、频率 | 当前重新建对象，随之重新分解；不扩大为全局缓存 |

### 7.3 主要数值风险及处理

1. **无数值主元选取。** AMD 减少填充不保证稳定。输入及因子检查只能排除已识别异常，不能证明 P 良态。若报极小主元，先核对网格、方程与尺度，再试验阈值和填充；不要静默跳过错误。若确需额外缩放或移位，应单独写明变换及逆变换。
2. **近场并非完整算子。** 远场耦合强时，即使近场分解更精细也可能收益有限。跨目标相互作用若属于远场，不会因采用近场 ILUT 自动进入预处理矩阵。
3. **并行收益有限。** 当前 Eigen ILUT 三角应用不因原 MLFMA 使用 OpenMP 就自动并行；单次 apply 成本可能抵消迭代数下降。
4. **既有 GMRES 数值限制。** 固定 `eps=1e-16`、小 Hessenberg 对角处理和不带缩放的范数仍可能造成停滞。包装检查可阻止错误结果通过，但不能保证收敛。若合成试验暴露问题，应作为独立修复处理。
5. **因子审核依赖版本。** 读取 protected `m_lu` 只用于检查和统计，编译时限制 3.4.0。升级 Eigen 时重新核对接口、置换、填充及零主元策略。
6. **严格失败行为。** 新 ILUT 路径比旧普通静态路径更严格；未达物理残差时会中止该任务。批处理应沿用现有异常传播和失败日志，Geometry 沿用帧号、频率、极化上下文及 `.part` 文件处理。

### 7.4 成本与收益判据

令 `s=nnz(A_near)`、`f=存储的nnz(LU)`，其中 L 单位对角线不显式统计。因子值、列号及行指针的基本有效载荷近似为 `20*f+4*(n+1)` 字节（复数 double + int）；上面的方法还加了两份长度 n 的 int 置换。每次 apply 为 O(f+n)，setup 复杂度取决于排序、填充和消元过程，不能简单写成 O(s)。

**峰值不等于上述有效载荷。** 原近场仍驻留；本片段构造中还同时存在逐行排序缓冲、Eigen 输入副本、AMD 中间矩阵、重排副本、因子及工作向量。若后续改用 `setFromTriplets`，还须加上全矩阵 triplets。实际内存须使用进程峰值计数并记录口径。

同精度对比至少计算：

\[
T_{all}=T_{assemble}+T_{setup}+\sum_{q=1}^{Q}T_{solve,q}.
\]

`T_solve` 包含完整 MLFMA 乘法、预处理、正交化、重启和物理残差复核。只有总时间降低且峰值可承受，才可判断有工程收益。不要只报告“迭代数减少”。初始残差、重启精确残差和最终恢复也会调用预处理或 ax，因此 apply 次数不必等于 Arnoldi 步数。

当前片段直接提供 setup 时间、非零量和最终残差；apply 累计时长、ax 次数和 Arnoldi 总步数须由后续验证程序或测试计数器另行采集，不能宣称示例已经输出全部性能指标。计数及计时应包在测试回调中，不改变求解算法；进程峰值用外部监测工具采集。

## 8. 验证计划与实施顺序

### 8.1 已完成的验证与本次修订检查

- 已读取附件，并核对当前工作树中的 CFIE 近场装配、求解入口、CFIE 的 RCS 调用、批处理配置链路和本机 Eigen 3.4.0 源码。
- 数学方案与求解路径、数据生命周期分别经过独立只读审查，并合并修正维度、容差、置换、`AssembleOnly` 和复用边界问题。
- 前次编写方案时，已将第 5.1、5.2 节的原样代码片段拼接到系统临时目录，链接当前 `GMRES.h` 与本机 Eigen 3.4.0，用 MSVC x64 C++17 独立编译并运行合成检查；它不等同于主工程已集成。本次收窄范围未更改这两个核心代码块。
- 本次同步检查了 CFIE 限定条件、批处理参数校验、CFIE 唯一构造调用点、`n=row` 的求解防御，以及测试清单中的适用范围。
- 未运行真实电磁散射算例，未测量迭代加速或峰值内存；未修改项目代码。

独立验证记录：

| 项目 | 实际结果 |
| --- | --- |
| 工具链 | Visual Studio 18 Community 的 MSVC，`vcvars64.bat`，`/std:c++17 /EHsc /O2 /MT` |
| 串行构建 | 通过，检查计数 `117` |
| `/openmp` 构建 | 通过，2 线程设置，检查计数 `117` |
| 输入/预处理检查 | 12 维复数非厄米近场，未排序列、重复条目和抵消零；另有 3 维重复对角条目的独立精确参考、1 维复数参考及 optional 原位构造 |
| 求解检查 | 完整 A 比近场多出额外耦合；零/非零初值、重启维度 3、初始已收敛、零 RHS 的两种初值、绝对容差主导、`1e-200` RHS |
| 失败检查 | 越界/不等长条目、NaN、零行/零对角、空矩阵、非法 drop/fill、原地 apply、非法迭代参数、非有限算子、迭代耗尽且 x 保持原值 |

检查计数包含重复调用的维度断言，不代表 117 个独立物理算例。OpenMP 构建仅证明这些小矩阵场景下的头文件兼容性，未验证大向量并行吞吐。未编译完整主工程、未验证批处理解析片段的集成；这些仍属于后续实施测试。

验证文件仅写到系统临时目录 `C:/Users/ylhpc/AppData/Local/Temp/mlfma_ilut_plan_102fb8be62994490aab2fcd10f7ac7e9`，未放入项目源码目录。该目录中的 `NearFieldILUT.h` 来自两个带 `snippet` 标记的代码块，`validate.cpp` 为本次临时自检入口；后续正式实现时应把有意义的覆盖整理进 `tests`。

### 8.2 后续实施的必要测试

| 测试层 | 必须覆盖的内容与通过标准 |
| --- | --- |
| 稀疏转换 | 未排序列、重复列相加、精确零删除；合并后矩阵与原逐行乘法一致 |
| 输入错误 | 行数/长度不符、负或越界列号、NaN/Inf、空矩阵、零行、缺失/抵消对角、非法参数及索引上限均明确失败 |
| 因子应用 | 已知解的复数非厄米矩阵；用独立稠密参考或明确的 LU 参考核对；不要把 ILUT 当作精确逆验证一般输入 |
| 右 GMRES | A_near 与含额外项的完整 A 区分；零/非零初值、重启、初始已收敛、零 RHS、小 RHS 与绝对容差主导 |
| 原残差防线 | 迭代耗尽、退化/停滞或异常算子不能输出成功结果；内部 bool 不替代真实残差 |
| 配置 | 默认关闭；三个字段通过所有复制路径；仅接受 MLFMA + CFIE + GMRES；EFIE、PMCHWT、CGS、FMM/MoM 混合算法、Calderón 组合明确拒绝；尾随字符和非法数字拒绝 |
| 主工程 | MSVC x64 Debug / Release 编译；运行既有求解器 OpenMP 回归，确认关闭 ILUT 的行为不变 |
| CFIE 基线 | 闭合小球/立方体，固定网格、频率、alpha、MLFMA 精度和容差，记录真实残差、电流和复远场差异 |
| 范围回归 | EFIE、PMCHWT 在 ILUT 关闭时保持原行为；开启时在建模前明确报错，不构造因子 |
| CFIE 多 RHS 与运动 | 扫角、Accurate、FSB、ACA-RHS、Geometry 至少各一个小例；日志确认 setup 次数等于对象数 |
| CFIE 多频 | 至少两个频率，频率与因子一一对应；Geometry 的两频率两帧案例不得误复用旧因子 |
| 规模与性能 | 单目标及多目标逐步增大；测 setup、solve、apply 总时长、实际填充、迭代数、ax次数和进程峰值 |

真实残差统一满足 `||b-Ax||<=max(tol_abs,tol_rel*||b||)`。电流或远场差异需设独立工程阈值，不能仅由残差推出；RCS 零陷附近应比较复远场或线性功率，避免只比较 dB。FSB/ACA 的近似误差必须与求解误差分开解释。

建议先比较 `(droptol,fillfactor)=(1e-3,5)` 与关闭状态，再根据资源预算比较 `(1e-2,2)`、`(1e-4,10)`。固定线程数及硬件条件，预热后重复计时；不要在更改 GMRES 容差的同时宣称预处理带来加速。

### 8.3 推荐落地顺序

1. 配置、Eigen 工程依赖及头文件包装，完成合成矩阵验证。
2. 仅接入 MLFMM 的 CFIE 构造调用点与统一求解入口的 CFIE 条件分支，验证默认关闭、范围拒绝及 CFIE 基线。
3. 在 CFIE 设置下逐项验证多 RHS、运动及扫频。
4. 在代表性模型上测总时间与峰值，决定参数和是否启用；性能不达标时仍保留默认关闭。

**审核边界：设计可实施不等于已完成集成，也不等于对任意网格、频率和目标数都能加速。**
