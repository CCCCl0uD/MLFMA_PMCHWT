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

#include "GMRES.h"

template<class Ax>
void solveRightILUTGMRES(
    int n, std::complex<double>* x, const std::complex<double>* rhs,
    int itrMax, int mr, double tolAbs, double tolRel,
    const NearFieldILUT& pre, Ax ax, bool verbose = true,
    MGMRES::IterationTotals* totals = nullptr, bool emitTiming = true,
    Stats::ScopeRecord* rhsRecord = nullptr)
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
    if (beta <= target) {
        if (rhsRecord) ++rhsRecord->ilutSkippedRhs;
        if (emitTiming) MGMRES::printIterationTiming(
            n, mr, 0, 0, 0.0, "skipped_initial_converged", verbose);
        return;
    }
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
        rightProduct, verbose, totals, emitTiming);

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
    if (!std::isfinite(physical) || physical > target) {
        if (rhsRecord) ++rhsRecord->physicalCheckFailures;
        throw std::runtime_error("ILUT: original MLFMA residual exceeds tolerance");
    }
    SolverVectorOps::copy(n, candidate.data(), x);
}
