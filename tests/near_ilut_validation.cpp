#include "../Code/BatchRunner.h"
#include "../Code/NearFieldILUT.h"

#include <algorithm>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

// Prepared for an explicit future run; the build script never executes this file.
// Synthetic matrices and configuration metadata only: no physical-model simulation.
namespace {
using Complex = std::complex<double>;
using Vector = std::vector<Complex>;
using Dense = std::vector<Vector>;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class Exception = std::exception, class Function>
void requireThrows(Function function) {
    try { function(); }
    catch (const Exception&) { return; }
    throw std::runtime_error("Expected operation to fail");
}

double norm(const Vector& vector) {
    return Eigen::Map<const Eigen::VectorXcd>(vector.data(),
        static_cast<Eigen::Index>(vector.size())).stableNorm();
}

double residual(const Dense& matrix, const Vector& x, const Vector& rhs) {
    Vector r(rhs);
    for (std::size_t i = 0; i < matrix.size(); ++i)
        for (std::size_t j = 0; j < x.size(); ++j) r[i] -= matrix[i][j] * x[j];
    return norm(r);
}

void checkNumerics() {
    constexpr int n = 12;
    NearFieldILUT::Rows values(n);
    NearFieldILUT::Indices ids(n);
    Dense near(n, Vector(n));
    for (int i = 0; i < n; ++i) {
        near[i][i] = Complex(4.0 + 0.1 * i, 0.3);
        if (i > 0) near[i][i - 1] = Complex(-0.35, 0.13);
        if (i + 1 < n) near[i][i + 1] = Complex(0.2, -0.17);
        for (int j = n - 1; j >= 0; --j) {
            if (near[i][j] == Complex{}) continue;
            ids[i].push_back(j); values[i].push_back(0.25 * near[i][j]);
            ids[i].push_back(j); values[i].push_back(0.75 * near[i][j]);
        }
        const int remote = (i + 6) % n;
        ids[i].push_back(remote); values[i].push_back(0.1);
        ids[i].push_back(remote); values[i].push_back(-0.1);
    }
    const auto originalValues = values;
    const auto originalIds = ids;
    Dense full = near;
    for (int i = 0; i < n; ++i) full[i][(i + 5) % n] += Complex(0.12, 0.08);
    const auto product = [&](int dim, const Complex* input, Complex* output) {
        require(dim == n, "Operator dimension changed");
#ifdef _OPENMP
        require(!omp_in_parallel(), "Operator entered inside a solver parallel region");
#endif
        for (int i = 0; i < n; ++i) {
            output[i] = Complex{};
            for (int j = 0; j < n; ++j) output[i] += full[i][j] * input[j];
        }
    };

    NearFieldILUT pre(n, values, ids, 1e-3, 5);
    require(pre.size() == n && pre.inputNonZeros() == 3 * n - 2,
        "Sparse conversion must merge duplicates and remove exact zeros");
    require(values == originalValues && ids == originalIds,
        "ILUT construction must preserve the original near-field rows");
    require(pre.factorNonZeros() >= n && pre.factorPayloadBytes() > 0,
        "Factor statistics must describe initialized factors");
    std::optional<NearFieldILUT> holder;
    holder.emplace(n, values, ids, 1e-3, 5);
    require(holder->size() == n, "MLFMM optional in-place construction must work");

    Vector truth(n), rhs(n), x(n);
    for (int i = 0; i < n; ++i) truth[i] = Complex(0.2 + 0.03 * i, -0.05 * i);
    product(n, truth.data(), rhs.data());
    for (const Complex initial : {Complex{}, Complex(0.6, -0.4)}) {
        std::fill(x.begin(), x.end(), initial);
        solveRightILUTGMRES(n, x.data(), rhs.data(), 200, 3, 1e-12, 1e-10,
            pre, product, false);
        require(residual(full, x, rhs) <= 1e-10 * norm(rhs),
            "The full operator residual must meet the physical tolerance");
        for (int i = 0; i < n; ++i)
            require(std::abs(x[i] - truth[i]) < 1e-8,
                "The recovered solution must preserve a nonzero physical initial guess");
    }
    x = truth;
    solveRightILUTGMRES(n, x.data(), rhs.data(), 100, 3, 1e-12, 1e-10,
        pre, product, false);
    require(x == truth, "An already-converged initial guess must remain unchanged");
    std::fill(rhs.begin(), rhs.end(), Complex{});
    for (const Complex initial : {Complex{}, Complex(0.6, -0.4)}) {
        std::fill(x.begin(), x.end(), initial);
        solveRightILUTGMRES(n, x.data(), rhs.data(), 200, 3, 1e-11, 1e-10,
            pre, product, false);
        require(residual(full, x, rhs) <= 1e-11, "Zero RHS must honor absolute tolerance");
    }

    for (auto& value : truth) value *= 1e-13;
    product(n, truth.data(), rhs.data());
    std::fill(x.begin(), x.end(), Complex{});
    solveRightILUTGMRES(n, x.data(), rhs.data(), 200, 4, 1e-22, 1e-14,
        pre, product, false);
    require(residual(full, x, rhs) <= 1e-22,
        "Absolute tolerance must refer to the physical residual");

    auto badIds = ids;
    badIds[0][0] = -1;
    requireThrows([&] { NearFieldILUT bad(n, values, badIds); });
    badIds = ids; badIds[0][0] = n;
    requireThrows([&] { NearFieldILUT bad(n, values, badIds); });
    badIds = ids; badIds[0].pop_back();
    requireThrows([&] { NearFieldILUT bad(n, values, badIds); });
    auto badValues = values;
    badValues[0][0] = Complex((std::numeric_limits<double>::quiet_NaN)());
    requireThrows([&] { NearFieldILUT bad(n, badValues, ids); });
    badValues = values;
    for (std::size_t k = 0; k < ids[0].size(); ++k)
        if (ids[0][k] == 0) badValues[0][k] = Complex{};
    requireThrows([&] { NearFieldILUT bad(n, badValues, ids); });
    badValues = values;
    for (auto& value : badValues[1]) value = Complex{};
    requireThrows([&] { NearFieldILUT bad(n, badValues, ids); });
    requireThrows([&] { NearFieldILUT bad(0, {}, {}); });
    requireThrows([&] { NearFieldILUT bad(n, values, ids, 0.0, 5); });
    requireThrows([&] { NearFieldILUT bad(n, values, ids, 1e-3, 0); });
    requireThrows([&] { pre.apply(x.data(), x.data()); });
    requireThrows([&] {
        solveRightILUTGMRES(n, x.data(), rhs.data(), 100, 0, 1e-12, 1e-10,
            pre, product, false);
    });
    requireThrows([&] {
        solveRightILUTGMRES(n, x.data(), rhs.data(), 100, 3, 0, 0,
            pre, product, false);
    });

    for (int i = 0; i < n; ++i) truth[i] = Complex(0.2 + 0.03 * i, -0.05 * i);
    product(n, truth.data(), rhs.data());
    std::fill(x.begin(), x.end(), Complex(0.6, -0.4));
    const Vector initial = x;
    requireThrows([&] {
        solveRightILUTGMRES(n, x.data(), rhs.data(), 1, 1, 1e-14, 1e-14,
            pre, product, false);
    });
    require(x == initial, "Residual rejection must preserve the caller's initial solution");
    const auto nonfinite = [](int dim, const Complex*, Complex* output) {
        std::fill_n(output, dim, Complex((std::numeric_limits<double>::infinity)()));
    };
    requireThrows([&] {
        solveRightILUTGMRES(n, x.data(), rhs.data(), 100, 3, 1e-12, 1e-10,
            pre, nonfinite, false);
    });
    require(x == initial, "Non-finite operator rejection must preserve the initial solution");

    NearFieldILUT diagonal(3, {{Complex(3), Complex(2)}, {Complex(4)}, {Complex(5)}},
        {{0, 0}, {1}, {2}});
    Complex diagonalRhs[]{5, 8, 15}, diagonalSolution[3];
    diagonal.apply(diagonalRhs, diagonalSolution);
    for (int i = 0; i < 3; ++i)
        require(std::abs(diagonalSolution[i] - Complex(i + 1)) < 1e-14,
            "Duplicate diagonal entries must produce the independent exact reference");
    NearFieldILUT scalar(1, {{Complex(2, 1)}}, {{0}}, 1e-3, 100);
    Complex scalarRhs(1, 2), scalarSolution;
    scalar.apply(&scalarRhs, &scalarSolution);
    require(std::abs(Complex(2, 1) * scalarSolution - scalarRhs) < 1e-14,
        "Scalar complex triangular solve must match the exact reference");
    Complex tinyRhs(1e-200), tinySolution{};
    const auto scalarProduct = [](int, const Complex* input, Complex* output) {
        output[0] = Complex(2, 1) * input[0];
    };
    solveRightILUTGMRES(1, &tinySolution, &tinyRhs, 20, 1, 0, 1e-10,
        scalar, scalarProduct, false);
    require(std::abs(Complex(2, 1) * tinySolution - tinyRhs) <= 1e-210 &&
        std::abs(tinySolution) > 0, "Tiny RHS must not be accepted through squared-norm underflow");
}

void checkConfiguration(const std::filesystem::path& temporaryConfig) {
    require(!std::filesystem::exists(temporaryConfig),
        "Use a new temporary configuration path; existing files will not be overwritten");
    const auto parse = [&](const std::string& text) {
        {
            std::ofstream file(temporaryConfig);
            require(static_cast<bool>(file << text), "Cannot write temporary configuration");
        }
        return BatchConfigParser::parse(temporaryConfig.string());
    };
    const auto defaults = parse("");
    require(!defaults.useNearILUT && defaults.ilutDropTol == 1e-3 &&
        defaults.ilutFillFactor == 5, "Batch ILUT defaults must preserve the existing disabled path");
    auto batch = parse("algorithm=2\nintegral_equation=1\nmatrix_solver=0\n"
        "near_ilut=1\nilut_droptol=0.002\nilut_fillfactor=7\n");
    batch.nasFiles = {"unused-A.nas", "unused-B.nas"};
    batch.frequencies = {1e9, 2e9};
    batch.incidentAngles = {{90, 0}, {90, 30}};
    const auto tasks = batch.generateTasks();
    require(tasks.size() == 8, "ILUT must not change the generated task count");
    for (const auto& task : tasks)
        require(task.useNearILUT && task.ilutDropTol == 0.002 && task.ilutFillFactor == 7,
            "Every generated task must retain all three ILUT fields");

    RCSExportConfig cfg;
    cfg.nPoints = 7;
    cfg.selectAlgo = selectAlgorithm::MLFMA;
    cfg.integralEqu = IntegralEquation::CFIE;
    require(!cfg.useNearILUT && cfg.ilutDropTol == 1e-3 && cfg.ilutFillFactor == 5,
        "Single-task ILUT defaults must match batch defaults");
    cfg.useNearILUT = true;
    cfg.finalizeTask(0, 1e9);
    for (auto equation : {IntegralEquation::EFIE, IntegralEquation::PMCHWT}) {
        auto bad = cfg; bad.integralEqu = equation;
        requireThrows<std::invalid_argument>([&] { bad.finalizeTask(0, 1e9); });
        bad.useNearILUT = false;
        bad.finalizeTask(1, 1e9);
    }
    for (auto algorithm : {selectAlgorithm::MoM, selectAlgorithm::FMM}) {
        auto bad = cfg; bad.selectAlgo = algorithm;
        requireThrows<std::invalid_argument>([&] { bad.finalizeTask(0, 1e9); });
    }
    requireThrows<std::invalid_argument>([&] { cfg.finalizeTask(1, 1e9); });
    auto calderon = cfg; calderon.useCalderonV1 = true;
    requireThrows<std::invalid_argument>([&] { calderon.finalizeTask(0, 1e9); });
    for (double drop : {0.0, -1e-3, 1.0, (std::numeric_limits<double>::infinity)()}) {
        auto bad = cfg; bad.ilutDropTol = drop;
        requireThrows<std::invalid_argument>([&] { bad.finalizeTask(0, 1e9); });
    }
    auto badFill = cfg; badFill.ilutFillFactor = 0;
    requireThrows<std::invalid_argument>([&] { badFill.finalizeTask(0, 1e9); });

    for (const std::string conflict : {"algorithm=0", "algorithm=1,2",
        "integral_equation=0", "integral_equation=2", "matrix_solver=1", "calderon_v1=1"})
        requireThrows<std::invalid_argument>([&] { parse("near_ilut=1\n" + conflict + "\n"); });
    for (const std::string invalid : {"near_ilut=true", "near_ilut=2", "near_ilut=1x",
        "ilut_droptol=0", "ilut_droptol=1", "ilut_droptol=nan", "ilut_droptol=0.001x",
        "ilut_fillfactor=0", "ilut_fillfactor=-1", "ilut_fillfactor=5x",
        "ilut_fillfactor=999999999999999999999999"})
        requireThrows<std::invalid_argument>([&] { parse(invalid + "\n"); });

    const auto geometryTrajectory = temporaryConfig.parent_path() /
        (temporaryConfig.filename().string() + "_geometry_trajectory.txt");
    require(!std::filesystem::exists(geometryTrajectory),
        "Use a new trajectory fixture path; existing files will not be overwritten");
    {
        std::ofstream file(geometryTrajectory);
        require(static_cast<bool>(file << "0 0 0 0 1 0 0 0\n"),
            "Cannot write the temporary Geometry trajectory");
    }
    const auto geometry = parse("algorithm=2\nintegral_equation=1\nmatrix_solver=0\n"
        "near_ilut=1\nilut_droptol=0.002\nilut_fillfactor=7\n"
        "frequency_range=1e9:2e9:1e9\nmono_dual=1\n"
        "use_geometry_mlfma_moving=1\nmoving_path_file=" + geometryTrajectory.filename().string() + "\n"
        "radar_theta_deg=90\nradar_phi_deg=0\nradar_range_m=1000\n");
    require(geometry.useNearILUT && geometry.ilutDropTol == 0.002 &&
        geometry.ilutFillFactor == 7 && geometry.frequencyRange.has_value(),
        "Geometry range metadata must accept and retain valid CFIE ILUT configuration");
}
} // namespace

int main(int argc, char* argv[]) try {
    require(argc == 2, "Usage: near_ilut_validation <new-temporary-config-file>");
#ifdef _OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(2);
#endif
    checkNumerics();
    checkConfiguration(argv[1]);
    std::cout << "Near-field ILUT synthetic and configuration checks passed (no physical model).\n";
    return 0;
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
