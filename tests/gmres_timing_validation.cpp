#include "../Code/NearFieldILUT.h"
#include "../Code/RunLogger.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <locale>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// Prepared for a future authorized run; the build script only compiles this file.
namespace {
using Complex = std::complex<double>;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

class CaptureCout {
public:
    CaptureCout() : buffer_(std::cout.rdbuf(output_.rdbuf())),
        flags_(std::cout.flags()), precision_(std::cout.precision()),
        fill_(std::cout.fill()), locale_(std::cout.getloc()) {}
    ~CaptureCout() {
        std::cout.rdbuf(buffer_);
        std::cout.flags(flags_);
        std::cout.precision(precision_);
        std::cout.fill(fill_);
        std::cout.imbue(locale_);
    }
    std::string text() const { return output_.str(); }
private:
    std::ostringstream output_;
    std::streambuf* buffer_;
    std::ios::fmtflags flags_;
    std::streamsize precision_;
    char fill_;
    std::locale locale_;
};

std::string timingLine(const std::string& output) {
    const std::string prefix = "GMRES timing: ";
    const auto begin = output.find(prefix);
    require(begin != std::string::npos, "Missing GMRES timing summary");
    require(output.find(prefix, begin + prefix.size()) == std::string::npos,
        "Each GMRES call must produce exactly one timing summary");
    const auto end = output.find('\n', begin);
    require(end != std::string::npos, "Timing summary must end with a newline");
    return output.substr(begin, end - begin);
}

double field(const std::string& line, const std::string& key) {
    const auto begin = line.find(key + "=");
    require(begin != std::string::npos, "Missing timing field");
    return std::stod(line.substr(begin + key.size() + 1));
}

void checkSummary(const std::string& output, const char* status,
    int iterations, int cycles) {
    const std::string line = timingLine(output);
    require(line.find(std::string("status=") + status + ",") != std::string::npos,
        "Wrong timing status");
    require(field(line, "iterations") == iterations, "Wrong Arnoldi step count");
    require(field(line, "cycles") == cycles, "Wrong restart cycle count");
    const double seconds = field(line, "elapsed_s");
    require(std::isfinite(seconds) && seconds >= 0, "Timing must be finite and nonnegative");
    if (cycles == 0) require(seconds == 0, "No entered cycles must report zero time");
}

void checkReturnPaths() {
    Complex rhs[2]{1.0, 2.0}, zero[2]{}, x[2]{};
    MGMRES::IterationTotals totals;
    require(totals.calls == 0 && totals.records == 0 && totals.iterations == 0 &&
        totals.cycles == 0 && totals.elapsedSeconds == 0 &&
        totals.notConvergedCalls == 0 && totals.exceptionCalls == 0 &&
        totals.initializationExceptionCalls == 0,
        "A new accumulator must start empty");
    int calls = 0;
    const auto identity = [&](int n, const Complex* in, Complex* out) {
        ++calls;
        std::copy_n(in, n, out);
    };
    {
        CaptureCout capture;
        require(MGMRES::mgmres(2, x, zero, 10, 2, 0, 1e-8, identity, true, &totals),
            "An initially converged solve must remain successful");
        checkSummary(capture.text(), "initial_converged", 0, 0);
        require(calls == 1, "Timing must not add an initial operator call");
        require(totals.calls == 1 && totals.records == 1 && totals.iterations == 0 &&
            totals.cycles == 0 && totals.elapsedSeconds == 0,
            "Initial convergence must count one call and one zero-step record");
    }
    calls = 0;
    {
        CaptureCout capture;
        require(MGMRES::mgmres(2, x, rhs, 10, 2, 0, 1e-8, identity, true, &totals),
            "Identity solve must converge");
        checkSummary(capture.text(), "converged", 1, 1);
        require(calls == 3, "Timing must not add iteration operator calls");
        require(std::abs(x[0] - rhs[0]) < 1e-12 && std::abs(x[1] - rhs[1]) < 1e-12,
            "Timing must preserve the physical solution");
        require(totals.calls == 2 && totals.records == 2 && totals.iterations == 1 &&
            totals.cycles == 1 && std::isfinite(totals.elapsedSeconds) &&
            totals.elapsedSeconds >= 0,
            "A second call must accumulate without resetting prior counts");
        require(std::abs(totals.elapsedSeconds - field(timingLine(capture.text()), "elapsed_s"))
            <= 0.500001e-6, "Accumulated and printed time must use the same interval");
    }
    std::fill_n(x, 2, Complex{});
    calls = 0;
    {
        CaptureCout capture;
        require(!MGMRES::mgmres(2, x, rhs, 0, 2, 0, 1e-8, identity, true, &totals),
            "Zero budget must retain the existing false result");
        checkSummary(capture.text(), "not_converged", 0, 0);
        require(calls == 1, "Zero budget must not add an operator call");
        require(totals.calls == 3 && totals.records == 3 &&
            totals.notConvergedCalls == 1 && totals.iterations == 1,
            "A zero-budget false return must be counted once");
    }
    const auto diagonal = [](int, const Complex* in, Complex* out) {
        out[0] = 2.0 * in[0]; out[1] = 3.0 * in[1];
    };
    {
        CaptureCout capture;
        require(!MGMRES::mgmres(2, x, rhs, 1, 1, 0, 1e-12, diagonal, true, &totals),
            "One step must exhaust this diagonal solve");
        checkSummary(capture.text(), "not_converged", 1, 1);
        require(totals.calls == 4 && totals.records == 4 &&
            totals.notConvergedCalls == 2 && totals.iterations == 2 && totals.cycles == 2,
            "An exhausted iteration must accumulate its step and failure count");
    }
    std::fill_n(x, 2, Complex{});
    {
        CaptureCout capture;
        const double before = totals.elapsedSeconds;
        require(MGMRES::mgmres(2, x, rhs, 100, 1, 0, 1e-8, diagonal, true, &totals),
            "Restarted diagonal solve must converge");
        const auto line = timingLine(capture.text());
        require(field(line, "cycles") > 1 && field(line, "iterations") == field(line, "cycles"),
            "A dimension-one restart must count each entered cycle");
        require(totals.calls == 5 && totals.records == 5 &&
            totals.iterations == 2 + field(line, "iterations") &&
            totals.cycles == 2 + field(line, "cycles"),
            "Restart counts must be added to previous RHS records");
        require(std::abs((totals.elapsedSeconds - before) - field(line, "elapsed_s"))
            <= 0.500001e-6, "Elapsed time must accumulate rather than replace prior time");
    }
    std::fill_n(x, 2, Complex{});
    {
        CaptureCout capture;
        const auto before = totals;
        require(MGMRES::mgmres(2, x, rhs, 10, 2, 0, 1e-8, identity, false, &totals),
            "Silent solve must retain its result");
        require(capture.text().empty(), "verbose=false must stay silent");
        require(totals.calls == 6 && totals.records == 6 &&
            totals.iterations == before.iterations + 1 && totals.cycles == before.cycles + 1 &&
            totals.elapsedSeconds >= before.elapsedSeconds &&
            totals.notConvergedCalls == 2 && totals.exceptionCalls == 0,
            "Silent calls must still accumulate the same statistics");
    }
}

struct CallbackFailure : std::runtime_error {
    CallbackFailure() : std::runtime_error("callback sentinel") {}
};

void checkExceptions() {
    Complex rhs[2]{1.0, 2.0}, x[2]{};
    MGMRES::IterationTotals totals;
    int calls = 0;
    const auto failInIteration = [&](int n, const Complex* in, Complex* out) {
        if (++calls == 2) throw CallbackFailure{};
        std::copy_n(in, n, out);
    };
    bool caught = false;
    {
        CaptureCout capture;
        try { MGMRES::mgmres(2, x, rhs, 10, 2, 0, 1e-8, failInIteration, true, &totals); }
        catch (const CallbackFailure& error) {
            caught = std::string(error.what()) == "callback sentinel";
        }
        require(caught && calls == 2, "Original callback exception must propagate unchanged");
        checkSummary(capture.text(), "exception", 1, 1);
        require(totals.calls == 1 && totals.records == 1 && totals.exceptionCalls == 1 &&
            totals.initializationExceptionCalls == 0 &&
            totals.notConvergedCalls == 0 && totals.iterations == 1 && totals.cycles == 1 &&
            std::isfinite(totals.elapsedSeconds) && totals.elapsedSeconds >= 0,
            "Iteration exceptions must record partial work without counting a false return");
    }
    const auto failBeforeIteration = [](int, const Complex*, Complex*) {
        throw CallbackFailure{};
    };
    {
        CaptureCout capture;
        caught = false;
        const auto before = totals;
        try { MGMRES::mgmres(2, x, rhs, 10, 2, 0, 1e-8, failBeforeIteration, true, &totals); }
        catch (const CallbackFailure&) { caught = true; }
        require(caught && capture.text().empty(),
            "An initial operator failure must not pretend iteration was started");
        require(totals.calls == 2 && totals.records == 1 && totals.exceptionCalls == 1 &&
            totals.initializationExceptionCalls == before.initializationExceptionCalls + 1 &&
            totals.iterations == before.iterations && totals.cycles == before.cycles &&
            totals.elapsedSeconds == before.elapsedSeconds && totals.notConvergedCalls == 0,
            "An initial failure must count entry without fabricating a completed timing record");
    }
}

void checkDeferredTimingAndCycleAlignment() {
    int operatorCalls = 0;
    const auto cyclicPermutation = [&](int n, const Complex* in, Complex* out) {
        ++operatorCalls;
        for (int i = 0; i < n; ++i) out[(i + 1) % n] = in[i];
    };
    const auto checkColumns = [](const std::string& text, int expectedLines) {
        std::istringstream input(text);
        std::string line;
        int cycleLines = 0;
        while (std::getline(input, line)) {
            if (line.rfind("Cycle", 0) != 0) continue;
            require(line.find("Res:") == 13, "Every Cycle row must align the residual label");
            ++cycleLines;
        }
        require(cycleLines == expectedLines, "Deferred timing must keep all Cycle progress rows");
        require(text.find("GMRES timing:") == std::string::npos,
            "emitTiming=false must suppress the immediate timing summary");
    };
    {
        // A cyclic permutation visits twelve orthogonal basis vectors before converging.
        std::vector<Complex> rhs(12), x(12);
        rhs[0] = 1.0;
        MGMRES::IterationTotals totals;
        CaptureCout capture;
        std::cout << std::left << std::scientific << std::setprecision(2) << std::setfill('#');
        const auto flags = std::cout.flags();
        const auto precision = std::cout.precision();
        const auto fill = std::cout.fill();
        require(MGMRES::mgmres(12, x.data(), rhs.data(), 12, 12, 0, 1e-12,
            cyclicPermutation, true, &totals, false), "The full permutation Krylov solve must converge");
        const auto text = capture.text();
        require(text.find("Cycle   1.08 Res:") != std::string::npos &&
            text.find("Cycle   1.09 Res:") != std::string::npos &&
            text.find("Cycle   1.10 Res:") != std::string::npos,
            "Single-digit inner steps must be zero padded through the 09/10 boundary");
        checkColumns(text, 12);
        require(operatorCalls == 14 && totals.calls == 1 && totals.records == 1 &&
            totals.iterations == 12 && totals.cycles == 1,
            "Deferring output must preserve the solve work and cumulative record");
        require(std::cout.flags() == flags && std::cout.precision() == precision && std::cout.fill() == fill,
            "Cycle formatting must not change the caller's cout formatting");
    }
    {
        // Restart dimension one stagnates for this permutation and reaches two-digit cycles.
        Complex rhs[2]{1.0, 0.0}, x[2]{};
        MGMRES::IterationTotals totals;
        operatorCalls = 0;
        CaptureCout capture;
        require(!MGMRES::mgmres(2, x, rhs, 12, 1, 0, 1e-12,
            cyclicPermutation, true, &totals, false), "The one-vector restarted permutation must exhaust its budget");
        const auto text = capture.text();
        require(text.find("Cycle   1.01 Res:") != std::string::npos &&
            text.find("Cycle  11.01 Res:") != std::string::npos,
            "The cycle number must be right aligned in four positions");
        checkColumns(text, 12);
        require(operatorCalls == 25 && totals.iterations == 12 && totals.cycles == 12 &&
            totals.notConvergedCalls == 1, "Restart progress formatting must not add operator calls");
    }
}

void checkFormattingAndILUTSkip() {
    {
        CaptureCout capture;
        std::cout << std::scientific << std::setprecision(2);
        const auto flags = std::cout.flags();
        const auto precision = std::cout.precision();
        const auto locale = std::cout.getloc();
        MGMRES::printIterationTiming(2, 2, 1, 1, 0.123456, "converged", true);
        require(std::cout.flags() == flags && std::cout.precision() == precision &&
            std::cout.getloc() == locale, "Timing output must preserve cout formatting");
        require(timingLine(capture.text()).find("elapsed_s=0.123456") != std::string::npos,
            "Timing output must use its own precision");
    }
    NearFieldILUT pre(1, {{Complex(2.0, 1.0)}}, {{0}});
    Complex x = 0.0, rhs(2.0, 1.0);
    Stats::ScopeRecord rhsRecord;
    auto& totals = rhsRecord.gmres;
    int calls = 0;
    const auto product = [&](int, const Complex* in, Complex* out) {
        ++calls; out[0] = Complex(2.0, 1.0) * in[0];
    };
    {
        CaptureCout capture;
        solveRightILUTGMRES(1, &x, &rhs, 10, 1, 1e-12, 1e-8, pre, product,
            false, &totals, true, &rhsRecord);
        require(capture.text().empty() && totals.calls == 1 && totals.records == 1 &&
            totals.iterations == 1 && totals.cycles == 1 &&
            totals.notConvergedCalls == 0 && totals.exceptionCalls == 0,
            "ILUT must forward the accumulator to its silent inner GMRES");
    }
    x = 1.0;
    calls = 0;
    const auto beforeSkip = totals;
    {
        CaptureCout capture;
        solveRightILUTGMRES(1, &x, &rhs, 10, 1, 1e-12, 1e-8, pre, product,
            true, &totals, true, &rhsRecord);
        checkSummary(capture.text(), "skipped_initial_converged", 0, 0);
        require(x == Complex(1.0) && calls == 1, "ILUT skip must preserve its original behavior");
    }
    {
        CaptureCout capture;
        solveRightILUTGMRES(1, &x, &rhs, 10, 1, 1e-12, 1e-8, pre, product,
            false, &totals, false, &rhsRecord);
        require(capture.text().empty(), "Silent ILUT skip must not produce timing output");
    }
    {
        CaptureCout capture;
        solveRightILUTGMRES(1, &x, &rhs, 10, 1, 1e-12, 1e-8, pre, product,
            true, &totals, false, &rhsRecord);
        require(capture.text().empty(), "A deferred ILUT skip must stay quiet even with verbose progress enabled");
    }
    require(totals.calls == beforeSkip.calls && totals.records == beforeSkip.records &&
        totals.iterations == beforeSkip.iterations && totals.cycles == beforeSkip.cycles &&
        totals.elapsedSeconds == beforeSkip.elapsedSeconds &&
        totals.notConvergedCalls == beforeSkip.notConvergedCalls &&
        totals.exceptionCalls == beforeSkip.exceptionCalls,
        "ILUT skips must neither count a GMRES call nor reset prior RHS totals");
    require(rhsRecord.ilutSkippedRhs == 3 && rhsRecord.physicalCheckFailures == 0,
        "Each skipped physical RHS must be recorded separately from GMRES entry");
}

void checkILUTPhysicalFailureRecord() {
    Stats::RunStatistics statistics;
    const auto context = statistics.createScope({Stats::ScopeKind::Solver, 1, 1.0e9,
        "synthetic", "MLFMA", "CFIE", "H", "static"});
    auto* record = Stats::record(context);
    require(record, "The synthetic RHS scope must exist");
    NearFieldILUT pre(1, {{Complex(2.0, 1.0)}}, {{0}});
    Complex x = 0.0, rhs(2.0, 1.0);
    int calls = 0;
    const auto changesAtPhysicalCheck = [&](int, const Complex* in, Complex* out) {
        // Preserve the inner operator, then reject its candidate in the final physical check.
        out[0] = ++calls == 5 ? Complex{} : Complex(2.0, 1.0) * in[0];
    };
    bool caught = false;
    CaptureCout capture;
    try {
        Stats::RhsTimer rhsTimer(context);
        solveRightILUTGMRES(1, &x, &rhs, 10, 1, 1e-12, 1e-8, pre,
            changesAtPhysicalCheck, false, &record->gmres, false, record);
    }
    catch (const std::runtime_error& error) {
        caught = std::string(error.what()).find("original MLFMA residual") != std::string::npos;
    }
    require(caught && calls == 5 && x == Complex{},
        "A failed physical check must retain the original exception and uncommitted solution");
    require(record->gmres.calls == 1 && record->gmres.records == 1 &&
        record->gmres.notConvergedCalls == 0 && record->gmres.exceptionCalls == 0 &&
        record->gmres.initializationExceptionCalls == 0,
        "Outer physical rejection must not be mislabeled as a GMRES failure");
    require(record->physicalCheckFailures == 1 && record->rhsCalls == 1 &&
        record->rhsFailedCalls == 1 && record->rhsPreGmresFailures == 0 && record->ilutSkippedRhs == 0,
        "The physical failure must count once within its failed RHS");
    require(capture.text().empty(), "The silent deferred wrapper must not emit a timing line");
}

void checkLogFiltering() {
    const std::string input =
        "Matrix solver: GMRES (MLFMM)\n"
        "ILUT timing: phase=setup, status=built, elapsed_s=0.123456\n"
        "ILUT memory: payload_mib=19.211\n"
        "Cycle 1.1 Res: 0.3271784\n"
        "GMRES converged! Final residual: 0.0000544\n"
        "  ILUT: inner converged=1, physical residual=0.000, target=0.000\n"
        "ILUT: inner converged=0, physical residual=1.000, target=0.000\n"
        "Mono angle point 1 / 3 completed: theta=90.000, phi=0.000\n"
        "GMRES timing: status=converged, n=2, mr=2, iterations=1, cycles=1, elapsed_s=0.123456\n"
        "GMRES timing: status=exception, n=2, mr=2, iterations=1, cycles=1, elapsed_s=0.123456\n"
        "Solver timing total: scope=rcs_export, rhs_calls=3, gmres_calls=3, iterations=30, total_s=12.468825, ilut_setup_s=8.935889, gmres_s=3.532936, gmres_nonconverged=0, gmres_exceptions=0\n"
        "RCS export completed.\n"
        "Near ILUT: Eigen=3.4.0, equation=CFIE\n"
        "ILUT: original MLFMA residual exceeds tolerance\n"
        "Mono angle point 2 / 3 failed: callback sentinel\n"
        "[Task 1] FAILED (code=1)\n";
    std::ostringstream console, log;
    std::mutex logMutex;
    {
        FilteredTeeBuf tee(console.rdbuf(), &log, &logMutex);
        std::ostream output(&tee);
        output << input;
        output.flush();
    }
    require(console.str() == input, "Log filtering must not remove console output");
    const auto saved = log.str();
    for (const char* filtered : {"Matrix solver:", "Cycle 1.1", "Final residual:",
        "ILUT: inner converged=", "Mono angle point 1 / 3 completed:"})
        require(saved.find(filtered) == std::string::npos, "A requested filtered line reached the log");
    for (const char* retained : {"ILUT timing:", "ILUT memory: payload_mib=19.211\n",
        "GMRES timing: status=converged", "GMRES timing: status=exception",
        "Solver timing total: scope=rcs_export", "RCS export completed.", "Near ILUT:",
        "ILUT: original MLFMA residual exceeds tolerance", "Mono angle point 2 / 3 failed:",
        "[Task 1] FAILED"})
        require(saved.find(retained) != std::string::npos, "A required statistics or error line was filtered");
    require(saved.find("storage_mib=") == std::string::npos && saved.find("payload_bytes=") == std::string::npos,
        "The memory example must retain only payload_mib");
}
} // namespace

int main() try {
#ifdef _OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(2);
#endif
    checkReturnPaths();
    checkExceptions();
    checkDeferredTimingAndCycleAlignment();
    checkFormattingAndILUTSkip();
    checkILUTPhysicalFailureRecord();
    checkLogFiltering();
    std::cout << "GMRES timing and log-filter checks passed (synthetic only).\n";
    return 0;
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
