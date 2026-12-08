#include "../Code/RunStatistics.h"
#include "../Code/RunLogger.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>

// Prepared for an authorized future run; the build script never executes this file.
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

std::size_t occurrences(const std::string& text, const std::string& needle) {
    std::size_t count = 0;
    for (std::size_t at = 0; (at = text.find(needle, at)) != std::string::npos; at += needle.size())
        ++count;
    return count;
}

Stats::Context task(Stats::RunStatistics& statistics, std::size_t id = 1) {
    return statistics.createScope({Stats::ScopeKind::Task, id, 1.0e9,
        "mesh.nas", "MLFMA", "CFIE", "shared", "static"});
}

void checkAggregationAndLayout() {
    Stats::RunStatistics statistics;
    const auto shared = task(statistics);
    const auto h = statistics.child(shared, Stats::ScopeKind::Solver, "H");
    const auto v = statistics.child(shared, Stats::ScopeKind::Solver, "V");
    auto* record = Stats::record(h);
    auto* other = Stats::record(v);
    require(record && other && record != other, "Scope records must be independent");
    Stats::addTime(shared, Stats::Stage::OctreeBuild, 2.0);
    Stats::observeMemory(shared, Stats::MemoryKind::OctreeStorageEstimate, 1048576,
        Stats::MemoryBasis::TreeOwnedCapacityEstimate);
    Stats::addTime(h, Stats::Stage::NearAssembly, 4.0);
    Stats::observeMemory(h, Stats::MemoryKind::NearValuesEstimate, 67108864,
        Stats::MemoryBasis::NearCapacityEstimate);
    Stats::observeMemory(h, Stats::MemoryKind::NearIdsEstimate, 16777216,
        Stats::MemoryBasis::NearCapacityEstimate);
    Stats::observeMemory(h, Stats::MemoryKind::NearTotalEstimate, 83886080,
        Stats::MemoryBasis::NearCapacityEstimate);
    Stats::addTime(h, Stats::Stage::IlutSetup, 8.935889);
    Stats::addTime(h, Stats::Stage::SolverWall, 5.0);
    Stats::observeMemory(h, Stats::MemoryKind::IlutFactorPayload,
        static_cast<std::uint64_t>(238.656 * 1048576), Stats::MemoryBasis::FactorPayload);
    Stats::observeMemory(h, Stats::MemoryKind::AlgorithmEstimate, 1073741824,
        Stats::MemoryBasis::LegacyPartialStorage);
    record->rhsCalls = 3;
    record->ilutUses = 3;
    record->ilutEnabled = true;
    record->gmres.calls = record->gmres.records = 3;
    record->gmres.iterations = 30;
    record->gmres.cycles = 3;
    record->gmres.elapsedSeconds = 3.532936;
    record->scopeWall.calls = 1;
    record->scopeWall.seconds = 20.0;
    require(other->gmres.calls == 0 && other->rhsCalls == 0,
        "Updates must not leak into another polarization");
    statistics.finishRun(true);
    const std::string output = statistics.formatReport();
    require(output.find("\n\n\n") == std::string::npos,
        "Task and phase details must not add extra empty lines to the requested layout");
    const std::string lines =
        "ILUT   : uses=3, setup_s=8.935889, payload_mib=238.656\n"
        "GMRES  : calls=3, iterations=30, cycles=3, elapsed_s=3.532936\n"
        "Solver : rhs_calls=3, failed_rhs=0, physical_check_failures=0, ilut_skipped_rhs=0, accounted_s=12.468825, wall_s=5.000000\n";
    require(output.find(lines) != std::string::npos, "The three solver rows must match the requested format");
    require(output.find("Matrix : name=Z_near, elapsed_s=4.000000, values_estimate_mib=64.000, ids_estimate_mib=16.000, total_estimate_mib=80.000\n")
        != std::string::npos, "Matrix time and memory must use one compact row");
    require(occurrences(output, "Octree : ") == 1,
        "A shared tree must only be displayed once across H and V");
    require(output.find("Octree : calls=1, elapsed_s=2.000000, estimate_mib=1.000\n")
        != std::string::npos, "Tree time and memory must use one compact row");
    require(output.find("Memory : algorithm_estimate_mib=1024.000, basis=partial_mixed_storage, includes_ilut=1")
        != std::string::npos, "Algorithm memory must not add the ILUT payload again");
    const auto scope = output.find("Scope  : task=1, algorithm=MLFMA, equation=CFIE, polarization=H, mode=static\n");
    const auto tree = output.find("\n\nOctree :", scope);
    const auto matrix = output.find("\n\nMatrix :", tree);
    const auto solve = output.find("\n\nILUT   :", matrix);
    const auto memory = output.find("\n\nMemory :", solve);
    require(scope != std::string::npos && tree < matrix && matrix < solve && solve < memory &&
        memory != std::string::npos, "Summary row groups must keep the requested order and blank lines");
    record->gmres.notConvergedCalls = 2;
    record->gmres.exceptionCalls = 1;
    record->gmres.initializationExceptionCalls = 1;
    const auto hidden = statistics.formatReport();
    require(hidden.find("not_converged=") == std::string::npos &&
        hidden.find("exceptions=") == std::string::npos &&
        hidden.find("initialization_exceptions=") == std::string::npos &&
        hidden.find("Memory note:") == std::string::npos,
        "Hidden counters and the old Memory note must not reappear");
}

void checkMemorySamplesAndDisabledValues() {
    Stats::RunStatistics statistics;
    const auto shared = task(statistics);
    const auto h = statistics.child(shared, Stats::ScopeKind::Solver, "H");
    for (const auto sample : {std::pair<std::uint64_t, std::uint64_t>{11, 100}, {100, 1}}) {
        Stats::observeMemory(h, Stats::MemoryKind::NearValuesEstimate, sample.first,
            Stats::MemoryBasis::NearCapacityEstimate);
        Stats::observeMemory(h, Stats::MemoryKind::NearIdsEstimate, sample.second,
            Stats::MemoryBasis::NearCapacityEstimate);
        Stats::observeMemory(h, Stats::MemoryKind::NearTotalEstimate, sample.first + sample.second,
            Stats::MemoryBasis::NearCapacityEstimate);
    }
    auto* record = Stats::record(h);
    require(record, "A valid context must resolve");
    const auto& total = Stats::memory(*record, Stats::MemoryKind::NearTotalEstimate);
    require(total.samples == 2 && total.lastBytes == 101 && total.maxObservedBytes == 111,
        "The maximum near total must use a simultaneous sample, not independent maxima");
    statistics.finishRun(false);
    const auto output = statistics.formatReport();
    require(output.find("execution=failed") != std::string::npos,
        "Failure summaries must not claim a completed execution");
    require(output.find("ILUT   : uses=0, setup_s=0.000000, payload_mib=disabled") != std::string::npos,
        "Disabled ILUT must not be reported as a measured zero-byte factor");
    require(output.find("algorithm_estimate_mib=not_measured") != std::string::npos,
        "Absent memory samples must not be replaced with zero");
    Stats::RunStatistics other;
    require(other.find(h) == nullptr, "Contexts from another owner must not resolve");
}

void checkTimersAndRhsFailure() {
    Stats::RunStatistics statistics;
    const auto shared = task(statistics);
    const auto h = statistics.child(shared, Stats::ScopeKind::Solver, "H");
    {
        Stats::ScopedStageTimer timer(h, Stats::Stage::TransferBuild);
        timer.stop();
        timer.stop();
    }
    try {
        Stats::ScopedStageTimer timer(h, Stats::Stage::InterpolationBuild);
        throw std::runtime_error("sentinel");
    }
    catch (const std::runtime_error&) {}
    {
        Stats::ScopedStageTimer timer(h, Stats::Stage::KernelBuild);
    }
    {
        Stats::RhsTimer timer(h);
        timer.fail();
        timer.fail();
    }
    const auto* record = Stats::record(h);
    require(Stats::time(*record, Stats::Stage::TransferBuild).calls == 1 &&
        Stats::time(*record, Stats::Stage::TransferBuild).completedCalls == 1,
        "Stopping a timer twice must not count a phase twice");
    require(Stats::time(*record, Stats::Stage::InterpolationBuild).exceptionCalls == 1 &&
        Stats::time(*record, Stats::Stage::KernelBuild).incompleteCalls == 1,
        "Unwinding and an ordinary incomplete phase must remain distinct");
    require(record->rhsCalls == 1 && record->rhsFailedCalls == 1 && record->rhsPreGmresFailures == 1,
        "A failed RHS must count once even if fail is requested twice");
    statistics.finishRun(false);
    require(statistics.formatReport().find("statistics=incomplete") != std::string::npos,
        "An incomplete phase must mark the report incomplete");
}

void checkGeometrySharedSetup() {
    Stats::RunStatistics statistics;
    const auto taskContext = task(statistics);
    const auto shared = statistics.child(taskContext, Stats::ScopeKind::Shared, "shared", "geometry_moving");
    const auto h = statistics.child(shared, Stats::ScopeKind::Solver, "H");
    const auto v = statistics.child(shared, Stats::ScopeKind::Solver, "V");
    auto* sharedRecord = Stats::record(shared);
    auto* horizontal = Stats::record(h);
    auto* vertical = Stats::record(v);
    require(sharedRecord && horizontal && vertical, "The synthetic geometry scopes must exist");
    sharedRecord->ilutEnabled = true;
    sharedRecord->frames = 3;
    for (int frame = 1; frame <= 3; ++frame) {
        Stats::addTime(shared, Stats::Stage::OctreeBuild, 0.5);
        Stats::addTime(shared, Stats::Stage::NearAssembly, 1.0);
        Stats::addTime(shared, Stats::Stage::IlutSetup, 2.0);
        const auto treeBytes = static_cast<std::uint64_t>(frame == 2 ? 3 : frame == 3 ? 2 : 1) * 1048576;
        Stats::observeMemory(shared, Stats::MemoryKind::OctreeStorageEstimate,
            treeBytes, Stats::MemoryBasis::TreeOwnedCapacityEstimate);
        Stats::observeMemory(shared, Stats::MemoryKind::NearValuesEstimate,
            1048576, Stats::MemoryBasis::NearCapacityEstimate);
        Stats::observeMemory(shared, Stats::MemoryKind::NearIdsEstimate,
            524288, Stats::MemoryBasis::NearCapacityEstimate);
        Stats::observeMemory(shared, Stats::MemoryKind::NearTotalEstimate,
            1572864, Stats::MemoryBasis::NearCapacityEstimate);
        Stats::observeMemory(shared, Stats::MemoryKind::IlutFactorPayload,
            2097152, Stats::MemoryBasis::FactorPayload);
        Stats::observeMemory(shared, Stats::MemoryKind::AlgorithmEstimate,
            67108864, Stats::MemoryBasis::LegacyPartialStorage);
    }
    for (auto* record : {horizontal, vertical}) {
        record->rhsCalls = record->ilutUses = 3;
        record->ilutEnabled = true;
        record->gmres.calls = record->gmres.records = 3;
        record->gmres.iterations = 30;
        record->gmres.cycles = 3;
    }
    horizontal->gmres.elapsedSeconds = 1.5;
    vertical->gmres.elapsedSeconds = 2.5;
    Stats::addTime(h, Stats::Stage::SolverWall, 2.0);
    Stats::addTime(v, Stats::Stage::SolverWall, 3.0);
    statistics.finishRun(true);
    const auto output = statistics.formatReport();
    require(occurrences(output, "Octree : ") == 1 && occurrences(output, "Matrix : ") == 1,
        "Each frame-shared assembly group must be displayed once across its H/V solves");
    require(output.find("Octree : calls=3, elapsed_s=1.500000, max_observed_estimate_mib=3.000, samples=3")
        != std::string::npos, "Frame tree bytes must use the largest observed tree, not their sum");
    require(output.find("Matrix : name=Z_near, elapsed_s=3.000000, max_observed_values_estimate_mib=1.000, max_observed_ids_estimate_mib=0.500, max_observed_total_estimate_mib=1.500, samples=3")
        != std::string::npos, "Frame-shared matrices must accumulate time but retain sampled storage");
    require(occurrences(output, "setup_s=6.000000") == 1 &&
        output.find("ILUT   : uses=3, setup_s=0.000000, payload_mib=2.000") != std::string::npos,
        "A frame-shared setup must be accounted once while the factor remains visible to V");
    require(output.find("accounted_s=7.500000, wall_s=2.000000") != std::string::npos &&
        output.find("accounted_s=2.500000, wall_s=3.000000") != std::string::npos,
        "H/V accounted times must sum one shared setup and the two independent GMRES totals");
    require(output.find("algorithm_estimate_mib=64.000") != std::string::npos &&
        output.find("payload_mib=6.000") == std::string::npos,
        "Repeated frame storage samples must not become cumulative payload bytes");
}

void checkAuxiliaryTreeAndReportCompleteness() {
    Stats::RunStatistics statistics;
    const auto taskContext = task(statistics);
    const auto shared = statistics.child(taskContext, Stats::ScopeKind::Shared, "shared", "geometry_moving");
    // Construction can fail before any Solver child is created; retain prior tree samples.
    Stats::addTime(shared, Stats::Stage::OctreeBuild, 0.5);
    Stats::observeMemory(shared, Stats::MemoryKind::OctreeStorageEstimate,
        3145728, Stats::MemoryBasis::TreeOwnedCapacityEstimate);
    Stats::addTime(shared, Stats::Stage::OctreeBuild, 0.5);
    Stats::observeMemory(shared, Stats::MemoryKind::OctreeStorageEstimate,
        2097152, Stats::MemoryBasis::TreeOwnedCapacityEstimate);
    Stats::addTime(shared, Stats::Stage::OctreeBuild, 0.2, Stats::StageOutcome::Exception);
    statistics.finishRun(false);
    const auto output = statistics.formatReport();
    require(output.find("Run    : execution=failed, statistics=complete") != std::string::npos,
        "A fully recorded computation failure is different from lost statistics");
    require(occurrences(output, "Octree : ") == 1 &&
        output.find("Octree : calls=3, elapsed_s=1.200000, max_observed_estimate_mib=3.000, samples=2")
            != std::string::npos,
        "An auxiliary shared tree must preserve the same maximum-sample labeling as a normal tree row");
    Stats::RunStatistics incomplete;
    incomplete.markIncomplete();
    incomplete.finishRun(true);
    require(incomplete.formatReport().find("Run    : execution=completed, statistics=incomplete") != std::string::npos,
        "Incomplete statistics must not automatically change successful computation into failure");
    Stats::RunStatistics unfinished;
    require(unfinished.formatReport().find("Run    : execution=incomplete, statistics=incomplete") != std::string::npos,
        "A report that has not reached finishRun must not invent a completed wall-time record");
}

void checkUnmeasuredAndSkippedSolverPhases() {
    Stats::RunStatistics failed;
    const auto parent = task(failed);
    const auto solver = failed.child(parent, Stats::ScopeKind::Solver, "H");
    auto* record = Stats::record(solver);
    record->rhsCalls = record->rhsFailedCalls = 1;
    record->gmres.calls = record->gmres.initializationExceptionCalls = 1;
    failed.finishRun(false);
    const auto failure = failed.formatReport();
    require(failure.find("GMRES  : calls=1, iterations=0, cycles=0, elapsed_s=not_measured") != std::string::npos &&
        failure.find("accounted_s=not_measured, wall_s=not_measured") != std::string::npos,
        "A pre-iteration failure must not fabricate a measured zero-second solve");

    Stats::RunStatistics skipped;
    const auto skipParent = task(skipped);
    const auto skipSolver = skipped.child(skipParent, Stats::ScopeKind::Solver, "H");
    auto* skipRecord = Stats::record(skipSolver);
    skipRecord->rhsCalls = skipRecord->ilutUses = skipRecord->ilutSkippedRhs = 1;
    skipRecord->ilutEnabled = true;
    Stats::addTime(skipSolver, Stats::Stage::IlutSetup, 1.0);
    Stats::observeMemory(skipSolver, Stats::MemoryKind::IlutFactorPayload,
        1048576, Stats::MemoryBasis::FactorPayload);
    Stats::addTime(skipSolver, Stats::Stage::SolverWall, 0.1);
    skipped.finishRun(true);
    const auto skipOutput = skipped.formatReport();
    require(skipOutput.find("GMRES  : calls=0, iterations=0, cycles=0, elapsed_s=0.000000") != std::string::npos &&
        skipOutput.find("ilut_skipped_rhs=1, accounted_s=1.000000, wall_s=0.100000") != std::string::npos,
        "An initial physical skip must report zero GMRES work while retaining spent setup time");

    Stats::RunStatistics cgs;
    const auto cgsParent = task(cgs);
    const auto cgsSolver = cgs.child(cgsParent, Stats::ScopeKind::Solver, "H");
    Stats::record(cgsSolver)->solverIsGmres = false;
    Stats::addTime(cgsSolver, Stats::Stage::SolverWall, 0.5);
    cgs.finishRun(true);
    const auto cgsOutput = cgs.formatReport();
    require(cgsOutput.find("GMRES  : not_applicable") != std::string::npos &&
        cgsOutput.find("accounted_s=not_applicable, wall_s=0.500000") != std::string::npos,
        "A CGS wall-time sample must not be relabeled as a GMRES iteration measurement");
}

class CaptureStreams {
public:
    CaptureStreams() : cout_(std::cout.rdbuf(console.rdbuf())), cerr_(std::cerr.rdbuf(errors.rdbuf())) {}
    ~CaptureStreams() { std::cout.rdbuf(cout_); std::cerr.rdbuf(cerr_); }
    std::ostringstream console, errors;
private:
    std::streambuf* cout_;
    std::streambuf* cerr_;
};

void checkFinalLoggerWrite() {
    const auto path = std::filesystem::temp_directory_path() /
        ("mlfma_statistics_validation_" + std::to_string(Stats::Clock::now().time_since_epoch().count()) + ".txt");
    struct RemoveFixture {
        std::filesystem::path path;
        ~RemoveFixture() { std::error_code error; std::filesystem::remove(path, error); }
    } fixture{path};
    Stats::RunStatistics statistics;
    const auto shared = task(statistics);
    statistics.child(shared, Stats::ScopeKind::Solver, "H");
    statistics.finishRun(true);
    CaptureStreams capture;
    {
        ScopedRunLogger logger(path.string());
        require(logger.enabled(), "The synthetic log fixture must open");
        std::cout << "pending cout";
        std::cerr << "pending cerr";
        require(writeFinalStatistics(logger, statistics), "The final report must be written");
        require(writeFinalStatistics(logger, statistics), "A repeated finalization must be a harmless no-op");
    }
    std::ifstream input(path);
    const std::string saved((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
    require(saved.find("pending cout\npending cerr\n\nRun    :") != std::string::npos,
        "Both pending lines must be completed before the report");
    require(occurrences(saved, "Run    :") == 1 && occurrences(capture.console.str(), "Run    :") == 1,
        "The report must reach each sink once without tee duplication");
}
} // namespace

int main() try {
    checkAggregationAndLayout();
    checkMemorySamplesAndDisabledValues();
    checkTimersAndRhsFailure();
    checkGeometrySharedSetup();
    checkAuxiliaryTreeAndReportCompleteness();
    checkUnmeasuredAndSkippedSolverPhases();
    checkFinalLoggerWrite();
    std::cout << "Unified statistics checks passed (synthetic only).\n";
    return 0;
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
