#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <exception>
#include <iomanip>
#include <locale>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace Stats {
using Clock = std::chrono::steady_clock;
using ScopeId = std::size_t;
class RunStatistics;
struct Context { RunStatistics* owner = nullptr; ScopeId scope = 0; };
enum class ScopeKind { Task, Shared, Solver };
enum class Stage : std::size_t {
    OctreeBuild, DenseAssembly, NearAssembly, KernelBuild, TransferBuild,
    InterpolationBuild, IlutSetup, AcaFactorization, SolverWall,
    GeometryFrameAssembly, GeometryMovingWall, Count
};
enum class MemoryKind : std::size_t {
    AlgorithmEstimate, OctreeStorageEstimate, NearValuesEstimate,
    NearIdsEstimate, NearTotalEstimate, DenseMatrixEstimate,
    IlutFactorPayload, ModeExtraEstimate, Count
};
enum class MemoryBasis {
    LegacyPartialStorage, TreeOwnedCapacityEstimate,
    NearCapacityEstimate, DenseCapacityEstimate, FactorPayload
};
enum class Completion { Pending, Completed, Failed };
enum class StageOutcome { Completed, Exception, Incomplete };
struct TimeAggregate {
    double seconds = 0.0;
    std::uint64_t calls = 0, completedCalls = 0, exceptionCalls = 0, incompleteCalls = 0;
};
struct MemoryAggregate {
    MemoryBasis basis = MemoryBasis::LegacyPartialStorage;
    std::optional<std::uint64_t> lastBytes, maxObservedBytes;
    std::uint64_t samples = 0;
};
struct GmresTotals {
    double elapsedSeconds = 0.0;
    std::uint64_t calls = 0, records = 0, iterations = 0, cycles = 0;
    std::uint64_t notConvergedCalls = 0, exceptionCalls = 0, initializationExceptionCalls = 0;
};
struct ScopeMetadata {
    ScopeKind kind = ScopeKind::Solver;
    std::size_t taskId = 0;
    double frequencyHz = 0.0;
    std::string_view nas, algorithm, equation, polarization, mode;
};
struct ScopeRecord {
    ScopeKind kind = ScopeKind::Solver;
    ScopeId parent = 0;
    std::size_t taskId = 0;
    double frequencyHz = 0.0;
    std::string nas, algorithm, equation, polarization, mode;
    TimeAggregate scopeWall;
    std::array<TimeAggregate, static_cast<std::size_t>(Stage::Count)> times{};
    std::array<MemoryAggregate, static_cast<std::size_t>(MemoryKind::Count)> memory{};
    GmresTotals gmres;
    std::uint64_t rhsCalls = 0, rhsFailedCalls = 0, rhsPreGmresFailures = 0;
    std::uint64_t physicalCheckFailures = 0, ilutUses = 0, ilutSkippedRhs = 0, frames = 0;
    bool ilutEnabled = false, solverIsGmres = true;
    Completion completion = Completion::Pending;
};
inline TimeAggregate& time(ScopeRecord& r, Stage s) noexcept {
    return r.times[static_cast<std::size_t>(s)];
}
inline const TimeAggregate& time(const ScopeRecord& r, Stage s) noexcept {
    return r.times[static_cast<std::size_t>(s)];
}
inline MemoryAggregate& memory(ScopeRecord& r, MemoryKind k) noexcept {
    return r.memory[static_cast<std::size_t>(k)];
}
inline const MemoryAggregate& memory(const ScopeRecord& r, MemoryKind k) noexcept {
    return r.memory[static_cast<std::size_t>(k)];
}
inline void accumulate(TimeAggregate& t, double seconds, StageOutcome outcome) noexcept {
    t.seconds += seconds;
    ++t.calls;
    if (outcome == StageOutcome::Completed) ++t.completedCalls;
    else if (outcome == StageOutcome::Exception) ++t.exceptionCalls;
    else ++t.incompleteCalls;
}

class RunStatistics {
public:
    Context rootContext() noexcept { return {this, 0}; }
    ScopeRecord* find(Context c) noexcept {
        if (c.owner != this || c.scope > scopes_.size()) return nullptr;
        return c.scope == 0 ? &root_ : &scopes_[c.scope - 1];
    }
    Context createScope(const ScopeMetadata& m, Context parent = {}) noexcept {
        if (parent.owner && !find(parent)) { markIncomplete(); return {}; }
        try {
            ScopeRecord r;
            r.kind = m.kind; r.parent = parent.owner ? parent.scope : 0;
            r.taskId = m.taskId; r.frequencyHz = m.frequencyHz;
            r.nas = m.nas; r.algorithm = m.algorithm; r.equation = m.equation;
            r.polarization = m.polarization; r.mode = m.mode;
            scopes_.push_back(std::move(r));
            return {this, scopes_.size()};
        }
        catch (...) { markIncomplete(); return {}; }
    }
    Context child(Context parent, ScopeKind kind, std::string_view polarization,
                  std::string_view mode = {}) noexcept {
        const auto* p = find(parent);
        if (!p) { markIncomplete(); return {}; }
        return createScope({kind, p->taskId, p->frequencyHz, p->nas, p->algorithm,
            p->equation, polarization, mode.empty() ? std::string_view(p->mode) : mode}, parent);
    }
    void addTime(Context c, Stage s, double seconds, StageOutcome outcome) noexcept {
        if (outcome == StageOutcome::Incomplete) markIncomplete();
        if (auto* r = find(c)) {
            accumulate(time(*r, s), seconds, outcome);
            if (outcome == StageOutcome::Exception) r->completion = Completion::Failed;
        }
        else markIncomplete();
    }
    void observeMemory(Context c, MemoryKind k, std::uint64_t bytes, MemoryBasis basis) noexcept {
        if (auto* r = find(c)) {
            auto& m = memory(*r, k);
            m.basis = basis; m.lastBytes = bytes;
            if (!m.maxObservedBytes || bytes > *m.maxObservedBytes) m.maxObservedBytes = bytes;
            ++m.samples;
        }
        else markIncomplete();
    }
    void finishRun(bool completed) noexcept {
        if (!finished_) {
            accumulate(root_.scopeWall, std::chrono::duration<double>(Clock::now() - start_).count(),
                       StageOutcome::Completed);
            finished_ = true;
            root_.completion = completed ? Completion::Completed : Completion::Failed;
        }
        else if (!completed) root_.completion = Completion::Failed;
    }
    void markIncomplete() noexcept { complete_ = false; }
    bool claimReport() noexcept { if (reported_) return false; reported_ = true; return true; }
    std::string formatReport() const;
private:
    const ScopeRecord& at(ScopeId id) const noexcept {
        return id == 0 ? root_ : scopes_[id - 1];
    }
    template<class Predicate>
    ScopeId nearest(ScopeId id, Predicate has) const noexcept {
        while (id) {
            if (has(at(id))) return id;
            id = at(id).parent;
        }
        return 0;
    }
    ScopeRecord root_;
    std::deque<ScopeRecord> scopes_;
    Clock::time_point start_ = Clock::now();
    bool complete_ = true, finished_ = false, reported_ = false;
};

inline ScopeRecord* record(Context c) noexcept { return c.owner ? c.owner->find(c) : nullptr; }
inline void addTime(Context c, Stage s, double seconds, StageOutcome outcome = StageOutcome::Completed) noexcept {
    if (c.owner) c.owner->addTime(c, s, seconds, outcome);
}
inline void observeMemory(Context c, MemoryKind k, std::uint64_t bytes, MemoryBasis basis) noexcept {
    if (c.owner) c.owner->observeMemory(c, k, bytes, basis);
}
template<class T>
inline std::uint64_t estimateMatrixStorageBytes(const std::vector<std::vector<T>>& matrix) noexcept {
    std::uint64_t bytes = sizeof(matrix);
    for (const auto& row : matrix)
        bytes += sizeof(row) + static_cast<std::uint64_t>(row.capacity()) * sizeof(T);
    return bytes;
}

class ScopedStageTimer {
public:
    ScopedStageTimer(Context c, Stage s) noexcept : context_(c), stage_(s),
        start_(Clock::now()), exceptions_(std::uncaught_exceptions()) {}
    ScopedStageTimer(const ScopedStageTimer&) = delete;
    ScopedStageTimer& operator=(const ScopedStageTimer&) = delete;
    ~ScopedStageTimer() noexcept {
        if (!stopped_) stop(std::uncaught_exceptions() > exceptions_
            ? StageOutcome::Exception : StageOutcome::Incomplete);
    }
    void stop(StageOutcome outcome = StageOutcome::Completed) noexcept {
        if (stopped_) return;
        stopped_ = true;
        addTime(context_, stage_, std::chrono::duration<double>(Clock::now() - start_).count(), outcome);
    }
private:
    Context context_;
    Stage stage_;
    Clock::time_point start_;
    int exceptions_;
    bool stopped_ = false;
};

class ScopeTimer {
public:
    explicit ScopeTimer(Context c) noexcept : record_(record(c)), start_(Clock::now()),
        exceptions_(std::uncaught_exceptions()) {}
    ScopeTimer(const ScopeTimer&) = delete;
    ScopeTimer& operator=(const ScopeTimer&) = delete;
    ~ScopeTimer() noexcept { stop(std::uncaught_exceptions() > exceptions_
        ? Completion::Failed : Completion::Completed); }
    void stop(Completion result = Completion::Completed) noexcept {
        if (stopped_) return;
        stopped_ = true;
        if (!record_) return;
        accumulate(record_->scopeWall, std::chrono::duration<double>(Clock::now() - start_).count(),
            std::uncaught_exceptions() > exceptions_ ? StageOutcome::Exception : StageOutcome::Completed);
        if (record_->completion != Completion::Failed) record_->completion = result;
    }
private:
    ScopeRecord* record_;
    Clock::time_point start_;
    int exceptions_;
    bool stopped_ = false;
};

class RhsTimer {
public:
    explicit RhsTimer(Context c) noexcept : record_(record(c)), start_(Clock::now()),
        exceptions_(std::uncaught_exceptions()), gmresCalls_(record_ ? record_->gmres.calls : 0) {
        if (record_) ++record_->rhsCalls;
    }
    RhsTimer(const RhsTimer&) = delete;
    RhsTimer& operator=(const RhsTimer&) = delete;
    void fail() noexcept { failed_ = true; }
    ~RhsTimer() noexcept {
        if (!record_) return;
        const bool exceptional = std::uncaught_exceptions() > exceptions_;
        accumulate(time(*record_, Stage::SolverWall),
            std::chrono::duration<double>(Clock::now() - start_).count(),
            exceptional ? StageOutcome::Exception : StageOutcome::Completed);
        if (failed_ || exceptional) {
            ++record_->rhsFailedCalls;
            if (record_->solverIsGmres && record_->gmres.calls == gmresCalls_)
                ++record_->rhsPreGmresFailures;
            record_->completion = Completion::Failed;
        }
    }
private:
    ScopeRecord* record_;
    Clock::time_point start_;
    int exceptions_;
    std::uint64_t gmresCalls_;
    bool failed_ = false;
};

inline const char* algorithmName(int algorithm) noexcept {
    return algorithm == 0 ? "MoM" : algorithm == 1 ? "FMM" : "MLFMA";
}
inline const char* equationName(int equation) noexcept {
    return equation == 0 ? "EFIE" : equation == 1 ? "CFIE" : "PMCHWT";
}
template<class Config>
inline const char* modeName(const Config& c) noexcept {
    if (c.useGeometryMLFMAMoving)
        return c.useMovingNasFrames ? "geometry_moving_nas_frames" : "geometry_moving";
    if (c.useAccurateMLFMAMoving) return "accurate_moving";
    if (c.useACARHSMoving) return "aca_rhs_moving";
    if (c.useFSBMLFMAMoving) return "fsb_moving";
    if (c.useFSBMono) return "fsb";
    return "static";
}

inline std::string RunStatistics::formatReport() const {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::fixed << std::setprecision(6);
    const auto label = [&](const char* name) { out << std::left << std::setw(7) << name << ": "; };
    const auto elapsed = [&](const TimeAggregate& t) {
        if (t.calls) out << std::fixed << std::setprecision(6) << t.seconds;
        else out << "not_measured";
    };
    const auto mib = [&](const MemoryAggregate& m) {
        const auto bytes = m.samples > 1 ? m.maxObservedBytes : m.lastBytes;
        if (bytes) out << std::fixed << std::setprecision(3)
                       << static_cast<double>(*bytes) / (1024.0 * 1024.0) << std::setprecision(6);
        else out << "not_measured";
    };
    label("Run");
    out << "execution=" << (!finished_ ? "incomplete" : root_.completion == Completion::Completed ? "completed" : "failed")
        << ", statistics=" << (complete_ && finished_ ? "complete" : "incomplete") << ", wall_s=";
    elapsed(root_.scopeWall); out << '\n';
    std::vector<bool> treeShown(scopes_.size() + 1), matrixShown(scopes_.size() + 1), setupShown(scopes_.size() + 1);
    const auto renderScope = [&](ScopeId id) {
        const auto& r = at(id);
        label("Scope"); out << "task=" << r.taskId << ", algorithm=" << r.algorithm
            << ", equation=" << r.equation << ", polarization=" << r.polarization << ", mode=" << r.mode;
        if (r.completion == Completion::Failed) out << ", completion=failed";
        out << '\n';
        const auto tree = nearest(id, [](const ScopeRecord& s) {
            return time(s, Stage::OctreeBuild).calls || memory(s, MemoryKind::OctreeStorageEstimate).samples;
        });
        if (tree && !treeShown[tree]) {
            treeShown[tree] = true;
            const auto& t = time(at(tree), Stage::OctreeBuild);
            const auto& m = memory(at(tree), MemoryKind::OctreeStorageEstimate);
            out << '\n'; label("Octree"); out << "calls=" << t.calls << ", elapsed_s="; elapsed(t);
            out << (m.samples > 1 ? ", max_observed_estimate_mib=" : ", estimate_mib="); mib(m);
            if (m.samples > 1) out << ", samples=" << m.samples;
            out << '\n';
        }
        const bool dense = r.algorithm == "MoM";
        const auto matrix = nearest(id, [&](const ScopeRecord& s) {
            return time(s, dense ? Stage::DenseAssembly : Stage::NearAssembly).calls ||
                memory(s, dense ? MemoryKind::DenseMatrixEstimate : MemoryKind::NearTotalEstimate).samples;
        });
        const ScopeId matrixId = matrix ? matrix : id;
        if (!matrixShown[matrixId]) {
            matrixShown[matrixId] = true;
            const auto& s = at(matrixId);
            const auto& total = memory(s, dense ? MemoryKind::DenseMatrixEstimate : MemoryKind::NearTotalEstimate);
            const bool multiple = total.samples > 1;
            out << '\n'; label("Matrix"); out << "name=" << (dense ? "Z" : "Z_near") << ", elapsed_s=";
            elapsed(time(s, dense ? Stage::DenseAssembly : Stage::NearAssembly));
            if (dense) out << (multiple ? ", max_observed_estimate_mib=" : ", estimate_mib=");
            else {
                out << (multiple ? ", max_observed_values_estimate_mib=" : ", values_estimate_mib=");
                mib(memory(s, MemoryKind::NearValuesEstimate));
                out << (multiple ? ", max_observed_ids_estimate_mib=" : ", ids_estimate_mib=");
                mib(memory(s, MemoryKind::NearIdsEstimate));
                out << (multiple ? ", max_observed_total_estimate_mib=" : ", total_estimate_mib=");
            }
            mib(total);
            if (multiple) out << ", samples=" << total.samples;
            out << '\n';
        }
        const auto factor = nearest(id, [](const ScopeRecord& s) {
            return time(s, Stage::IlutSetup).calls || memory(s, MemoryKind::IlutFactorPayload).samples;
        });
        const bool enabled = r.ilutEnabled || (factor && at(factor).ilutEnabled);
        const bool includeSetup = factor && !setupShown[factor];
        const double setup = includeSetup ? time(at(factor), Stage::IlutSetup).seconds : 0.0;
        const bool gmresMeasured = r.gmres.records != 0 || r.ilutSkippedRhs != 0;
        const bool accountedMeasured = gmresMeasured || (includeSetup && time(at(factor), Stage::IlutSetup).calls);
        if (factor) setupShown[factor] = true;
        out << '\n'; label("ILUT"); out << "uses=" << r.ilutUses << ", setup_s=";
        if (enabled && !factor) out << "not_measured";
        else out << std::fixed << std::setprecision(6) << setup;
        out << ", payload_mib=";
        if (factor) mib(memory(at(factor), MemoryKind::IlutFactorPayload));
        else out << (enabled ? "not_measured" : "disabled");
        out << '\n'; label("GMRES");
        if (r.solverIsGmres) {
            out << "calls=" << r.gmres.calls << ", iterations=" << r.gmres.iterations
                << ", cycles=" << r.gmres.cycles << ", elapsed_s=";
            if (gmresMeasured) out << std::fixed << std::setprecision(6) << r.gmres.elapsedSeconds;
            else out << "not_measured";
        }
        else out << "not_applicable";
        out << '\n'; label("Solver"); out << "rhs_calls=" << r.rhsCalls << ", failed_rhs=" << r.rhsFailedCalls
            << ", physical_check_failures=" << r.physicalCheckFailures << ", ilut_skipped_rhs=" << r.ilutSkippedRhs
            << ", accounted_s=";
        if (!r.solverIsGmres) out << "not_applicable";
        else if (accountedMeasured) out << std::fixed << std::setprecision(6) << setup + r.gmres.elapsedSeconds;
        else out << "not_measured";
        out << ", wall_s=";
        elapsed(time(r, Stage::SolverWall)); out << '\n';
        const auto algorithm = nearest(id, [](const ScopeRecord& s) { return memory(s, MemoryKind::AlgorithmEstimate).samples != 0; });
        out << '\n'; label("Memory"); out << "algorithm_estimate_mib=";
        if (algorithm) mib(memory(at(algorithm), MemoryKind::AlgorithmEstimate)); else out << "not_measured";
        out << ", basis=partial_mixed_storage, includes_ilut="
            << (algorithm && factor && memory(at(factor), MemoryKind::IlutFactorPayload).samples ? 1 : 0) << '\n';
    };
    bool taskShown = false;
    for (ScopeId task = 1; task <= scopes_.size(); ++task) {
        const auto& t = at(task);
        if (t.kind != ScopeKind::Task) continue;
        if (taskShown) out << '\n';
        taskShown = true;
        label("Task"); out << "id=" << t.taskId << ", frequency_hz=" << std::defaultfloat << std::setprecision(17)
            << t.frequencyHz << std::fixed << std::setprecision(6) << ", nas=" << t.nas << ", wall_s=";
        elapsed(t.scopeWall);
        if (t.completion == Completion::Failed) out << ", completion=failed";
        out << '\n';
        bool rendered = false;
        for (ScopeId solver = 1; solver <= scopes_.size(); ++solver) {
            const auto& s = at(solver);
            if (s.kind != ScopeKind::Solver) continue;
            ScopeId parent = s.parent;
            while (parent && at(parent).kind != ScopeKind::Task) parent = at(parent).parent;
            if (parent != task) continue;
            if (rendered) out << '\n';
            renderScope(solver); rendered = true;
        }
        if (!rendered) renderScope(task);
    }
    // Nested phases are separate details, never summed into wall time.
    static constexpr std::pair<Stage, const char*> details[] = {
        {Stage::KernelBuild, "kernel_build"}, {Stage::TransferBuild, "transfer_build"},
        {Stage::InterpolationBuild, "interpolation_build"}, {Stage::AcaFactorization, "aca_factorization"},
        {Stage::GeometryFrameAssembly, "geometry_frame_assembly"}, {Stage::GeometryMovingWall, "geometry_moving"}
    };
    for (ScopeId id = 1; id <= scopes_.size(); ++id) {
        const auto& r = at(id);
        if (r.kind == ScopeKind::Shared && !treeShown[id] && time(r, Stage::OctreeBuild).calls) {
            out << '\n'; label("Scope"); out << "task=" << r.taskId << ", algorithm=" << r.algorithm
                << ", equation=" << r.equation << ", polarization=" << r.polarization << ", mode=" << r.mode;
            if (r.completion == Completion::Failed) out << ", completion=failed";
            out << '\n';
            label("Octree"); out << "calls=" << time(r, Stage::OctreeBuild).calls << ", elapsed_s=";
            const auto& treeMemory = memory(r, MemoryKind::OctreeStorageEstimate);
            elapsed(time(r, Stage::OctreeBuild));
            out << (treeMemory.samples > 1 ? ", max_observed_estimate_mib=" : ", estimate_mib=");
            mib(treeMemory);
            if (treeMemory.samples > 1) out << ", samples=" << treeMemory.samples;
            out << '\n';
        }
        if (r.scopeWall.calls && r.kind != ScopeKind::Task) {
            out << '\n'; label("Timing"); out << "task=" << r.taskId << ", polarization=" << r.polarization
                << ", stage=solver_pipeline, elapsed_s="; elapsed(r.scopeWall); out << '\n';
        }
        for (const auto& detail : details) {
            if (!time(r, detail.first).calls) continue;
            out << '\n'; label("Timing"); out << "task=" << r.taskId << ", polarization=" << r.polarization
                << ", stage=" << detail.second << ", elapsed_s="; elapsed(time(r, detail.first)); out << '\n';
        }
        if (memory(r, MemoryKind::ModeExtraEstimate).samples) {
            out << '\n'; label("Extra"); out << "task=" << r.taskId << ", polarization=" << r.polarization
                << ", mode_extra_estimate_mib="; mib(memory(r, MemoryKind::ModeExtraEstimate)); out << '\n';
        }
    }
    return out.str();
}
} // namespace Stats
