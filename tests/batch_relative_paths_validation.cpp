#include "../Code/BatchRunner.h"

// Parser/path fixtures only; no NAS loading, matrix assembly or solver calls.
// Added for a later authorized run; this task only compiles the source.
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class Function>
std::string requirePathError(Function function) {
    try { function(); }
    catch (const std::invalid_argument& error) { return error.what(); }
    throw std::runtime_error("Expected an invalid path to be rejected");
}

void writeFile(const std::filesystem::path& path, const std::string& content) {
    std::ofstream file(path, std::ios::binary);
    require(static_cast<bool>(file << content), "Cannot write path fixture");
}
}

int main(int argc, char* argv[]) try {
    namespace fs = std::filesystem;
    require(argc == 2, "Usage: batch_relative_paths_validation <new-temporary-directory>");
    const fs::path originalDirectory = fs::current_path();
    const fs::path root = fs::absolute(argv[1]).lexically_normal();
    require(!fs::exists(root), "Use a new directory; existing data will not be removed");
    const fs::path caseDirectory = root / "case with spaces";
    const fs::path configFile = caseDirectory / "batch_config.txt";
    fs::create_directories(caseDirectory / "meshes" / "directory.nas");
    fs::create_directories(caseDirectory / "paths");
    fs::create_directories(root / "shared");
    fs::create_directories(root / "frames");
    writeFile(caseDirectory / "meshes" / "A.nas", "$ existence-only fixture\n");
    writeFile(root / "shared" / "B.NAS", "$ existence-only fixture\n");
    const std::string trajectory = "0 0 0 0 1 0 0 0\n0.25 1 0 0 1 0 0 0\n";
    writeFile(caseDirectory / "paths" / "route.txt", trajectory);
    const fs::path unicodeName = fs::u8path(u8"\u8def\u5f84 \u6d4b\u8bd5.txt");
    writeFile(caseDirectory / "paths" / unicodeName, trajectory);
    writeFile(root / "frames" / "target_frame_000001.nas", "$ first frame\n");
    writeFile(root / "frames" / "target_frame_000002.nas", "$ second frame\n");

    const std::string common =
        "algorithm = 2\nintegral_equation = 1\nmono_dual = 1\nfrequencies = 2e9\n"
        "incident_angles = 90:0\ngauss_points = 7\nradar_position = 1000,0,0\n"
        "radar_theta_deg = 90\nradar_phi_deg = 0\n";
    const auto parse = [&](const std::string& text, const fs::path& suppliedConfig = fs::path{}) {
        writeFile(configFile, common + text);
        return BatchConfigParser::parse((suppliedConfig.empty() ? configFile : suppliedConfig).string());
    };

    const fs::path absoluteNas = root / "shared" / "B.NAS";
    const std::string mixed = "nas_files = meshes/A.nas;../shared/B.NAS;" +
        absoluteNas.string() + ";./meshes/A.nas\n";
    const auto batch = parse(mixed);
    require(batch.nasFiles.size() == 4 &&
        fs::equivalent(batch.nasFiles[0], caseDirectory / "meshes" / "A.nas") &&
        fs::equivalent(batch.nasFiles[1], absoluteNas) &&
        batch.nasFiles[2] == absoluteNas.string() && batch.nasFiles[0] == batch.nasFiles[3],
        "Mixed NAS paths must retain subdirectories, parent references, order and duplicates");
    const fs::path absentAbsolute = root / "unavailable" / "preserve.nas";
    const auto preserved = parse("nas_files = " + absentAbsolute.string() + "\n");
    require(preserved.nasFiles.front() == absentAbsolute.string(),
        "Absolute NAS paths must retain the existing deferred-read behavior");

    const fs::path relativeConfig = fs::relative(configFile, originalDirectory);
    if (!relativeConfig.empty() && !relativeConfig.is_absolute()) {
        const auto relative = parse(mixed, relativeConfig);
        require(relative.nasFiles == batch.nasFiles,
            "A relative command-line config path must establish the same internal base");
    }
    for (const std::string mode : {"use_fsb_mlfma_moving", "use_accurate_mlfma_moving",
        "use_aca_rhs_moving", "use_geometry_mlfma_moving"}) {
        const auto moving = parse("nas_files = meshes/A.nas\n"
            "moving_path_file = paths/route.txt\n" + mode + " = 1\n");
        require(fs::path(moving.movingPathFile).is_absolute() &&
            fs::equivalent(moving.movingPathFile, caseDirectory / "paths" / "route.txt"),
            "All four Moving modes must use the configuration-relative trajectory");
    }
    const auto unicode = parse("use_accurate_mlfma_moving = 1\nmoving_path_file = " +
        (fs::path("paths") / unicodeName).string() + "\n");
    require(fs::equivalent(unicode.movingPathFile, caseDirectory / "paths" / unicodeName),
        "Native trajectory paths must preserve spaces and representable Unicode characters");
    const auto staticBatch = parse("nas_files = meshes/A.nas\nuse_fsb_mono = 1\n"
        "export_moving_complex_field = 1\nmoving_path_file = missing/unused.txt\n"
        "moving_nas_frames_dir = missing/unused-frames\n");
    require(staticBatch.movingPathFile == "missing/unused.txt" && !staticBatch.movingNasFrameSequence,
        "Static and export flags must not activate unused trajectory or frame paths");

    const auto lastWins = parse("use_accurate_mlfma_moving = 1\n"
        "moving_path_file = paths/not-present.txt\nmoving_path_file = paths/route.txt\n");
    require(fs::equivalent(lastWins.movingPathFile, caseDirectory / "paths" / "route.txt"),
        "Only the final duplicate trajectory value may be validated");
    const std::string duplicateError = requirePathError([&] {
        parse("use_accurate_mlfma_moving = 1\n"
            "moving_path_file = paths/route.txt\nmoving_path_file = paths/not-present.txt\n");
    });
    const auto duplicateLine = std::count(common.begin(), common.end(), '\n') + 3;
    require(duplicateError.find("Line " + std::to_string(duplicateLine)) != std::string::npos &&
        duplicateError.find("paths/not-present.txt") != std::string::npos,
        "Trajectory errors must identify the final duplicate value and its line");

    const auto framed = parse("nas_files = absent/original.nas;bad?.nas\n"
        "moving_path_file = paths/route.txt\nmoving_nas_frames_dir = ../frames\n"
        "use_moving_nas_frames = 1\nuse_geometry_mlfma_moving = 1\n");
    require(framed.movingNasFrameSequence && framed.nasFiles.size() == 1 &&
        fs::equivalent(framed.movingNasFrameSequence->directory, root / "frames") &&
        fs::equivalent(framed.nasFiles.front(), root / "frames" / "target_frame_000001.nas"),
        "Frame mode must resolve parent-directory inputs and completely ignore legacy NAS values");
    requirePathError([&] { parse("nas_files = meshes/missing.nas\n"); });
    requirePathError([&] { parse("nas_files = meshes/directory.nas\n"); });
    requirePathError([&] { parse("nas_files = meshes/*.nas\n"); });
    requirePathError([&] { parse("use_accurate_mlfma_moving = 1\nmoving_path_file = paths\n"); });
    requirePathError([&] { parse("use_accurate_mlfma_moving = 1\nmoving_path_file =\n"); });
    requirePathError([&] { parse("use_geometry_mlfma_moving = 1\nuse_moving_nas_frames = 1\n"
        "moving_path_file = paths/route.txt\nmoving_nas_frames_dir = paths/route.txt\n"); });

    require(resolveBatchInputPath("meshes/A.nas", caseDirectory) == caseDirectory / "meshes" / "A.nas" &&
        resolveBatchInputPath("../shared/B.NAS", caseDirectory) == caseDirectory / ".." / "shared" / "B.NAS",
        "Path location must keep the complete relative path without canonicalizing it");
    require(resolveBatchInputPath(absentAbsolute, caseDirectory) == absentAbsolute &&
        !fs::exists(absentAbsolute), "Locating an absolute input must not access or create it");
    requirePathError([&] { resolveBatchInputPath({}, caseDirectory); });
    requirePathError([&] { resolveBatchInputPath("meshes/A?.nas", caseDirectory); });
    require(getParentPath("A.nas") == ".", "A filename without a parent must retain the dot fallback");
#ifdef _WIN32
    for (const fs::path incomplete : {fs::path("D:A.nas"), fs::path("D:"), fs::path("\\Models\\A.nas")}) {
        requirePathError([&] { resolveBatchInputPath(incomplete, caseDirectory); });
        requirePathError([&] { parse("nas_files = " + incomplete.string() + "\n"); });
    }
    for (const fs::path absolute : {fs::path("D:\\Models\\A.nas"),
        fs::path("\\\\server\\share\\A.nas"), fs::path("\\\\?\\D:\\Models\\A.nas")}) {
        require(resolveBatchInputPath(absolute, caseDirectory) == absolute,
            "Complete drive, UNC and extended-length absolute inputs must pass through unchanged");
    }
    for (const fs::path rootNas : {fs::path("D:\\A.nas"), fs::path("\\\\server\\share\\A.nas")}) {
        const fs::path parent(getParentPath(rootNas.string()));
        require(parent.is_absolute() && parent / rootNas.filename() == rootNas,
            "Drive and UNC roots must remain complete absolute parents");
        RCSExportConfig output(rootNas.string());
        require(fs::path(output.buildFilePath("_RCS")).parent_path() == parent,
            "Root-level NAS output must remain next to its input without accessing the root");
    }
#endif
    require(fs::current_path() == originalDirectory, "Parsing must never change the process working directory");
    std::cout << "Relative batch path fixtures passed (no simulation).\n";
    return 0;
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
