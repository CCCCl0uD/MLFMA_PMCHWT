#include "../Code/BatchRunner.h"

// Sequence/configuration and synthetic output only; no mesh loading or solver calls.
// This source was added without executing any test or simulation.
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class Function>
void requireThrows(Function function) {
    try { function(); }
    catch (const std::exception&) { return; }
    throw std::runtime_error("Expected operation to fail");
}

void writeFile(const std::filesystem::path& path, const std::string& content) {
    std::ofstream file(BatchSweepFiles::ioPath(path), std::ios::binary);
    require(static_cast<bool>(file << content), "Cannot write fixture");
}

void writeFrames(const std::filesystem::path& directory,
    const std::vector<std::string>& names) {
    std::filesystem::create_directories(directory);
    for (const auto& name : names) writeFile(directory / name, "$ fixture; never loaded as a mesh\n");
}

const std::string validIndex =
    "frame\ttime_s\tnas_file\n"
    "1\t0\ttarget.part_frame_000001.nas\n"
    "2\t0.1\ttarget.part_frame_000002.NAS\n"
    "3\t0.25\ttarget.part_frame_000003.nas\n";
}

int main(int argc, char* argv[]) try {
    namespace fs = std::filesystem;
    require(argc == 2, "Usage: moving_nas_frames_validation <new-temporary-directory>");
    const fs::path root = fs::absolute(argv[1]).lexically_normal();
    require(!fs::exists(root), "Use a new temporary directory; existing data will not be removed");
    fs::create_directories(root);

    const fs::path frames = root / "frames with spaces";
    writeFrames(frames, { "target.part_frame_000003.nas", "target.part_frame_000001.nas",
        "target.part_frame_000002.NAS" });
    writeFile(frames / "unrelated.txt", "ignored\n");
    writeFrames(frames / "nested", { "unrelated.nas" });

    const auto sequence = MovingTarget::readNasFrameSequence(frames.string());
    require(sequence.prefix == "target.part" && sequence.files.size() == 3,
        "Discover exactly one top-level sequence with a dotted prefix");
    require(fs::equivalent(sequence.directory, frames), "Keep the resolved sequence directory");
    require(fs::equivalent(sequence.files.front(), frames / "target.part_frame_000001.nas") &&
        fs::equivalent(sequence.files.back(), frames / "target.part_frame_000003.nas"),
        "Sort files by numeric frame number, independent of creation order");

    std::vector<MovingState> states(3);
    states[1].time_s = 0.1;
    states[2].time_s = 0.25;
    MovingTarget::validateNasFrameSequence(sequence, states); // Index is optional.
    writeFile(frames / "frame_index.txt", validIndex);
    MovingTarget::validateNasFrameSequence(sequence, states);
    requireThrows([&] { MovingTarget::validateNasFrameSequence(sequence,
        std::vector<MovingState>(2)); });

    const auto badIndex = [&](const std::string& content) {
        writeFile(frames / "frame_index.txt", content);
        requireThrows([&] { MovingTarget::validateNasFrameSequence(sequence, states); });
    };
    badIndex("frame\ttime_s\tnas_file\n1\t0\ttarget.part_frame_000001.nas\n");
    badIndex("frame\ttime_s\tnas_file\n"
        "1\t0\ttarget.part_frame_000001.nas\n"
        "2\t0.2\ttarget.part_frame_000002.NAS\n"
        "3\t0.25\ttarget.part_frame_000003.nas\n");
    badIndex("frame\ttime_s\tnas_file\n"
        "1\t0\t../target.part_frame_000001.nas\n"
        "2\t0.1\ttarget.part_frame_000002.NAS\n"
        "3\t0.25\ttarget.part_frame_000003.nas\n");
    badIndex("frame\ttime_s\tnas_file\n"
        "2\t0\ttarget.part_frame_000001.nas\n"
        "1\t0.1\ttarget.part_frame_000002.NAS\n"
        "3\t0.25\ttarget.part_frame_000003.nas\n");
    writeFile(frames / "frame_index.txt", validIndex);

    const auto badNames = [&](const char* label, const std::vector<std::string>& names) {
        const fs::path directory = root / label;
        writeFrames(directory, names);
        requireThrows([&] { MovingTarget::readNasFrameSequence(directory.string()); });
    };
    badNames("empty", {});
    badNames("starts_at_two", { "A_frame_000002.nas" });
    badNames("missing_middle", { "A_frame_000001.nas", "A_frame_000003.nas" });
    badNames("mixed_prefixes", { "A_frame_000001.nas", "B_frame_000002.nas" });
    badNames("unrelated_mesh", { "A_frame_000001.nas", "original.nas" });
    badNames("unpadded", { "A_frame_1.nas" });
    badNames("overpadded", { "A_frame_0000001.nas" });
    badNames("zero", { "A_frame_000000.nas" });
    badNames("overflow", { "A_frame_999999999999999999999999999999999999.nas" });

    fs::create_directories(root / "paths");
    const fs::path movingPath = root / "paths" / "moving_path.txt";
    writeFile(movingPath, "# time x y z qw qx qy qz\n"
        "0 0 0 0 1 0 0 0\n0.1 0.1 0 0 1 0 0 0\n0.25 0.25 0 0 1 0 0 0\n");
    writeFile(root / "legacy.nas", "$ only its existence is used\n");
    const std::string base =
        "algorithm = 2\nintegral_equation = 1\nmono_dual = 1\n"
        "incident_angles = 90:0,90:90\ngauss_points = 7\n"
        "use_geometry_mlfma_moving = 1\nradar_theta_deg = 90\nradar_phi_deg = 0\n"
        "moving_path_file = paths/moving_path.txt\n";
    const auto parse = [&](const std::string& text) {
        const fs::path config = root / "batch_config.txt";
        writeFile(config, base + text);
        return BatchConfigParser::parse(config.string());
    };

    const auto disabled = parse("frequencies = 2e9\nnas_files = legacy.nas\n"
        "use_moving_nas_frames = 0\nmoving_nas_frames_dir = missing-directory\n");
    require(!disabled.useMovingNasFrames && !disabled.movingNasFrameSequence &&
        disabled.nasFiles.size() == 1 && fs::equivalent(disabled.nasFiles.front(), root / "legacy.nas"),
        "Disabled frame mode must retain legacy NAS parsing without visiting the frame directory");

    const auto enabled = parse("nas_files = missing/original.nas;*.nas\n"
        "moving_nas_frames_dir = frames with spaces\n"
        "use_moving_nas_frames = 1\nfrequencies = 2e9,2.1e9\n");
    require(enabled.useMovingNasFrames && enabled.movingNasFrameSequence && enabled.nasFiles.size() == 1,
        "Frame mode must ignore an unavailable legacy NAS regardless of key ordering");
    require(fs::path(enabled.movingPathFile).is_absolute() &&
        fs::equivalent(enabled.movingPathFile, movingPath),
        "Frame mode must resolve its relative trajectory from the configuration directory");
    require(fs::equivalent(enabled.nasFiles.front(), sequence.files.front()),
        "The real first frame must be the stable task anchor");
    const auto reordered = parse("use_moving_nas_frames = 1\n"
        "nas_files = another-missing-original.nas\nfrequencies = 2e9\n"
        "moving_nas_frames_dir = frames with spaces\n");
    require(reordered.useMovingNasFrames && reordered.nasFiles == enabled.nasFiles,
        "The mode switch may appear before or after nas_files");
    const auto siblingFrames = parse("use_moving_nas_frames = 1\n"
        "nas_files = ../not-present.nas;bad?.nas\nfrequencies = 2e9\n"
        "moving_nas_frames_dir = paths/../frames with spaces\n");
    require(siblingFrames.nasFiles == enabled.nasFiles,
        "Parent-directory frame references must preserve the sequence and ignore unused NAS paths");
    const auto tasks = enabled.generateTasks();
    require(tasks.size() == 2 && tasks.front().useMovingNasFrames &&
        tasks.front().movingNasFrameSequence == enabled.movingNasFrameSequence &&
        tasks[0].nasFile == tasks[1].nasFile,
        "Generate one trajectory task per frequency and share its sequence metadata");
    require(std::string(Stats::modeName(tasks.front())) == "geometry_moving_nas_frames",
        "Statistics must distinguish the frame input mode");

    const auto ranged = parse("nas_files = missing-original.nas\n"
        "use_moving_nas_frames = 1\nmoving_nas_frames_dir = frames with spaces\n"
        "frequency_range = 2e9:2.1e9:1e8\n");
    require(ranged.frequencyRange && !ranged.mergeRcsOutput,
        "Geometry range output must not enter the legacy static merger");
    const auto rangeTasks = ranged.generateTasks();
    require(rangeTasks.size() == 2, "A range must keep one trajectory task for each frequency");
    {
        BatchSweepFiles files(rangeTasks.front(), *ranged.frequencyRange, "20300102_040506");
        for (std::size_t pol = 0; pol < files.paths.size(); ++pol) {
            const auto name = files.paths[pol].filename().string();
            require(fs::equivalent(files.paths[pol].parent_path(), frames) &&
                name.find("target.part_") == 0 && name.find("_NasFrames") != std::string::npos &&
                name.find("_GEOMETRY_MOVING_SWEEP_") != std::string::npos &&
                name.find("_frame_000001") == std::string::npos,
                "Range filenames must use the series prefix and input-source marker");
            require(name.find(pol == 0 ? "_Mono_H_" : "_Mono_V_") != std::string::npos,
                "Keep the transmit polarization in the filename");
        }
        files.publish(); // Header-only synthetic files, with no simulation.
        requireThrows([&] { BatchSweepFiles conflict(rangeTasks.front(),
            *ranged.frequencyRange, "20300102_040506"); });
    }

    std::cout << "NAS frame sequence, configuration and synthetic output checks passed (no simulation).\n";
    return 0;
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
