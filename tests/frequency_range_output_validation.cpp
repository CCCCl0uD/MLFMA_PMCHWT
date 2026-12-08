#include "../Code/BatchRunner.h"
#include "../Code/RCS.h"

// Metadata and synthetic output only: no NAS loading, matrix assembly or solver calls.
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

bool outputExists(const std::filesystem::path& path) {
    return std::filesystem::exists(BatchSweepFiles::ioPath(path));
}

template<class Exception = std::exception, class Function>
void requireThrows(Function function) {
    try {
        function();
    }
    catch (const Exception&) {
        return;
    }
    throw std::runtime_error("Expected operation to fail");
}

std::vector<std::string> fields(const std::string& line) {
    std::istringstream input(line);
    std::vector<std::string> result;
    std::string field;
    while (std::getline(input, field, '\t')) result.push_back(field);
    return result;
}

std::vector<std::string> readLines(const std::filesystem::path& path) {
    std::ifstream file(BatchSweepFiles::ioPath(path));
    require(static_cast<bool>(file), "Cannot read synthetic output");
    std::vector<std::string> result;
    std::string line;
    while (std::getline(file, line)) result.push_back(line);
    return result;
}
}

int main(int argc, char* argv[]) try {
    namespace fs = std::filesystem;
    require(argc == 2, "Usage: frequency_range_output_validation <new-temporary-directory>");
    const fs::path root = fs::absolute(argv[1]).lexically_normal();
    require(!outputExists(root), "Use a new temporary directory; existing data will not be removed");
    fs::create_directories(root);

    const std::string monoConfig =
        "algorithm = 2\nintegral_equation = 1\nmono_dual = 1\n"
        "incident_angles = 90:0\ngauss_points = 7\ncfie_alpha = 0.3\n";
    const auto parse = [&](const std::string& text) {
        const fs::path path = root / "batch_config.txt";
        {
            std::ofstream file(path);
            require(static_cast<bool>(file << monoConfig << text), "Cannot write temporary configuration");
        }
        return BatchConfigParser::parse(path.string());
    };

    auto batch = parse("frequency_range = 5.0e9:6.0e9:5.0e7\nmerge_rcs_output = 0\n");
    require(batch.frequencyRange.has_value(), "Range metadata must identify the new output mode");
    require(batch.mergeRcsOutput, "A range must enable sweep output even with the old merge switch off");
    require(batch.frequencies.size() == 21, "The existing 21-point sweep must be preserved");
    require(batch.frequencyRange->startHz == 5.0e9 && batch.frequencyRange->endHz == 6.0e9 &&
        batch.frequencyRange->stepHz == 5.0e7, "All three configured range values must be retained");

    const auto uneven = parse("frequency_range = 5e9:6e9:3e8\n");
    require(uneven.frequencies.size() == 4 && uneven.frequencies.back() == 5.9e9,
        "A non-divisible sweep must not invent an endpoint");
    require(uneven.frequencyRange->endHz == 6.0e9 && uneven.frequencyRange->stepHz == 3.0e8,
        "File labels need the configured endpoint and step, not inferred values");
    const auto single = parse("frequency_range = 5e9:5e9:5e7\n");
    require(single.frequencies.size() == 1 && single.frequencyRange->stepHz == 5.0e7,
        "A single-frequency range must retain its configured step");
    const auto wide = parse("frequency_range = 5e9:6e9:2e9\n");
    require(wide.frequencies.size() == 1 && wide.frequencyRange->endHz == 6.0e9,
        "A step wider than the range must retain the requested endpoint");

    for (const std::string merge : {"0", "1"}) {
        const auto legacy = parse("frequencies = 5e9,6e9\nmerge_rcs_output = " + merge + "\n");
        require(!legacy.frequencyRange, "Explicit frequencies must not enter range output mode");
        require(legacy.mergeRcsOutput == (merge == "1"), "The old merge switch must keep its meaning");
    }
    requireThrows<std::invalid_argument>([&] {
        parse("frequencies = 5e9\nfrequency_range = 5e9:6e9:5e7\n");
    });
    requireThrows<std::invalid_argument>([&] {
        parse("frequency_range = 5e9:6e9:5e7\nfrequencies = 5e9\n");
    });

    {
        std::ofstream file(root / "unused-trajectory.txt");
        require(static_cast<bool>(file << "0 0 0 0 1 0 0 0\n"),
            "Moving path preflight needs a readable fixture relative to the configuration");
    }
    const std::string geometryConfig =
        "use_geometry_mlfma_moving = 1\nmoving_path_file = unused-trajectory.txt\n"
        "radar_theta_deg = 90\nradar_phi_deg = 0\nradar_range_m = 1000\n"
        "sca_theta = 90:90\nsca_phi = 0:0\nstep = 1\n";
    auto geometry = parse(geometryConfig + "frequency_range = 5e9:6e9:5e7\nmerge_rcs_output = 0\n");
    require(geometry.frequencyRange && !geometry.mergeRcsOutput && geometry.frequencies.size() == 21,
        "Geometry ranges need dedicated 14-column output rather than static merging");
    const auto geometryEfie = parse(geometryConfig + "integral_equation = 0\nfrequency_range = 5e9:6e9:5e7\n");
    require(geometryEfie.selectIntegralEqu == 0 && !geometryEfie.mergeRcsOutput,
        "Geometry range output must support EFIE as well as CFIE");
    const auto geometrySingle = parse(geometryConfig + "frequency_range = 5e9:5e9:5e7\n");
    require(geometrySingle.frequencyRange && !geometrySingle.mergeRcsOutput &&
        geometrySingle.frequencies.size() == 1 && geometrySingle.frequencyRange->stepHz == 5e7,
        "A single-point Geometry range must keep its output mode and configured step");
    const auto geometryUneven = parse(geometryConfig + "frequency_range = 5e9:6e9:3e8\n");
    require(geometryUneven.frequencies.size() == 4 && geometryUneven.frequencies.back() == 5.9e9 &&
        geometryUneven.frequencyRange->endHz == 6e9, "Geometry ranges must retain the existing endpoint rule");
    const auto geometryExplicit = parse(geometryConfig + "frequencies = 5e9,6e9\n");
    require(!geometryExplicit.frequencyRange && !geometryExplicit.mergeRcsOutput &&
        geometryExplicit.frequencies.size() == 2, "Explicit Geometry frequencies must retain independent output");
    requireThrows<std::invalid_argument>([&] {
        parse(geometryConfig + "frequency_range = 5e9:6e9:5e7\nmerge_rcs_output = 1\n");
    });
    for (const std::string conflict : {"algorithm = 0", "integral_equation = 2", "mono_dual = 2",
        "use_fsb_mono = 1", "use_fsb_mlfma_moving = 1", "use_accurate_mlfma_moving = 1",
        "use_aca_rhs_moving = 1", "calderon_v1 = true", "radar_theta_deg = 181",
        "radar_phi_deg = 361", "radar_range_m = 0", "moving_path_file ="}) {
        requireThrows<std::invalid_argument>([&] {
            parse(geometryConfig + "frequency_range = 5e9:6e9:5e7\n" + conflict + "\n");
        });
    }
    requireThrows<std::invalid_argument>([&] {
        parse("use_accurate_mlfma_moving = 1\nmoving_path_file = unused-trajectory.txt\n"
            "frequency_range = 5e9:6e9:5e7\n");
    });

    require(BatchSweepFiles::frequencyString(5.0e9) == "5e9" &&
        BatchSweepFiles::frequencyString(5.0e7) == "5e7", "Frequency labels need compact exponents");
    const double closeFrequency = std::nextafter(5.0e9, 6.0e9);
    require(std::stod(BatchSweepFiles::frequencyString(closeFrequency)) == closeFrequency,
        "Filename formatting must preserve distinct representable frequencies");

    RCSUtils::RCSGridValue value;
    value.rcs = 1.234567890123;
    value.rcs_v = -2.345678901234;
    value.rcs_h = 3.456789012345;
    for (bool includePol : {false, true}) {
        std::ostringstream output;
        RCSExportConfig cfg;
        cfg.mergedRcs = &output;
        cfg.sweepTaskIndex = 27;
        cfg.sweepFrequencyHz = closeFrequency;
        cfg.sweepIncludeIncidentPol = includePol;
        cfg.polWave = Polarization::V;
        writeRcsSweepHeader(output, includePol);
        RCSUtils::writeMonoStaticRow(output, cfg, 90.0, 12.5, 9, value);
        std::istringstream input(output.str());
        std::string header, row;
        std::getline(input, header);
        std::getline(input, row);
        const auto columns = fields(row);
        require(fields(header).size() == (includePol ? 8 : 7) &&
            columns.size() == fields(header).size(), "Headers and data rows must agree on 7/8 columns");
        require((header.find("incident_pol") != std::string::npos) == includePol,
            "Only the old mixed-polarization format may contain incident_pol");
        require(fields(header)[1] == "frequency_GHz", "Sweep frequency header must identify GHz");
        require(columns[0] == "27" && std::stod(columns[1]) == closeFrequency / 1.0e9,
            "Global task IDs and GHz frequency precision must survive output");
        if (includePol) require(columns[2] == "V", "Legacy rows must still record transmit polarization");
        const std::size_t thetaColumn = includePol ? 3 : 2;
        require(columns[thetaColumn] == "90.000000000000" &&
            columns[thetaColumn + 1] == "12.500000000000" &&
            columns[thetaColumn + 2] == "1.234567890123" &&
            columns[thetaColumn + 3] == "-2.345678901234" &&
            columns[thetaColumn + 4] == "3.456789012345", "Angles and RCS must retain 12 decimal places");
        std::ostringstream subGhzOutput;
        cfg.mergedRcs = &subGhzOutput;
        cfg.sweepFrequencyHz = 3.0e8;
        RCSUtils::writeMonoStaticRow(subGhzOutput, cfg, 90.0, 12.5, 9, value);
        require(std::stod(fields(subGhzOutput.str())[1]) == 0.3,
            "A 300 MHz sweep row must write 0.3 GHz in either merged format");
    }
    {
        std::ostringstream output;
        RCSExportConfig cfg;
        RCSUtils::writeMonoStaticRow(output, cfg, 90.0, 12.5, 9, value);
        const auto columns = fields(output.str());
        require(columns.size() == 6 && columns[2] == "9", "Ordinary output must retain its six columns and index");
    }

    fs::create_directories(root / "first");
    fs::create_directories(root / "second");
    for (const auto& directory : {root / "first", root / "second"}) {
        std::ofstream file(directory / "Model.with_underscores.nas");
        require(static_cast<bool>(file << "$ existence-only fixture; no mesh loading\n"),
            "Cannot write relative NAS fixture");
    }
    batch = parse("nas_files = first/Model.with_underscores.nas;second/Model.with_underscores.nas\n"
        "frequency_range = 5.0e9:6.0e9:5.0e7\nmerge_rcs_output = 0\n");
    require(batch.nasFiles.size() == 2 &&
        fs::equivalent(batch.nasFiles[0], root / "first" / "Model.with_underscores.nas") &&
        fs::equivalent(batch.nasFiles[1], root / "second" / "Model.with_underscores.nas"),
        "Relative NAS subdirectories must remain distinct before synthetic output");
    const auto tasks = batch.generateTasks();
    require(tasks.size() == 42 && tasks[21].nasFile == batch.nasFiles[1],
        "Tasks must remain grouped by NAS without changing the frequency count");
    const std::string stamp = "20300102_030405";
    std::array<fs::path, 2> firstPaths;
    {
        BatchSweepFiles files(tasks.front(), *batch.frequencyRange, stamp);
        firstPaths = files.paths;
        for (std::size_t pol = 0; pol < 2; ++pol) {
            const std::string polName = pol == 0 ? "H" : "V";
            require(files.paths[pol].parent_path() == root / "first",
                "Sweep output must be placed next to its NAS");
            require(files.paths[pol].filename().string() == "Model.with_underscores_MLFMA_PEC_CFIE_" +
                polName + "_7pts_5e9_6e9_5e7_RCS_SWEEP_alpha0.3_" + stamp + ".txt",
                "File names must follow the requested field order exactly");
            require(outputExists(files.partialPaths[pol]) && !outputExists(files.paths[pol]),
                "Only partial files may exist before successful publication");
            RCSExportConfig cfg;
            cfg.polWave = pol == 0 ? Polarization::H : Polarization::V;
            cfg.mergedRcs = &files.streams[pol];
            cfg.sweepIncludeIncidentPol = false;
            cfg.sweepTaskIndex = 1;
            cfg.sweepFrequencyHz = tasks.front().freq;
            auto polarizedValue = value;
            polarizedValue.rcs = pol == 0 ? 11.0 : 22.0;
            RCSUtils::writeMonoStaticRow(files.streams[pol], cfg, 90.0, 0.0, 0, polarizedValue);
        }
        files.publish();
        for (std::size_t pol = 0; pol < 2; ++pol) {
            const auto lines = readLines(files.paths[pol]);
            require(lines.size() == 2 && fields(lines.front()).size() == 7 &&
                fields(lines.back()).size() == 7, "Published files need one seven-column header and the synthetic row");
            require(std::stod(fields(lines.back())[4]) == (pol == 0 ? 11.0 : 22.0),
                "H and V output targets must remain separate");
            require(!outputExists(files.partialPaths[pol]), "Published files must no longer have a partial counterpart");
        }
    }
    requireThrows([&] { BatchSweepFiles duplicate(tasks.front(), *batch.frequencyRange, stamp); });
    require(readLines(firstPaths[0]).size() == 2, "A name collision must not truncate a completed file");
    {
        BatchSweepFiles files(tasks[21], *batch.frequencyRange, stamp);
        require(files.paths[0].parent_path() == root / "second" && files.paths[0] != firstPaths[0],
            "Same-named NAS files in different directories must have independent output");
        files.publish();
    }
    std::array<fs::path, 2> incompletePaths, incompletePartialPaths;
    {
        BatchSweepFiles files(tasks.front(), *batch.frequencyRange, "20300102_030406");
        incompletePaths = files.paths;
        incompletePartialPaths = files.partialPaths;
        requireThrows([&] { BatchSweepFiles duplicate(tasks.front(), *batch.frequencyRange, "20300102_030406"); });
        files.streams[1].setstate(std::ios::badbit);
        requireThrows([&] { files.flush(); });
    }
    for (std::size_t pol = 0; pol < 2; ++pol) {
        require(!outputExists(incompletePaths[pol]) && outputExists(incompletePartialPaths[pol]),
            "Failed or unfinished output must remain partial rather than appear as completed TXT");
    }

    geometry.nasFiles = batch.nasFiles;
    geometry.incidentAngles = {{90.0, 0.0}, {90.0, 30.0}};
    const auto geometryTasks = geometry.generateTasks();
    require(geometryTasks.size() == 42 && geometryTasks[21].nasFile == geometry.nasFiles[1],
        "Geometry task generation must ignore incident-angle multiplication and keep NAS grouping");
    MovingTarget::GeometryObservation observation;
    observation.range = 1234.0;
    observation.rangeDelta = 0.125;
    observation.thetaDeg = 90.0;
    observation.phiDeg = 12.5;
    const std::complex<double> echoV{1.25, -2.5}, echoH{-3.75, 4.125};
    {
        std::ostringstream output;
        RCSUtils::writeGeometryMovingRow(output, 0, 0.0, 3.0e8, observation, value, echoV, echoH);
        require(std::stod(fields(output.str())[2]) == 0.3,
            "A 300 MHz Geometry row must write 0.3 GHz");
    }
    std::array<fs::path, 2> geometryPaths;
    {
        BatchSweepFiles files(geometryTasks.front(), *geometry.frequencyRange, stamp);
        geometryPaths = files.paths;
        for (std::size_t pol = 0; pol < 2; ++pol) {
            const std::string polName = pol == 0 ? "H" : "V";
            require(files.paths[pol].parent_path() == root / "first" &&
                files.paths[pol].filename().string() == "Model.with_underscores_MLFMA_PEC_CFIE_Mono_" +
                polName + "_7pts_alpha0.3_GeometryMLFMAMoving_thetas90_90_phis0_0_step1.0_"
                "frange5e9_6e9_5e7_GEOMETRY_MOVING_SWEEP_" + stamp + ".txt",
                "Geometry filenames must identify NAS, polarization and configured frequency range");
            for (double frequency : {geometry.frequencies[0], geometry.frequencies[1]}) {
                for (std::size_t frame = 0; frame < 2; ++frame) {
                    auto polarizedValue = value;
                    polarizedValue.rcs = pol == 0 ? 11.0 : 22.0;
                    RCSUtils::writeGeometryMovingRow(files.streams[pol], frame,
                        static_cast<double>(frame) * 0.25, frequency, observation,
                        polarizedValue, echoV, echoH);
                }
            }
        }
        files.publish();
    }
    for (std::size_t pol = 0; pol < 2; ++pol) {
        const auto lines = readLines(geometryPaths[pol]);
        require(lines.size() == 5 && fields(lines.front()).size() == 14 &&
            fields(lines.front())[2] == "frequency_GHz" &&
            lines.front().find("tx_pol") == std::string::npos &&
            lines.front().find("incident_pol") == std::string::npos,
            "Each Geometry file needs one 14-column header without redundant polarization");
        for (std::size_t row = 1; row < lines.size(); ++row) {
            const auto columns = fields(lines[row]);
            const std::size_t frame = (row - 1) % 2;
            const double frequency = geometry.frequencies[(row - 1) / 2];
            require(columns.size() == 14 && std::stoul(columns[0]) == frame &&
                std::stod(columns[1]) == static_cast<double>(frame) * 0.25 &&
                std::stod(columns[2]) == frequency / 1.0e9,
                "Geometry rows must preserve trajectory indices and times while writing GHz frequencies");
            require(std::stod(columns[3]) == observation.range && std::stod(columns[4]) == observation.rangeDelta &&
                std::stod(columns[7]) == (pol == 0 ? 11.0 : 22.0) &&
                std::stod(columns[10]) == echoV.real() && std::stod(columns[11]) == echoV.imag() &&
                std::stod(columns[12]) == echoH.real() && std::stod(columns[13]) == echoH.imag(),
                "Geometry output must preserve separate transmit results and both coherent receive channels");
        }
    }
    requireThrows([&] { BatchSweepFiles duplicate(geometryTasks.front(), *geometry.frequencyRange, stamp); });
    require(readLines(geometryPaths[0]).size() == 5, "A Geometry name collision must not truncate completed output");
    {
        BatchSweepFiles files(geometryTasks[21], *geometry.frequencyRange, stamp);
        require(files.paths[0].parent_path() == root / "second" && files.paths[0] != geometryPaths[0],
            "Same-named moving NAS files in different directories must not share output");
        files.publish();
    }
    {
        auto efieTasks = geometryEfie;
        efieTasks.nasFiles = {geometry.nasFiles[0]};
        const auto task = efieTasks.generateTasks().front();
        BatchSweepFiles files(task, *efieTasks.frequencyRange, stamp);
        require(files.paths[0].filename().string().find("_PEC_EFIE_Mono_H_7pts_GeometryMLFMAMoving_") !=
            std::string::npos && files.paths[0].filename().string().find("_alpha") == std::string::npos,
            "EFIE Geometry filenames must not include unused CFIE weights");
        files.publish();
    }
    {
        BatchSweepFiles files(geometryTasks.front(), *geometry.frequencyRange, "20300102_030407");
        incompletePaths = files.paths;
        incompletePartialPaths = files.partialPaths;
        requireThrows([&] { files.streams[1].setstate(std::ios::badbit); });
        requireThrows([&] { files.publish(); });
    }
    for (std::size_t pol = 0; pol < 2; ++pol) {
        require(!outputExists(incompletePaths[pol]) && outputExists(incompletePartialPaths[pol]),
            "Failed Geometry output must remain partial for both transmit polarizations");
    }
    {
        BatchSweepFiles files(geometryTasks.front(), *geometry.frequencyRange, "20300102_030408");
        {
            std::ofstream existing(BatchSweepFiles::ioPath(files.paths[1]));
            require(static_cast<bool>(existing << "keep-existing-V\n"), "Cannot create publication-conflict fixture");
        }
        requireThrows([&] { files.publish(); });
        require(readLines(files.paths[1]).front() == "keep-existing-V" && outputExists(files.partialPaths[1]),
            "A conflict discovered during publication must preserve old output and pending V data");
        require(outputExists(files.paths[0]) != outputExists(files.partialPaths[0]),
            "H output must remain available as either completed or partial after a paired publication failure");
    }

    std::cout << "Frequency range metadata and synthetic output checks passed (no simulation).\n";
    return 0;
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
