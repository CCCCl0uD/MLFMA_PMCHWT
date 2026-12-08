#include "../Code/BatchRunner.h"

// Configuration checks only: no mesh loading, matrix assembly or solver calls.
namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template<class Function>
void requireInvalid(Function function) {
    try {
        function();
    }
    catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("Expected invalid_argument");
}
}

int main(int argc, char* argv[]) try {
    require(argc == 2, "Usage: cfie_alpha_config_validation <temporary-config-path>");
    const auto parse = [&](const std::string& text) {
        {
            std::ofstream file(argv[1]);
            require(static_cast<bool>(file << text), "Cannot write temporary configuration");
        }
        return BatchConfigParser::parse(argv[1]);
    };

    require(defaultCfieAlpha == 0.3, "The existing default must remain 0.3");
    require(parse("integral_equation = 1\n").cfieAlpha == defaultCfieAlpha,
        "Omitted alpha must preserve the default");

    for (const std::string value : {"0", "0.3", "0.5", "1"}) {
        const auto batch = parse("cfie_alpha = " + value + "\nintegral_equation = 1\n");
        RCSExportConfig cfg;
        cfg.nPoints = 7;
        cfg.integralEqu = IntegralEquation::CFIE;
        cfg.cfieAlpha = batch.cfieAlpha;
        cfg.finalizeTask(0, 1.0e9);
        require(cfg.cfieAlpha == std::stod(value), "A valid alpha must be preserved");
        require(cfg.toCoreString().find("_alpha" + value) != std::string::npos,
            "CFIE output names must record the weight");
    }

    for (const std::string value : {"", "-0.01", "1.01", "nan", "inf", "-inf", "0.5x", "0.3,0.5"}) {
        requireInvalid([&] { parse("cfie_alpha = " + value + "\n"); });
    }

    auto batch = parse("cfie_alpha = 0.73\nalgorithm = 0,1,2\n");
    batch.nasFiles = {"unused-A.nas", "unused-B.nas"};
    batch.frequencies = {1.0e9, 2.0e9};
    batch.incidentAngles = {{90.0, 0.0}, {90.0, 30.0}};
    const auto tasks = batch.generateTasks();
    require(tasks.size() == 24, "Alpha must not change the number of tasks");
    for (const auto& task : tasks) {
        require(task.cfieAlpha == 0.73, "Every generated task must carry its weight");
    }

    RCSExportConfig cfg;
    cfg.nPoints = 7;
    cfg.integralEqu = IntegralEquation::CFIE;
    require(cfg.cfieAlpha == defaultCfieAlpha, "Single-task configurations need the same default");
    for (double value : {-0.01, 1.01, std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::infinity()}) {
        cfg.cfieAlpha = value;
        require(!cfg.isValid(), "Direct CFIE configurations must reject invalid weights");
        requireInvalid([&] { cfg.finalizeTask(0, 1.0e9); });
    }

    for (const auto equation : {IntegralEquation::EFIE, IntegralEquation::PMCHWT}) {
        cfg.integralEqu = equation;
        cfg.cfieAlpha = 0.0;
        cfg.finalizeTask(0, 1.0e9);
        const auto originalName = cfg.toCoreString();
        cfg.cfieAlpha = 1.0;
        require(cfg.toCoreString() == originalName, "Non-CFIE output names must be unchanged");
        require(originalName.find("_alpha") == std::string::npos,
            "Non-CFIE names must not record an unused weight");
    }

    const double closeWeight = std::nextafter(0.3, 1.0);
    require(RCSExportConfig::cfieAlphaString(0.3) == "0.3", "Default alpha needs a readable label");
    require(RCSExportConfig::cfieAlphaString(closeWeight) != RCSExportConfig::cfieAlphaString(0.3),
        "Distinct weights must have distinct labels");
    require(std::stod(RCSExportConfig::cfieAlphaString(closeWeight)) == closeWeight,
        "Output labels must preserve the exact weight");

    std::cout << "CFIE alpha configuration checks passed (no simulation).\n";
    return 0;
}
catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
