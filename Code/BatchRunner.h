#pragma once
#ifndef BATCHRUNNER_H
#define BATCHRUNNER_H

#include <algorithm>
#include <array>
#include <charconv>
#include <climits>
#include <cstddef>
#include <string>
#include <vector>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <initializer_list>
#include <limits>
#include <memory>
#include <locale>
#include <sstream>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include <exception>
#include <chrono>
#include <complex>
#include <optional>
#include <cctype>
#include <omp.h>

#include "OCTree.h"
#include "MoM.h"
#include "FMM.h"
#include "MLFMM.h"
#include "RCS.h"
#include "RWGGenerator.h"
#include "RunLogger.h"
#include "PathUtils.h"

struct MaterialParam {
	double epsilonR_real = 1.0;
	double epsilonR_imag = 0.0;
	double muR_real = 1.0;
	double muR_imag = 0.0;
};

struct SimTask {
	std::string nasFile;
	double freq;
	std::string polarization;
	double inc_th, inc_ph;
	double sca_th_s, sca_th_f;
	double sca_ph_s, sca_ph_f;
	double step;
	int selectAlgorithm;
	int selectIntegralEqu;
	double cfieAlpha = defaultCfieAlpha;
	int selectMatrixSolver;
	MonoDual monoDual;
	int N_points;
	double epsilonR_real, epsilonR_imag;
	double muR_real, muR_imag;
	bool useFSBMono;
	bool useCalderonV1 = false;
	bool useNearILUT = false;
	double ilutDropTol = 1.0e-3;
	int ilutFillFactor = 5;
	double fsbRho;
	bool exportFSBComplexField;
	bool exportFSBSamples;
	bool useFSBMLFMAMoving;
	bool useGeometryMLFMAMoving;
	bool useMovingNasFrames = false;
	std::shared_ptr<const MovingTarget::NasFrameSequence> movingNasFrameSequence;
	double radarThetaDeg, radarPhiDeg, radarRangeM;
	std::string movingPathFile;
	double radarX, radarY, radarZ;
	double movingAngleMarginDeg;
	double movingAngleMergeTolDeg;
	bool exportMovingAngles;
	bool exportMovingComplexField;
	bool exportMovingSamples;
	bool useAccurateMLFMAMoving;
	bool useACARHSMoving;
	double acaRHSTol;
	int acaRHSMaxRank;
	double acaRHSPivotEps;
	bool exportACARHSCheck;
	int acaRHSCheckCount;
	bool exportACARHSFactors;
};

struct FrequencyRange {
	double startHz, endHz, stepHz;
};

struct BatchConfig {
	std::vector<std::string> nasFiles;
	std::vector<double> frequencies;
	std::optional<FrequencyRange> frequencyRange;
	bool mergeRcsOutput = false;
	std::vector<std::pair<double, double>> incidentAngles;

	double sca_th_s = 0.0, sca_th_f = 180.0;
	double sca_ph_s = 0.0, sca_ph_f = 360.0;
	double step = 1.0;

	std::vector<int> selectAlgorithms{ 2 };
	int selectIntegralEqu = 1;
	double cfieAlpha = defaultCfieAlpha;
	int selectMatrixSolver = 0;
	MonoDual monoDual = MonoDual::Dual;
	int N_points = 7;
	std::vector<MaterialParam> materialParams{ MaterialParam{} };
	int ompThreads = 12;
	bool useFSBMono = false;
	bool useCalderonV1 = false;
	bool useNearILUT = false;
	double ilutDropTol = 1.0e-3;
	int ilutFillFactor = 5;
	double fsbRho = 1.2;
	bool exportFSBComplexField = false;
	bool exportFSBSamples = false;
	bool useFSBMLFMAMoving = false;
	bool useGeometryMLFMAMoving = false;
	bool useMovingNasFrames = false;
	std::string movingNasFramesDir;
	std::shared_ptr<const MovingTarget::NasFrameSequence> movingNasFrameSequence;
	double radarThetaDeg = std::numeric_limits<double>::quiet_NaN();
	double radarPhiDeg = std::numeric_limits<double>::quiet_NaN();
	double radarRangeM = 1000.0;
	std::string movingPathFile;
	double radarX = 0.0, radarY = 0.0, radarZ = 0.0;
	double movingAngleMarginDeg = 2.0;
	double movingAngleMergeTolDeg = 0.25;
	bool exportMovingAngles = true;
	bool exportMovingComplexField = false;
	bool exportMovingSamples = false;
	bool useAccurateMLFMAMoving = false;
	bool useACARHSMoving = false;
	double acaRHSTol = 1.0e-3;
	int acaRHSMaxRank = 0;
	double acaRHSPivotEps = 1.0e-14;
	bool exportACARHSCheck = true;
	int acaRHSCheckCount = 10;
	bool exportACARHSFactors = false;

	std::vector<SimTask> generateTasks() const {
		std::vector<SimTask> tasks;
		const std::vector<MaterialParam> pecMaterial{ MaterialParam{} };
		const auto& activeMaterials = (selectIntegralEqu == 2) ? materialParams : pecMaterial;
		const std::vector<std::pair<double, double>> singleTrajectory{ {0.0, 0.0} };
		const auto& activeAngles = useGeometryMLFMAMoving ? singleTrajectory : incidentAngles;

		for (const auto& nas : nasFiles) {
			for (double freq : frequencies) {
				for (const auto& [th, ph] : activeAngles) {
					for (int algorithm : selectAlgorithms) {
						for (const auto& material : activeMaterials) {
							SimTask task;
							task.nasFile = nas;
							task.freq = freq;
							task.inc_th = th;
							task.inc_ph = ph;
							task.sca_th_s = sca_th_s;
							task.sca_th_f = sca_th_f;
							task.sca_ph_s = sca_ph_s;
							task.sca_ph_f = sca_ph_f;
							task.step = step;
							task.selectAlgorithm = algorithm;
							task.selectIntegralEqu = selectIntegralEqu;
							task.cfieAlpha = cfieAlpha;
							task.selectMatrixSolver = selectMatrixSolver;
							task.monoDual = monoDual;
							task.N_points = N_points;
							task.epsilonR_real = material.epsilonR_real;
							task.epsilonR_imag = material.epsilonR_imag;
							task.muR_real = material.muR_real;
							task.muR_imag = material.muR_imag;
							task.useFSBMono = useFSBMono;
							task.useCalderonV1 = useCalderonV1;
							task.useNearILUT = useNearILUT;
							task.ilutDropTol = ilutDropTol;
							task.ilutFillFactor = ilutFillFactor;
							task.fsbRho = fsbRho;
							task.exportFSBComplexField = exportFSBComplexField;
							task.exportFSBSamples = exportFSBSamples;
							task.useFSBMLFMAMoving = useFSBMLFMAMoving;
							task.useGeometryMLFMAMoving = useGeometryMLFMAMoving;
							task.useMovingNasFrames = useMovingNasFrames;
							task.movingNasFrameSequence = movingNasFrameSequence;
							task.radarThetaDeg = radarThetaDeg;
							task.radarPhiDeg = radarPhiDeg;
							task.radarRangeM = radarRangeM;
							task.movingPathFile = movingPathFile;
							task.radarX = radarX;
							task.radarY = radarY;
							task.radarZ = radarZ;
							task.movingAngleMarginDeg = movingAngleMarginDeg;
							task.movingAngleMergeTolDeg = movingAngleMergeTolDeg;
							task.exportMovingAngles = exportMovingAngles;
							task.exportMovingComplexField = exportMovingComplexField;
							task.exportMovingSamples = exportMovingSamples;
							task.useAccurateMLFMAMoving = useAccurateMLFMAMoving;
							task.useACARHSMoving = useACARHSMoving;
							task.acaRHSTol = acaRHSTol;
							task.acaRHSMaxRank = acaRHSMaxRank;
							task.acaRHSPivotEps = acaRHSPivotEps;
							task.exportACARHSCheck = exportACARHSCheck;
							task.acaRHSCheckCount = acaRHSCheckCount;
							task.exportACARHSFactors = exportACARHSFactors;
							tasks.push_back(task);
						}
					}
				}
			}
		}

		return tasks;
	}
};

class BatchConfigParser {
	static constexpr int maxOmpThreads = 64;

public:
	static BatchConfig parse(const std::string& configPath) {
		namespace fs = std::filesystem;
		BatchConfig cfg;
		const fs::path configFile = fs::absolute(configPath).lexically_normal();
		const fs::path configDirectory = configFile.parent_path();

		std::ifstream file(configFile);
		if (!file.is_open()) {
			throw std::runtime_error("Cannot open config file: " + configFile.string());
		}

		bool hasGlobalMu = false;
		double globalMuReal = 1.0;
		double globalMuImag = 0.0;
		std::string frequencyKey, frequencyValue, legacyMergeValue, ompThreadsValue;
		std::size_t frequencyLine = 0, legacyMergeLine = 0, ompThreadsLine = 0;
		bool legacyMergeRcsOutput = false;
		std::string nasFilesValue;
		std::size_t nasFilesLine = 0, movingNasFramesLine = 0, movingNasFramesDirLine = 0;
		std::size_t movingPathFileLine = 0;

		std::string line;
		std::size_t lineNo = 0;
		while (std::getline(file, line)) {
			++lineNo;
			if (line.empty() || line[0] == '#') continue;

			auto pos = line.find('=');
			if (pos == std::string::npos) continue;

			std::string key = trim(line.substr(0, pos));
			std::string value = trim(line.substr(pos + 1));

			if (key == "nas_files") {
				nasFilesValue = value;
				nasFilesLine = lineNo;
			}
			else if (key == "frequencies" || key == "frequency_range") {
				if (!frequencyKey.empty() && frequencyKey != key) {
					throw configValueError(key, value, lineNo,
						"frequencies and frequency_range are mutually exclusive");
				}
				frequencyKey = key;
				frequencyValue = value;
				frequencyLine = lineNo;
				if (key == "frequency_range") {
					const auto [start, end, step] = parseRange(value, key, lineNo);
					cfg.frequencyRange = FrequencyRange{start, end, step};
					cfg.frequencies = parseFrequencyRange(*cfg.frequencyRange, value, key, lineNo);
				}
				else {
					cfg.frequencies = parseFrequencyList(value, key, lineNo);
				}
			}
			else if (key == "merge_rcs_output") {
				legacyMergeRcsOutput = parseBool(value);
				legacyMergeValue = value;
				legacyMergeLine = lineNo;
			}
			else if (key == "incident_angles") {
				cfg.incidentAngles.clear();
				for (const auto& pair : splitString(value, ',')) {
					auto parts = splitString(pair, ':');
					if (parts.size() == 2) {
						cfg.incidentAngles.emplace_back(std::stod(parts[0]), std::stod(parts[1]));
					}
				}
			}
			else if (key == "incident_theta_range" || key == "incident_phi_range") {
				const auto [start, end, step] = parseRange(value, key, lineNo);
				const auto rangeError = [&](const char* message) {
					return configValueError(key, value, lineNo, message);
				};

				if (key == "incident_theta_range") {
					if (start < 0.0 || start > 180.0 || end < 0.0 || end > 180.0 ||
						step == 0.0 || (start < end && step < 0.0) || (start > end && step > 0.0)) {
						throw rangeError("expected theta in [0,180] and a nonzero step toward the end");
					}

					const double steps = std::round((end - start) / step);
					if (!std::isfinite(steps) || steps < 0.0 || steps > INT_MAX - 1) {
						throw rangeError("too many theta samples");
					}
					const double last = start + steps * step;
					if (last < 0.0 || last > 180.0) {
						throw rangeError("last theta sample is outside [0,180]");
					}

					const int count = static_cast<int>(steps) + 1;
					for (int i = 0; i < count; ++i) {
						cfg.incidentAngles.emplace_back(start + i * step, 0.0);
					}
				}
				else {
					if (start < 0.0 || end > 360.0 || start > end || step <= 0.0) {
						throw rangeError("expected ascending phi in [0,360] and a positive step");
					}

					const double limit = end + 1e-9;
					if (std::floor((limit - start) / step) > INT_MAX - 1) {
						throw rangeError("too many phi samples");
					}

					std::vector<double> phiValues;
					for (double phi = start; phi <= limit;) {
						if (phiValues.size() == static_cast<std::size_t>(INT_MAX)) {
							throw rangeError("too many phi samples");
						}
						phiValues.push_back(phi);
						const double next = phi + step;
						if (next <= phi) {
							throw rangeError("phi step does not advance the angle");
						}
						phi = next;
					}

					if (cfg.incidentAngles.empty()) {
						cfg.incidentAngles.emplace_back(90.0, 0.0);
					}
					std::vector<std::pair<double, double>> expanded;
					if (cfg.incidentAngles.size() > expanded.max_size() / phiValues.size()) {
						throw rangeError("too many incident angles");
					}
					expanded.reserve(cfg.incidentAngles.size() * phiValues.size());
					for (const auto& angle : cfg.incidentAngles) {
						for (double phi : phiValues) {
							expanded.emplace_back(angle.first, phi);
						}
					}
					cfg.incidentAngles.swap(expanded);
				}
			}
			else if (key == "sca_theta") {
				const auto separator = value.find(':');
				if (separator == std::string::npos || value.find(':', separator + 1) != std::string::npos ||
					!parseFiniteNumber(trim(value.substr(0, separator)), cfg.sca_th_s) ||
					!parseFiniteNumber(trim(value.substr(separator + 1)), cfg.sca_th_f) ||
					cfg.sca_th_s < 0.0 || cfg.sca_th_s > 360.0 ||
					cfg.sca_th_f < 0.0 || cfg.sca_th_f > 360.0) {
					throw configValueError(key, value, lineNo, "expected start:end with finite endpoints in [0, 360] degrees");
				}
			}
			else if (key == "sca_phi") {
				auto parts = splitString(value, ':');
				if (parts.size() == 2) {
					cfg.sca_ph_s = std::stod(parts[0]);
					cfg.sca_ph_f = std::stod(parts[1]);
				}
			}
			else if (key == "step") {
				if (!parseFiniteNumber(value, cfg.step) || cfg.step <= 0.0) {
					throw configValueError(key, value, lineNo, "expected a finite positive angle step in degrees");
				}
			}
			else if (key == "algorithm") {
				cfg.selectAlgorithms.clear();
				std::size_t start = 0;
				for (;;) {
					const auto comma = value.find(',', start);
					const auto count = comma == std::string::npos ? comma : comma - start;
					const auto field = trim(value.substr(start, count));
					cfg.selectAlgorithms.push_back(parseSelection(field, key, lineNo, {0, 1, 2},
						"expected 0 (MoM), 1 (FMM) or 2 (MLFMA) in each entry", &value));
					if (comma == std::string::npos) break;
					start = comma + 1;
				}
			}
			else if (key == "integral_equation") {
				cfg.selectIntegralEqu = parseSelection(value, key, lineNo, {0, 1, 2},
					"expected 0 (EFIE), 1 (CFIE) or 2 (PMCHWT)");
			}
			else if (key == "cfie_alpha") {
				if (!parseFiniteNumber(value, cfg.cfieAlpha) || cfg.cfieAlpha < 0.0 || cfg.cfieAlpha > 1.0) {
					throw configValueError(key, value, lineNo, "expected a finite number in [0, 1]");
				}
			}
			else if (key == "matrix_solver") {
				cfg.selectMatrixSolver = parseSelection(value, key, lineNo, {0, 1},
					"expected 0 (GMRES) or 1 (CGS)");
			}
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
			else if (key == "mono_dual") {
				if (value == "mono") cfg.monoDual = MonoDual::Mono;
				else if (value == "dual") cfg.monoDual = MonoDual::Dual;
				else {
					const int mode = parseSelection(value, key, lineNo, {1, 2},
						"expected 1 (monostatic) or 2 (bistatic)");
					cfg.monoDual = (mode == 1) ? MonoDual::Mono : MonoDual::Dual;
				}
			}
			else if (key == "gauss_points") {
				cfg.N_points = parseSelection(value, key, lineNo, {1, 3, 4, 6, 7, 12, 13, 16},
					"expected one of 1, 3, 4, 6, 7, 12, 13, 16");
			}
			else if (key == "epsilon_r") {
				cfg.materialParams.clear();

				MaterialParam material;
				auto parts = splitString(value, ',');
				if (parts.size() >= 1) material.epsilonR_real = std::stod(parts[0]);
				if (parts.size() >= 2) material.epsilonR_imag = std::stod(parts[1]);

				if (hasGlobalMu) {
					material.muR_real = globalMuReal;
					material.muR_imag = globalMuImag;
				}

				cfg.materialParams.push_back(material);
			}
			else if (key == "epsilon_r_list") {
				cfg.materialParams.clear();

				for (const auto& item : splitString(value, ';')) {
					auto parts = splitString(item, ',');
					if (parts.size() >= 1) {
						MaterialParam material;
						material.epsilonR_real = std::stod(parts[0]);
						if (parts.size() >= 2) material.epsilonR_imag = std::stod(parts[1]);

						if (hasGlobalMu) {
							material.muR_real = globalMuReal;
							material.muR_imag = globalMuImag;
						}

						cfg.materialParams.push_back(material);
					}
				}

				if (cfg.materialParams.empty()) {
					cfg.materialParams.push_back(MaterialParam{});
				}
			}
			else if (key == "mu_r") {
				auto parts = splitString(value, ',');
				if (parts.size() >= 1) globalMuReal = std::stod(parts[0]);
				if (parts.size() >= 2) globalMuImag = std::stod(parts[1]);
				hasGlobalMu = true;

				for (auto& material : cfg.materialParams) {
					material.muR_real = globalMuReal;
					material.muR_imag = globalMuImag;
				}
			}
			else if (key == "material_list") {
				cfg.materialParams.clear();

				for (const auto& item : splitString(value, ';')) {
					auto parts = splitString(item, ',');
					if (parts.size() >= 2) {
						MaterialParam material;
						material.epsilonR_real = std::stod(parts[0]);
						material.epsilonR_imag = std::stod(parts[1]);
						if (parts.size() >= 3) material.muR_real = std::stod(parts[2]);
						if (parts.size() >= 4) material.muR_imag = std::stod(parts[3]);

						if (hasGlobalMu && parts.size() < 3) {
							material.muR_real = globalMuReal;
							material.muR_imag = globalMuImag;
						}

						cfg.materialParams.push_back(material);
					}
				}

				if (cfg.materialParams.empty()) {
					cfg.materialParams.push_back(MaterialParam{});
				}
			}
			else if (key == "omp_threads") {
				cfg.ompThreads = parseOmpThreads(value, key, lineNo);
				ompThreadsValue = value;
				ompThreadsLine = lineNo;
			}
			else if (key == "use_fsb_mono") {
				cfg.useFSBMono = parseBool(value);
			}
			else if (key == "calderon_v1") {
				cfg.useCalderonV1 = parseBool(value);
			}
			else if (key == "fsb_rho") {
				cfg.fsbRho = std::stod(value);
			}
			else if (key == "export_fsb_complex_field") {
				cfg.exportFSBComplexField = parseBool(value);
			}
			else if (key == "export_fsb_samples") {
				cfg.exportFSBSamples = parseBool(value);
			}
			else if (key == "use_fsb_mlfma_moving") {
				cfg.useFSBMLFMAMoving = parseBool(value);
			}
			else if (key == "use_geometry_mlfma_moving") {
				cfg.useGeometryMLFMAMoving = parseBool(value);
			}
			else if (key == "use_moving_nas_frames") {
				cfg.useMovingNasFrames = parseBool(value);
				movingNasFramesLine = lineNo;
			}
			else if (key == "moving_nas_frames_dir") {
				cfg.movingNasFramesDir = value;
				movingNasFramesDirLine = lineNo;
			}
			else if (key == "radar_theta_deg" || key == "radar_phi_deg" || key == "radar_range_m") {
				double number = 0.0;
				if (!parseFiniteNumber(value, number)) {
					throw configValueError(key, value, lineNo, "expected a finite number");
				}
				if (key == "radar_theta_deg") cfg.radarThetaDeg = number;
				else if (key == "radar_phi_deg") cfg.radarPhiDeg = number;
				else cfg.radarRangeM = number;
			}
			else if (key == "moving_path_file") {
				cfg.movingPathFile = value;
				movingPathFileLine = lineNo;
			}
			else if (key == "radar_position") {
				auto parts = splitString(value, ',');
				if (parts.size() == 3) {
					cfg.radarX = std::stod(parts[0]);
					cfg.radarY = std::stod(parts[1]);
					cfg.radarZ = std::stod(parts[2]);
				}
			}
			else if (key == "moving_angle_margin_deg") {
				cfg.movingAngleMarginDeg = std::stod(value);
			}
			else if (key == "moving_angle_merge_tol_deg") {
				cfg.movingAngleMergeTolDeg = std::stod(value);
			}
			else if (key == "export_moving_angles") {
				cfg.exportMovingAngles = parseBool(value);
			}
			else if (key == "export_moving_complex_field") {
				cfg.exportMovingComplexField = parseBool(value);
			}
			else if (key == "export_moving_samples") {
				cfg.exportMovingSamples = parseBool(value);
			}
			else if (key == "use_accurate_mlfma_moving") {
				cfg.useAccurateMLFMAMoving = parseBool(value);
			}
			else if (key == "use_aca_rhs_moving") {
				cfg.useACARHSMoving = parseBool(value);
			}
			else if (key == "aca_rhs_tol") {
				cfg.acaRHSTol = std::stod(value);
			}
			else if (key == "aca_rhs_max_rank") {
				cfg.acaRHSMaxRank = std::stoi(value);
			}
			else if (key == "aca_rhs_pivot_eps") {
				cfg.acaRHSPivotEps = std::stod(value);
			}
			else if (key == "export_aca_rhs_check") {
				cfg.exportACARHSCheck = parseBool(value);
			}
			else if (key == "aca_rhs_check_count") {
				cfg.acaRHSCheckCount = std::stoi(value);
			}
			else if (key == "export_aca_rhs_factors") {
				cfg.exportACARHSFactors = parseBool(value);
			}
		}

		if (cfg.useMovingNasFrames && !cfg.useGeometryMLFMAMoving)
			throw configValueError("use_moving_nas_frames", "1", movingNasFramesLine,
				"requires use_geometry_mlfma_moving=1");

		const bool needsMovingPath = cfg.useFSBMLFMAMoving || cfg.useAccurateMLFMAMoving ||
			cfg.useACARHSMoving || cfg.useGeometryMLFMAMoving;
		if (needsMovingPath) {
			const std::string originalPath = cfg.movingPathFile;
			fs::path candidate;
			try {
				candidate = resolveBatchInputPath(fs::path(originalPath), configDirectory);
				if (!fs::is_regular_file(candidate))
					throw std::invalid_argument("expected a readable regular trajectory file");
				std::ifstream probe(candidate);
				if (!probe.is_open())
					throw std::invalid_argument("cannot open the trajectory file for reading");
				cfg.movingPathFile = candidate.string();
			}
			catch (const std::exception& error) {
				throw configPathError("moving_path_file", originalPath, movingPathFileLine,
					configDirectory, candidate, error.what());
			}
		}

		if (cfg.useMovingNasFrames) {
			fs::path directory;
			try {
				directory = resolveBatchInputPath(fs::u8path(cfg.movingNasFramesDir), configDirectory);
				if (cfg.movingNasFramesDir.find_first_of("*?") != std::string::npos)
					throw std::invalid_argument("expected a directory without wildcards");
				cfg.movingNasFrameSequence = std::make_shared<const MovingTarget::NasFrameSequence>(
					MovingTarget::readNasFrameSequence(directory.string()));
				cfg.nasFiles = {cfg.movingNasFrameSequence->files.front()};
			}
			catch (const std::exception& error) {
				throw configPathError("moving_nas_frames_dir", cfg.movingNasFramesDir,
					movingNasFramesDirLine, configDirectory, directory, error.what());
			}
		}
		else if (nasFilesLine != 0) {
			cfg.nasFiles = parseNasFiles(nasFilesValue, configDirectory, nasFilesLine);
		}

		if (cfg.useNearILUT && (cfg.selectIntegralEqu != 1 ||
			cfg.selectMatrixSolver != 0 || cfg.useCalderonV1 ||
			std::any_of(cfg.selectAlgorithms.begin(), cfg.selectAlgorithms.end(),
				[](int algorithm) { return algorithm != 2; })))
			throw std::invalid_argument(
				"near_ilut requires algorithm=2, integral_equation=1, matrix_solver=0, calderon_v1=0");
		const bool rangeSweep = frequencyKey == "frequency_range";
		const bool geometryRangeSweep = rangeSweep && cfg.useGeometryMLFMAMoving;
		if (cfg.useGeometryMLFMAMoving && legacyMergeRcsOutput)
			throw configValueError("merge_rcs_output", legacyMergeValue, legacyMergeLine,
				"Geometry Moving does not support the legacy static merge; remove this key or set it to 0");
		cfg.mergeRcsOutput = (rangeSweep && !cfg.useGeometryMLFMAMoving) || legacyMergeRcsOutput;
		if (geometryRangeSweep || cfg.useMovingNasFrames) {
			RCSExportConfig check;
			check.integralEqu = static_cast<IntegralEquation>(cfg.selectIntegralEqu);
			check.monoDual = cfg.monoDual;
			check.nPoints = cfg.N_points;
			check.cfieAlpha = cfg.cfieAlpha;
			check.scaThetaStart = cfg.sca_th_s;
			check.scaThetaEnd = cfg.sca_th_f;
			check.scaPhiStart = cfg.sca_ph_s;
			check.scaPhiEnd = cfg.sca_ph_f;
			check.scaStep = cfg.step;
			check.fsbRho = cfg.fsbRho;
			check.useGeometryMLFMAMoving = true;
			check.useMovingNasFrames = cfg.useMovingNasFrames;
			check.movingNasFrameSequence = cfg.movingNasFrameSequence;
			check.useFSBMono = cfg.useFSBMono;
			check.useCalderonV1 = cfg.useCalderonV1;
			check.useNearILUT = cfg.useNearILUT;
			check.ilutDropTol = cfg.ilutDropTol;
			check.ilutFillFactor = cfg.ilutFillFactor;
			check.useFSBMLFMAMoving = cfg.useFSBMLFMAMoving;
			check.useAccurateMLFMAMoving = cfg.useAccurateMLFMAMoving;
			check.useACARHSMoving = cfg.useACARHSMoving;
			check.movingPathFile = cfg.movingPathFile;
			check.radarThetaDeg = cfg.radarThetaDeg;
			check.radarPhiDeg = cfg.radarPhiDeg;
			check.radarRangeM = cfg.radarRangeM;
			try {
				if (cfg.selectAlgorithms.empty() || cfg.frequencies.empty())
					throw std::invalid_argument("requires at least one algorithm and frequency");
				for (int algorithm : cfg.selectAlgorithms) {
					check.selectAlgo = static_cast<selectAlgorithm>(algorithm);
					check.finalizeTask(cfg.selectMatrixSolver, cfg.frequencies.front());
				}
			}
			catch (const std::invalid_argument& error) {
				const std::string message = std::string(geometryRangeSweep
					? "Geometry Moving frequency_range: " : "Geometry Moving NAS frames: ") + error.what();
				throw configValueError(frequencyKey, frequencyValue, frequencyLine, message.c_str());
			}
		}
		if (cfg.mergeRcsOutput) {
			if (const char* conflict = mergedRcsConflict(cfg)) {
				const std::string message = std::string("merged RCS requires ordinary static monostatic MLFMA-CFIE. ")
					+ conflict + (rangeSweep ? ". Use frequencies for separate output" : "");
				if (rangeSweep)
					throw configValueError(frequencyKey, frequencyValue, frequencyLine, message.c_str());
				throw configValueError("merge_rcs_output", legacyMergeValue, legacyMergeLine, message.c_str());
			}
		}
		if (cfg.ompThreads > maxOmpThreads) {
			std::cerr << "Warning: Line " << ompThreadsLine << ": omp_threads = " << ompThreadsValue
				<< " exceeds " << maxOmpThreads << "; using " << maxOmpThreads << " threads\n";
			cfg.ompThreads = maxOmpThreads;
		}

		if (cfg.useGeometryMLFMAMoving && (!std::isfinite(cfg.radarThetaDeg) || !std::isfinite(cfg.radarPhiDeg))) {
			throw std::invalid_argument("Geometry MLFMA Moving requires radar_theta_deg and radar_phi_deg");
		}
		return cfg;
	}

private:
	static std::invalid_argument configValueError(const std::string& key,
		const std::string& value, std::size_t lineNo, const char* message) {
		return std::invalid_argument("Line " + std::to_string(lineNo) + ": " + key + " = " + value + " (" + message + ")");
	}

	static std::invalid_argument configPathError(const std::string& key,
		const std::string& value, std::size_t lineNo, const std::filesystem::path& configDirectory,
		const std::filesystem::path& candidate, const std::string& reason) {
		const std::string message = "base directory: " + configDirectory.string() +
			"; resolved path: " + (candidate.empty() ? "<not resolved>" : candidate.string()) +
			"; reason: " + reason;
		return configValueError(key, value, lineNo, message.c_str());
	}

	static std::vector<std::string> parseNasFiles(const std::string& value,
		const std::filesystem::path& configDirectory, std::size_t lineNo) {
		namespace fs = std::filesystem;
		auto files = splitString(value, ';');
		for (auto& entry : files) {
			fs::path candidate;
			try {
				const fs::path input(entry);
				if (input.is_absolute()) continue;

				candidate = resolveBatchInputPath(input, configDirectory);
				if (entry.find(':') != std::string::npos)
					throw std::invalid_argument("expected a NAS path without a relative stream or drive suffix");
				std::string extension = input.extension().string();
				for (char& ch : extension) {
					ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
				}
				if (extension != ".nas") throw std::invalid_argument("expected a .nas file");
				const fs::path resolved = fs::canonical(candidate);
				if (!fs::is_regular_file(resolved)) {
					throw std::invalid_argument("expected a regular NAS file");
				}
				entry = resolved.string();
			}
			catch (const std::exception& error) {
				throw configPathError("nas_files", entry, lineNo, configDirectory, candidate, error.what());
			}
		}
		return files;
	}

	static bool parseFiniteNumber(const std::string& field, double& number) {
		std::size_t consumed = 0;
		try {
			number = std::stod(field, &consumed);
		}
		catch (const std::logic_error&) {
			return false;
		}
		return consumed == field.size() && std::isfinite(number);
	}

	static std::array<double, 3> parseRange(const std::string& value,
		const std::string& key, std::size_t lineNo) {
		const auto first = value.find(':');
		const auto second = first == std::string::npos ? first : value.find(':', first + 1);
		if (second == std::string::npos || value.find(':', second + 1) != std::string::npos) {
			throw configValueError(key, value, lineNo, "expected start:end:step");
		}

		const std::array<std::string, 3> fields{
			value.substr(0, first),
			value.substr(first + 1, second - first - 1),
			value.substr(second + 1)
		};
		std::array<double, 3> range{};
		for (std::size_t i = 0; i < fields.size(); ++i) {
			if (!parseFiniteNumber(trim(fields[i]), range[i])) {
				throw configValueError(key, value, lineNo, "expected three finite numbers");
			}
		}
		return range;
	}

	static std::vector<double> parseFrequencyList(const std::string& value,
		const std::string& key, std::size_t lineNo) {
		const auto fields = splitString(value, ',');
		if (fields.empty()) {
			throw configValueError(key, value, lineNo, "expected at least one frequency in Hz");
		}
		std::vector<double> frequencies;
		frequencies.reserve(fields.size());
		for (const auto& field : fields) {
			double frequency = 0.0;
			if (!parseFiniteNumber(field, frequency) || frequency <= 0.0) {
				throw configValueError(key, value, lineNo, "expected positive finite frequencies in Hz");
			}
			frequencies.push_back(frequency);
		}
		return frequencies;
	}

	static std::vector<double> parseFrequencyRange(const FrequencyRange& range, const std::string& value,
		const std::string& key, std::size_t lineNo) {
		const auto [start, end, step] = range;
		if (start <= 0.0 || end < start || step <= 0.0) {
			throw configValueError(key, value, lineNo, "expected 0 < start <= end and step > 0 in Hz");
		}

		constexpr std::size_t maxSweepPoints = 100'000;
		std::vector<double> frequencies{start};
		if (start == end) return frequencies;

		const double endSpacing = end - std::nextafter(end, 0.0);
		const double tolerance = std::min(2.0 * endSpacing, step / 8.0);
		for (std::size_t i = 1; ; ++i) {
			const double frequency = std::fma(static_cast<double>(i), step, start);
			const double delta = frequency - end;
			if (delta > tolerance) break;
			if (frequency <= frequencies.back()) {
				throw configValueError(key, value, lineNo, "frequency step does not advance the frequency");
			}
			if (frequencies.size() == maxSweepPoints) {
				throw configValueError(key, value, lineNo, "too many frequency points (maximum 100000)");
			}
			if (std::abs(delta) <= tolerance) {
				frequencies.push_back(end);
				break;
			}
			frequencies.push_back(frequency);
		}
		return frequencies;
	}

	static int parseSelection(const std::string& field, const std::string& key, std::size_t lineNo,
		std::initializer_list<int> allowed, const char* expected, const std::string* listValue = nullptr) {
		std::size_t consumed = 0;
		try {
			const int selection = std::stoi(field, &consumed);
			if (consumed == field.size() && std::find(allowed.begin(), allowed.end(), selection) != allowed.end())
				return selection;
		}
		catch (const std::logic_error&) {
			// Conversion errors use the same diagnostic as out-of-domain selections.
		}
		if (listValue) {
			const std::string message = "invalid entry '" + field + "'. " + expected;
			throw configValueError(key, *listValue, lineNo, message.c_str());
		}
		throw configValueError(key, field, lineNo, expected);
	}

	static int parseOmpThreads(const std::string& value, const std::string& key, std::size_t lineNo) {
		const bool hasSign = !value.empty() && (value.front() == '+' || value.front() == '-');
		std::size_t pos = hasSign ? 1 : 0;
		int count = 0;
		for (; pos < value.size(); ++pos) {
			const char digit = value[pos];
			if (digit < '0' || digit > '9')
				throw configValueError(key, value, lineNo, "expected a positive integer");
			// Saturate the magnitude while still checking every remaining character.
			count = (std::min)(maxOmpThreads + 1, count * 10 + (digit - '0'));
		}
		if (count == 0 || value.front() == '-')
			throw configValueError(key, value, lineNo, "expected a positive integer");
		return count;
	}

	static const char* mergedRcsConflict(const BatchConfig& cfg) {
		if (cfg.monoDual != MonoDual::Mono) return "mono_dual must be 1 (monostatic)";
		if (cfg.selectIntegralEqu != 1) return "integral_equation must be 1 (CFIE)";
		if (std::any_of(cfg.selectAlgorithms.begin(), cfg.selectAlgorithms.end(),
			[](int algorithm) { return algorithm != 2; }))
			return "algorithm must be 2 (MLFMA)";
		if (cfg.useFSBMono) return "use_fsb_mono must be disabled";
		if (cfg.useCalderonV1) return "calderon_v1 must be disabled";
		if (cfg.useFSBMLFMAMoving) return "use_fsb_mlfma_moving must be disabled";
		if (cfg.useAccurateMLFMAMoving) return "use_accurate_mlfma_moving must be disabled";
		if (cfg.useACARHSMoving) return "use_aca_rhs_moving must be disabled";
		if (cfg.useGeometryMLFMAMoving) return "use_geometry_mlfma_moving must be disabled";
		return nullptr;
	}

	static bool parseBool(const std::string& s) {
		std::string v = trim(s);
		for (char& ch : v) {
			ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
		}
		return v == "1" || v == "true" || v == "yes" || v == "on";
	}

	static std::string trim(const std::string& s) {
		size_t start = s.find_first_not_of(" \t\r\n");
		size_t end = s.find_last_not_of(" \t\r\n");
		return (start == std::string::npos) ? "" : s.substr(start, end - start + 1);
	}

	static std::vector<std::string> splitString(const std::string& s, char delim) {
		std::vector<std::string> result;
		std::stringstream ss(s);
		std::string item;

		while (std::getline(ss, item, delim)) {
			std::string trimmed = trim(item);
			if (!trimmed.empty()) {
				result.push_back(trimmed);
			}
		}

		return result;
	}
};

inline void writeRcsSweepHeader(std::ostream& output, bool includeIncidentPol) {
	output << "task_id\tfrequency_GHz\t";
	if (includeIncidentPol) output << "incident_pol\t";
	output << "theta_deg\tphi_deg\trcs_total_dbsm\trcs_v_dbsm\trcs_h_dbsm\n";
}

struct BatchSweepFiles {
	std::array<std::ofstream, 2> streams;
	std::array<std::filesystem::path, 2> paths, partialPaths;

	static std::filesystem::path ioPath(const std::filesystem::path& path) {
#ifdef _WIN32
		const auto native = std::filesystem::absolute(path).lexically_normal().native();
		if (native.size() >= 260 && native.compare(0, 4, L"\\\\?\\") != 0) {
			if (native.compare(0, 2, L"\\\\") == 0)
				return std::filesystem::path(L"\\\\?\\UNC\\" + native.substr(2));
			return std::filesystem::path(L"\\\\?\\" + native);
		}
#endif
		return path;
	}

	static std::string frequencyString(double frequency) {
		char buffer[64];
		const auto result = std::to_chars(buffer, buffer + sizeof(buffer), frequency);
		if (result.ec != std::errc{}) throw std::runtime_error("Cannot format sweep frequency");
		std::string label(buffer, result.ptr);
		const auto exponent = label.find_first_of("eE");
		if (exponent != std::string::npos)
			label = label.substr(0, exponent) + "e" + std::to_string(std::stoi(label.substr(exponent + 1)));
		return label;
	}

	BatchSweepFiles(const SimTask& task, const FrequencyRange& range, const std::string& timestamp) {
		namespace fs = std::filesystem;
		RCSExportConfig cfg(task.nasFile);
		cfg.selectAlgo = static_cast<selectAlgorithm>(task.selectAlgorithm);
		cfg.integralEqu = static_cast<IntegralEquation>(task.selectIntegralEqu);
		cfg.monoDual = task.monoDual;
		cfg.nPoints = task.N_points;
		cfg.cfieAlpha = task.cfieAlpha;
		cfg.useNearILUT = task.useNearILUT;
		cfg.ilutDropTol = task.ilutDropTol;
		cfg.ilutFillFactor = task.ilutFillFactor;
		cfg.useGeometryMLFMAMoving = task.useGeometryMLFMAMoving;
		cfg.useMovingNasFrames = task.useMovingNasFrames;
		cfg.movingNasFrameSequence = task.movingNasFrameSequence;
		if (task.useGeometryMLFMAMoving) {
			cfg.movingPathFile = task.movingPathFile;
			cfg.radarThetaDeg = task.radarThetaDeg;
			cfg.radarPhiDeg = task.radarPhiDeg;
			cfg.radarRangeM = task.radarRangeM;
			cfg.scaThetaStart = task.sca_th_s;
			cfg.scaThetaEnd = task.sca_th_f;
			cfg.scaPhiStart = task.sca_ph_s;
			cfg.scaPhiEnd = task.sca_ph_f;
			cfg.scaStep = task.step;
		}
		cfg.finalizeTask(task.selectMatrixSolver, task.freq);
		cfg.setFixedTimeStamp(timestamp);
		const auto nasPath = fs::path(task.nasFile);
		const std::string prefix = nasPath.stem().string() + "_" + cfg.algoStr() + "_" +
			cfg.materialStr() + "_" + cfg.integralEquStr() + "_";
		const std::string rangeTag = frequencyString(range.startHz) + "_" +
			frequencyString(range.endHz) + "_" + frequencyString(range.stepHz);
		const std::string suffix = "_" + std::to_string(cfg.nPoints) + "pts_" + rangeTag + "_RCS_SWEEP_alpha" +
			RCSExportConfig::cfieAlphaString(cfg.cfieAlpha) + "_" + timestamp;
		for (std::size_t i = 0; i < streams.size(); ++i) {
			if (task.useGeometryMLFMAMoving) {
				cfg.polWave = i == 0 ? Polarization::H : Polarization::V;
				cfg.batchOutputTag = "_frange" + rangeTag;
				paths[i] = cfg.buildFilePath("_GEOMETRY_MOVING_SWEEP");
				partialPaths[i] = cfg.buildFilePath("_GEOMETRY_MOVING_SWEEP", "part");
			}
			else {
				const std::string stem = prefix + (i == 0 ? "H" : "V") + suffix;
				paths[i] = nasPath.parent_path() / (stem + ".txt");
				partialPaths[i] = nasPath.parent_path() / (stem + ".part");
			}
			for (const auto& path : {paths[i], partialPaths[i]}) {
				if (fs::exists(ioPath(path)))
					throw std::runtime_error("RCS sweep output already exists: " + path.string());
			}
		}
		for (std::size_t i = 0; i < streams.size(); ++i) {
			streams[i].open(ioPath(partialPaths[i]));
			if (!streams[i]) throw std::runtime_error("Failed to open RCS sweep output: " + partialPaths[i].string());
			streams[i].imbue(std::locale::classic());
			if (task.useGeometryMLFMAMoving) {
				try {
					streams[i].exceptions(std::ios::badbit | std::ios::failbit);
					RCSUtils::writeGeometryMovingHeader(streams[i]);
				}
				catch (const std::ios_base::failure& error) {
					throw std::runtime_error("Failed to write Geometry Moving header: " +
						partialPaths[i].string() + ": " + error.what());
				}
			}
			else writeRcsSweepHeader(streams[i], false);
			std::cout << "RCS sweep " << (i == 0 ? "H" : "V") << " output: " << paths[i].string() << '\n';
		}
		flush();
	}

	void flush() {
		for (std::size_t i = 0; i < streams.size(); ++i) {
			try {
				streams[i].flush();
			}
			catch (const std::ios_base::failure& error) {
				throw std::runtime_error("Failed to flush RCS sweep output: " +
					partialPaths[i].string() + ": " + error.what());
			}
			if (!streams[i]) throw std::runtime_error(std::string("Failed to write RCS sweep ") +
				(i == 0 ? "H" : "V") + " output: " + partialPaths[i].string());
		}
	}

	void publish() {
		flush();
		for (std::size_t i = 0; i < streams.size(); ++i) {
			streams[i].close();
			if (!streams[i]) throw std::runtime_error("Failed to close RCS sweep output: " + partialPaths[i].string());
		}
		for (std::size_t i = 0; i < streams.size(); ++i) {
			if (std::filesystem::exists(ioPath(paths[i])))
				throw std::runtime_error("RCS sweep output already exists; partial results retained: " + paths[i].string());
			std::filesystem::rename(ioPath(partialPaths[i]), ioPath(paths[i]));
			std::cout << "RCS sweep saved: " << paths[i].string() << '\n';
		}
	}
};

class BatchRunner {
public:
	static void run(const std::string& configPath) {
		const auto configFile = std::filesystem::absolute(configPath).lexically_normal();
		BatchConfig batchCfg = BatchConfigParser::parse(configFile.string());
		if (batchCfg.useMovingNasFrames) {
			const auto states = MovingTarget::readMovingPathFile(batchCfg.movingPathFile);
			MovingTarget::computeGeometryObservations(states, batchCfg.radarThetaDeg,
				batchCfg.radarPhiDeg, batchCfg.radarRangeM);
			MovingTarget::validateNasFrameSequence(*batchCfg.movingNasFrameSequence, states);
		}
		std::vector<SimTask> tasks = batchCfg.generateTasks();
		if (batchCfg.useGeometryMLFMAMoving && tasks.empty()) {
			throw std::invalid_argument("Geometry MLFMA Moving requires at least one NAS mesh and frequency");
		}
		ScopedRunLogger runLogger(makeBatchLogPath(configFile.string()));
		if (runLogger.enabled()) {
			std::cout << "Run log file: " << runLogger.path() << "\n\n";
		}

		Stats::RunStatistics statistics;
		bool anyTaskFailed = false;
		try {
			std::ofstream sweepOutput;
			std::filesystem::path sweepPath, partialPath;
			std::optional<BatchSweepFiles> rangeOutputs;
			const bool rangeSweep = batchCfg.frequencyRange.has_value();
			const std::string timestamp = getCurrentTimeString();

			std::cout << "========================================\n";
			std::cout << " Algorithm Batch Simulation Runner\n";
			std::cout << "========================================\n\n";
			if (batchCfg.mergeRcsOutput && tasks.empty())
				throw std::invalid_argument("Merged RCS requires at least one simulation task. Check nas_files, frequencies and incident_angles.");
			if (batchCfg.mergeRcsOutput && !rangeSweep) {
				const auto directory = configFile.parent_path();
				const std::string stem = configFile.stem().string() + "_RCS_SWEEP_alpha" +
					RCSExportConfig::cfieAlphaString(batchCfg.cfieAlpha) + "_" + timestamp;
				std::string name = stem;
				for (std::size_t suffix = 2; ; ++suffix) {
					sweepPath = directory / (name + ".txt");
					partialPath = directory / (name + ".part");
					if (!std::filesystem::exists(sweepPath) && !std::filesystem::exists(partialPath)) break;
					name = stem + "_" + std::to_string(suffix);
				}
				sweepOutput.open(partialPath);
				if (!sweepOutput) throw std::runtime_error("Failed to open RCS sweep output: " + partialPath.string());
				sweepOutput.imbue(std::locale::classic());
				writeRcsSweepHeader(sweepOutput, true);
				sweepOutput.flush();
				if (!sweepOutput) throw std::runtime_error("Failed to write RCS sweep header: " + partialPath.string());
				std::cout << "RCS sweep output: " << sweepPath.string() << "\n\n";
			}

			auto* mergedRcs = batchCfg.mergeRcsOutput && !rangeSweep ? &sweepOutput : nullptr;
			const bool numberOutputTasks = rangeSweep || batchCfg.mergeRcsOutput || batchCfg.frequencies.size() > 1;

			omp_set_dynamic(0);
			omp_set_num_threads(batchCfg.ompThreads);
			std::cout << "OpenMP threads requested: " << batchCfg.ompThreads << '\n';
			std::cout << "Total tasks: " << tasks.size()
				<< " (x2 polarizations = " << tasks.size() * 2 << " runs)\n\n";


			for (size_t i = 0; i < tasks.size(); ++i) {
				const auto& task = tasks[i];
				const auto taskStatistics = statistics.createScope({Stats::ScopeKind::Task, i + 1,
					task.freq, task.nasFile, Stats::algorithmName(task.selectAlgorithm),
					Stats::equationName(task.selectIntegralEqu), "shared", Stats::modeName(task)});
				if (auto* r = Stats::record(taskStatistics)) {
					r->solverIsGmres = task.selectMatrixSolver == 0;
					r->ilutEnabled = task.useNearILUT;
				}
				Stats::ScopeTimer taskTimer(taskStatistics);
				if (rangeSweep && !rangeOutputs)
					rangeOutputs.emplace(task, *batchCfg.frequencyRange, timestamp);

				std::cout << "----------------------------------------\n";
				std::cout << "[Task " << (i + 1) << "/" << tasks.size() << "]\n";
				std::cout << "  NAS: " << task.nasFile << "\n";
				std::cout << "  Freq: " << task.freq / 1e9 << " GHz\n";
				if (task.useGeometryMLFMAMoving) {
					std::cout << "  Geometry MLFMA Moving: radar theta=" << task.radarThetaDeg
						<< " deg, phi=" << task.radarPhiDeg << " deg, range=" << task.radarRangeM << " m\n";
					if (task.useMovingNasFrames) {
						const auto& sequence = *task.movingNasFrameSequence;
						std::cout << "  Mesh input: NAS frames, directory=" << sequence.directory
							<< ", prefix=" << sequence.prefix << ", frames=" << sequence.files.size()
							<< "\n  First frame: " << sequence.files.front()
							<< "\n  Last frame: " << sequence.files.back() << '\n';
					}
				}
				else {
					std::cout << "  Inc: theta=" << task.inc_th << ", phi=" << task.inc_ph << "\n";
				}
				std::cout << "  Material: eps=(" << task.epsilonR_real << ", "
					<< task.epsilonR_imag << "), mu=("
					<< task.muR_real << ", " << task.muR_imag << ")\n";
				std::cout << "  Algo: " << task.selectAlgorithm
					<< ", IE: " << task.selectIntegralEqu
					<< ", Solver: " << task.selectMatrixSolver
					<< " (0=GMRES, 1=CGS)\n";
				if (task.selectIntegralEqu == 1) {
					std::cout << "  CFIE alpha: " << RCSExportConfig::cfieAlphaString(task.cfieAlpha) << '\n';
				}
				std::cout << "  FSB Mono: " << (task.useFSBMono ? "on" : "off")
					<< ", rho=" << task.fsbRho
					<< ", field=" << (task.exportFSBComplexField ? "on" : "off")
					<< ", samples=" << (task.exportFSBSamples ? "on" : "off")
					<< ", moving=" << (task.useFSBMLFMAMoving ? "on" : "off") << "\n";
				std::cout << "  Accurate MLFMA Moving: "
					<< (task.useAccurateMLFMAMoving ? "on" : "off") << "\n";
				std::cout << "  ACA-RHS Moving: " << (task.useACARHSMoving ? "on" : "off")
					<< ", tol=" << task.acaRHSTol
					<< ", maxRank=" << task.acaRHSMaxRank << "\n";
				std::cout << "  Polarization: h -> v (sequential)\n";
				std::cout << "----------------------------------------\n";

				std::ostream* hRcs = rangeOutputs ? &rangeOutputs->streams[0] : mergedRcs;
				std::ostream* vRcs = rangeOutputs ? &rangeOutputs->streams[1] : mergedRcs;
				int ret = 0;
				try {
					ret = executeSingleTask(task, numberOutputTasks ? i + 1 : 0, hRcs, vRcs, !rangeSweep, taskStatistics);
					if (task.useGeometryMLFMAMoving && ret != 0)
						throw std::runtime_error("Geometry MLFMA Moving failed for " + task.nasFile +
							" (code " + std::to_string(ret) + ")");
					if (rangeOutputs) {
						rangeOutputs->flush();
						if (ret != 0)
							throw std::runtime_error("Simulation returned code " + std::to_string(ret));
						if (i + 1 == tasks.size() || tasks[i + 1].nasFile != task.nasFile) {
							rangeOutputs->publish();
							rangeOutputs.reset();
						}
					}
					else if (mergedRcs) {
						mergedRcs->flush();
						if (ret != 0 || !*mergedRcs) {
							std::ostringstream error;
							error << "RCS sweep failed at task " << (i + 1) << " ("
								<< std::setprecision(std::numeric_limits<double>::max_digits10)
								<< task.freq << " Hz";
							if (ret != 0) error << ", code " << ret;
							else error << ", write error";
							error << "). Partial results: " << partialPath.string();
							throw std::runtime_error(error.str());
						}
					}
				}
				catch (const std::exception& e) {
					if (!rangeOutputs) throw;
					const auto fileState = [](const std::filesystem::path& path) {
						std::error_code error;
						const bool present = std::filesystem::exists(BatchSweepFiles::ioPath(path), error);
						return error ? "unknown" : (present ? "present" : "absent");
					};
					std::ostringstream error;
					error << "RCS sweep failed for NAS " << task.nasFile << ", task " << (i + 1)
						<< ", frequency " << std::setprecision(std::numeric_limits<double>::max_digits10)
						<< task.freq << " Hz: " << e.what();
					for (std::size_t pol = 0; pol < rangeOutputs->streams.size(); ++pol) {
						error << "; " << (pol == 0 ? "H" : "V") << " TXT ["
							<< fileState(rangeOutputs->paths[pol]) << "]: " << rangeOutputs->paths[pol].string()
							<< ", partial [" << fileState(rangeOutputs->partialPaths[pol]) << "]: "
							<< rangeOutputs->partialPaths[pol].string();
					}
					throw std::runtime_error(error.str());
				}
				taskTimer.stop(ret == 0 ? Stats::Completion::Completed : Stats::Completion::Failed);
				anyTaskFailed = anyTaskFailed || ret != 0;

				if (ret == 0) {
					std::cout << "[Task " << (i + 1) << "] DONE\n\n";
				}
				else {
					std::cerr << "[Task " << (i + 1) << "] FAILED (code=" << ret << ")\n\n";
				}
			}

			if (mergedRcs) {
				sweepOutput.close();
				if (!sweepOutput) throw std::runtime_error("Failed to close RCS sweep output: " + partialPath.string());
				std::filesystem::rename(partialPath, sweepPath);
				std::cout << "RCS sweep saved: " << sweepPath.string() << "\n";
			}

			statistics.finishRun(!anyTaskFailed);
			std::cout << "========================================\n";
			std::cout << "Batch complete.\n";
			std::cout << "========================================\n";
			writeFinalStatistics(runLogger, statistics);
		}
		catch (const std::exception& error) {
			std::cerr << "Batch failed: " << error.what() << std::endl;
			statistics.finishRun(false);
			writeFinalStatistics(runLogger, statistics);
			throw;
		}
		catch (...) {
			std::cerr << "Batch failed: unknown exception\n";
			statistics.finishRun(false);
			writeFinalStatistics(runLogger, statistics);
			throw;
		}
	}

private:
	static std::string makeBatchLogPath(const std::string& configPath) {
		const std::filesystem::path configFile(configPath);
		return (configFile.parent_path() / (configFile.stem().string() +
			"_RUN_LOG_" + getCurrentTimeString() + ".txt")).string();
	}

	static Stats::Context statisticsContextForPolarization(Stats::Context taskStatistics,
		const char* polarization, const RCSExportConfig& cfg) noexcept {
		if (!taskStatistics.owner) return {};
		auto context = taskStatistics.owner->child(taskStatistics, Stats::ScopeKind::Solver,
			polarization, Stats::modeName(cfg));
		if (auto* r = Stats::record(context)) {
			r->ilutEnabled = cfg.useNearILUT;
		}
		return context;
	}
	static int executeSingleTask(const SimTask& task, std::size_t outputTaskIndex,
		std::ostream* hRcs, std::ostream* vRcs, bool includeIncidentPol = true, Stats::Context taskStatistics = {}) {
		const char* activePol = "not started";
		try {
			if ((hRcs == nullptr) != (vRcs == nullptr))
				throw std::invalid_argument("Both H and V RCS streams must be supplied together");
			RCSExportConfig cfg(task.nasFile);
			cfg.statistics = taskStatistics;
			cfg.sweepIncludeIncidentPol = includeIncidentPol;
			if (hRcs && !task.useGeometryMLFMAMoving) {
				cfg.mergedRcs = hRcs;
				cfg.sweepTaskIndex = outputTaskIndex;
				cfg.sweepFrequencyHz = task.freq;
			}
			else if (!hRcs && outputTaskIndex != 0) {
				std::ostringstream tag;
				tag.imbue(std::locale::classic());
				tag << "_f" << std::defaultfloat << std::setprecision(std::numeric_limits<double>::max_digits10)
					<< task.freq << "Hz_t" << outputTaskIndex;
				cfg.batchOutputTag = tag.str();
			}
			cfg.selectAlgo = static_cast<selectAlgorithm>(task.selectAlgorithm);
			cfg.integralEqu = static_cast<IntegralEquation>(task.selectIntegralEqu);
			cfg.cfieAlpha = task.cfieAlpha;
			cfg.monoDual = task.monoDual;
			cfg.nPoints = task.N_points;
			cfg.incTheta = task.inc_th;
			cfg.incPhi = task.inc_ph;
			cfg.scaThetaStart = task.sca_th_s;
			cfg.scaThetaEnd = task.sca_th_f;
			cfg.scaPhiStart = task.sca_ph_s;
			cfg.scaPhiEnd = task.sca_ph_f;
			cfg.scaStep = task.step;
			cfg.useFSBMono = task.useFSBMono;
			cfg.useCalderonV1 = task.useCalderonV1;
			cfg.useNearILUT = task.useNearILUT;
			cfg.ilutDropTol = task.ilutDropTol;
			cfg.ilutFillFactor = task.ilutFillFactor;
			cfg.fsbRho = task.fsbRho;
			cfg.exportFSBComplexField = task.exportFSBComplexField;
			cfg.exportFSBSamples = task.exportFSBSamples;
			cfg.useFSBMLFMAMoving = task.useFSBMLFMAMoving;
			cfg.useGeometryMLFMAMoving = task.useGeometryMLFMAMoving;
			cfg.useMovingNasFrames = task.useMovingNasFrames;
			cfg.movingNasFrameSequence = task.movingNasFrameSequence;
			cfg.radarThetaDeg = task.radarThetaDeg;
			cfg.radarPhiDeg = task.radarPhiDeg;
			cfg.radarRangeM = task.radarRangeM;
			cfg.movingPathFile = task.movingPathFile;
			cfg.radarX = task.radarX;
			cfg.radarY = task.radarY;
			cfg.radarZ = task.radarZ;
			cfg.movingAngleMarginDeg = task.movingAngleMarginDeg;
			cfg.movingAngleMergeTolDeg = task.movingAngleMergeTolDeg;
			cfg.exportMovingAngles = task.exportMovingAngles;
			cfg.exportMovingComplexField = task.exportMovingComplexField;
			cfg.exportMovingSamples = task.exportMovingSamples;
			cfg.useAccurateMLFMAMoving = task.useAccurateMLFMAMoving;
			cfg.useACARHSMoving = task.useACARHSMoving;
			cfg.acaRHSTol = task.acaRHSTol;
			cfg.acaRHSMaxRank = task.acaRHSMaxRank;
			cfg.acaRHSPivotEps = task.acaRHSPivotEps;
			cfg.exportACARHSCheck = task.exportACARHSCheck;
			cfg.acaRHSCheckCount = task.acaRHSCheckCount;
			cfg.exportACARHSFactors = task.exportACARHSFactors;
			if (cfg.integralEqu == IntegralEquation::PMCHWT) {
				cfg.epsilonR = {task.epsilonR_real, task.epsilonR_imag};
				cfg.muR = {task.muR_real, task.muR_imag};
			}
			cfg.finalizeTask(task.selectMatrixSolver, task.freq);
			gaussPoints gausspoint(cfg.nPoints);

			std::vector<Point> points;
			std::vector<FaceElement> faces;
			std::vector<RWGBase> rwgBases;
			RWGGenerationReport rwgReport;

			if (!cfg.useMovingNasFrames) {
				MeshReadReport meshReport;
				if (readNasData(task.nasFile, points, faces, meshReport) != 0) {
					std::cerr << "Error: Failed to read NAS file: " << task.nasFile << "\n";
					return 1;
				}

				RWGOptions rwgOptions;
				rwgOptions.requireClosedSurface = cfg.integralEqu != IntegralEquation::EFIE;
				if (!RWGGenerator::GenerateRWG(faces, points, rwgBases, rwgOptions, rwgReport)) {
					std::cerr << "Error: RWG generation failed\n";
					return 2;
				}
			}

			const double E0 = 1.0;
			if (cfg.useGeometryMLFMAMoving) {
				const EMSource wave(task.freq, 0.0);
				runGeometryMLFMAMoving(cfg, task.selectMatrixSolver, points, faces, rwgBases,
					gausspoint, E0, wave, true, hRcs, vRcs);
				return 0;
			}

			std::optional<CalderonGeometry> cpGeometry;
			const CalderonGeometry* cpData = nullptr;
			if (cfg.useCalderonV1)
				cpData = &cpGeometry.emplace(points, faces, rwgBases, rwgReport);

			std::optional<OCTree> octree;
			if (cfg.selectAlgo != selectAlgorithm::MoM) {
				EMSource waveForTree(task.freq, 90.0);
				if (cfg.material == materialType::Die) {
					waveForTree.initDielectric(cfg.epsilonR, cfg.muR);
				}
				octree.emplace(rwgBases, waveForTree.wavelength(), task.nasFile, taskStatistics);
			}

			for (const auto pol : {Polarization::H, Polarization::V}) {
				cfg.polWave = pol;
				cfg.mergedRcs = pol == Polarization::H ? hRcs : vRcs;
				const bool vertical = pol == Polarization::V;
				const char* polName = vertical ? "v" : "h";
				activePol = vertical ? "V" : "H";
				cfg.statistics = statisticsContextForPolarization(taskStatistics, activePol, cfg);
				std::cout << "  >> Computing polarization: " << polName << "\n";
				EMSource wave(task.freq, vertical ? 0.0 : 90.0);
				if (cfg.material == materialType::Die) {
					wave.initDielectric(cfg.epsilonR, cfg.muR);
				}

				if (cfg.selectAlgo == selectAlgorithm::MoM) {
					MoM mom(cfg, task.selectMatrixSolver, rwgBases, gausspoint, E0, wave);
				}
				else if (cfg.selectAlgo == selectAlgorithm::FMM) {
					FMM fmm(cfg, task.selectMatrixSolver, octree->octreeNodes_, rwgBases,
						octree->maxLevel_, gausspoint, E0, wave);
				}
				else if (cfg.selectAlgo == selectAlgorithm::MLFMA) {
					MLFMM mlfmm(cfg, task.selectMatrixSolver, octree->octreeNodes_, octree->octreeNodesDRvec_,
						rwgBases, octree->maxLevel_, gausspoint, E0, wave, cpData);
				}

				std::cout << "  >> Polarization " << polName << " done.\n";
			}

			return 0;
		}
		catch (const std::exception& e) {
			if (task.useGeometryMLFMAMoving) throw;
			std::cerr << "Exception for NAS " << task.nasFile << ", polarization " << activePol
				<< ": " << e.what() << "\n";
			return -1;
		}
	}
};

#endif // BATCHRUNNER_H
