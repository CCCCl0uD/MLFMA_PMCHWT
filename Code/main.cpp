// main.cpp
#include "BatchRunner.h"
#include "MoM.h"
#include "FMM.h"
#include "MLFMM.h"
#include "RWGGenerator.h"
#include "RunLogger.h"

//\f:Times New Roman(f = 0.8GHz)
//\f:Times New Roman(HH polarizations)
//\g(q)\ - (\f:Times New Roman(i)) = \g(q)\ - (\f:Times New Roman(s)) = 90\ + (�?, \g(f)\ - (\f:Times New Roman(i)) = 0\ + (�?
//\g(e)\ - (\f:Times New Roman(r)) = (4, -0.001)

int main(int argc, char* argv[]) try {
	// ------- Batch -------
	if (argc >= 2) {
		std::string arg1 = argv[1];
		if (arg1 == "batch") {
			if (argc < 3) {
				std::cerr << "Usage: MLFMA.exe batch <config_file>\n";
				return 1;
			}
			BatchRunner::run(argv[2]);
			return 0;
		}
		else if (arg1 == "--help" || arg1 == "-h") {
			std::cout << "Usage:\n"
				<< "  MLFMA.exe              (single mode)\n"
				<< "  MLFMA.exe batch <cfg>  (batch mode)\n";
			return 0;
		}
		else {
			std::cerr << "Unknown argument: " << arg1 << "\n";
			std::cerr << "Usage: MLFMA.exe [batch <config_file>]\n";
			return 1;
		}
	}

	// ------- Single -------
	std::vector<Point> points;
	std::vector<FaceElement> faces;
	const std::string inputFile = "D:\\MyCode\\PMCHWT_MLFMA\\DATA\\Die\\Sphere_Die_1e9\\Sphere_Die_1e9.nas";
	RCSExportConfig cfg(inputFile);
	cfg.movingPathFile = "D:\\MyCode\\PMCHWT_MLFMA\\DATA\\Cube_0d5_0f20\\moving_path_Cube_1e9_z.txt";
	const double freq = 1.0e9, E0 = 1.0;
	cfg.incTheta = 90.0;
	cfg.incPhi = 0.0;
	cfg.scaThetaStart = 90.0;
	cfg.scaThetaEnd = 90.0;
	cfg.scaPhiStart = 0.0;
	cfg.scaPhiEnd = 360.0;
	cfg.scaStep = 1.0;
	cfg.nPoints = 7; // 1, 3, 4, 6, 7, 12, 13, 16

	cfg.selectAlgo = selectAlgorithm::MLFMA;
	cfg.integralEqu = IntegralEquation::PMCHWT;
	cfg.monoDual = MonoDual::Dual;
	cfg.polWave = Polarization::H;
	const int selectMatrixSolver = 0; // 0 = GMRES, 1 = CGS

	cfg.useFSBMono = false;
	cfg.useCalderonV1 = false;
	// Near ILUT is supported only for MLFMA + CFIE + GMRES.
	cfg.useNearILUT = false;
	cfg.ilutDropTol = 1.0e-3;
	cfg.ilutFillFactor = 5;
	cfg.fsbRho = 1.2;
	cfg.exportFSBComplexField = false;
	cfg.exportFSBSamples = false;
	cfg.radarX = 0.5;
	cfg.radarY = 0.5;
	cfg.radarZ = 0.7071067812;
	cfg.useFSBMLFMAMoving = false;
	// Geometry moving mode requires PEC EFIE/CFIE, mono, and a MATLAB trajectory.
	cfg.useGeometryMLFMAMoving = false;
	cfg.radarThetaDeg = 90.0;
	cfg.radarPhiDeg = 0.0;
	cfg.movingAngleMarginDeg = 2.0;
	cfg.movingAngleMergeTolDeg = 0.25;
	cfg.exportMovingAngles = false;
	cfg.exportMovingComplexField = false;
	cfg.exportMovingSamples = false;
	cfg.useAccurateMLFMAMoving = false;
	cfg.useACARHSMoving = false;
	cfg.acaRHSTol = 1.0e-3;
	cfg.acaRHSMaxRank = 0;
	cfg.acaRHSPivotEps = 1.0e-14;
	cfg.acaRHSCheckCount = 10;
	cfg.exportACARHSCheck = false;
	cfg.exportACARHSFactors = false;

	if (cfg.integralEqu == IntegralEquation::PMCHWT) {
		cfg.epsilonR = { 4.0, -0.001 };
		cfg.muR = { 1.0, 0.0 };
	}

	omp_set_dynamic(0);
	omp_set_num_threads(12);
	/************************************************************************/
	std::ios::sync_with_stdio(false);
	std::cin.tie(nullptr);
	/************************************************************************/
	int debugInfoToFile = 0;// 0=>off�?=>on
	/************************************************************************/
	cfg.finalizeTask(selectMatrixSolver, freq);
	EMSource wave(freq, cfg.polWave == Polarization::V ? 0.0 : 90.0);
	if (cfg.material == materialType::Die) {
		wave.initDielectric(cfg.epsilonR, cfg.muR);
	}
	ScopedRunLogger runLogger(cfg.buildFilePath("_RUN_LOG", "txt"));
	if (runLogger.enabled()) {
		std::cout << "Run log file: " << runLogger.path() << std::endl;
	}

	Stats::RunStatistics statistics;
	const auto taskStatistics = statistics.createScope({Stats::ScopeKind::Task, 1, freq,
		cfg.nasPath, Stats::algorithmName(static_cast<int>(cfg.selectAlgo)),
		Stats::equationName(static_cast<int>(cfg.integralEqu)), "shared", Stats::modeName(cfg)});
	cfg.statistics = taskStatistics;
	if (auto* r = Stats::record(taskStatistics)) {
		r->solverIsGmres = selectMatrixSolver == 0;
		r->ilutEnabled = cfg.useNearILUT;
	}
	Stats::ScopeTimer taskTimer(taskStatistics);
	const auto runCalculation = [&]() -> int {
	gaussPoints gausspoint(cfg.nPoints);

	MeshReadReport meshReport;
	if (readNasData(inputFile, points, faces, meshReport) != 0) {
		std::cerr << "Error: Failed to read Nastran file (main.cpp)" << std::endl;
		return 1;
	}

	std::vector<RWGBase> rwgBases;
	RWGOptions rwgOptions;
	rwgOptions.requireClosedSurface = cfg.integralEqu != IntegralEquation::EFIE;
	RWGGenerationReport rwgReport;
	if (!RWGGenerator::GenerateRWG(faces, points, rwgBases, rwgOptions, rwgReport)) {
		std::cerr << "Error: RWG basis generation failed (main.cpp)" << std::endl;
		return 2;
	}

	if (cfg.useGeometryMLFMAMoving) {
		runGeometryMLFMAMoving(cfg, selectMatrixSolver, points, faces, rwgBases,
			gausspoint, E0, wave, false);
		return 0;
	}

	std::optional<CalderonGeometry> cpGeometry;
	const CalderonGeometry* cpData = nullptr;
	if (cfg.useCalderonV1)
		cpData = &cpGeometry.emplace(points, faces, rwgBases, rwgReport);

	if (debugInfoToFile == 1) {
		if (!writeOutputFiles(inputFile, faces, points)) {
			std::cerr << "Error: Cannot write face element data to file (main.cpp)" << std::endl;
			return 1;
		}

		if (!RWGGenerator::WriteRWGToFile(rwgBases, inputFile)) {
			std::cerr << "Error: Cannot write RWG basis data to file (main.cpp)" << std::endl;
			return 2;
		}
	}

	cfg.statistics = statistics.child(taskStatistics, Stats::ScopeKind::Solver,
		cfg.polWave == Polarization::H ? "H" : "V", Stats::modeName(cfg));
	if (auto* r = Stats::record(cfg.statistics)) {
		r->solverIsGmres = selectMatrixSolver == 0;
		r->ilutEnabled = cfg.useNearILUT;
	}
	if (cfg.selectAlgo == selectAlgorithm::MoM) {
		MoM mom(cfg, selectMatrixSolver, rwgBases, gausspoint, E0, wave);
		return 0;
	}

	OCTree octree(rwgBases, wave.wavelength(), inputFile, taskStatistics);

	if (cfg.selectAlgo == selectAlgorithm::FMM) {
		FMM fmm(cfg, selectMatrixSolver,
			octree.octreeNodes_, rwgBases, octree.maxLevel_, gausspoint,
			E0, wave);
	}
	else if (cfg.selectAlgo == selectAlgorithm::MLFMA) {
		MLFMM mlfmm(cfg, selectMatrixSolver,
			octree.octreeNodes_, octree.octreeNodesDRvec_, rwgBases, octree.maxLevel_, gausspoint,
			E0, wave, cpData);
	}

	return 0;
	};
	try {
		const int result = runCalculation();
		taskTimer.stop(result == 0 ? Stats::Completion::Completed : Stats::Completion::Failed);
		statistics.finishRun(result == 0);
		writeFinalStatistics(runLogger, statistics);
		return result;
	}
	catch (const std::exception& error) {
		std::cerr << "Task failed: " << error.what() << '\n';
		taskTimer.stop(Stats::Completion::Failed);
		statistics.finishRun(false);
		writeFinalStatistics(runLogger, statistics);
		return 1;
	}
	catch (...) {
		std::cerr << "Task failed: unknown exception\n";
		taskTimer.stop(Stats::Completion::Failed);
		statistics.finishRun(false);
		writeFinalStatistics(runLogger, statistics);
		throw;
	}
}
catch (const std::exception& e) {
	std::cerr << "Task failed: " << e.what() << '\n';
	return 1;
}