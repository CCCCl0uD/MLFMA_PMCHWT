// RCSExportConfig.h
#pragma once
#ifndef RCS_EXPORT_CONFIG_H
#define RCS_EXPORT_CONFIG_H
#include "RunStatistics.h"
#include "MovingTarget.h"
#include <charconv>
#include <complex>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <ostream>
#include <string>
#include <stdexcept>
#include <sstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <cmath>

#include "PathUtils.h"
#include "PhyConstant.h"

enum class selectAlgorithm { MoM = 0, FMM = 1, MLFMA = 2 };
enum class materialType { PEC = 0, Die = 1 };
enum class IntegralEquation { EFIE = 0, CFIE = 1, PMCHWT = 2 };
enum class MonoDual { Mono, Dual };
enum class Polarization { V, H };

struct RCSExportConfig {
    Stats::Context statistics{};
	selectAlgorithm selectAlgo{ selectAlgorithm::MoM };
	materialType material{ materialType::PEC };
	IntegralEquation integralEqu{ IntegralEquation::EFIE };
	double cfieAlpha{ defaultCfieAlpha };
	MonoDual monoDual{ MonoDual::Dual };
	Polarization polWave{ Polarization::V };
	int nPoints{ 0 };
	double incTheta{ 0.0 }, incPhi{ 0.0 };
	double scaThetaStart{ 0.0 }, scaPhiStart{ 0.0 };
	double scaThetaEnd{ 0.0 }, scaPhiEnd{ 0.0 };
	double scaStep{ 1.0 };
	bool useFSBMono{ false };
	bool useCalderonV1{ false };
	bool useNearILUT{ false };
	double ilutDropTol{ 1.0e-3 };
	int ilutFillFactor{ 5 };
	double fsbRho{ 1.2 };
	bool exportFSBComplexField{ false };
	bool exportFSBSamples{ false };
	bool useFSBMLFMAMoving{ false };
	bool useGeometryMLFMAMoving{ false };
	bool useMovingNasFrames{ false };
	std::shared_ptr<const MovingTarget::NasFrameSequence> movingNasFrameSequence;
	double radarThetaDeg{ std::numeric_limits<double>::quiet_NaN() };
	double radarPhiDeg{ std::numeric_limits<double>::quiet_NaN() };
	double radarRangeM{ 1000.0 };
	std::string movingPathFile;
	double radarX{ 0.0 };
	double radarY{ 0.0 };
	double radarZ{ 0.0 };
	double movingAngleMarginDeg{ 2.0 };
	double movingAngleMergeTolDeg{ 0.25 };
	bool exportMovingAngles{ true };
	bool exportMovingComplexField{ false };
	bool exportMovingSamples{ false };
	bool useAccurateMLFMAMoving{ false };
	bool useACARHSMoving{ false };
	double acaRHSTol{ 1.0e-3 };
	int acaRHSMaxRank{ 0 };
	double acaRHSPivotEps{ 1.0e-14 };
	bool exportACARHSCheck{ true };
	int acaRHSCheckCount{ 10 };
	bool exportACARHSFactors{ false };
	std::complex<double> epsilonR{ 1.0,0.0 };
	std::complex<double> muR{ 1.0,0.0 };

	std::string nasPath;
	std::string parentPath;
	std::string baseName;
	std::string fixedTimeStamp;
	std::string batchOutputTag;
	std::ostream* mergedRcs{ nullptr };
	bool sweepIncludeIncidentPol{ true };
	std::size_t sweepTaskIndex{ 0 };
	double sweepFrequencyHz{ 0.0 };

	// Ĭ�Ϲ��캯��
	RCSExportConfig() = default;

	explicit RCSExportConfig(const std::string& path) : nasPath(path) {
		updatePathInfo();
	}

	// �������캯��
	RCSExportConfig(
		const std::string& path,
		IntegralEquation ie, MonoDual md, Polarization pw, int np,
		double ith, double iph, double sts, double sps,
		double ste, double spe, double step = 1.0)
		: nasPath(path), integralEqu(ie), monoDual(md), polWave(pw), nPoints(np),
		incTheta(ith), incPhi(iph), scaThetaStart(sts), scaPhiStart(sps),
		scaThetaEnd(ste), scaPhiEnd(spe), scaStep(step) {
		updatePathInfo();
		validate();
	}

	// �� nasPath �ı�ʱ�����¼��� parentPath �� baseName
	void setNasPath(const std::string& path) {
		nasPath = path;
		updatePathInfo();
	}

	// ��ȡʱ���
	void setFixedTimeStamp(const std::string& timestamp) {
		fixedTimeStamp = timestamp;
	}

	std::string getTimeStamp() const {
		return fixedTimeStamp.empty() ? getCurrentTimeString() : fixedTimeStamp;
	}

	// ��֤�����Ƿ���Ч
	bool isValid() const noexcept {
		if (nPoints <= 0) return false;
		if (integralEqu == IntegralEquation::CFIE &&
			(!std::isfinite(cfieAlpha) || cfieAlpha < 0.0 || cfieAlpha > 1.0)) return false;
		if (!std::isfinite(scaStep) || scaStep <= 0.0) return false;
		if (incTheta < 0.0 || incTheta > 180.0) return false;
		if (incPhi < 0.0 || incPhi > 360.0) return false;
		if (!std::isfinite(scaThetaStart) || scaThetaStart < 0.0 || scaThetaStart > 360.0) return false;
		if (!std::isfinite(scaThetaEnd) || scaThetaEnd < 0.0 || scaThetaEnd > 360.0) return false;
		if (!std::isfinite(scaPhiStart) || scaPhiStart < 0.0 || scaPhiStart > 360.0) return false;
		if (!std::isfinite(scaPhiEnd) || scaPhiEnd < 0.0 || scaPhiEnd > 360.0) return false;
		if (fsbRho <= 0.0) return false;
		const int movingModeCount =
			(useAccurateMLFMAMoving ? 1 : 0) +
			(useACARHSMoving ? 1 : 0) +
			(useFSBMLFMAMoving ? 1 : 0) +
			(useGeometryMLFMAMoving ? 1 : 0);
		if (movingModeCount > 1) return false;
		if (useMovingNasFrames && (!useGeometryMLFMAMoving || !movingNasFrameSequence ||
			movingNasFrameSequence->files.empty() || movingNasFrameSequence->directory.empty() ||
			movingNasFrameSequence->prefix.empty())) return false;
		const bool hasMovingRadar =
			(radarX * radarX + radarY * radarY + radarZ * radarZ) > 0.0;
		if (movingModeCount == 1) {
			if (selectAlgo != selectAlgorithm::MLFMA) return false;
			if (material != materialType::PEC) return false;
			if (monoDual != MonoDual::Mono) return false;
			if (integralEqu == IntegralEquation::PMCHWT) return false;
			if (movingPathFile.empty()) return false;
			if (!useGeometryMLFMAMoving && !hasMovingRadar) return false;
		}
		if (useGeometryMLFMAMoving) {
			if (useFSBMono || useCalderonV1 || mergedRcs) return false;
			if (!std::isfinite(radarThetaDeg) || radarThetaDeg < 0.0 || radarThetaDeg > 180.0) return false;
			if (!std::isfinite(radarPhiDeg) || radarPhiDeg < 0.0 || radarPhiDeg > 360.0) return false;
			if (!std::isfinite(radarRangeM) || radarRangeM <= 0.0) return false;
		}
		if (useFSBMLFMAMoving) {
			if (movingAngleMarginDeg < 0.0) return false;
			if (movingAngleMergeTolDeg <= 0.0) return false;
		}
		if (useACARHSMoving) {
			if (acaRHSTol <= 0.0) return false;
			if (acaRHSMaxRank < 0) return false;
			if (acaRHSPivotEps <= 0.0) return false;
			if (acaRHSCheckCount < 0) return false;
		}
		return true;
	}

	void validate() const {
		if (!isValid()) {
			throw std::invalid_argument("RCSExportConfig: invalid parameters");
		}
	}

	void validateNearILUT(int matrixSolver) const {
		if (!useNearILUT) return;
		if (selectAlgo != selectAlgorithm::MLFMA || integralEqu != IntegralEquation::CFIE ||
			matrixSolver != 0 || useCalderonV1)
			throw std::invalid_argument("Near ILUT requires MLFMA + CFIE + GMRES and calderon_v1=0");
		if (!std::isfinite(ilutDropTol) || ilutDropTol <= 0.0 ||
			ilutDropTol >= 1.0 || ilutFillFactor < 1)
			throw std::invalid_argument("Near ILUT requires 0<droptol<1 and fillfactor>=1");
	}
	void finalizeTask(int matrixSolver, double frequency) {
		const int algorithm = static_cast<int>(selectAlgo);
		const int equation = static_cast<int>(integralEqu);
		if (algorithm < 0 || algorithm > 2 || equation < 0 || equation > 2 ||
			matrixSolver < 0 || matrixSolver > 1)
			throw std::invalid_argument("Invalid algorithm, integral_equation or matrix_solver");
		validateNearILUT(matrixSolver);
		material = integralEqu == IntegralEquation::PMCHWT ? materialType::Die : materialType::PEC;
		validate();
		if (useGeometryMLFMAMoving) {
			if (!std::isfinite(frequency) || frequency <= 0.0)
				throw std::invalid_argument("Geometry MLFMA Moving requires a positive finite frequency");
			if (radarPhiDeg == 360.0) radarPhiDeg = 0.0;
			if (useMovingNasFrames) {
				nasPath = movingNasFrameSequence->files.front();
				parentPath = movingNasFrameSequence->directory;
				baseName = movingNasFrameSequence->prefix;
			}
		}
		if (useCalderonV1) {
			const auto passive = [](const std::complex<double>& value) {
				return std::isfinite(value.real()) && std::isfinite(value.imag()) &&
					value.real() > 0.0 && value.imag() <= 0.0;
			};
			if (selectAlgo != selectAlgorithm::MLFMA || integralEqu != IntegralEquation::PMCHWT ||
				useFSBMono || !(frequency > 0.0) || !std::isfinite(frequency) ||
				!passive(epsilonR) || !passive(muR))
				throw std::invalid_argument("Calderon v1 requires static MLFMA PMCHWT and passive material");
		}
	}

	// ö��ת�ַ����������ļ�����
	std::string algoStr() const {
		switch (selectAlgo) {
		case selectAlgorithm::MoM:   return "MoM";
		case selectAlgorithm::FMM:   return "FMM";
		case selectAlgorithm::MLFMA: return "MLFMA";
		default: return "Unknown";
		}
	}

	std::string materialStr() const {
		switch (material) {
		case materialType::PEC:   return "PEC";
		case materialType::Die:   return "Die";
		default: return "Unknown";
		}
	}

	std::string integralEquStr() const {
		switch (integralEqu) {
		case IntegralEquation::EFIE: return "EFIE";
		case IntegralEquation::CFIE: return "CFIE";
		case IntegralEquation::PMCHWT: return "PMCHWT";

		default: return "Unknown";
		}
	}

	std::string monoDualStr() const {
		return (monoDual == MonoDual::Mono) ? "Mono" : "Dual";
	}

	std::string polWaveStr() const {
		return (polWave == Polarization::V) ? "V" : "H";
	}

	static std::string cfieAlphaString(double value) {
		char buffer[32];
		const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value);
		return std::string(buffer, result.ptr);
	}

	// �����ļ����ĺ��Ĳ��֣�����·����ǰ׺��ʱ�����
	std::string toCoreString() const {
		std::ostringstream oss;
		oss << algoStr() << "_"
			<< materialStr() << "_"
			<< integralEquStr() << "_"
			<< monoDualStr() << "_"
			<< polWaveStr() << "_"
			<< nPoints << "pts";
		if (integralEqu == IntegralEquation::CFIE) oss << "_alpha" << cfieAlphaString(cfieAlpha);
		if (useGeometryMLFMAMoving) oss << "_GeometryMLFMAMoving";
		if (useMovingNasFrames) oss << "_NasFrames";
		if (useCalderonV1) oss << "_CalderonV1";
		if (useAccurateMLFMAMoving) {
			oss << "_AccurateMLFMAMoving";
		}
		if (useFSBMLFMAMoving) {
			oss << "_FSBMLFMAMoving";
		}
		if (useACARHSMoving) {
			oss << "_ACARHSMoving";
		}
		if (material == materialType::Die) {
			oss << "_eps" << epsilonR.real() << "_" << epsilonR.imag();
		}
		if (monoDual == MonoDual::Dual) {
			oss << "_thetai" << static_cast<int>(incTheta)
				<< "_phii" << static_cast<int>(incPhi);
		}
		oss << "_thetas" << static_cast<int>(scaThetaStart) << "_"
			<< static_cast<int>(scaThetaEnd)
			<< "_phis" << static_cast<int>(scaPhiStart) << "_"
			<< static_cast<int>(scaPhiEnd)
			<< "_step" << std::fixed << std::setprecision(1) << scaStep;
		return oss.str();
	}
	// ----- ͨ���ļ������ɺ��ļ��� -----
	// ��������·���������� + ���Ĵ� + �Զ����׺ + ʱ��� + ��չ��
	std::string buildFilePath(const std::string& suffix, const std::string& extension = "txt") const {
		namespace fs = std::filesystem;
		std::string time = getTimeStamp();
		std::string filename = baseName + "_" + toCoreString() + batchOutputTag + suffix + "_" + time + "." + extension;
		return (fs::path(parentPath) / filename).string();
	}
	// ֱ�Ӵ��ļ������� ofstream (mode Ĭ�ϲ���Ϊstd::ios::out => �ı�ģʽ|  std::ios::binary => ������ģʽ)
	std::ofstream openFile(
		const std::string& suffix,
		const std::string& extension = "txt",
		std::ios::openmode mode = std::ios::out) const {
		namespace fs = std::filesystem;
		fs::create_directories(parentPath);
		std::string fullPath = buildFilePath(suffix, extension);
		std::ofstream file(fullPath, mode);
		if (!file.is_open()) {
			throw std::runtime_error("Failed to open file: " + fullPath);
		}
		return file;
	}
private:
	void updatePathInfo() {
		parentPath = getParentPath(nasPath);
		baseName = getBaseName(nasPath);
	}
};
#endif // RCS_EXPORT_CONFIG_H
