// MovingTarget.h
#pragma once
#ifndef MOVING_TARGET_H
#define MOVING_TARGET_H

#include <array>
#include <string>
#include <vector>

#include "MyStruct.h"

struct MovingState {
	double time_s = 0.0;
	double position[3] = { 0.0, 0.0, 0.0 };
	double quat[4] = { 1.0, 0.0, 0.0, 0.0 };
};

struct MovingAngleSample {
	double time_s = 0.0;
	double pos[3] = { 0.0, 0.0, 0.0 };
	double range = 0.0;
	double thetaGlobalDeg = 0.0;
	double phiGlobalDeg = 0.0;
	double thetaBodyDeg = 0.0;
	double phiBodyDeg = 0.0;
};

namespace MovingTarget {
	struct NasFrameSequence {
		std::string directory;
		std::string prefix;
		std::vector<std::string> files;
	};

	struct GeometryObservation {
		std::array<double, 3> direction{};
		std::array<double, 3> vertical{};
		std::array<double, 3> horizontal{};
		double range = 0.0;
		double rangeDelta = 0.0;
		double phaseCorrectionDistance = 0.0;
		double thetaDeg = 0.0;
		double phiDeg = 0.0;
	};

	class GeometryPose {
	public:
		GeometryPose(const std::vector<Point>& points, const std::vector<FaceElement>& faces,
			const std::vector<RWGBase>& rwgs);
		void apply(const MovingState& state, const std::array<double, 3>& origin,
			std::vector<Point>& points, std::vector<FaceElement>& faces,
			std::vector<RWGBase>& rwgs) const;

	private:
		std::vector<Point> vertices_;
		std::vector<Point> faceCenters_;
		std::vector<Point> faceNormals_;
		std::vector<Point> edgeCenters_;
	};

	std::vector<MovingState> readMovingPathFile(const std::string& path);
	NasFrameSequence readNasFrameSequence(const std::string& directory);
	void validateNasFrameSequence(const NasFrameSequence& sequence,
		const std::vector<MovingState>& states);
	std::vector<GeometryObservation> computeGeometryObservations(const std::vector<MovingState>& states,
		double thetaDeg, double phiDeg, double radarRangeM);
	void normalizeQuaternion(double q[4]);
	void quaternionToMatrix(const double q[4], double R[3][3]);
	std::array<double, 3> normalizeVector(const std::array<double, 3>& v);
	std::array<double, 3> rotateGlobalToBody(
		const double R[3][3],
		const std::array<double, 3>& vGlobal);
	void vectorToThetaPhiDeg(
		const std::array<double, 3>& v,
		double& thetaDeg,
		double& phiDeg);
	MovingAngleSample computeMovingAngleSample(
		const MovingState& state,
		const std::array<double, 3>& radarPos);
	std::vector<MovingAngleSample> computeMovingAngleSamples(
		const std::vector<MovingState>& states,
		const std::array<double, 3>& radarPos);
	std::vector<MovingAngleSample> mergeMovingAngleSamples(
		const std::vector<MovingAngleSample>& samples,
		double mergeTolDeg);
}

#endif // MOVING_TARGET_H
