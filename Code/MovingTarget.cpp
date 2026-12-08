// MovingTarget.cpp
#include "MovingTarget.h"
#include "EMSource.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace {
	constexpr double kRangeEps = 1.0e-12;
	constexpr double kAnglePoleEpsDeg = 1.0e-9;

	std::string trimMovingLine(const std::string& s) {
		const size_t start = s.find_first_not_of(" \t\r\n");
		if (start == std::string::npos) {
			return "";
		}
		const size_t end = s.find_last_not_of(" \t\r\n");
		return s.substr(start, end - start + 1);
	}

	double normalizePhiDegLocal(double phiDeg) {
		double v = std::fmod(phiDeg, 360.0);
		if (v < 0.0) {
			v += 360.0;
		}
		return v;
	}

	bool isThetaPoleLocal(double thetaDeg) {
		return std::abs(thetaDeg) < kAnglePoleEpsDeg ||
			std::abs(thetaDeg - 180.0) < kAnglePoleEpsDeg;
	}

	double deltaPhiDeg(double a, double b) {
		const double da = normalizePhiDegLocal(a);
		const double db = normalizePhiDegLocal(b);
		const double d = std::abs(da - db);
		return std::min(d, 360.0 - d);
	}

	using Vector3 = std::array<double, 3>;

	Vector3 difference(const Vector3& a, const Vector3& b) {
		return { a[0] - b[0], a[1] - b[1], a[2] - b[2] };
	}

	double dotVector(const Vector3& a, const Vector3& b) {
		return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
	}

	Point rotatePoint(const double rotation[3][3], const Point& reference) {
		return { reference.id,
			rotation[0][0] * reference.x + rotation[0][1] * reference.y + rotation[0][2] * reference.z,
			rotation[1][0] * reference.x + rotation[1][1] * reference.y + rotation[1][2] * reference.z,
			rotation[2][0] * reference.x + rotation[2][1] * reference.y + rotation[2][2] * reference.z };
	}

	std::runtime_error geometryFrameError(std::size_t frame, const char* message) {
		return std::runtime_error("Geometry motion frame " + std::to_string(frame) + ": " + message);
	}

	std::size_t parseNasFrameNumber(const std::string& text, const std::string& context) {
		std::size_t frame = 0;
		const auto parsed = std::from_chars(text.data(), text.data() + text.size(), frame);
		if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() || frame == 0) {
			throw std::runtime_error("Invalid positive NAS frame number in " + context);
		}
		return frame;
	}

	std::string nasFrameDigits(std::size_t frame) {
		const std::string digits = std::to_string(frame);
		return std::string(digits.size() < 6 ? 6 - digits.size() : 0, '0') + digits;
	}
}

namespace MovingTarget {
	NasFrameSequence readNasFrameSequence(const std::string& directory) {
		namespace fs = std::filesystem;
		const fs::path folder(directory);
		if (!fs::is_directory(folder)) {
			throw std::runtime_error("Moving NAS frames directory is not a directory: " + directory);
		}
		const fs::path resolved = fs::canonical(folder);
		std::vector<std::pair<std::size_t, fs::path>> frames;
		std::string prefixUtf8;
		for (const auto& entry : fs::directory_iterator(resolved)) {
			std::string extension = entry.path().extension().u8string();
			std::transform(extension.begin(), extension.end(), extension.begin(), [](char c) {
				return c >= 'A' && c <= 'Z' ? static_cast<char>(c + ('a' - 'A')) : c;
			});
			if (extension != ".nas") continue;
			if (!entry.is_regular_file()) {
				throw std::runtime_error("Moving NAS frame is not a regular file: " + entry.path().string());
			}
			const std::string stem = entry.path().stem().u8string();
			const std::size_t marker = stem.rfind("_frame_");
			if (marker == std::string::npos || marker == 0) {
				throw std::runtime_error("Expected <prefix>_frame_000001.nas: " + entry.path().string());
			}
			const std::string digits = stem.substr(marker + 7);
			const std::size_t frame = parseNasFrameNumber(digits, entry.path().string());
			if (digits != nasFrameDigits(frame)) {
				throw std::runtime_error("Noncanonical NAS frame number: " + entry.path().string());
			}
			const std::string currentPrefix = stem.substr(0, marker);
			if (!prefixUtf8.empty() && prefixUtf8 != currentPrefix) {
				throw std::runtime_error("Moving NAS frames directory contains multiple sequence prefixes: " +
					resolved.string());
			}
			prefixUtf8 = currentPrefix;
			frames.emplace_back(frame, entry.path());
		}
		if (frames.empty()) {
			throw std::runtime_error("Moving NAS frames directory contains no NAS frames: " + resolved.string());
		}
		std::sort(frames.begin(), frames.end(), [](const auto& a, const auto& b) {
			return a.first < b.first;
		});
		NasFrameSequence sequence;
		sequence.directory = resolved.string();
		sequence.prefix = fs::u8path(prefixUtf8).string();
		sequence.files.reserve(frames.size());
		for (std::size_t i = 0; i < frames.size(); ++i) {
			if (i > 0 && frames[i].first == frames[i - 1].first) {
				throw std::runtime_error("Duplicate NAS frame number: " + frames[i].second.string());
			}
			if (frames[i].first != i + 1) {
				const fs::path expected = resolved / fs::u8path(prefixUtf8 + "_frame_" + nasFrameDigits(i + 1) + ".nas");
				throw std::runtime_error("Missing NAS frame: " + expected.string());
			}
			sequence.files.push_back(frames[i].second.string());
		}
		return sequence;
	}

	void validateNasFrameSequence(const NasFrameSequence& sequence,
		const std::vector<MovingState>& states) {
		namespace fs = std::filesystem;
		if (sequence.files.empty() || sequence.files.size() != states.size()) {
			throw std::runtime_error("Moving NAS frame count (" + std::to_string(sequence.files.size()) +
				") must match the nonempty trajectory state count (" + std::to_string(states.size()) + ")");
		}
		for (std::size_t i = 0; i < states.size(); ++i) {
			if (!std::isfinite(states[i].time_s) || (i > 0 && !(states[i].time_s > states[i - 1].time_s))) {
				throw std::runtime_error("Moving NAS trajectory times must be finite and strictly increasing at frame " +
					std::to_string(i + 1));
			}
		}
		const fs::path indexPath = fs::path(sequence.directory) / "frame_index.txt";
		if (!fs::exists(indexPath)) return;
		if (!fs::is_regular_file(indexPath)) {
			throw std::runtime_error("Moving NAS frame index is not a regular file: " + indexPath.string());
		}
		std::ifstream index(indexPath, std::ios::binary);
		if (!index) throw std::runtime_error("Cannot open moving NAS frame index: " + indexPath.string());
		std::string line;
		if (!std::getline(index, line)) {
			throw std::runtime_error("Missing moving NAS frame index header: " + indexPath.string());
		}
		if (!line.empty() && line.back() == '\r') line.pop_back();
		if (line.compare(0, 3, "\xEF\xBB\xBF") == 0) line.erase(0, 3);
		if (line != "frame\ttime_s\tnas_file") {
			throw std::runtime_error("Expected frame, time_s, nas_file TSV header in " + indexPath.string());
		}
		std::size_t row = 0;
		while (std::getline(index, line)) {
			if (!line.empty() && line.back() == '\r') line.pop_back();
			const std::string context = indexPath.string() + ":" + std::to_string(row + 2);
			const std::size_t firstTab = line.find('\t');
			const std::size_t secondTab = firstTab == std::string::npos ? std::string::npos : line.find('\t', firstTab + 1);
			if (firstTab == std::string::npos || secondTab == std::string::npos ||
				line.find('\t', secondTab + 1) != std::string::npos || row >= states.size()) {
				throw std::runtime_error("Invalid moving NAS frame index record at " + context);
			}
			if (parseNasFrameNumber(line.substr(0, firstTab), context) != row + 1) {
				throw std::runtime_error("Moving NAS frame index must follow frame order at " + context);
			}
			double time = 0.0;
			std::istringstream timeField(line.substr(firstTab + 1, secondTab - firstTab - 1));
			timeField.imbue(std::locale::classic());
			if (!(timeField >> time) || !std::isfinite(time)) {
				throw std::runtime_error("Invalid moving NAS frame index time at " + context);
			}
			timeField >> std::ws;
			if (!timeField.eof()) {
				throw std::runtime_error("Invalid moving NAS frame index time at " + context);
			}
			const double tolerance = std::max(1.0e-12, 32.0 * std::numeric_limits<double>::epsilon() *
				std::max(std::abs(time), std::abs(states[row].time_s)));
			if (std::abs(time - states[row].time_s) > tolerance) {
				throw std::runtime_error("Moving NAS frame index time differs from trajectory at " + context);
			}
			const fs::path filename = fs::u8path(line.substr(secondTab + 1));
			if (filename.empty() || filename.has_root_path() || filename.has_parent_path() ||
				filename != fs::path(sequence.files[row]).filename()) {
				throw std::runtime_error("Moving NAS frame index filename differs from sequence at " + context);
			}
			++row;
		}
		if (!index.eof()) throw std::runtime_error("Failed to read moving NAS frame index: " + indexPath.string());
		if (row != states.size()) {
			throw std::runtime_error("Moving NAS frame index record count differs from trajectory: " + indexPath.string());
		}
	}

	std::vector<MovingState> readMovingPathFile(const std::string& path) {
		std::ifstream file(path);
		if (!file.is_open()) {
			throw std::runtime_error("Cannot open moving path file: " + path);
		}

		std::vector<MovingState> states;
		std::string line;
		int lineNo = 0;
		while (std::getline(file, line)) {
			++lineNo;
			const std::string trimmed = trimMovingLine(line);
			if (trimmed.empty() || trimmed[0] == '#') {
				continue;
			}

			std::istringstream iss(trimmed);
			iss.imbue(std::locale::classic());
			MovingState state;
			if (!(iss >> state.time_s
				>> state.position[0] >> state.position[1] >> state.position[2]
				>> state.quat[0] >> state.quat[1] >> state.quat[2] >> state.quat[3])) {
				throw std::runtime_error(
					"Invalid moving path line " + std::to_string(lineNo) +
					": expected time x y z qw qx qy qz");
			}
			const auto finite = [](double value) { return std::isfinite(value); };
			if (!finite(state.time_s) || !std::all_of(state.position, state.position + 3, finite) ||
				!std::all_of(state.quat, state.quat + 4, finite)) {
				throw std::runtime_error("Non-finite pose on moving path line " + std::to_string(lineNo));
			}
			normalizeQuaternion(state.quat);
			states.push_back(state);
		}

		if (states.empty()) {
			throw std::runtime_error("Moving path file has no valid states: " + path);
		}
		return states;
	}

	void normalizeQuaternion(double q[4]) {
		const double scale = std::max({std::abs(q[0]), std::abs(q[1]), std::abs(q[2]), std::abs(q[3])});
		if (scale == 0.0) {
			throw std::runtime_error("Invalid zero-length moving target quaternion.");
		}
		for (int i = 0; i < 4; ++i) {
			q[i] /= scale;
		}
		const double n = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
		for (int i = 0; i < 4; ++i) {
			q[i] /= n;
		}
	}

	void quaternionToMatrix(const double q[4], double R[3][3]) {
		const double w = q[0];
		const double x = q[1];
		const double y = q[2];
		const double z = q[3];

		R[0][0] = 1.0 - 2.0 * (y * y + z * z);
		R[0][1] = 2.0 * (x * y - z * w);
		R[0][2] = 2.0 * (x * z + y * w);

		R[1][0] = 2.0 * (x * y + z * w);
		R[1][1] = 1.0 - 2.0 * (x * x + z * z);
		R[1][2] = 2.0 * (y * z - x * w);

		R[2][0] = 2.0 * (x * z - y * w);
		R[2][1] = 2.0 * (y * z + x * w);
		R[2][2] = 1.0 - 2.0 * (x * x + y * y);
	}

	GeometryPose::GeometryPose(const std::vector<Point>& points, const std::vector<FaceElement>& faces,
		const std::vector<RWGBase>& rwgs)
		: vertices_(points) {
		faceCenters_.reserve(faces.size());
		faceNormals_.reserve(faces.size());
		for (const auto& face : faces) {
			faceCenters_.push_back(face.triangleCenter);
			faceNormals_.push_back(face.externalNormalVector);
		}
		edgeCenters_.reserve(rwgs.size());
		for (const auto& rwg : rwgs) {
			edgeCenters_.push_back(rwg.edgeCenterCenter);
		}
	}

	void GeometryPose::apply(const MovingState& state, const std::array<double, 3>& origin,
		std::vector<Point>& points, std::vector<FaceElement>& faces, std::vector<RWGBase>& rwgs) const {
		double rotation[3][3];
		quaternionToMatrix(state.quat, rotation);
		const Vector3 position{state.position[0], state.position[1], state.position[2]};
		const auto translation = difference(position, origin);
		const auto transform = [&](const Point& reference) {
			Point transformed = rotatePoint(rotation, reference);
			transformed.x += translation[0];
			transformed.y += translation[1];
			transformed.z += translation[2];
			return transformed;
		};
		for (std::size_t i = 0; i < points.size(); ++i) {
			points[i] = transform(vertices_[i]);
		}
		for (std::size_t i = 0; i < faces.size(); ++i) {
			faces[i].triangleCenter = transform(faceCenters_[i]);
			faces[i].externalNormalVector = rotatePoint(rotation, faceNormals_[i]);
		}
		for (std::size_t i = 0; i < rwgs.size(); ++i) {
			rwgs[i].edgeCenterCenter = transform(edgeCenters_[i]);
		}
	}

	std::vector<GeometryObservation> computeGeometryObservations(const std::vector<MovingState>& states,
		double thetaDeg, double phiDeg, double radarRangeM) {
		if (states.empty()) {
			throw std::invalid_argument("Geometry motion requires at least one pose.");
		}

		const double theta = thetaDeg * Pi / 180.0;
		const double phi = normalizePhiDegLocal(phiDeg) * Pi / 180.0;
		const double sinTheta = std::sin(theta);
		const Vector3 radarPosition{radarRangeM * (sinTheta * std::cos(phi)),
			radarRangeM * (sinTheta * std::sin(phi)), radarRangeM * std::cos(theta)};
		const Vector3 origin{states.front().position[0], states.front().position[1], states.front().position[2]};
		const auto radarFromOrigin = difference(radarPosition, origin);

		std::vector<GeometryObservation> observations;
		observations.reserve(states.size());
		EMSource polarization;
		for (std::size_t i = 0; i < states.size(); ++i) {
			const auto& state = states[i];
			if (i > 0 && !(state.time_s > states[i - 1].time_s)) {
				throw geometryFrameError(i, "trajectory times must be strictly increasing");
			}

			const Vector3 position{state.position[0], state.position[1], state.position[2]};
			const auto delta = difference(position, origin);
			const auto toRadar = difference(radarFromOrigin, delta);
			GeometryObservation observation;
			observation.range = std::hypot(toRadar[0], toRadar[1], toRadar[2]);
			if (!std::isfinite(observation.range) || observation.range <= kRangeEps) {
				throw geometryFrameError(i, "range to the radar must be finite and positive");
			}
			const auto& n = observation.direction = { toRadar[0] / observation.range,
				toRadar[1] / observation.range, toRadar[2] / observation.range };
			vectorToThetaPhiDeg(n, observation.thetaDeg, observation.phiDeg);

			Vector3 vertical{};
			if (i == 0) {
				polarization.initPW(0.0, observation.thetaDeg, observation.phiDeg);
				vertical = { polarization.vTh(0), polarization.vTh(1), polarization.vTh(2) };
			}
			else {
				const auto& first = observations.front();
				const auto& previous = observations.back();
				const auto directionDifference = difference(n, first.direction);
				// Equivalent to n dot (radar - origin) minus the initial range.
				observation.phaseCorrectionDistance = (-0.5 * first.range) *
					dotVector(directionDifference, directionDifference);
				observation.rangeDelta = (dotVector(delta, delta) - 2.0 * dotVector(radarFromOrigin, delta)) /
					(observation.range + first.range);
				if (!std::isfinite(observation.phaseCorrectionDistance) || !std::isfinite(observation.rangeDelta)) {
					throw geometryFrameError(i, "non-finite distance change");
				}

				const double denominator = 1.0 + dotVector(previous.direction, n);
				if (denominator <= kRangeEps) {
					throw geometryFrameError(i, "adjacent lines of sight are nearly opposite. Reduce the trajectory step");
				}
				// Smallest rotation between the two sight lines, applied to a tangent vector.
				const double factor = dotVector(previous.vertical, n) / denominator;
				for (std::size_t axis = 0; axis < vertical.size(); ++axis) {
					vertical[axis] = previous.vertical[axis] - factor * (previous.direction[axis] + n[axis]);
				}
			}

			const double longitudinal = dotVector(vertical, n);
			for (std::size_t axis = 0; axis < vertical.size(); ++axis) {
				vertical[axis] -= longitudinal * n[axis];
			}
			observation.vertical = normalizeVector(vertical);
			polarization.crossPW(observation.vertical.data(), n.data(), observation.horizontal.data());
			observations.push_back(observation);
		}
		return observations;
	}

	std::array<double, 3> normalizeVector(const std::array<double, 3>& v) {
		const double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
		if (n <= kRangeEps) {
			throw std::runtime_error("Cannot normalize zero-length vector.");
		}
		return { v[0] / n, v[1] / n, v[2] / n };
	}

	std::array<double, 3> rotateGlobalToBody(
		const double R[3][3],
		const std::array<double, 3>& vGlobal)
	{
		return {
			R[0][0] * vGlobal[0] + R[1][0] * vGlobal[1] + R[2][0] * vGlobal[2],
			R[0][1] * vGlobal[0] + R[1][1] * vGlobal[1] + R[2][1] * vGlobal[2],
			R[0][2] * vGlobal[0] + R[1][2] * vGlobal[1] + R[2][2] * vGlobal[2]
		};
	}

	void vectorToThetaPhiDeg(
		const std::array<double, 3>& v,
		double& thetaDeg,
		double& phiDeg)
	{
		const std::array<double, 3> u = normalizeVector(v);
		const double z = std::max(-1.0, std::min(1.0, u[2]));
		thetaDeg = std::acos(z) * 180.0 / Pi;
		phiDeg = normalizePhiDegLocal(std::atan2(u[1], u[0]) * 180.0 / Pi);
		if (isThetaPoleLocal(thetaDeg)) {
			phiDeg = 0.0;
		}
	}

	MovingAngleSample computeMovingAngleSample(
		const MovingState& state,
		const std::array<double, 3>& radarPos)
	{
		const std::array<double, 3> rangeVec = {
			radarPos[0] - state.position[0],
			radarPos[1] - state.position[1],
			radarPos[2] - state.position[2]
		};
		const double range = std::sqrt(
			rangeVec[0] * rangeVec[0] +
			rangeVec[1] * rangeVec[1] +
			rangeVec[2] * rangeVec[2]);
		if (range <= kRangeEps) {
			throw std::runtime_error("Moving target range is too small.");
		}

		const std::array<double, 3> rGlobal{
			rangeVec[0] / range, rangeVec[1] / range, rangeVec[2] / range
		};
		double R[3][3];
		quaternionToMatrix(state.quat, R);
		const std::array<double, 3> rBody = rotateGlobalToBody(R, rGlobal);

		MovingAngleSample sample;
		sample.time_s = state.time_s;
		sample.pos[0] = state.position[0];
		sample.pos[1] = state.position[1];
		sample.pos[2] = state.position[2];
		sample.range = range;
		vectorToThetaPhiDeg(rGlobal, sample.thetaGlobalDeg, sample.phiGlobalDeg);
		vectorToThetaPhiDeg(rBody, sample.thetaBodyDeg, sample.phiBodyDeg);
		return sample;
	}

	std::vector<MovingAngleSample> computeMovingAngleSamples(
		const std::vector<MovingState>& states,
		const std::array<double, 3>& radarPos)
	{
		std::vector<MovingAngleSample> samples;
		samples.reserve(states.size());
		for (const auto& state : states) {
			samples.push_back(computeMovingAngleSample(state, radarPos));
		}
		return samples;
	}

	std::vector<MovingAngleSample> mergeMovingAngleSamples(
		const std::vector<MovingAngleSample>& samples,
		double mergeTolDeg)
	{
		if (mergeTolDeg <= 0.0) {
			throw std::runtime_error("Moving angle merge tolerance must be positive.");
		}

		std::vector<MovingAngleSample> uniqueSamples;
		for (auto sample : samples) {
			if (isThetaPoleLocal(sample.thetaBodyDeg)) {
				sample.phiBodyDeg = 0.0;
			}

			bool exists = false;
			for (const auto& kept : uniqueSamples) {
				if (std::abs(sample.thetaBodyDeg - kept.thetaBodyDeg) <= mergeTolDeg &&
					deltaPhiDeg(sample.phiBodyDeg, kept.phiBodyDeg) <= mergeTolDeg) {
					exists = true;
					break;
				}
			}
			if (!exists) {
				uniqueSamples.push_back(sample);
			}
		}
		return uniqueSamples;
	}
}
