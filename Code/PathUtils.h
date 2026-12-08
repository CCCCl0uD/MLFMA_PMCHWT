#pragma once
#ifndef PATHUTILS_H
#define PATHUTILS_H

#include <chrono>
#include <ctime>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

inline std::string getCurrentTimeString() {
	auto now = std::chrono::system_clock::now();
	std::time_t now_time = std::chrono::system_clock::to_time_t(now);
	std::tm local_tm;
	localtime_s(&local_tm, &now_time);
	std::ostringstream oss;
	oss << std::put_time(&local_tm, "%Y%m%d_%H%M%S");
	return oss.str();
}

inline std::string getParentPath(const std::string& filePath) {
	const auto parent = std::filesystem::path(filePath).parent_path();
	return parent.empty() ? "." : parent.string();
}

inline std::filesystem::path resolveBatchInputPath(const std::filesystem::path& input,
	const std::filesystem::path& configDirectory) {
	if (input.empty()) throw std::invalid_argument("Input path must not be empty");
	if (input.is_absolute()) return input;
	if (input.has_root_path())
		throw std::invalid_argument("Expected a complete absolute path or a configuration-relative path");
	if (input.native().find_first_of(std::filesystem::path("*?").native()) !=
		std::filesystem::path::string_type::npos)
		throw std::invalid_argument("Relative input paths must not contain wildcards");
	return configDirectory / input;
}

inline std::string getBaseName(const std::string& filePath) {
	std::string name = filePath;
	size_t pos1 = name.find_last_of("\\/");
	if (pos1 != std::string::npos) {
		name = name.substr(pos1 + 1);
	}
	size_t pos2 = name.find_last_of('.');
	if (pos2 != std::string::npos) {
		name = name.substr(0, pos2);
	}
	return name;
}

#endif // PATHUTILS_H
