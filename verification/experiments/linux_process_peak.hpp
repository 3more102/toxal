#pragma once

#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>

namespace thermal_witness {

// Linux /proc labels these values "kB" but reports KiB.
inline std::uint64_t peak_virtual_kib() {
    std::ifstream status("/proc/self/status");
    std::string label;
    while (status >> label) {
        if (label == "VmPeak:") {
            std::uint64_t value = 0;
            std::string unit;
            if ((status >> value >> unit) && value > 0 && unit == "kB") return value;
            break;
        }
        std::getline(status, label);
    }
    throw std::runtime_error("Missing Linux VmPeak measurement");
}


struct CurrentProcessMemory {
    std::uint64_t rss_kib{};
    std::uint64_t virtual_kib{};
};

inline CurrentProcessMemory current_process_memory() {
    std::ifstream status("/proc/self/status");
    CurrentProcessMemory result;
    std::string label, unit;
    while (status >> label) {
        if (label == "VmRSS:" || label == "VmSize:") {
            auto& value = label == "VmRSS:" ? result.rss_kib : result.virtual_kib;
            if (!(status >> value >> unit) || unit != "kB") break;
            if (result.rss_kib && result.virtual_kib) return result;
        }
        std::getline(status, label);
    }
    throw std::runtime_error("Missing Linux resident or virtual-memory sample");
}

} // namespace thermal_witness
