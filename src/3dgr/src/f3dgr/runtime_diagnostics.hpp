#pragma once
#include <cstdlib>
#include <stdexcept>
#include <string>

namespace f3dgr::diagnostics {
// Process-wide options: read once, before workers start. These only control
// redundant audits and telemetry, never candidate acceptance or output closure.
inline bool readSwitch(const char* name) {
    const char* value = std::getenv(name);
    if (!value || std::string(value) == "0") return false;
    if (std::string(value) == "1") return true;
    throw std::invalid_argument(std::string(name) + " must be 0 or 1");
}
inline bool runtimeChecks() {
    static const bool enabled = readSwitch("MYGR_RUNTIME_CHECKS");
    return enabled;
}
inline bool componentProfile() {
    static const bool enabled = readSwitch("MYGR_COMPONENT_PROFILE");
    return enabled;
}
} // namespace f3dgr::diagnostics
