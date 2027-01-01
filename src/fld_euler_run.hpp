#pragma once

#include <string_view>

namespace problems {
struct Run;

inline constexpr std::string_view fldEulerModes[]{"pulse", "tube"};
void runFldEuler(Run const &run);

}    // namespace problems
