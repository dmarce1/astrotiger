#pragma once

#include <string>
#include <string_view>

#include "problems.hpp"

namespace problems {

inline constexpr int kNodalOrder = 4;
void checkNodalHydro(Options const &options, std::string_view name);
void runNodalHydro(Run const &run, std::string const &base);

}    // namespace problems
