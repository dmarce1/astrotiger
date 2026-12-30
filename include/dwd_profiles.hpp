#pragma once

#include <array>
#include <string>

#include "scf.hpp"

namespace dwd {

// Write the two individually relaxed MESA-format inputs to a fresh directory.
// Set both p.star[].mesaProfile paths beforehand to import the thermal profiles.
// Returns peak temperatures in K, with p ready for white_dwarf::solve.
std::array<double, 2> profiles(scf::Parameters& p, std::string const& directory);

}    // namespace dwd
