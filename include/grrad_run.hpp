#pragma once

#include <cstddef>
#include <iosfwd>
#include <string_view>

namespace grrad {

// Unit periodic box, c = G = 1. Times in coordinate light crossing units.
// The optional profile stream receives one final CSV, with x fastest.
void run(std::string_view mode, std::size_t cells, double finalTime, std::ostream &summary,
    std::ostream *profile = nullptr);

} // namespace grrad

namespace problems {
struct Run;
void runGrRad(Run const &request);
} // namespace problems
