#pragma once

#include <array>
#include <cstdint>
#include <limits>

namespace opacity_tables {

// GN93hz prints log10(kappa) to three decimal places. Keep all those digits,
// with the same marker for 9.999 and the omitted high-density tails.
struct Table {
    double X;
    std::int16_t milliDex[70][19];
};

struct TopsRow {
    double logT;
    std::uint8_t first;
    std::uint8_t last;
    std::uint16_t offset;    // Add the global density index to address this packed row.
};

using TopsTable = std::int32_t[1729];
inline constexpr auto missing = std::numeric_limits<std::int32_t>::min();

inline constexpr int densityFirstBin = -24;
inline constexpr int temperatureFirstBin = 240;
inline constexpr int temperatureLastBin = 565;
using TemperatureRows = std::array<std::uint8_t, temperatureLastBin - temperatureFirstBin + 1>;

extern double const logDensities[39];
extern TopsRow const temperatures[73];
extern TemperatureRows const temperatureRows;

extern Table const z0000[10];
extern Table const z0001[10];
extern Table const z0003[10];
extern Table const z0010[10];
extern Table const z0020[10];
extern Table const z0040[10];
extern Table const z0100[10];
extern Table const z0200[10];
extern Table const z0300[10];
extern Table const z0400[10];
extern Table const z0600[9];
extern Table const z0800[9];
extern Table const z1000[8];

extern TopsTable const p0000[10];
extern TopsTable const p0001[10];
extern TopsTable const p0003[10];
extern TopsTable const p0010[10];
extern TopsTable const p0020[10];
extern TopsTable const p0040[10];
extern TopsTable const p0100[10];
extern TopsTable const p0200[10];
extern TopsTable const p0300[10];
extern TopsTable const p0400[10];
extern TopsTable const p0600[9];
extern TopsTable const p0800[9];
extern TopsTable const p1000[8];

extern TopsTable const s0000[10];
extern TopsTable const s0001[10];
extern TopsTable const s0003[10];
extern TopsTable const s0010[10];
extern TopsTable const s0020[10];
extern TopsTable const s0040[10];
extern TopsTable const s0100[10];
extern TopsTable const s0200[10];
extern TopsTable const s0300[10];
extern TopsTable const s0400[10];
extern TopsTable const s0600[9];
extern TopsTable const s0800[9];
extern TopsTable const s1000[8];

}    // namespace opacity_tables
