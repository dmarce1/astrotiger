#pragma once

#include <array>
#include <cstdint>
#include <ctime>
#include <stdexcept>

// Private single-thread process. No per-interaction timer.
namespace diagnostic {
struct Level {
    double translations{};
    std::uint64_t packets{}, occupied{}, scalar{};
};
struct Totals {
    double upward{}, root{}, shift{}, direct{}, evaluate{}, gauge{};
    std::uint64_t directPairs{};
    std::array<Level, 12> levels{};
};
inline Totals data{};
inline Level* current{};

inline double cpu() {
    timespec ts;
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts))
        throw std::runtime_error("thread CPU clock");
    return ts.tv_sec + 1.e-9 * ts.tv_nsec;
}
}    // namespace diagnostic
