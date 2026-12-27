#pragma once

#include <array>
#include <chrono>
#include <cstdint>

// Standalone single-threaded diagnostic. No timer inside the interaction loop.
namespace profile {
using Clock = std::chrono::steady_clock;

struct Totals {
    double upward = 0, root = 0, evaluate = 0, local = 0;
    std::array<double, 16> m2l{};
    std::array<std::uint64_t, 16> calls{}, packets{}, occupied{};
};
inline Totals totals;

inline auto now() {
    return Clock::now();
}

inline double ms(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(now() - start).count();
}
}    // namespace profile
