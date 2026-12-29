#pragma once

#include <array>
#include <chrono>
#include <cstddef>

namespace mg {
// The benchmark has one driver task per locality. No locks or collectives
// are added to the traced solve.
using Clock = std::chrono::steady_clock;
inline double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

enum Phase { smooth, interior, halo, haloWait, restrictDefect, prolong, remap, remapWait,
    source, restore, residual, fold, scalarLink, vote, boundary, moment, momentLink, broadcast,
    phases };
enum Mode { base, stride, fewer, scalar, moments, both, combined, delayed, modes };
inline Mode mode = base;
inline bool spaced() { return mode == stride || mode == fewer || mode == combined; }
inline bool sums() { return mode == scalar || mode == both || mode == combined; }
inline bool expansion() { return mode == moments || mode == both || mode == combined; }

struct Traffic {
    std::size_t sends = 0, bytes = 0, cross = 0, crossBytes = 0;
};
struct Sample {
    std::array<double, phases> ms{};
    std::array<Traffic, phases> traffic{};
    std::array<double, 4> haloMs{}, remapMs{};
    int maxima = 0, sums = 0;
};
inline Sample sample;
inline bool enabled = false;
inline int perNode = 1;

struct Timer {
    inline static Timer *current = nullptr;
    Phase phase;
    int width;
    Timer *outer = nullptr;
    Clock::time_point begin;
    double nested = 0;
    explicit Timer(Phase tag, int n = 0) : phase(tag), width(n) {
        if (enabled) {
            outer = current;
            current = this;
            begin = Clock::now();
        }
    }
    ~Timer() {
        if (enabled) {
            double const total = elapsed(begin);
            double const own = total - nested;
            sample.ms[phase] += own;
            if (width >= 32) {
                int const i = width == 32 ? 0 : width == 64 ? 1 : width == 128 ? 2 : 3;
                if (phase == halo || phase == haloWait)
                    sample.haloMs[i] += own;
                else
                    sample.remapMs[i] += own;
            }
            if (outer)
                outer->nested += total;
            current = outer;
        }
    }
};

inline void account(int from, int to, std::size_t bytes) {
    if (enabled) {
        auto &cost = sample.traffic[Timer::current->phase];
        ++cost.sends;
        cost.bytes += bytes;
        if (from / perNode != to / perNode) {
            ++cost.cross;
            cost.crossBytes += bytes;
        }
    }
}
}    // namespace mg
