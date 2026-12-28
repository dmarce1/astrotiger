#pragma once

#include <array>
#include <bit>
#include <chrono>
#include <cstddef>

namespace mg {

// One HPX driver task per locality. A task can move between worker threads.
using Clock = std::chrono::steady_clock;
enum Phase { smooth, face, restrictDefect, prolong, remap, boundary, source, restore, residual,
    fold, chain, vote, phases };
inline bool enabled = false;
inline int direct = 0;    // 0 = original, 1 = periodic halos, 2 = also non-halo transfers.
inline constexpr int bins = 12;
struct Sample {
    std::array<double, phases> ms{};
    std::array<double, bins> faceMs{}, calls{}, packets{}, bytes{};
    double reductions = 0, transfers = 0;
};
inline Sample sample;
inline double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

// Exclusive phase times. Charge a nested scope to its own phase only.
struct Timer {
    static inline Timer *current = nullptr;
    Phase phase;
    Timer *outer = nullptr;
    Clock::time_point begin;
    double nested = 0;
    int bin;
    explicit Timer(Phase p, int width = 0) : phase(p), bin(std::bit_width(unsigned(width))) {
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
            if (phase == face)
                sample.faceMs[bin] += own;
            if (outer)
                outer->nested += total;
            current = outer;
        }
    }
};

struct Halo {
    std::size_t const &bytes, &packets;
    std::size_t b0, p0;
    Timer timer;
    Halo(int width, std::size_t const &b, std::size_t const &p)
      : bytes(b), packets(p), b0(b), p0(p), timer(face, width) {}
    ~Halo() {
        if (enabled) {
            int const i = timer.bin;
            sample.calls[i] += 1;
            sample.bytes[i] += bytes - b0;
            sample.packets[i] += packets - p0;
        }
    }
};
}    // namespace mg
