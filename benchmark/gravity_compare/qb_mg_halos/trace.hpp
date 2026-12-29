#pragma once

#include <array>
#include <bit>
#include <chrono>
#include <cstddef>

namespace halo {
using Clock = std::chrono::steady_clock;
inline double ms(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

enum Mode { base, pair, small, cut32, four, small32, skip64, skip128, skipPair,
    pre, post, one, thin, fine, onePair, finePair, skipOne, skipFine, modes };
inline Mode mode = base;
inline bool fuse(int width) {
    return mode == pair || mode == skipPair || mode >= onePair ||
        ((mode == small || mode == small32) && width <= 64);
}
inline int planes(int width) {
    bool const group = mode == four || (width == 128 && mode == skip128) ||
        (width == 64 && (mode == skip64 || mode == skipPair || mode == skipOne || mode == skipFine));
    return group ? 4 : 2;
}
inline int sweeps(int width, int owners, int n, bool after) {
    bool const half = mode == one || mode == onePair || mode == skipOne ||
        ((mode == fine || mode == finePair || mode == skipFine) && width == n) ||
        (mode == thin && width / owners == 2 && width >= 32);
    return half || mode == (after ? post : pre) ? 1 : 2;
}

enum Phase { faces, waitFaces, redundant, down, waitDown, up, waitUp, waitingForReturn, other, phases };
struct Traffic {
    std::size_t sends = 0, bytes = 0, remote = 0, remoteBytes = 0;
};
struct Row {
    std::array<double, phases> time{};
    std::array<Traffic, 4> cost{};
    int rounds = 0;
};
inline std::array<Row, 9> rows;
inline bool trace = false;
inline int perHost;
inline int bin(int m) {
    return m ? std::countr_zero(unsigned(m)) : 0;
}

// Timers are exclusive on the single driver. HPX servicing can run
// during a wait. Never charge an inactive fine owner for a network stall.
struct Timer {
    inline static Timer *top = nullptr;
    Phase phase;
    int level;
    Timer *parent = nullptr;
    Clock::time_point start;
    double child = 0;
    explicit Timer(Phase p, int width = 0) : phase(p), level(bin(width)) {
        if (trace) {
            parent = top;
            top = this;
            start = Clock::now();
        }
    }
    ~Timer() {
        if (trace) {
            double const elapsed = ms(start);
            rows[level].time[phase] += elapsed - child;
            if (parent)
                parent->child += elapsed;
            top = parent;
        }
    }
};

inline void count(int from, int to, std::size_t bytes) {
    if (!trace)
        return;
    auto const *t = Timer::top;
    auto const index = !t ? 3 : t->phase == faces ? 0 : t->phase == down ? 1 : 2;
    auto &cost = rows[t ? t->level : 0].cost[index];
    ++cost.sends;
    cost.bytes += bytes;
    if (from / perHost != to / perHost) {
        ++cost.remote;
        cost.remoteBytes += bytes;
    }
}
}    // namespace halo
