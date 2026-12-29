#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <hpx/modules/runtime_local.hpp>

namespace wp {

using Clock = std::chrono::steady_clock;
using Packet = std::vector<double>;
inline double elapsed(Clock::time_point t) {
    return std::chrono::duration<double, std::milli>(Clock::now() - t).count();
}

enum Phase { prepare, moments, momentComm, faces, smooth, post, haloWait, replay, restrictOp,
    down, downWait, up, upWait, parked, interpolate, check, vote, restore, control, phases };
enum Metric { serialWall, taskWall, chunkSum, chunkMax, launches, chunks, distinct, sends, bytes,
    offNode, offBytes, rounds, checks, metrics };
struct Row {
    std::array<double, phases> ms{};
    std::array<double, metrics> count{};
};
inline std::array<Row, 9> rows;
inline int bin(int n) { return n ? std::countr_zero(unsigned(n)) : 0; }
inline bool enabled = false, defer = false, split = false;
inline std::size_t grain = 16384;
inline int perNode;

// Exactly one solver driver per process, possibly migrating between workers.
// Timers never wrap an individual worker callback and are exclusive.
struct Timer {
    static inline Timer *top = nullptr;
    Timer *parent = nullptr;
    Phase phase;
    int level;
    Clock::time_point start{};
    double nested = 0.;
    explicit Timer(Phase p, int width = 0) : phase(p), level(bin(width)) {
        if (enabled) {
            parent = top;
            top = this;
            start = Clock::now();
        }
    }
    ~Timer() {
        if (enabled) {
            double const ms = elapsed(start);
            rows[level].ms[phase] += ms - nested;
            if (parent)
                parent->nested += ms;
            top = parent;
        }
    }
};

inline void sent(int me, int peer, std::size_t size) {
    if (!enabled)
        return;
    auto &r = rows[Timer::top ? Timer::top->level : 0].count;
    ++r[sends];
    r[bytes] += size;
    if (me / perNode != peer / perNode) {
        ++r[offNode];
        r[offBytes] += size;
    }
}

// One private slot per logical chunk. Read after runPatches joins.
// Chunk durations are wall spans and may include preemption.
struct Work {
    struct alignas(64) Slot {
        Clock::time_point start;
        std::size_t id;
        double ms;
    };
    std::array<Slot, 4> slots;
    Clock::time_point start;
    std::size_t tasks;
    int n;
    Work(std::size_t count, int width) : tasks(count), n(width) {
        if (enabled)
            start = Clock::now();
    }
    void begin(std::size_t task) {
        if (enabled) {
            slots[task].id = hpx::get_local_worker_thread_num();
            slots[task].start = Clock::now();
        }
    }
    void finish(std::size_t task) {
        if (enabled)
            slots[task].ms = elapsed(slots[task].start);
    }
    ~Work() {
        if (!enabled)
            return;
        auto &r = rows[bin(n)].count;
        double const total = elapsed(start);
        if (tasks < 2) {
            r[serialWall] += total;
            return;
        }
        double longest = 0;
        for (std::size_t i = 0; i < tasks; ++i) {
            auto const &slot = slots[i];
            r[chunkSum] += slot.ms;
            longest = std::max(longest, slot.ms);
            bool first = true;
            for (std::size_t j = 0; j < i; ++j)
                first &= slot.id != slots[j].id;
            r[distinct] += first;
        }
        r[chunkMax] += longest;
        r[taskWall] += total;
        ++r[launches];
        r[chunks] += tasks;
    }
};
}    // namespace wp
