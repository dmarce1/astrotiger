// Benchmark overlay only. One process per HPX locality, one DWD interval in flight.
#pragma once

#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

#include <sys/resource.h>

namespace merger_probe {

using Clock = std::chrono::steady_clock;
inline std::atomic<std::size_t> cpuPoints{}, devicePoints{}, compactPatches{};
inline std::size_t retries{}, fallbacks{};

// One atomic addition per patch, including work submitted before a rejection.
struct Source {
    bool device;
    std::size_t points = 0;
    ~Source() {
        (device ? devicePoints : cpuPoints).fetch_add(points, std::memory_order_relaxed);
    }
};

inline long highWater() {
    rusage info{};
    if (getrusage(RUSAGE_SELF, &info))
        throw std::runtime_error("Cannot read DWD resident high water");
    return info.ru_maxrss * 1024L;    // Linux
}

inline double seconds(Clock::time_point begin, Clock::time_point end) {
    return std::chrono::duration<double>(end - begin).count();
}

struct Owner {
    Clock::time_point start = Clock::now();
    void finish(std::size_t site) const {
        double const elapsed = seconds(start, Clock::now());
        std::fprintf(stderr, "merger_owner site=%zu owner_s=%.17g rss=%ld retries=%zu "
            "fallbacks=%zu cpu_points=%zu device_points=%zu compact_patches=%zu\n",
            site, elapsed, highWater(), retries, fallbacks, cpuPoints.exchange(0),
            devicePoints.exchange(0), compactPatches.exchange(0));
        retries = fallbacks = 0;
    }
};

// Untimed diagnostic replay only. Store in solver order to permit streaming
// comparisons without allocating a second copy of the DG state.
inline void snapshot(auto const &mesh, auto const &rates, std::filesystem::path const &path) {
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(path, std::ios::binary | std::ios::noreplace);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        auto const &u = mesh.state(p);
        auto const partial = mesh.species(p);
        for (int i = 0; i < box.volume(); ++i) {
            std::array<double, 20> row{};
            row[0] = level;
            for (int d = 0; d < 3; ++d)
                row[1 + d] = box.lowerBound(d) + i / box.strides()[d] % box.span(d);
            row[4] = rates[p][i] == 0;
            row[5] = u[4][0][i];
            row[6] = u.equilibriumGas(partial, i).pressure;
            for (int s = 0; s < 13; ++s)
                row[s + 7] = partial[s * box.volume() + i];
            out.write(reinterpret_cast<char const *>(row.data()), sizeof(row));
        }
    }
    out.close();
}

struct Interval {
    Clock::time_point start = Clock::now(), advanced{}, adapted{}, diagnosed{}, traced{};
    bool changed = false;
    long regridHwm = 0;

    void finish(int cycle, auto const &mesh, auto const &step, std::filesystem::path const &dir,
        bool saved, bool screen, bool compact) const {
        auto const end = Clock::now();
        std::array<std::size_t, 15> counts{};
        for (auto const &[level, box] : mesh.layout())
            counts.at(level) += box.volume();
        auto const checkpoint = saved ? std::filesystem::file_size(dir / "restart.h5") : 0;
        std::string levels;
        for (int l = 0; l <= mesh.maxLevel(); ++l)
            levels += (l ? "," : "") + std::to_string(counts.at(l));
        std::fprintf(stderr, "merger_step cycle=%d levels=%s updates=%zu fine_steps=%zu "
            "advance_s=%.17g adapt_s=%.17g orbit_s=%.17g history_s=%.17g checkpoint_s=%.17g "
            "regrid=%d rss=%ld regrid_hwm=%ld checkpoint_bytes=%zu transfer_bytes=%zu "
            "transfer_packets=%zu gravity_packets=%zu screen=%d compact_build=%d\n",
            cycle, levels.c_str(), step.updates, step.fineSteps, seconds(start, advanced),
            seconds(advanced, adapted), seconds(adapted, diagnosed), seconds(diagnosed, traced),
            seconds(traced, end), int(changed), highWater(), regridHwm,
            std::size_t(checkpoint), step.transferBytes, step.transferPackets, step.gravityPackets,
            int(screen), int(compact));
    }
};

}    // namespace merger_probe
