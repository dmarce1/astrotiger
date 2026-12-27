#pragma once

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "cuda_backend.hpp"

namespace bench {
inline bool verify_only = false;

template <typename F>
double single_wall(F const& f) {
    using Clock = std::chrono::steady_clock;
    auto const start = Clock::now();
    asm volatile("" ::: "memory");
    f();
    asm volatile("" ::: "memory");
    return std::chrono::duration<double, std::micro>(Clock::now() - start).count();
}

template <typename Cpu, typename Gpu>
void measure(std::string const& family, std::string const& kernel, std::string const& variant,
    int side, std::size_t cells, std::string scope, Cpu const& cpu, Gpu const& gpu, double error) {
    std::string const key = family + "/" + kernel + "/" + variant + "/" + std::to_string(side);
    if (verify_only || !std::isfinite(error) || error < 0 || error > 1e-8)
        std::fprintf(stderr, "CHECK %s %.10g\n", key.c_str(), error);
    if (!std::isfinite(error) || error < 0 || error > 1e-8)
        throw std::runtime_error("Mismatch in " + key + ", error = " + std::to_string(error));
    if (verify_only)
        return;
    // Discard one sample from each path after checking the states.
    double const c = cpu();
    auto const start = astro_cuda::transfers();
    double const g = gpu();
    if (astro_cuda::transfers().downloads == start.downloads)
        throw std::runtime_error("No GPU download in wall measurement " + key);
    int const n = std::max(c, g) > 100000. ? 5 : 9;
    for (int k = 0; k < n; ++k) {
        bool const first = (k & 1) == 0;
        auto const before = astro_cuda::transfers();
        double const a = first ? cpu() : gpu();
        double const b = first ? gpu() : cpu();
        auto const after = astro_cuda::transfers();
        double const tc = first ? a : b, tg = first ? b : a;
        if (!(tc > 0 && tg > 0 && std::isfinite(tc) && std::isfinite(tg)))
            throw std::runtime_error("Invalid timing for " + key);
        std::printf("%s,%s,%s,%d,%zu,%s,%d,%d,%.12g,%.12g,%.12g,%.10g,%d,%d,%zu,%zu,%zu,%zu\n",
            family.c_str(), kernel.c_str(), variant.c_str(), side, cells, scope.c_str(), k + 1,
            int(first), tc, tg, tc / tg, error, 1, 1, after.uploads - before.uploads,
            after.downloads - before.downloads, after.bytesToDevice - before.bytesToDevice,
            after.bytesToHost - before.bytesToHost);
    }
    std::fflush(stdout);
}
}    // namespace bench
