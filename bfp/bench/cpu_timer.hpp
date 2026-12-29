#pragma once

#include <cstddef>

namespace cpu_bench {

// Two double inputs and one output occupy at most 24 KiB per kernel.
// Use only complete blocks and give native arrays the same element count.
inline constexpr std::size_t target_values = 1024;

// A preceding AVX-512 kernel can leave the core at a different clock rate.
// Repeat this exact batch for at least 6 ms before *each* sample. Calibration
// alone is insufficient when the benchmark interleaves different kernels.
template <class Batch>
double warmed_sample_ns(Batch const &elapsed_ns, std::size_t passes) {
    double warmup_ns = 0;
    while (warmup_ns < 6'000'000.0) {
        warmup_ns += elapsed_ns(passes);
    }
    return elapsed_ns(passes);
}

} // namespace cpu_bench
