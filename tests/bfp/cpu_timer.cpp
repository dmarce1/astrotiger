#include <array>
#include <cstddef>
#include <stdexcept>

#include "cpu_timer.hpp"

int main() {
    // Vary the simulated batch duration to catch a fixed number of warmups
    // and ensure only the next batch is reported, even after a kernel switch.
    constexpr std::array<double, 9> elapsed{
        2'000'000, 2'000'000, 2'000'000, 101,
        5'999'999, 500'000, 202,
        7'000'000, 303};
    std::size_t i = 0;
    auto const batch = [&](std::size_t passes) {
        if (passes != 23) throw std::runtime_error("changed calibrated pass count");
        return elapsed.at(i++);
    };
    for (double expected : {101, 202, 303}) {
        if (cpu_bench::warmed_sample_ns(batch, 23) != expected)
            throw std::runtime_error("unexpected timed batch");
    }
    return i == elapsed.size() ? 0 : 1;
}
