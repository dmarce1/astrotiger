// Compare accepted timesteps and every final Euler mode before timing either binary.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace {

template <typename Scheme>
void runCase(char const* name, double v, std::ofstream& check) {
    constexpr int width = 35;
    constexpr int count = 4;
    using Gas = EulerStateHLLC<double, 2>;
    HyperSubgrid<double, 2, width, 3, Scheme, EulerStateHLLC> grid;
    grid.initialize([v](auto const& x) {
        double const rho = 1. + 0.02 * std::sin(2 * std::numbers::pi * (x[0] + x[1]));
        Gas u;
        u.setDensity(rho);
        u.setMomentum({rho * v, -rho * v});
        u.setEnergy(1.5 + rho * v * v);
        u.setTau(Gas::entropyTracer(1.5));
        return u;
    });
    auto const totals = [&] {
        std::array<double, 4> total{};
        for (int f = 0; f < 4; ++f)
            for (auto x : grid.state()[f][0])
                total[f] += x;
        return total;
    };
    auto const before = totals();
    auto const step = [&] {
        double const dt = grid.beginStep();
        if constexpr (std::is_same_v<Scheme, Ader>) {
            grid.aderStep(dt);
        } else {
            for (int s = 0; s < Scheme::stageCount(); ++s)
                grid.subStep(dt, s);
            grid.endStep();
        }
        return dt;
    };
    std::array<double, count + 1> dt;
    dt[0] = step();
    using Clock = std::chrono::steady_clock;
    bool const timing = !check.is_open();
    auto const start = timing ? Clock::now() : Clock::time_point{};
    for (int s = 1; s <= count; ++s)
        dt[s] = step();
    auto const end = timing ? Clock::now() : start;
    auto const after = totals();
    for (int f = 0; f < 4; ++f) {
        if (std::abs(after[f] - before[f]) > 1.e-12 * std::max(1., std::abs(before[f])))
            throw std::runtime_error("Euler conservation failure");
    }
    std::uint64_t hash = 0;
    auto const record = [&](double x) {
        if (!std::isfinite(x))
            throw std::runtime_error("Nonfinite coefficient");
        if (!timing)
            check.write(reinterpret_cast<char const*>(&x), sizeof(x));
        hash = 31 * hash + std::bit_cast<std::uint64_t>(x);
    };
    for (auto x : dt) {
        if (!(x > 0))
            throw std::runtime_error("Invalid timestep");
        record(x);
    }
    for (auto const& field : grid.state())
        for (auto const& row : field)
            for (auto x : row)
                record(x);
    if (timing)
        std::cout << name << ',' << count << ','
                  << std::chrono::duration_cast<std::chrono::nanoseconds>(end - start).count()
                  << ',' << hash << '\n';
}

int run(hpx::program_options::variables_map& options) {
    std::ofstream check;
    if (options.count("dump")) {
        check.exceptions(std::ios::badbit | std::ios::failbit);
        check.open(options["dump"].as<std::string>(), std::ios::binary);
    }
    runCase<Rk3Stage3<double>>("rk_wind", 4., check);
    runCase<Rk3Stage3<double>>("rk_slow", 0.125, check);
    runCase<Ader>("ader_wind", 4., check);
    runCase<Ader>("ader_slow", 0.125, check);
    if (check.is_open())
        check.close();
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char** argv) {
    hpx::program_options::options_description options("Periodic Euler comparison");
    options.add_options()("dump", hpx::program_options::value<std::string>(), "Write binary output");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=4194304"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
