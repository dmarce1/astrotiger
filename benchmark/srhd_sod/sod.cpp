// Run the built-in periodic SRHD tube and record the planar DG solution.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#include <hpx/hpx_init.hpp>

#include "dg/dg_tables.hpp"
#include "hyper_subgrid.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"
#include "srhd_problems.hpp"
#include "srhd_state.hpp"
#include "util.hpp"

namespace {

#ifdef USE_HLLC
constexpr auto solver = RiemannSolver::hllc;
constexpr char label[] = "hllc";
#else
constexpr auto solver = RiemannSolver::hll;
constexpr char label[] = "hll";
#endif

template <typename T, int D>
using Model = SRHDState<T, D, solver>;

template <int width>
void runTube() {
    using Clock = std::chrono::steady_clock;
    using Seconds = std::chrono::duration<double>;
    auto const start = Clock::now();
    constexpr int order = problems::kHydro.order;
    static_assert(order == 3 && width % 4 == 0);
    using RK = RungeKutta<double, order>::type;
    HyperSubgrid<double, 2, width, order, RK, Model> grid;
    grid.initialize(problems::srhdSod);
    grid.applyLimiter();
    auto const &cells = grid.state();
    auto const totals = [&] {
        std::array<double, 4> sum{};
        for (int field = 0; field < 4; ++field) {
            sum[field] = cells[field][0].sum() / (width * width);
        }
        return sum;
    };
    auto const initial = totals();
    constexpr double end = 0.125;
    int steps = 0;
    double time = 0;
    auto const beginAdvance = Clock::now();
    while (time < end) {
        time += grid.advanceHydro(time, end);
        ++steps;
    }
    auto const endAdvance = Clock::now();
    auto const final = totals();
    double drift = 0;
    for (int f = 0; f < 4; ++f) {
        drift = std::max(drift, std::abs(initial[f] - final[f]));
    }

    // Only x modes are needed. Verify all rows and discarded transverse modes.
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(std::string(label) + "_" + std::to_string(width) + ".csv");
    out << "i,S0,S1,S2,D0,D1,D2,e0,e1,e2\n" << std::setprecision(17);
    double transverse = 0;
    for (int i = 0; i < width; ++i) {
        out << i;
        for (int f = 0; f < 4; ++f) {
            for (int m = 0; m < kModeSize<2, order>; ++m) {
                auto const &values = cells[f][m];
                bool const keep = f != 1 && dg_detail::gradedPowers<2, order>[m][1] == 0;
                double const value = keep ? values[i * width] : 0;
                for (int j = 0; j < width; ++j) {
                    double const diff = std::abs(values[i * width + j] - value);
                    if (!(diff < 1e-11)) {
                        throw std::runtime_error("Expected planar Sod solution");
                    }
                    transverse = std::max(transverse, diff);
                }
                if (keep) {
                    out << ',' << value;
                }
            }
        }
        out << '\n';
    }
    out.close();
    if (!(drift < 1e-10 && time == end && Model<double, 2>::adiabaticIndex() == 5. / 3)) {
        throw std::runtime_error("Invalid conservation, final time or adiabatic index");
    }
    double const wall = Seconds(Clock::now() - start).count();
    double const advance = Seconds(endAdvance - beginAdvance).count();
    std::printf("%s N=%d steps=%d drift=%.3e transverse=%.3e wall_s=%.9f advance_s=%.9f\n",
        label, width, steps, drift, transverse, wall, advance);
    std::fflush(stdout);
}

}    // namespace

int hpx_main(int, char **) {
    enableFPE();
    runTube<64>();
    runTube<128>();
    runTube<256>();
    return hpx::local::finalize();
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
