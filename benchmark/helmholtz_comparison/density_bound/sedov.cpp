#include <cmath>
#include <cstdio>
#include <stdexcept>

#include <hpx/hpx_init.hpp>

#include "helmholtz_state.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

using State = HelmholtzState<double, 2>;
using Grid = HyperSubgrid<double, 2, density_test::width, 3, RungeKutta<double, 3>::type,
    HelmholtzState, Degree::total>;

void save(char const *path, Grid const &grid) {
    auto *out = std::fopen(path, "w");
    if (!out) {
        throw std::runtime_error("Cannot save Sedov fields");
    }
    auto const &u = grid.state();
    constexpr int n = density_test::width;
    std::fprintf(out, "x,y,rho,mx,my,energy\n");
    for (int i = 0; i < n * n; ++i) {
        std::fprintf(out, "%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
            (i / n + 0.5) / n, (i % n + 0.5) / n, u[2][0][i], u[0][0][i], u[1][0][i], u[3][0][i]);
    }
    if (std::fclose(out)) {
        throw std::runtime_error("Sedov write failed");
    }
}

int hpx_main(int, char **) {
    namespace test = density_test;
    globalOptions.hydro.eos = "helmholtz";
    globalOptions.hydro.densityUnit = 1.e-4;
    Grid grid;
    auto const ambient = State::fromPrimitive(1, {0, 0}, 1.e-4);
    auto blast = ambient;
    blast.back() += 0.25 * test::width * test::width;
    grid.initialize([&](auto const &x) {
        return problems::sedovCenter(x, test::width) ? blast : ambient;
    });
    grid.applyLimiter();
    std::printf("flux=%s\nbound=%d\n", measurement::useHll ? "hll" : "hllc", int(test::enabled));
    std::printf("neighbors=%d\n", !test::enabled ? 0 : (test::diagonals ? 8 : 4));
    std::printf("common=%d\n", int(test::common));
    if (test::smooth) {
        std::printf("transition=%.17g\n", test::transition);
    }
    save("initial.csv", grid);
    double t = 0;
    int n = 0;
    while (t < 0.1) {
        test::peak = 0;
        double const dt = grid.advanceHydro(t, 0.1);
        if (!(t + dt > t)) {
            throw std::runtime_error("Sedov step stalled");
        }
        std::printf("cfl,%d,%.17g,%.17g,%.17g,%.17g\n", n, t, dt, test::peak, test::ratio);
        t += dt;
        ++n;
    }
    save("final.csv", grid);
    if (test::smooth) {
        std::printf("coupled_zero=%zu\nretained=%zu\n", test::coupledZero, test::retained);
    }
    std::printf("zero_scales=%zu\nring_resets=%zu\n", test::zero, test::ringResets);
    std::printf("checks,%zu,%zu,%zu,%.17g\n", test::checked, test::limited, test::flattened, test::worst);
    std::printf("steps=%d time=%.17g\n", n, t);
    return hpx::local::finalize();
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
