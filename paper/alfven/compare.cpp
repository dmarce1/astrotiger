// Repeat the integrated oblique-wave test, retaining separate component errors.
#include <cmath>
#include <cstdio>
#include <numbers>
#include <stdexcept>

#include "hyper_subgrid.hpp"
#include "mhd_problems.hpp"
#include "mhd_state.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

template <int n>
void compare(RiemannSolver const solver, MhdCleaning const cleaning) {
    globalOptions.hydro.mhdCleaning = cleaning;
    globalOptions.hydro.mhdSolver = solver;
    HyperSubgrid<double, 2, n, 3, Rk3Stage3<double>, MHDState> grid;
    grid.initialize([](auto const &x) { return mhd::alfvenWave(x); });
    double constexpr end = 0.25 / std::numbers::sqrt2;
    int steps = 0;
    for (double t = 0; t < end; ++steps) {
        double const dt = grid.template advanceHydro<false>(t, end);
        if (!(t + dt > t)) {
            throw std::runtime_error("Non-advancing Alfven step");
        }
        t += dt;
    }

    auto const &u = grid.state();
    double const h = std::numbers::pi / n;
    double const sinc = std::sin(h) / h;
    double mass = 0, velocity = 0, momentum = 0, magnetic = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int const k = i * n + j;
            auto const exact = mhd::alfvenWave({(i + 0.5) / n, (j + 0.5) / n}, end);
            double const mz = u[2][0][k];
            double const rho = u[3][0][k];
            double const bz = u[7][0][k];
            if (!(rho > 0)) {
                throw std::runtime_error("Nonpositive mean density");
            }
            double const mean = sinc * sinc * exact[2];
            mass += std::abs(rho - 1);
            velocity += std::abs(mz / rho - mean);
            momentum += std::abs(mz - mean);
            magnetic += std::abs(bz - sinc * sinc * exact[7]);
        }
    }
    double constexpr cells = n * n;
    std::printf("%s,%s,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g\n",
        solver == RiemannSolver::hll ? "hll" : "hlld", cleaning == MhdCleaning::ct ? "ct" : "glm",
        n, steps, mass / cells,
        velocity / cells, momentum / cells, magnetic / cells, (momentum + magnetic) / (2 * cells));
}

int main() {
    std::puts("solver,cleaning,width,steps,rho_l1,mz_over_rho_l1,mz_l1,bz_l1,mean_l1");
    for (auto const solver : {RiemannSolver::hll, RiemannSolver::hlld}) {
        for (auto const cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
            compare<8>(solver, cleaning);
            compare<16>(solver, cleaning);
            compare<32>(solver, cleaning);
        }
    }
}
