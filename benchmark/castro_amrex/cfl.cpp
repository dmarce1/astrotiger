// Measure the production state snapshot and CFL estimate together. With no
// argument, print hexadecimal timesteps for comparison without reading a clock.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

#include "hyper_subgrid.hpp"

namespace {

using Clock = std::chrono::steady_clock;

template <int D, int P>
void probe(int width, int cold, int repeats) {
    using Grid = HyperSubgrid<double, D, 0, P, typename RungeKutta<double, P>::type, EulerStateHLLC>;
    using Gas = EulerStateHLLC<double, D>;
    Box<D, int> const box(width);
    Grid grid(box, 1. / width);
    // Put the largest velocity for each direction in a different cell. Change
    // thermal energy only at cell boundaries, mixing both closures in one pack.
    grid.initialize([=](auto const &x) {
        Gas u;
        double const rho = 1 + x[0] / 16;
        int const j = int(width * x.back());
        bool const mixed = cold == 1 && (j % 3 == 0 || j == width - 1);
        bool const fallback = cold == 2 || mixed;
        double const thermal = fallback ? 0x1p-20 : 1.;
        u.setDensity(rho);
        double energy = thermal;
        for (int d = 0; d < D; ++d) {
            // Make a cold lane win the last direction even in the mixed case.
            double const peak = int(width * x[0]) == d ? .5 : 0.;
            double const boost = mixed && d == D - 1 ? (j == width - 1 ? 4. : 3.) : 0.;
            double const v = (d == 1 ? -1. : 1.) * (1. + peak + boost);
            u.setMomentum(d, rho * v);
            energy += 0.5 * rho * v * v;
        }
        u.setEnergy(energy);
        u.setTau(Gas::entropyTracer(thermal));
        return u;
    });
    double const dt = grid.beginStep();
    if (!(std::isfinite(dt) && dt > 0))
        throw std::runtime_error("Invalid CFL estimate");
    if (!repeats) {
        std::printf("%d,%d,%d,%d,%a\n", D, P, width, cold, dt);
        return;
    }
    auto const start = Clock::now();
    for (int i = 0; i < repeats; ++i)
        if (grid.beginStep() != dt)
            throw std::runtime_error("CFL estimate changed without an update");
    double const ns = std::chrono::duration<double, std::nano>(Clock::now() - start).count();
    std::printf("%d,%d,%d,%d,%.6f\n", D, P, width, cold, ns / repeats / box.volume());
}

}    // namespace

int main(int argc, char **argv) {
    int const n = argc == 1 ? 0 : std::stoi(argv[1]);
    if (n < 0)
        return 1;
    for (int cold : {0, 1, 2}) {
        if (!n) {
            probe<2, 1>(3, cold, n);
            probe<3, 3>(1, cold, n);
            probe<3, 3>(3, cold, n);
        }
        probe<2, 3>(65, cold, n);
        probe<3, 3>(16, cold, n);
        probe<3, 3>(17, cold, n);
    }
}
