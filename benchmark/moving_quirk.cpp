// Moving Quirk shock on the production piecewise-constant HLLC grid.
// See moving_quirk.md for the initial states, diagnostics and comparison.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace {

using Gas = EulerStateHLLC<double, 2>;
constexpr int width = 128;
constexpr int shock = 50;
constexpr double stop = 0.4;

void run(int axis, double cfl) {
    HyperSubgrid<double, 2, width, 1, Rk1Stage1<double>, EulerStateHLLC> grid;
    grid.initialize([&](auto const &x) {
        int const i = int(x[axis] * width);
        int const j = int(x[1 - axis] * width);
        bool const perturb = i == shock && j % 2 == 0;
        double const rho = i > shock ? 1 : 3.692 - (perturb ? 0.135 : 0);
        double const v = i > shock ? -5 : -0.625 + (perturb ? 0.219 : 0);
        double const p = i > shock ? 0.6 : 26.85 - (perturb ? 1.31 : 0);
        double const internal = p * Gas::kInverseGammaMinusOne;
        Gas u;
        u.setDensity(rho);
        u.setMomentum(axis, rho * v);
        u.setEnergy(internal + 0.5 * rho * v * v);
        u.setTau(Gas::entropyTracer(internal));
        return u;
    });
    auto const index = [axis](int i, int j) {
        return axis == 0 ? width * i + j : width * j + i;
    };
    int steps = 0;
    for (double t = 0; t < stop; ++steps) {
        double const dt = std::min(cfl * grid.beginStep(), stop - t);
        if (!(t + dt > t)) {
            throw std::runtime_error("Moving shock timestep cannot advance time");
        }
        auto &delta = grid.subStep(dt, 0);
        auto const &input = grid.state();
        // Copy the updated adjacent cell to each end. Keep the periodic transverse seam.
        for (int f = 0; f < Gas::kFields; ++f) {
            for (int j = 0; j < width; ++j) {
                for (int i : {0, width - 1}) {
                    int const k = index(i, j);
                    int const l = index(i == 0 ? 1 : width - 2, j);
                    delta[f][0][k] = input[f][0][l] - input[f][0][k] + delta[f][0][l];
                }
            }
        }
        grid.endStep();
        t += dt;
    }

    auto const entropy = [&](int i, int j) {
        Gas u;
        for (int f = 0; f < Gas::kFields; ++f) {
            u[f] = grid.state()[f][0][index(i, j)];
        }
        return u.getPressure() / std::pow(u.getDensity(), Gas::kGamma);
    };
    double sum = 0, peak = 0, density = 0;
    auto const &rho = grid.state().getDensity()[0];
    for (int i = 0; i < width; ++i) {
        double previous = entropy(i, width - 1);
        for (int j = 0; j < width; ++j) {
            double const current = entropy(i, j);
            double const d = current - previous;
            sum += d * d;
            peak = std::max(peak, std::abs(d));
            int const last = j == 0 ? width - 1 : j - 1;
            density = std::max(density, std::abs(rho[index(i, j)] - rho[index(i, last)]));
            previous = current;
        }
    }
    if (!std::isfinite(sum)) {
        throw std::runtime_error("Nonfinite entropy in moving shock");
    }
    std::printf("%.6g,%d,%d,%.14g,%.14g,%.14g,%.14g\n", cfl, axis, steps,
        std::abs(entropy(shock, 0) - entropy(shock, 1)), std::sqrt(sum / (width * width)),
        peak, density);
}

} // namespace

int main(int argc, char **argv) {
    char *end = nullptr;
    double const cfl = argc > 1 ? std::strtod(argv[1], &end) : 0.4;
    if (argc > 2 || (end && *end) || !(cfl > 0 && cfl <= 1)) {
        std::fprintf(stderr, "Usage: moving_quirk [CFL fraction in (0, 1]]\n");
        return 1;
    }
    std::puts("cfl,axis,steps,entropy_probe,entropy_rms,entropy_max,density_max");
    for (int axis : {0, 1}) {
        run(axis, cfl);
    }
}
