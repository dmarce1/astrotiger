#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#include "linear_gr_dg.hpp"
#include "linear_gr_wave.hpp"
#include "problems.hpp"

namespace problems {
namespace {
    using namespace linear_gr;

    double squared(double x) {
        return x * x;
    }

    struct Errors {
        double h = 0, state = 0, gauge = 0, rate = 0, reduction = 0;

        void add(State const &u, State const &exact, Constraints const &c, double w) {
            for (int f = 0; f < 10; ++f) {
                double const diff = squared(u.h[f] - exact.h[f]);
                h += w * diff;
                state += w * (diff + squared(u.pi[f] - exact.pi[f]));
                for (int d = 0; d < 3; ++d) {
                    state += w * squared(u.phi[d][f] - exact.phi[d][f]);
                    reduction += w * squared(c.reduction[d][f]);
                }
            }
            for (int nu = 0; nu < 4; ++nu) {
                gauge += w * squared(c.harmonic[nu]);
                rate += w * squared(c.harmonicRate[nu]);
            }
        }

        void report(std::size_t steps, double time) const {
#ifndef NDEBUG
            if (!std::isfinite(h + state + gauge + rate + reduction)) {
                throw std::runtime_error("Nonfinite linear GR diagnostics");
            }
#endif
            std::printf("linear_gr steps=%zu t=%.12g hbar_l2=%.12g state_l2=%.12g "
                        "harmonic_l2=%.12g harmonic_rate_l2=%.12g reduction_l2=%.12g\n",
                steps, time, std::sqrt(h), std::sqrt(state), std::sqrt(gauge), std::sqrt(rate),
                std::sqrt(reduction));
        }
    };

    template <int N>
    void evolve(Run const &run) {
        PlaneWave const wave{run.name == "linear_gr_source"};
        Dg<1, N> grid(run.width);
        grid.initialize([&](auto const &x) { return wave.exact(x, 0); });
        double time = 0;
        std::size_t steps = 0;
        while (time < run.finalTime) {
            double const dt = std::min(grid.stableStep(), run.finalTime - time);
            if (wave.sourced) {
                grid.step(dt, time, wave);
            } else {
                grid.step(dt, time);
            }
            time += dt;
            ++steps;
        }
        std::ofstream out;
        if (run.output) {
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.open(std::string(run.name) + ".csv");
            out << "x,hbar,hbar_exact,pi,pi_exact,phi_x,phi_x_exact,T,C_t,C_x,C_y,C_z\n"
                << std::setprecision(17);
        }
        Errors errors;
        int const f = wave.sourced ? linear_gr::index(0, 0) : linear_gr::index(2, 2);
        grid.forEachNodeWithGradient(
            [&](auto const &x, State const &u, double w, Gradient const &du) {
                auto const exact = wave.exact(x, time);
                auto const stress = wave(x, time);
                auto const c = constraints(u, du, stress);
                errors.add(u, exact, c, w);
                if (run.output) {
                    out << x[0] << ',' << u.h[f] << ',' << exact.h[f] << ',' << u.pi[f] << ','
                        << exact.pi[f] << ',' << u.phi[0][f] << ',' << exact.phi[0][f] << ','
                        << stress[f];
                    for (double value : c.harmonic) {
                        out << ',' << value;
                    }
                    out << '\n';
                }
            });
        if (run.output) {
            out.close();
        }
        errors.report(steps, time);
    }

}    // namespace

void runLinearGr(Run const &run) {
    switch (run.order) {
    case 1:
        return evolve<1>(run);
    case 2:
        return evolve<2>(run);
    case 3:
        return evolve<3>(run);
    case 4:
        return evolve<4>(run);
    default:
        throw std::invalid_argument("Linear GR requires grid.order 1-4");
    }
}
}    // namespace problems
