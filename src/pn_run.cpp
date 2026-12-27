#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "constants.hpp"
#include "gaussian_pulse.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "pn_cartesian.hpp"
#include "pn_dg.hpp"
#include "problems.hpp"

namespace problems {
namespace {

    int degreeOf(std::string_view name) {
        auto const suffix = name.substr(name.rfind('_') + 1);
        int n = 0;
        if (suffix.size() > 1 && suffix.front() == 'p' && suffix[1] != '0') {
            auto const end = suffix.data() + suffix.size();
            auto const [ptr, ec] = std::from_chars(suffix.data() + 1, end, n);
            if (ec == std::errc{} && ptr == end && n > 0) {
                return n;
            }
        }
        throw std::invalid_argument("Expected a positive P_N degree, for example radiation_p3");
    }

    void checkBudget(double value, double expected) {
        if (!(std::abs(value - expected) <= 1e-10 * std::abs(expected))) {
            throw std::runtime_error("P_N conservation check failed");
        }
    }

    int advance(double end, double limit, auto step) {
        double time = 0;
        int steps = 0;
        while (time < end) {
            double const dt = std::min(end - time, limit);
            if (!(time + dt > time)) {
                throw std::runtime_error("P_N step stalled");
            }
            step(dt);
            time += dt;
            ++steps;
        }
        return steps;
    }

    std::ofstream profile(Run const& run) {
        std::ofstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << std::setprecision(17);
        return file;
    }

    void cube(Run const& run, int degree) {
        if (run.width < 1 || run.width > 128 || run.order != 1) {
            throw std::invalid_argument("Cartesian P_N requires order 1 and width 1-128");
        }
        radiation::PnCartesian angular(degree);
        std::size_t const n = run.width, cells = n * n * n, fields = angular.fields();
        double const dx = 1. / n;
        double const ratio = getOptions().radiation.clightRsla;
        if (fields > std::vector<double>().max_size() / cells) {
            throw std::length_error("P_N cube too large");
        }
        std::vector<double> u(cells * fields), next(u.size());
        // Same plane-parallel cell averages as the Cartesian M_N pulse.
        GaussianPulse const pulse(0, dx);
        double initial = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double const e = pulse((i + .5) * dx)[0];
            initial += e * dx;
            for (std::size_t j = i; j < cells; j += n) {
                u[j * fields] = e;
            }
        }
        int const steps = advance(run.finalTime, .3 * dx * ratio, [&](double dt) {
            angular.transport(u, next, {n, n, n}, dx, dt, kGaussianOpacities.chi, ratio);
            u.swap(next);
        });
        long double total = 0;
        for (std::size_t j = 0; j < cells; ++j) {
            total += u[j * fields];
        }
        double const energy = double(total / cells);
        checkBudget(energy, initial);
        if (!std::ranges::all_of(u, [](double x) { return std::isfinite(x); })) {
            throw std::runtime_error("Nonfinite Cartesian P_N moment");
        }
        if (run.output) {
            auto file = profile(run);
            file << "x,y,z,E,Fx,Fy,Fz";
            for (std::size_t l = 4; l < fields; ++l) {
                file << ",Y" << l;
            }
            file << '\n';
            for (std::size_t j = 0; j < cells; ++j) {
                auto const* v = u.data() + fields * j;
                file << (j % n + .5) * dx << ',' << (j / n % n + .5) * dx << ','
                     << (j / (n * n) + .5) * dx << ',' << v[0];
                for (int k : {3, 1, 2}) {
                    file << ',' << v[k] / std::numbers::sqrt3;
                }
                for (std::size_t l = 4; l < fields; ++l) {
                    file << ',' << v[l];
                }
                file << '\n';
            }
            file.close();
        }
        std::printf("steps=%d energy=%.15g\n", steps, energy);
    }

    template <int order>
    void slab(Run const& run, int degree) {
        using Grid = radiation::PnDG<order>;
        using DG = typename Grid::DG;
        bool const moving = run.name.starts_with("radiation_");
        double const dx = 1. / run.width;
        double const ratio = getOptions().radiation.clightRsla;
        auto const c = getCodeConstants();
        constexpr double gamma = 5. / 3, background = 1.e-4;
        constexpr double velocity = .01, heat = .01;
        constexpr double gasEnergy = heat + .5 * velocity * velocity;
        double const temperature = std::sqrt(std::sqrt(background / c.aR));
        double const mu = temperature * c.kB / ((gamma - 1) * c.amu * heat);
        Grid grid(degree, run.width, dx);
        std::vector<typename Grid::Gas> gas;
        if (moving) {
            gas.resize(std::size_t(run.width) * order, {velocity, 0., 0., gasEnergy});
        }
        std::optional<GaussianPulse> pulse;
        if (!moving && order == 1) {
            pulse.emplace(0, dx);
        }
        double initial = 0;
        for (int i = 0; i < run.width; ++i) {
            for (int a = 0; a < order; ++a) {
                double const x = (i + .5 * (1 + DG::nodes[a])) * dx;
                double const e = moving ?
                    background * (1 + .25 * std::cos(2 * std::numbers::pi * x)) :
                    order == 1 ? (*pulse)(x)[0] :
                                 GaussianPulse::energy(x);
                grid.point(i, a)[0] = e;
                initial += .5 * DG::weights[a] * e * dx;
            }
        }
        double const limit = .6 * dx * ratio / ((2 * order - 1) * (moving ? c.c : 1.));
        int const steps = advance(run.finalTime, limit, [&](double dt) {
            if (moving) {
                grid.exchange(dt, gas, 1., mu, {10, 40, 30}, gamma, ratio);
            } else {
                grid.scatter(dt, kGaussianOpacities.chi, ratio);
            }
        });

        if (!moving) {
            pulse.emplace(run.finalTime / ratio, dx);
        }
        std::ofstream file;
        std::vector<double> u(grid.angular().fields()), raw;
        if (run.output) {
            file = profile(run);
            raw.resize(std::max<std::size_t>(moving ? 3 : 2, u.size()));
            file << "x,E,F";
            for (std::size_t l = 2; l < raw.size(); ++l) {
                if (l < 5) {
                    file << ',' << "PQR"[l - 2] << std::string(l, 'x');
                } else {
                    file << ",moment" << l;
                }
            }
            file << (moving ? ",gas_energy,gas_momentum\n" : ",E_telegraph,F_telegraph\n");
        }
        double total = 0, momentum = 0, e2 = 0, f2 = 0;
        for (int i = 0; i < run.width; ++i) {
            double const x = (i + .5) * dx;
            grid.mean(i, u);
            if (!std::ranges::all_of(u, [](double x) { return std::isfinite(x); })) {
                throw std::runtime_error("Nonfinite P_N moment");
            }
            double a = 0, b = 0;
            if (moving) {
                for (int q = 0; q < order; ++q) {
                    auto const& material = gas[std::size_t(i) * order + q];
                    a += .5 * DG::weights[q] * material[3];
                    b += .5 * DG::weights[q] * material[0];
                }
                total += dx * (a + ratio * u[0]);
                momentum += dx * (b + ratio / c.c * u[1]);
            } else {
                auto const exact = (*pulse)(x);
                a = exact[0];
                b = exact[1];
                total += dx * u[0];
                e2 += (a - u[0]) * (a - u[0]);
                f2 += (b - u[1]) * (b - u[1]);
            }
            if (run.output) {
                grid.angular().rawMoments(u, raw);
                file << x;
                for (double value : raw) {
                    file << ',' << value;
                }
                file << ',' << a << ',' << b << '\n';
            }
        }
        if (run.output) {
            file.close();
        }
        checkBudget(total, moving ? gasEnergy + ratio * initial : initial);
        if (moving) {
            checkBudget(momentum, velocity);
            std::printf("steps=%d radiation.clightRsla=%g energy=%.15g momentum=%.15g\n", steps,
                ratio, total, momentum);
        } else {
            std::printf("steps=%d telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n", steps,
                std::sqrt(dx * e2), std::sqrt(dx * f2));
        }
    }

}    // namespace

void runPn(Run const& run) {
    int const degree = degreeOf(run.name);
    std::printf("angular_degree=%d\n", degree);
    if (run.name.starts_with("gaussian_pulse_3d_")) {
        cube(run, degree);
        return;
    }
    if (run.order < 1 || run.order > 4) {
        throw std::invalid_argument("Slab P_N requires grid.order 1-4");
    }
    constexpr std::array solve{slab<1>, slab<2>, slab<3>, slab<4>};
    solve.at(run.order - 1)(run, degree);
}

}    // namespace problems
