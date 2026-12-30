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
#include <utility>
#include <vector>

#include "amr_pn_cartesian_run.hpp"
#include "amr_pn_cube.hpp"
#include "amr_pn_exchange.hpp"
#include "amr_pn_pulse.hpp"
#include "amr_pn_zero.hpp"
#include "constants.hpp"
#include "gaussian_pulse.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "pn_cartesian.hpp"
#include "pn_dg.hpp"
#include "problems.hpp"

HPX_PLAIN_ACTION(problems::monopole::solve, amrMonopole_action);

namespace problems {
namespace {

    int degreeOf(std::string_view name) {
        auto const suffix = name.substr(name.rfind('_') + 1);
        if (suffix == "p0" || suffix == "m0") {
            return 0;
        }
        int n = 0;
        if (suffix.size() > 1 && suffix.front() == 'p' && suffix[1] != '0') {
            auto const end = suffix.data() + suffix.size();
            auto const [ptr, ec] = std::from_chars(suffix.data() + 1, end, n);
            if (ec == std::errc{} && ptr == end && n > 0) {
                return n;
            }
        }
        throw std::invalid_argument("Expected a nonnegative P_N degree, for example radiation_p3");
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

    void adaptiveMonopole(Run const& run) {
        namespace d = amr::distributed;
        auto const& options = getOptions().amr;
        if (run.order != 1 || options.subcycle || options.regridInterval || options.batchCycles) {
            throw std::invalid_argument("Stationary monopoles require synchronized fixed FV leaves");
        }
        bool const coupled = run.name.starts_with("radiation_");
        auto const leaves = monopole::layout(run.width, coupled);
        amr::validateLayout(leaves, run.width, options.levels);
        auto const sites = options.distributed ? d::sites() : 1;
        auto const active = std::min(sites, leaves.size());
        auto const owner = d::partition<1>(leaves, options.levels, active, false);
        int finest = 0;
        for (auto const& patch : leaves) finest = std::max(finest, patch.level);
        std::vector<monopole::Job> jobs(active, {run.width, finest, run.finalTime, coupled, run.output, {}});
        std::vector<int> counts(active);
        for (std::size_t p = 0; p < leaves.size(); ++p) {
            auto const& [level, box] = leaves[p];
            auto& boxes = jobs[owner[p]].boxes;
            boxes.push_back(level);
            boxes.push_back(box.lowerBound(0));
            boxes.push_back(box.upperBound(0));
            counts[owner[p]] += box.volume();
        }
        std::size_t bytes = 0;
        for (std::size_t s = 1; s < active; ++s) bytes += jobs[s].bytes();
        auto const replies = monopole::launch<amrMonopole_action>(std::move(jobs), monopole::solve);
        int const steps = replies.front().steps;
        std::size_t cells = 0;
        for (std::size_t s = 0; s < active; ++s) {
            auto const& reply = replies[s];
            if (steps < 1 || reply.steps != steps || reply.cells != counts[s]) {
                throw std::runtime_error("Incomplete monopole owner solve");
            }
            if (s) bytes += reply.bytes();
            cells += reply.cells;
        }

        double const ratio = getOptions().radiation.clightRsla;
        std::ofstream file;
        if (run.output) {
            file = profile(run);
            file << "x,E,F,Pxx," << (coupled ? "gas_energy,gas_momentum" : "E_telegraph,F_telegraph")
                 << ",level,dx\n";
        }
        std::vector<std::size_t> offset(active);
        monopole::Sums total;
        for (std::size_t p = 0; p < leaves.size(); ++p) {
            auto const& [level, box] = leaves[p];
            auto const s = owner[p];
            auto const read = [&] { return replies[s].values.at(offset[s]++); };
            monopole::Sums patch;
            if (run.output) {
                double const dx = 1. / (run.width * amr::refinementPower(level));
                forEach(box, [&](auto const& i) {
                    double const e = read(), a = read(), b = coupled ? 0. : read();
                    patch.add(dx, e, a, b, coupled, ratio);
                    file << (i[0] + .5) * dx << ',' << e << ",0," << e / 3 << ',' << a << ','
                         << b << ',' << level << ',' << dx << '\n';
                });
            } else {
                patch.energy = read();
                if (!coupled) {
                    patch.e2 = read();
                    patch.f2 = read();
                }
            }
            total.energy += patch.energy;
            total.e2 += patch.e2;
            total.f2 += patch.f2;
        }
        if (run.output) file.close();
        for (std::size_t s = 0; s < active; ++s) {
            if (offset[s] != replies[s].values.size()) throw std::runtime_error("Excess monopole data");
        }
        checkBudget(total.energy, coupled ? monopole::heat + ratio * monopole::background :
            GaussianPulse(0., 1.)(.5)[0]);
        if (options.distributed) {
            std::printf("localities=%zu halo_bytes=0 halo_buffers=0 transfer_bytes=%zu "
                        "transfer_buffers=%zu remote_cells=%zu\n",
                sites, bytes, 2 * (active - 1), cells - replies.front().cells);
        }
        std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                    "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
            options.layout.c_str(), leaves.size(), cells, finest, steps, coupled ? steps * cells : 0);
        if (coupled) {
            std::printf("steps=%d radiation.clightRsla=%g energy=%.15g momentum=0\n",
                steps, ratio, total.energy);
        } else {
            std::printf("steps=%d energy=%.15g flux=0 telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n",
                steps, total.energy, std::sqrt(total.e2), std::sqrt(total.f2));
        }
    }

    void cube(Run const& run, int degree) {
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
#ifndef NDEBUG
        if (!std::ranges::all_of(u, [](double x) { return std::isfinite(x); })) {
            throw std::runtime_error("Nonfinite Cartesian P_N moment");
        }
#endif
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

    // Both isotropic cube problems are plane parallel. With no streaming,
    // every line parallel to x has the same solution. Expand only for CSV.
    void writeIsotropicCube(Run const& run, radiation::PnDG<1>& grid,
        std::vector<radiation::PnDG<1>::Gas> const& gas) {
        auto file = profile(run);
        file << (gas.empty() ? "x,y,z,E,Fx,Fy,Fz\n" :
                              "x,y,z,E,Hx,Hy,Hz,rho,vx,vy,vz,gas_energy\n");
        int const n = run.width;
        double const dx = 1. / n;
        for (int k = 0; k < n; ++k) {
            for (int j = 0; j < n; ++j) {
                for (int i = 0; i < n; ++i) {
                    file << (i + .5) * dx << ',' << (j + .5) * dx << ',' << (k + .5) * dx
                         << ',' << grid.point(i, 0)[0] << ",0,0,0";
                    if (!gas.empty()) {
                        file << ",1,0,0,0," << gas[i][3];
                    }
                    file << '\n';
                }
            }
        }
        file.close();
    }

    template <int order>
    void slab(Run const& run, int degree) {
        using Grid = radiation::PnDG<order>;
        using DG = typename Grid::DG;
        bool const coupled = run.name.starts_with("radiation_");
        bool const volume = order == 1 && run.name.find("_3d_") != std::string_view::npos;
        bool const slabOutput = run.output && !volume;
        double const dx = 1. / run.width;
        double const ratio = getOptions().radiation.clightRsla;
        auto const c = getCodeConstants();
        constexpr double gamma = 5. / 3, background = 1.e-4;
        constexpr double heat = .01;
        double const velocity = degree ? .01 : 0.;
        double const gasEnergy = heat + .5 * velocity * velocity;
        double const temperature = std::sqrt(std::sqrt(background / c.aR));
        double const mu = temperature * c.kB / ((gamma - 1) * c.amu * heat);
        double const z = std::numbers::pi * dx;
        double const amplitude = volume && coupled ? .25 * std::sin(z) / z : .25;
        Grid grid(degree, run.width, dx);
        std::vector<typename Grid::Gas> gas;
        if (coupled) {
            gas.resize(std::size_t(run.width) * order, {velocity, 0., 0., gasEnergy});
        }
        std::optional<GaussianPulse> pulse;
        if (!coupled && order == 1) {
            pulse.emplace(0, dx);
        }
        double initial = 0;
        for (int i = 0; i < run.width; ++i) {
            for (int a = 0; a < order; ++a) {
                double const x = (i + .5 * (1 + DG::nodes[a])) * dx;
                double const e = coupled ?
                    background * (1 + amplitude * std::cos(2 * std::numbers::pi * x)) :
                    order == 1 ? (*pulse)(x)[0] :
                                 GaussianPulse::energy(x);
                grid.point(i, a)[0] = e;
                initial += .5 * DG::weights[a] * e * dx;
            }
        }
        // Keep the exchange accuracy schedule even at degree zero. A pure
        // scattering monopole needs no subcycling.
        double const limit = !degree && !coupled ? run.finalTime :
            .6 * dx * ratio / ((2 * order - 1) * (coupled ? c.c : 1.));
        int const steps = advance(run.finalTime, limit, [&](double dt) {
            if (coupled) {
                grid.exchange(dt, gas, 1., mu, {10, 40, 30}, gamma, ratio);
            } else {
                grid.scatter(dt, kGaussianOpacities.chi, ratio);
            }
        });

        if (!coupled && !volume) {
            pulse.emplace(run.finalTime / ratio, dx);
        }
        std::ofstream file;
        std::vector<double> u(grid.angular().fields()), raw;
        if (slabOutput) {
            file = profile(run);
            raw.resize(std::max<std::size_t>(coupled || !degree ? 3 : 2, u.size()));
            file << "x,E,F";
            for (std::size_t l = 2; l < raw.size(); ++l) {
                if (l < 5) {
                    file << ',' << "PQR"[l - 2] << std::string(l, 'x');
                } else {
                    file << ",moment" << l;
                }
            }
            file << (coupled ? ",gas_energy,gas_momentum\n" : ",E_telegraph,F_telegraph\n");
        }
        double total = 0, momentum = 0, e2 = 0, f2 = 0;
        for (int i = 0; i < run.width; ++i) {
            double const x = (i + .5) * dx;
            grid.mean(i, u);
#ifndef NDEBUG
            if (!std::ranges::all_of(u, [](double x) { return std::isfinite(x); })) {
                throw std::runtime_error("Nonfinite P_N moment");
            }
#endif
            double const flux = degree ? u[1] : 0.;
            double a = 0, b = 0;
            if (coupled) {
                for (int q = 0; q < order; ++q) {
                    auto const& material = gas[std::size_t(i) * order + q];
                    a += .5 * DG::weights[q] * material[3];
                    b += .5 * DG::weights[q] * material[0];
                }
                total += dx * (a + ratio * u[0]);
                momentum += dx * (b + ratio / c.c * flux);
            } else {
                total += dx * u[0];
                if (!volume) {
                    auto const exact = (*pulse)(x);
                    a = exact[0];
                    b = exact[1];
                    e2 += (a - u[0]) * (a - u[0]);
                    f2 += (b - flux) * (b - flux);
                }
            }
            if (slabOutput) {
                grid.angular().rawMoments(u, raw);
                file << x;
                for (double value : raw) {
                    file << ',' << value;
                }
                file << ',' << a << ',' << b << '\n';
            }
        }
        if (slabOutput) {
            file.close();
        }
        checkBudget(total, coupled ? gasEnergy + ratio * initial : initial);
        if constexpr (order == 1) {
            if (volume && run.output) {
                writeIsotropicCube(run, grid, gas);
            }
        }
        if (coupled) {
            checkBudget(momentum, velocity);
            std::printf("steps=%d radiation.clightRsla=%g energy=%.15g momentum=%.15g\n", steps,
                ratio, total, momentum);
        } else if (volume) {
            std::printf("steps=%d energy=%.15g\n", steps, total);
        } else {
            std::printf("steps=%d telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n", steps,
                std::sqrt(dx * e2), std::sqrt(dx * f2));
        }
    }

}    // namespace

void runPn(Run const& run) {
    int const degree = degreeOf(run.name);
    std::printf("angular_degree=%d\n", degree);
    if (run.name.find("_3d_") != std::string_view::npos) {
        if (run.width < 1 || run.width > 128 || run.order != 1) {
            throw std::invalid_argument("Cartesian moments require order 1 and width 1-128");
        }
        if (degree && (getOptions().amr.levels || getOptions().amr.layout == "octree")) {
            cartesian_p1::adaptive(run, profile);
        } else if (degree) {
            cube(run, degree);
        } else if (getOptions().amr.levels || getOptions().amr.layout == "octree") {
            pn_cube::adaptive(run, profile);
        } else {
            slab<1>(run, 0);
        }
        return;
    }
    if (degree && (getOptions().amr.levels || getOptions().amr.layout == "octree")) {
        if (run.name == "radiation_p1") {
            pn_exchange::adaptive(run, profile);
        } else {
            pn_pulse::adaptive(run, profile);
        }
        return;
    }
    if (!degree && (getOptions().amr.levels || getOptions().amr.layout == "octree")) {
        adaptiveMonopole(run);
        return;
    }
    if (run.order < 1 || run.order > 4) {
        throw std::invalid_argument("Slab P_N requires grid.order 1-4");
    }
    constexpr std::array solve{slab<1>, slab<2>, slab<3>, slab<4>};
    solve.at(run.order - 1)(run, degree);
}

}    // namespace problems
