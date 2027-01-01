// Gray moment benchmarks. The radial and planar 1D cases use the same
// finite-volume face flux and outgoing hemisphere as the Ensman suite.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "amr_advected_pulse.hpp"
#include "amr_dusty_shell.hpp"
#include "amr_emitting_sphere.hpp"
#include "amr_su_olson.hpp"
#include "benchmark_slab.hpp"
#include "constants.hpp"
#include "ensman.hpp"
#include "literature_initial.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {

void runRadiationPlane(Run const& run);
void runPressureTubeAmr(Run const& run);

namespace {
    using namespace slab;
    using namespace radtest;
    using std::numbers::pi;

    template <int order>
    void report(Run const&, Setup const&, std::vector<Cell>&, double);

    template <int order>
    void evolve(Run const& run, Setup& p) {
        int const n = run.width;
        if (p.test == Test::sphere && n % 2) {
            throw std::invalid_argument("Align the emitter surface with an even number of shells");
        }
        if (p.test == Test::wave) {
            p.wave.solve(order);
        }
        double const dx = p.length / n;
        std::vector<Cell> cells(n);
        auto ends = initialize<order>(cells, p, dx);
        // The stationary sphere has no gas energy. Divide its entire
        // budget by R when R times the mesh volume can exceed double.
        bool const scaled = p.test == Test::sphere &&
            p.ratio >= std::numeric_limits<double>::max() / (double(n) * n * n);
        double const budgetRatio = scaled ? 1. : p.ratio;
        auto total = [&]() {
            long double sum = 0;
            for (int i = 0; i < n; ++i) {
                auto const& a = cells[i];
                sum += p.volume(i) * (budgetRatio * a.u.e + a.gas[2]);
            }
            return sum;
        };
        long double const initial = total();
        long double boundary = 0, deposited = 0, floorHeat = 0, floorMass = 0;
        double const end = run.finalTime * p.time;
        double time = 0;
        long long steps = 0;
        while (time < end) {
            double speed = 1 / p.ratio;
            if (p.moving) {
                for (auto const& a : cells) {
                    auto const& g = a.gas;
                    speed = std::max(speed,
                        std::abs(g[0] / g[1]) + std::sqrt(gammaGas * g.getPressure() / g[1]));
                }
            }
            double const dt = std::min(end - time, (p.radial ? .24 : .48) * dx / speed);
            if (!(time + dt > time)) {
                throw std::runtime_error("Radiation benchmark timestep stalled");
            }
            std::optional<GrayStage> stage;
            if (p.moving) stage.emplace(p.mu, gammaGas, dt, p.ratio);
            double const step = dt / dx;
            auto interior = [&](Cell const& a, Cell const& b, double r, double rr) {
                return face<order>(a, b, r, rr, dx, p.moving, !p.radial);
            };
            // Cache the periodic face before the in-place update of cell 0.
            double r = close<order>(cells.front());
            Face left{};
            if (p.test == Test::suOlson) {
                auto wall = cells.front();
                wall.u.mirror();
                left = interior(wall, cells.front(), r, r);
            } else if (p.test == Test::tube) {
                left = interior(ends[0], cells.front(), close<order>(ends[0]), r);
            } else if (!p.radial) {
                left = interior(cells.back(), cells.front(), close<order>(cells.back()), r);
            }
            Face const wrap = left;
            double const duration = p.test == Test::suOlson ? std::clamp(10 - time, 0., dt) : dt;
            boundary += step * p.area(0) * (left.rad.e + left.gas[2]);
            for (int i = 0; i < n; ++i) {
                auto& cell = cells[i];
                double rr = 0;
                Face right{};
                if (i + 1 < n) {
                    rr = close<order>(cells[i + 1]);
                    right = interior(cell, cells[i + 1], r, rr);
                } else if (p.radial) {
                    right = vacuumFace<order>(cell.u);
                    if (p.moving) {
                        // Outflow, with zero mass flux in the event of inflow.
                        auto ghost = cell.gas;
                        if (ghost[0] < 0) {
                            ghost[0] *= -1;
                        }
                        right.gas = solveRiemannProblem(cell.gas, ghost, 0);
                    }
                } else if (p.test == Test::suOlson) {
                    auto wall = cell;
                    wall.u.mirror();
                    right = interior(cell, wall, r, r);
                } else if (p.test == Test::tube) {
                    right = interior(cell, ends[1], r, close<order>(ends[1]));
                } else {
                    right = wrap;
                }
                double const a = p.area(i), b = p.area(i + 1), v = p.volume(i);
                double const gasWeight = step / v;
                double const w = gasWeight / p.ratio;
                auto& u = cell.u;
                auto const old = u;
                u.e += w * (a * left.rad.e - b * right.rad.e);
                u.h += w * (a * left.rad.h - b * right.rad.h + .5 * (b - a) * (old.e - old.p));
                if constexpr (order > 1) {
                    u.p += w * (a * left.rad.p - b * right.rad.p + (b - a) * (old.h - old.q));
                }
                if constexpr (order == 3) {
                    u.q += w * (a * left.rad.q - b * right.rad.q + 1.5 * (b - a) * (old.p - r));
                }
                double const source = cell.source * duration;
                deposited += v * source;
                u.e += source / p.ratio;
                if constexpr (order > 1) {
                    u.p += source / (3 * p.ratio);
                }
                auto& g = cell.gas;
                if (p.moving) {
                    double const pressure = g.getPressure();
                    for (int f = 0; f < Gas::kFields; ++f) {
                        g[f] += gasWeight * (a * left.gas[f] - b * right.gas[f]);
                    }
                    g[0] += gasWeight * (b - a) * pressure;
                    if (p.test == Test::dust) {
                        // Skinner & Ostriker (2013), after eq. 112. Add
                        // stationary atmosphere with zero net momentum and
                        // include its energy in the conservation budget.
                        if (!(g[1] > 0)) {
                            throw std::runtime_error("Nonpositive shell density");
                        }
                        double const mass = std::max(0., p.rhoFloor * p.density - g[1]);
                        floorMass += v * mass;
                        g[1] += mass;
                        double const heat = p.pressureFloor * p.energy / (gammaGas - 1);
                        double const minimum = .5 * g[0] * g[0] / g[1] + heat;
                        if (g[2] < minimum) {
                            floorHeat += v * (minimum - g[2]);
                            g[2] = minimum;
                            g[3] = Gas::entropyTracer(heat);
                        }
                    }
                    double const chi =
                        p.test == Test::wave ? p.wave.extinction : p.opacity * g[1] / p.density;
                    exchange<order>(cell, {chi, chi, 0}, *stage);
                } else {
                    double const depth = radial_sphere::opticalDepth(cell.chi, dt, p.ratio);
                    double const quadrupole = u.p - u.e / 3;
                    if (p.test == Test::sphere) {
                        double const before = u.e;
                        u.e = (u.e + depth) / (1 + depth);
                        deposited += v * budgetRatio * (u.e - before);
                        u.h /= 1 + depth;
                    } else {
                        auto m = u.m1();
                        stationaryExchange(m, g[2], {1, 1, 0, true}, dt / p.ratio, p.ratio);
                        u.h = m[0];
                        u.e = m[1];
                    }
                    if constexpr (order > 1) {
                        u.p = u.e / 3 + quadrupole / (1 + depth);
                    }
                    if constexpr (order == 3) {
                        u.q /= 1 + depth;
                    }
                }
                left = right;
                r = rr;
            }
            boundary -= (scaled ? step / p.ratio : step) * p.area(n) * (left.rad.e + left.gas[2]);
            time += dt;
            ++steps;
        }
        auto const final = total();
        double const residual =
            std::abs(final - initial - boundary - deposited - floorHeat) / std::max(initial, final);
        if (!(residual < 1e-8 && final > 0)) {
            throw std::runtime_error("Slab or sphere radiation energy budget failed");
        }
        std::printf("steps=%lld energy_residual=%.9g c_over_chat=%.9g ", steps, residual, p.ratio);
        if (p.test == Test::dust) {
            double const mass = 4 * pi * std::pow(dx, 3) * floorMass / p.density;
            std::printf("atmosphere_mass_fraction=%.9g atmosphere_energy_fraction=%.9g ",
                mass / (5e5 * p.c.msol), double(floorHeat / initial));
        }
        report<order>(run, p, cells, dx);
    }

    template <int order>
    void report(Run const& run, Setup const& p, std::vector<Cell>& cells, double dx) {
        int const n = run.width;
        std::ofstream csv;
        if (run.output) {
            csv.exceptions(std::ios::badbit | std::ios::failbit);
            csv.open(std::string(run.name) + ".csv");
            csv << (p.radial ? "r" : "x") << ",E,F_over_c,P";
            if constexpr (order == 3) {
                csv << ",Q";
            }
            if (p.test == Test::sphere) {
                csv << ",E_exact,H_exact,P_exact,Q_exact,R_exact,luminosity_over_c";
            } else if (p.test == Test::suOlson) {
                csv << ",material_energy";
            } else {
                csv << ",rho,v,p,Tgas,Trad";
                if (p.test == Test::pulse) {
                    csv << ",x_comoving";
                }
            }
            csv << '\n' << std::setprecision(17);
        }
        double mass = 0, massRadius = 0, momentum = 0;
        double error = 0, maxSpeed = 0, maxT = 0, minFactor = 1;
        double integral = 0, gasIntegral = 0;
        Wave::C mode{};
        double const equilibrium = Tube{p.c.aR, p.gasConstant}.total;
        double const waveDensity = p.c.aR * 1e28 / (p.wave.energy * sqr(p.c.c));
        for (int j = 0; j < n; ++j) {
            auto& a = cells[j];
            close<order>(a);
            auto const& u = a.u;
            auto const& g = a.gas;
            double const x = p.origin + (j + .5) * dx;
#ifndef NDEBUG
            if (!(u.e > 0 && std::isfinite(u.e) && std::abs(u.h) <= u.e * (1 + 1e-11) && u.p >= 0 &&
                    u.p <= u.e * (1 + 1e-11))) {
                throw std::runtime_error("Invalid benchmark radiation moments");
            }
#endif
            minFactor = std::min(minFactor, u.p / u.e);
            if (run.output) {
                csv << x << ',' << u.e / p.energy << ',' << u.h / p.energy << ',' << u.p / p.energy;
                if constexpr (order == 3) {
                    csv << ',' << u.q / p.energy;
                }
            }
            if (p.test == Test::sphere) {
                auto const exact = shell(j * dx, (j + 1) * dx, p.opacity);
                error += p.volume(j) * std::abs(u.e - exact[0]);
                if (run.output) {
                    for (double m : exact) {
                        csv << ',' << m;
                    }
                    csv << ',' << 4 * pi * x * x * u.h;
                }
            } else if (p.test == Test::suOlson) {
                integral += dx * u.e;
                gasIntegral += dx * g[2];
                if (run.output) {
                    csv << ',' << g[2];
                }
            } else {
                double const rho = g[1] / p.density;
                double const vel = g[0] * p.c.c / g[1];
                double const pressure = g.getPressure() / p.energy;
                if (
#ifndef NDEBUG
                    !std::isfinite(pressure) || !std::isfinite(vel) ||
#endif
                    !(rho > 0 && pressure > 0)) {
                    throw std::runtime_error("Invalid benchmark gas state");
                }
                double const t = pressure / (p.gasConstant * rho);
                maxT = std::max(maxT, t);
                maxSpeed = std::max(maxSpeed, std::abs(vel - p.boost));
                if (p.test == Test::dust) {
                    double const dm = p.volume(j) * rho;
                    mass += dm;
                    massRadius += dm * x;
                    momentum += dm * vel;
                } else if (p.test == Test::wave) {
                    mode += (rho / waveDensity - 1) * std::polar(1., -Wave::k * x);
                } else if (p.test == Test::tube) {
                    error =
                        std::max(error, std::abs((pressure + u.p / p.energy) / equilibrium - 1));
                }
                if (run.output) {
                    csv << ',' << rho << ',' << vel << ',' << pressure << ',' << t << ','
                        << std::pow(u.e / (p.energy * p.c.aR), .25);
                    if (p.test == Test::pulse) {
                        csv << ',' << std::remainder(x - p.boost * run.finalTime, p.length);
                    }
                }
            }
            if (run.output) {
                csv << '\n';
            }
        }
        if (run.output) {
            csv.close();
        }
        if (p.test == Test::sphere) {
            auto const exact = sphere(1, p.opacity);
            Cell surface{};
            surface.u = {exact[0], exact[1], exact[2], exact[3]};
            double const r = close<order>(surface);
            double const predicted = order == 3 ? r : order == 2 ? surface.u.q : surface.u.p;
            std::printf("E_L1=%.9g surface_closure=%.10g surface_exact=%.10g\n",
                3 * error / std::pow(n, 3), predicted / exact[0], exact[order + 1] / exact[0]);
        } else if (p.test == Test::suOlson) {
            std::printf("integral_E=%.9g integral_material=%.9g min_P_over_E=%.9g\n", integral,
                gasIntegral, minFactor);
        } else if (p.test == Test::wave) {
            mode *= 2 / (n * Wave::amplitude);
            auto const expected = std::exp(Wave::C(0., -Wave::k * run.finalTime) * p.wave.z);
            if (std::abs(mode) > 1e-9) {
                // Unwrap the measured phase to the nearest analytic period.
                double const phase = std::arg(mode) + Wave::k * run.finalTime * p.wave.z.real();
                double const speed =
                    p.wave.z.real() - std::remainder(phase, 2 * pi) / (Wave::k * run.finalTime);
                std::printf("measured_speed=%.9g measured_damping=%.9g ", speed,
                    -std::log(std::abs(mode)) / run.finalTime);
            }
            std::printf("phase_speed=%.9g damping=%.9g mode_error=%.9g measured_amplitude=%.9g\n",
                p.wave.z.real(), -Wave::k * p.wave.z.imag(), std::abs(mode - expected),
                std::abs(mode));
        } else if (p.test == Test::dust) {
            double const radius = massRadius / mass / p.r0;
            double const scale = 2e42 * p.opacity / (4 * pi * p.r0 * p.c.c);
            std::printf("r_over_r0=%.9g mean_speed=%.9g thin_speed_at_r=%.9g\n", radius,
                momentum / mass, std::sqrt(2 * scale * std::max(0., 1 - 1 / radius)));
        } else {
            if (p.test == Test::tube) {
                std::printf("max_pressure_drift=%.9g ", error);
            }
            std::printf("max_Tgas=%.9g max_delta_v=%.9g\n", maxT, maxSpeed);
        }
    }
}    // namespace

void runLiteratureRadiation(Run const& run) {
    auto const key = run.name.substr(0, run.name.size() - 3);
    if (key == "crossing_beams" || key == "single_shadow" || key == "double_shadow" ||
        key == "line_source") {
        runRadiationPlane(run);
        return;
    }
    Test const test = key == "emitting_sphere" ? Test::sphere :
        key == "su_olson"                      ? Test::suOlson :
        key == "pressure_tube"                 ? Test::tube :
        key == "advected_pulse"                ? Test::pulse :
        key == "radiative_acoustic"            ? Test::wave :
        key == "dusty_shell"                   ? Test::dust :
                               throw std::invalid_argument("Unknown radiation benchmark");
    Setup p(test, getOptions().run.mode);
    if (test == Test::dust && (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        dusty_shell::adaptive(run, p);
        return;
    }
    if (test == Test::tube && (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        runPressureTubeAmr(run);
        return;
    }
    if ((test == Test::pulse || test == Test::wave) &&
        (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        int const degree = run.name.ends_with("_m3") ? 3 : run.name.ends_with("_m2") ? 2 : 1;
        advected_pulse::adaptive(run, degree, p);
        return;
    }
    if (test == Test::sphere && (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        int const degree = run.name.ends_with("_m3") ? 3 : run.name.ends_with("_m2") ? 2 : 1;
        radial_sphere::adaptive(run, degree);
        return;
    }
    if (test == Test::suOlson && (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        int const degree = run.name.ends_with("_m3") ? 3 : run.name.ends_with("_m2") ? 2 : 1;
        su_olson::adaptive(run, degree);
        return;
    }
    if (run.name.ends_with("_m3")) {
        evolve<3>(run, p);
    } else if (run.name.ends_with("_m2")) {
        evolve<2>(run, p);
    } else {
        evolve<1>(run, p);
    }
}
}    // namespace problems
