// One-dimensional finite volumes for planar wall shocks and spherical radiation tests.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "constants.hpp"
#include "ensman.hpp"
#include "euler_state.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation.hpp"
#include "radiation_problems.hpp"
#include "radiation_state.hpp"
#include "thermal_root.hpp"

namespace problems {
namespace {
    using namespace ensman;
    using Gas = EulerState<double, 1, RiemannSolver::hllc>;
    using M1 = RadiationState<double, 1>;

    // Axial symmetry fixes transverse moments through Pii=E and Qijj=Hi.
    struct Moment {
        double e, h, p, q = 0;

        radiation::M2 tensor() const {
            return {e, h, 0, 0, p, 0, 0, (e - p) / 2, 0};
        }
        radiation::M3 cubic() const {
            return {e, h, 0, 0, p, 0, 0, (e - p) / 2, 0, q, 0, 0, (h - q) / 2, 0, 0, 0};
        }
        void mirror() {
            h = -h;
            q = -q;
        }
        M1 m1() const {
            return M1({h, e});
        }
    };

    struct Cell {
        Gas gas;
        Moment u;
        double source;
        double chi;
    };

    struct Face {
        Gas gas;
        Moment rad;
    };

    struct Scale {
        double density, energy, speed, time, distance, aR, cv, mu;
        explicit Scale(bool lightBulb) {
            auto const c = getCgsConstants();
            auto const& units = getUnits();
            distance = lightBulb ? 1 : units.cm2code();
            time = lightBulb ? 1 : units.s2code();
            density = lightBulb ? 1 : units.g2code() / ipow(distance, 3);
            energy = lightBulb ? 1 : units.erg2code() / ipow(distance, 3);
            speed = lightBulb ? 1 : c.c;
            aR = lightBulb ? 1 : c.aR * energy;
            cv = lightBulb ? 1 : c.kB / ((kGamma - 1) * kMu * kHydrogenMass * sqr(c.c));
            mu = kMu * kHydrogenMass / c.amu;
        }

        Cell cell(Initial const& state, double chi) const {
            double const rho = state.rho * density;
            double const v = state.velocity / speed;
            double const heat = state.heat * energy;
            Gas const gas({rho * v, rho, heat + 0.5 * rho * sqr(v), Gas::entropyTracer(heat)});
            Moment u{state.energy * energy, state.flux * energy / speed, 0};
            u.p = u.m1().flux(0)[0];
            return {gas, u, state.source * energy / time, chi};
        }
    };

    // Backward Euler at fixed density and zero velocity. After eliminating
    // radiation energy the material temperature obeys T + a T^4 = b.
    template <int order>
    void stationary(Cell& cell, Scale const& scale, double dt, double ratio, double absorption) {
        auto& u = cell.u;
        double const depth = cell.chi * dt / ratio;
        double const anisotropy = u.p - u.e / 3;
        u.e += cell.source * dt / ratio;
        if (absorption > 0) {
            double const z = absorption * depth;
            double const weight = z / (1 + z);
            double const capacity = scale.cv * cell.gas[1];
            double const t = radiation::thermalRoot((cell.gas[2] + ratio * weight * u.e) / capacity,
                ratio * weight * scale.aR / capacity);
            cell.gas[2] = capacity * t;
            u.e = (u.e + z * scale.aR * ipow(t, 4)) / (1 + z);
        }
        u.h /= 1 + depth;
        u.p = u.e / 3 + anisotropy / (1 + depth);
        if constexpr (order == 3) {
            u.q /= 1 + depth;
        }
    }

    template <int order>
    void exchange(Cell& cell, Scale const& scale, double dt, double ratio) {
        auto& g = cell.gas;
        auto& u = cell.u;
        auto const opacity = shockOpacities(g[1]);
        cell.chi = opacity.chi;
        std::array<double, 4> gas{g[0], 0, 0, g[2]};
        if constexpr (order == 3) {
            auto rad = u.cubic();
            radiation::solveImplicitM3(
                rad, gas, g[1], scale.mu, opacity, kGamma, dt, &g[3], ratio, true);
            u = {rad[0], rad[1], rad[4], rad[9]};
        } else if constexpr (order == 2) {
            auto rad = u.tensor();
            radiation::solveImplicitM2(
                rad, gas, g[1], scale.mu, opacity, kGamma, dt, &g[3], ratio, true);
            u = {rad[0], rad[1], rad[4]};
        } else {
            std::array<double, 4> rad{u.h, 0, 0, u.e};
            solveImplicitRadiation(rad, gas, g[1], scale.mu, opacity, kGamma, dt, &g[3], ratio);
            u = {rad[3], rad[0], 0};
        }
        g[0] = gas[0];
        g[2] = gas[3];
    }

    template <int order>
    double close(Cell& cell) {
        if constexpr (order == 3) {
            return radiation::closeM3Slab(cell.u.cubic()).r[0];
        } else if constexpr (order == 2) {
            cell.u.q = radiation::closeM2Slab(cell.u.tensor()).q[0];
        } else {
            cell.u.p = cell.u.m1().flux(0)[0];
        }
        return 0;
    }

    template <int order>
    Face face(Cell const& left, Cell const& right, double rl, double rr, double dx,
        bool moving, bool planar) {
        Face f{};
        if (moving) {
            f.gas = solveRiemannProblem(left.gas, right.gas, 0);
        }
        // Retain free transport if either cell is optically thin.
        double const tau = dx * std::min(left.chi, right.chi);
        auto const& a = left.u;
        auto const& b = right.u;
        if constexpr (order >= 2) {
            // Same thick-cell energy jump scaling as the M1 Riemann solver.
            // Apply it to the isotropic part of P as well, preserving the trace.
            double const de = a.e - b.e;
            double jump = de;
            if (tau > 1) {
                double const target = de / sqr(tau);
                // Both intermediate states are the LLF state plus or minus
                // an isotropic correction. Check the one that loses energy.
                double const loss = std::abs(de - target);
                double const e = a.e + b.e + a.h - b.h - loss;
                double const h = a.h + b.h + a.p - b.p;
                double const p = a.p + b.p + a.q - b.q - loss / 3;
                if constexpr (order == 3) {
                    Moment reduced{e, h, p, a.q + b.q + rl - rr};
                    if (planar) {
                        // At CFL > 1/2 check the incoming half-state U +/- F
                        // which loses isotropic energy. The other gains it.
                        reduced = de > 0 ?
                            Moment{a.e + a.h - loss, a.h + a.p, a.p + a.q - loss / 3, a.q + rl} :
                            Moment{b.e - b.h - loss, b.h - b.p, b.p - b.q - loss / 3, b.q - rr};
                    }
                    if (radiation::m3Realizable(reduced.cubic(), true)) {
                        jump = target;
                    }
                } else if (p > 0 && p < e && sqr(h) < e * p) {
                    jump = target;
                }
            }
            f.rad = {0.5 * (a.h + b.h + jump), 0.5 * (a.p + b.p + a.h - b.h),
                0.5 * (a.q + b.q + a.p - b.p + (jump - de) / 3)};
            if constexpr (order == 3) {
                f.rad.q = 0.5 * (rl + rr + a.q - b.q);
            }
        } else {
            auto flux = solveRiemannProblem(a.m1(), b.m1(), 0, tau);
            if (tau > 1 &&
                (a.e + a.h - flux[1] < std::abs(a.h + a.p - flux[0]) ||
                    b.e - b.h + flux[1] < std::abs(b.h - b.p + flux[0]))) {
                // Use the unmodified HLL flux on both sides if either
                // intermediate state would fall outside the M1 cone.
                flux = solveRiemannProblem(a.m1(), b.m1(), 0, 0.0);
            }
            f.rad = {flux[1], flux[0], 0};
        }
        return f;
    }

    // No incident intensity at the exterior of a thermal sphere. A positive
    // net flux alone still permits an inward hemisphere. Integrate the
    // outgoing intensity for every flux component, in (H, P, Q, R) order.
    template <int order>
    Face vacuumFace(Moment const& u) {
        Face f{};
        if constexpr (order == 3) {
            auto const flux = radiation::outgoingM3Slab(u.e, u.h, u.p, u.q, 1);
            f.rad = {flux[0], flux[1], flux[2], flux[3]};
        } else if constexpr (order == 2) {
            auto const flux = radiation::outgoingM2Slab(u.e, u.h, u.p, 1);
            f.rad = {flux[0], flux[1], flux[2]};
        } else {
            auto const flux = marshakFlux(u.m1(), 1, 0);
            f.rad = {flux[1], flux[0], 0};
        }
        return f;
    }

    Case select(std::string_view name) {
        name = name.substr(0, name.size() - 3);
        if (name == "ensman_heating") {
            return Case::heating;
        }
        if (name == "ensman_cooling") {
            return Case::cooling;
        }
        if (name == "subcritical_shock") {
            return Case::subcritical;
        }
        if (name == "supercritical_shock") {
            return Case::supercritical;
        }
        if (name == "radiating_blast") {
            return Case::blast;
        }
        if (name == "equilibrium_sphere") {
            return Case::equilibrium;
        }
        throw std::invalid_argument("Unknown radiation benchmark");
    }

    template <int order>
    void evolve(Run const& run, Case problem) {
        int const n = run.width;
        bool const shock = problem == Case::subcritical || problem == Case::supercritical;
        bool const moving = shock || problem == Case::blast;
        bool const bulb = problem == Case::equilibrium;
        bool const thermal = problem == Case::heating || problem == Case::cooling;
        double const absorption = problem == Case::heating ? 1e-5 : (bulb ? 0 : 1e-7);
        Scale const scale(bulb);
        double const dx = length(problem) * scale.distance / n;
        double const ratio = getOptions().radiation.clightRsla;
        auto const area = [shock](double i) { return shock ? 1 : i * i; };
        auto const volume = [shock](double i) { return shock ? 1 : i * (i + 1) + 1.0 / 3; };
        std::vector<Cell> cells(n);
        auto const make = [&](int i) {
            auto const state = initial(problem, i, n);
            double const rho = state.rho * scale.density;
            double const chi = moving ?
                shockOpacities(rho).chi :
                (bulb ? kGaussianOpacities.chi : sphereOpacities(rho, absorption).chi);
            auto cell = scale.cell(state, chi);
            // A free-streaming tail mixed with even a little isotropic emission
            // must lie inside the finite polar quadrature cone in M2/M3. Preserve
            // the prescribed luminosity and use a 1% angular margin there.
            if (order >= 2 && problem == Case::blast && cell.u.h > 0.99 * cell.u.e) {
                cell.u.e = cell.u.h / 0.99;
                cell.u.p = cell.u.m1().flux(0)[0];
            }
            if constexpr (order == 3) {
                // Seed Q from the same gray angular distribution as the
                // lower moments, then evolve it independently.
                cell.u.q = radiation::closeM2Slab(cell.u.tensor()).q[0];
            }
            return cell;
        };
        double source = 0;
        for (int i = 0; i < n; ++i) {
            cells[i] = make(i);
            source += volume(i) * cells[i].source;
        }
        auto const total = [&]() {
            double result = 0;
            for (int i = 0; i < n; ++i) {
                auto const& cell = cells[i];
                result += volume(i) * ((bulb ? 0 : cell.gas[2]) + ratio * cell.u.e);
            }
            return result;
        };
        double const begin = total();
        Cell outer = shock || bulb ? make(n) : cells.back();
        double const finalTime = run.finalTime * scale.time;
        double time = 0;
        long double net = 0;
        long long steps = 0;
        while (time < finalTime) {
            double speed = 1 / ratio;
            if (moving) {
                for (auto const& cell : cells) {
                    auto const& g = cell.gas;
                    speed = std::max(
                        speed, std::abs(g[0]) / g[1] + std::sqrt(kGamma * g.getPressure() / g[1]));
                }
            }
            double const dt = std::min((shock ? 0.75 : 0.25) * dx / speed, finalTime - time);
            if (!(time + dt > time)) {
                throw std::runtime_error("Radiation timestep stalled");
            }
            double const courant = dt / dx;
            // The origin has zero face area. The planar left wall reflects
            // both momenta, while the reservoir at the right stays at 10 K.
            Face left{};
            double r = close<order>(cells.front());
            if (shock) {
                auto ghost = cells.front();
                ghost.gas[0] *= -1;
                ghost.u.mirror();
                left = face<order>(ghost, cells.front(), r, r, dx, true, true);
            } else if (problem == Case::blast) {
                outer = cells.back();
                // Extrapolate outward radiation. Mirror an inward flux so that
                // the two states give zero net energy flux at the outer face.
                if (outer.u.h < 0) {
                    outer.u.mirror();
                }
            }
            double const incoming = left.gas[2] + left.rad.e;
            for (int i = 0; i < n; ++i) {
                auto& cell = cells[i];
                auto& next = i + 1 < n ? cells[i + 1] : outer;
                bool const vacuum = thermal && i + 1 == n;
                double const rr = vacuum ? 0 : close<order>(next);
                Face const right = vacuum ? vacuumFace<order>(cell.u) :
                    face<order>(cell, next, r, rr, dx, moving, shock);
                double const a = area(i), b = area(i + 1);
                double const weight = courant / volume(i);
                // The nth angular moment has geometric source
                // n (M_{n-1} - M_{n+1})/r. Its shell integral contributes
                // n (b-a)/2 times this moment difference.
                auto& u = cell.u;
                double const transverse = (u.e - u.p) / 2;
                double const angular = u.h - u.q;
                if constexpr (order == 3) {
                    u.q += weight / ratio *
                        (a * left.rad.q - b * right.rad.q + 1.5 * (b - a) * (u.p - r));
                }
                u.e += weight / ratio * (a * left.rad.e - b * right.rad.e);
                u.h += weight / ratio * (a * left.rad.h - b * right.rad.h + (b - a) * transverse);
                if constexpr (order >= 2) {
                    u.p += weight / ratio * (a * left.rad.p - b * right.rad.p + (b - a) * angular);
                }
                if (moving) {
                    auto& g = cell.gas;
                    double const pressure = g.getPressure();
                    for (int k = 0; k < Gas::kFields; ++k) {
                        g[k] += weight * (a * left.gas[k] - b * right.gas[k]);
                    }
                    g[0] += weight * (b - a) * pressure;
                    exchange<order>(cell, scale, dt, ratio);
                } else {
                    stationary<order>(cell, scale, dt, ratio, absorption);
                }
                left = right;
                r = rr;
            }
            net += courant * (incoming - area(n) * (left.gas[2] + left.rad.e));
            time += dt;
            ++steps;
        }
        double const end = total();
        double const expected = begin + finalTime * source + net;
        double const residual = std::abs(end - expected) / std::max(begin, end);
        if (!(residual < 1e-8 && end > 0)) {
            throw std::runtime_error("Radiation energy budget failed");
        }
        std::ofstream csv;
        if (run.output) {
            csv.exceptions(std::ios::badbit | std::ios::failbit);
            csv.open(std::string(run.name) + ".csv");
            csv << (shock ? "x" : "r") << ",E,F,P,rho,v,gas_energy,Tgas,Trad,";
            csv << (shock ? "E_initial" : "luminosity,E_initial") << ",F_initial,Tgas_initial";
            if constexpr (order == 3) {
                csv << ",Q,Q_initial";
            }
            csv << '\n' << std::setprecision(17);
        }
        // The fixed-material solve updates thermal energy directly and
        // does not evolve the hydrodynamic entropy tracer.
        auto const temperature = [&](Gas const& g) {
            return moving ? g.getPressure() / ((kGamma - 1) * g[1] * scale.cv)
                          : g[2] / (g[1] * scale.cv);
        };
        double error = 0, peak = 0;
        for (int i = 0; i < n; ++i) {
            auto& cell = cells[i];
            close<order>(cell);
            auto const& g = cell.gas;
            auto const& u = cell.u;
            double const tgas = g[1] > 0 ? temperature(g) : 0;
            if (!(tgas > 0 && u.e > 0 && std::abs(u.h) <= u.e * (1 + 1e-12))) {
                throw std::runtime_error("Invalid radiation benchmark state");
            }
            peak = std::max(peak, tgas);
            auto const ref = make(i);
            double const e = u.e / scale.energy, flux = u.h * scale.speed / scale.energy;
            error += volume(i) * std::abs(e - ref.u.e / scale.energy);
            if (run.output) {
                double const x = (i + 0.5 - (shock ? 0.5 * n : 0)) * dx / scale.distance;
                csv << x << ',' << e << ',' << flux << ',' << u.p / scale.energy << ','
                    << g[1] / scale.density << ',' << scale.speed * g[0] / g[1] << ','
                    << g[2] / scale.energy << ',' << tgas << ','
                    << std::sqrt(std::sqrt(u.e / scale.aR)) << ',';
                if (!shock) {
                    csv << 4 * std::numbers::pi * x * x * flux << ',';
                }
                csv << ref.u.e / scale.energy << ',' << ref.u.h * scale.speed / scale.energy << ','
                    << temperature(ref.gas);
                if constexpr (order == 3) {
                    csv << ',' << u.q / scale.energy << ',' << ref.u.q / scale.energy;
                }
                csv << '\n';
            }
        }
        if (run.output) {
            csv.close();
        }
        std::printf("steps=%lld energy_residual=%.8g max_Tgas=%.10g rho_left=%.12g", steps,
            residual, peak, cells[0].gas[1] / scale.density);
        if (bulb) {
            std::printf(" diffusion_mean_abs_E=%.9g", 3 * error / ipow(double(n), 3));
        }
        if (thermal) {
            auto const& u = cells.back().u;
            std::printf(" outer_flux_factor=%.9g", u.h / u.e);
        }
        std::puts("");
    }
}    // namespace

void runEnsman(Run const& run) {
    auto const problem = select(run.name);
    if (run.name.ends_with("_m3")) {
        evolve<3>(run, problem);
    } else if (run.name.ends_with("_m2")) {
        evolve<2>(run, problem);
    } else {
        evolve<1>(run, problem);
    }
}
}    // namespace problems
