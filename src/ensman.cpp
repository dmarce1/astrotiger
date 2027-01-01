// One-dimensional finite volumes for planar wall shocks and spherical radiation tests.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "amr_ensman.hpp"
#include "amr_equilibrium_sphere.hpp"
#include "amr_planar_radiation.hpp"
#include "amr_radiating_blast.hpp"
#include "benchmark_slab.hpp"
#include "constants.hpp"
#include "ensman.hpp"
#include "ensman_hydro.hpp"
#include "ensman_shell.hpp"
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
    using namespace slab;

    using radial_ensman::Scale;
    using radial_ensman::stationary;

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
    void evolve(Run const& run, Case problem, double coolingFraction = kCoolingAbsorption) {
        int const n = run.width;
        bool const shock = problem == Case::subcritical || problem == Case::supercritical;
        bool const moving = shock || problem == Case::blast;
        bool const bulb = problem == Case::equilibrium;
        bool const thermal = problem == Case::heating || problem == Case::cooling;
        double const absorption = problem == Case::heating ? 1e-5 : (bulb ? 0 : coolingFraction);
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
            if constexpr (order >= 2)
                if (problem == Case::blast) radial_blast::margin(cell);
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
            std::optional<GrayStage> stage;
            if (moving) stage.emplace(scale.mu, kGamma, dt, ratio);
            double const courant = dt / dx;
            double const radiationCourant = courant / ratio;
            // The origin has zero face area. The planar left wall reflects
            // both momenta, while the reservoir at the right stays at 10 K.
            Face left{};
            double r = close<order>(cells.front());
            if (shock) {
                auto ghost = cells.front();
                ghost.gas[0] *= -1;
                ghost.u.mirror();
                left = face<order>(ghost, cells.front(), r, r, dx, true, true, radiationCourant);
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
                    face<order>(cell, next, r, rr, dx, moving, shock, radiationCourant);
                double const a = area(i), b = area(i + 1);
                double const weight = courant / volume(i);
                double const radiationWeight = weight / ratio;
                // The nth angular moment has geometric source
                // n (M_{n-1} - M_{n+1})/r. Its shell integral contributes
                // n (b-a)/2 times this moment difference.
                auto& u = cell.u;
                double const transverse = (u.e - u.p) / 2;
                double const angular = u.h - u.q;
                if constexpr (order == 3) {
                    u.q += radiationWeight *
                        (a * left.rad.q - b * right.rad.q + 1.5 * (b - a) * (u.p - r));
                }
                u.e += radiationWeight * (a * left.rad.e - b * right.rad.e);
                u.h += radiationWeight * (a * left.rad.h - b * right.rad.h + (b - a) * transverse);
                if constexpr (order >= 2) {
                    u.p += radiationWeight * (a * left.rad.p - b * right.rad.p + (b - a) * angular);
                }
                if (moving) {
                    auto& g = cell.gas;
                    double const pressure = g.getPressure();
                    for (int k = 0; k < Gas::kFields; ++k) {
                        g[k] += weight * (a * left.gas[k] - b * right.gas[k]);
                    }
                    g[0] += weight * (b - a) * pressure;
                    exchange<order>(cell, shockOpacities(cell.gas[1]), *stage);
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

// Keep the shared 1D HPX action in this translation unit only.
void runPressureTubeAmr(Run const& run) {
    planar::adaptive(run, planar::Model::tube);
}

void runEnsman(Run const& run) {
    using namespace ensman_paper;
    auto const name = run.name;
    bool const uniformSphere = name.starts_with("ensman_heating_m") || name.starts_with("ensman_cooling_m");
    if (name.starts_with("ensman_") && !uniformSphere) {
        if (run.width < 4 || run.width > 1000000 || run.order != 1 ||
            getOptions().amr.levels || getOptions().amr.layout == "octree" ||
            getOptions().radiation.clightRsla != 1)
            throw std::invalid_argument("Ensman paper tests require a single mesh, FV1 and physical c");
        if (name == "ensman_collapse") return collapse(run);
        if (name.starts_with("ensman_sedov_") || name.starts_with("ensman_blowoff_") ||
            name == "ensman_sound_sphere")
            return ensman_paper::hydro(run);
        if (name.starts_with("ensman_subcritical_") || name.starts_with("ensman_supercritical_") ||
            name.starts_with("ensman_blast_")) {
            if (name.ends_with("_adiabatic")) return shell::evolve<0>(run);
            if (name.ends_with("_1t")) return shell::evolve<-1>(run);
            if (name.ends_with("_2t")) return shell::evolve<-2>(run);
            if (name.ends_with("_m1")) return shell::evolve<1>(run);
            if (name.ends_with("_m2")) return shell::evolve<2>(run);
            if (name.ends_with("_m3")) return shell::evolve<3>(run);
        }
        bool const heating = name.starts_with("ensman_heating_");
        double const fraction = heating ? 1.e-5 : name.contains("scattering") ? 0. :
            name.contains("k6") ? 1.e-6 : name.contains("k7") ? 1.e-7 : 1.;
        if (name.contains("_1t") || name.contains("_2t"))
            return diffusion(run, heating, name.ends_with("_1t"), fraction);
        if (name.ends_with("_m1")) return evolve<1>(run, Case::cooling, fraction);
        if (name.ends_with("_m2")) return evolve<2>(run, Case::cooling, fraction);
        if (name.ends_with("_m3")) return evolve<3>(run, Case::cooling, fraction);
        throw std::invalid_argument("Unknown Ensman paper benchmark");
    }
    auto const problem = select(run.name);
    if (problem == ensman::Case::blast &&
        (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        planar::adaptive(run, planar::Model::blast);
        return;
    }
    if ((problem == ensman::Case::subcritical || problem == ensman::Case::supercritical) &&
        (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        planar::adaptive(run, problem == ensman::Case::subcritical ?
            planar::Model::subcritical : planar::Model::supercritical);
        return;
    }
    if ((problem == ensman::Case::heating || problem == ensman::Case::cooling) &&
        (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        int const degree = run.name.ends_with("_m3") ? 3 : run.name.ends_with("_m2") ? 2 : 1;
        radial_ensman::adaptive(run, problem, degree);
        return;
    }
    if (problem == ensman::Case::equilibrium &&
        (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree")) {
        int const degree = run.name.ends_with("_m3") ? 3 : run.name.ends_with("_m2") ? 2 : 1;
        radial_equilibrium::adaptive(run, degree);
        return;
    }
    if (run.name.ends_with("_m3")) {
        evolve<3>(run, problem);
    } else if (run.name.ends_with("_m2")) {
        evolve<2>(run, problem);
    } else {
        evolve<1>(run, problem);
    }
}
}    // namespace problems
