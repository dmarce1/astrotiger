// Full 3D TOV benchmarks on an isolated Cartesian box (G=c=M_sun=1).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "fo_ccz4_history.hpp"
#include "grmhd_coupled.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "rotating_star.hpp"
#include "tov.hpp"
#include "tov_run.hpp"
#include "valencia_coupled.hpp"

namespace tov {
namespace {

using Vector = valencia::Vector;

struct Settings {
    int width, order;
    double length, finalTime, cfl;
    bool limiter = true;
    double shockThreshold = 0.2;
    valencia::Atmosphere atmosphere{1e-10, 1e-18};
    int outputEvery = 0;
    std::ofstream *history = nullptr;
    Balance balance = Balance::hydrostatic;
    RotatingStar const *rotating = nullptr;
};

template <class Model>
constexpr bool magnetic = std::is_same_v<Model, grmhd::Coupled>;

template <class Model>
typename Model::State atRest(Sample const &data, valencia::Eos eos) {
    auto const &g = data.geometry;
    if constexpr (magnetic<Model>) {
        return {g, grmhd::fromPrimitive(g, {data.rho, {}, data.pressure, {}, 0}, eos)};
    } else {
        return {g, valencia::fromPrimitive(g, {data.rho, {}, data.pressure}, eos)};
    }
}

Vector centered(Vector x, double length) {
    for (auto &v : x) {
        v -= 0.5 * length;
    }
    return x;
}

template <class Model>
typename Model::State equilibrium(Vector const &x, Profile const &star, Settings const &s) {
    if constexpr (!magnetic<Model>) {
        if (s.rotating) {
            auto const data = s.rotating->sample(centered(x, s.length));
            return {data.geometry, valencia::fromPrimitive(data.geometry,
                {data.rho, data.velocity, data.pressure}, star.eos())};
        }
    }
    return atRest<Model>(star.sample(centered(x, s.length)), star.eos());
}

template <int N, class Model>
void initialize(fo_ccz4::Dg<3, N, Model> &grid, Profile const &star, Settings const &s) {
    if constexpr (magnetic<Model>) {
        PoloidalSeed const seed(star);
        grid.initialize([&](Vector x) {
            x = centered(x, s.length);
            auto const data = star.sample(x);
            auto const field = seed.field(x, data);
            return grmhd::State{data.geometry, grmhd::fromPrimitive(data.geometry,
                {data.rho, {}, data.pressure, field, 0}, star.eos())};
        });
    } else {
        grid.initialize([&](Vector const &x) { return equilibrium<Model>(x, star, s); });
    }
}

template <int N, class Model>
Diagnostics measure(fo_ccz4::Dg<3, N, Model> const &grid, double length, valencia::Eos eos) {
    Diagnostics d;
    int centers = 0;
    double const mid = 0.5 * length;
    constexpr int offset = magnetic<Model> ? int(fo_ccz4::State{}.size()) + grmhd::magnetic : -1;
    grid.template forEachNodeWithGradient<offset>([&](Vector const &x, auto const &u, double w,
        fo_ccz4::Gradient const &du, double div = 0) {
        auto const &g = u.geometry;
        typename Model::Point const gas(g, u.fluid, eos);
        auto const &v = gas.primitive;
        bool center = true;
        for (double coordinate : x) {
            center &= std::abs(coordinate - mid) <= 4 * std::numeric_limits<double>::epsilon() * mid;
        }
        if (center) {
            d.centralDensity += v.rho;
            d.centralLapse += gas.lapse;
            ++centers;
        }
        d.baryonMass += w * u.fluid[valencia::mass];
        d.maxAbsK = std::max(d.maxAbsK, std::abs(g[fo_ccz4::K]));
        auto const residual = constraints(g, du, gas);
        d.hamiltonianL2 += w * residual.hamiltonian * residual.hamiltonian;
        double speed2 = 0;
        for (int i = 0; i < 3; ++i) {
            d.momentumL2 += w * residual.momentum[i] * residual.momentum[i];
            for (int j = 0; j < 3; ++j) {
                speed2 += gas.metric.g[i][j] * v.velocity[i] * v.velocity[j];
            }
        }
        speed2 /= gas.phi2;
        d.maxSpeed = std::max(d.maxSpeed, std::sqrt(std::max(0., speed2)));
        if constexpr (magnetic<Model>) {
            double b2 = 0, bv = 0;
            for (int i = 0; i < 3; ++i) {
                b2 += gas.lowerMagnetic[i] * v.magnetic[i];
                bv += gas.lowerMagnetic[i] * v.velocity[i];
            }
            d.maxField = std::max(d.maxField, std::sqrt(b2));
            // Integral of Eulerian electromagnetic energy, E = -v x B.
            d.magneticEnergy += 0.5 * w * gas.volume * (b2 * (1 + speed2) - bv * bv);
            div /= gas.volume;
            d.divBL2 += w * div * div;
        }
    });
    if (centers != 8) {
        throw std::logic_error("TOV needs eight coincident central Lobatto traces");
    }
    d.centralDensity /= centers;
    d.centralLapse /= centers;
    double const volume = length * length * length;
    d.hamiltonianL2 = std::sqrt(d.hamiltonianL2 / volume);
    d.momentumL2 = std::sqrt(d.momentumL2 / volume);
    d.divBL2 = std::sqrt(d.divBL2 / volume);
    if (
#ifndef NDEBUG
        !std::isfinite(d.baryonMass + d.centralDensity + d.centralLapse + d.maxAbsK
            + d.hamiltonianL2 + d.momentumL2 + d.divBL2 + d.magneticEnergy + d.maxSpeed) ||
#endif
        !(d.baryonMass > 0 && d.centralDensity > 0 && d.maxSpeed < 1)) {
        throw std::domain_error("Invalid TOV diagnostics");
    }
    return d;
}

void record(std::ofstream &out, Result const &r) {
    auto const &d = r.final;
    auto const &a = r.stats;
    out << r.steps << ',' << r.time << ',' << d.centralDensity << ',' << d.centralLapse << ','
        << d.baryonMass << ',' << d.maxSpeed << ',' << d.maxAbsK << ',' << d.hamiltonianL2
        << ',' << d.momentumL2 << ',' << d.magneticEnergy << ',' << d.maxField << ','
        << d.divBL2 << ',' << a.massChange << ',' << a.energyChange << ',' << a.limitedCells
        << ',' << a.rescaledCells << ',' << a.atmosphereResets << ',' << a.predictorRescales
        << ',' << a.predictorFallbacks << '\n';
}

template <int N, class Model>
Result runModel(Profile const &star, Settings const &s) {
    auto const eos = star.eos();
    typename Model::Parameters const p{.gamma = eos.gamma, .fixedMetric = false, .limiter = s.limiter,
        .shockThreshold = s.shockThreshold, .atmosphere = s.atmosphere, .hybrid = eos.hybrid};
    fo_ccz4::Dg<3, N, Model> grid(s.width, p, {.length = s.length, .periodic = false});
    initialize(grid, star, s);
    Result r;
    r.initial = r.final = measure(grid, s.length, eos);
    if (magnetic<Model> && !(r.initial.maxField > 0)) {
        throw std::invalid_argument("TOV mesh does not resolve the magnetic seed");
    }
    auto const start = grid.statistics(); // mass at t=0 already includes the atmosphere
    if (s.history) {
        *s.history << std::setprecision(17)
            << "step,t,rho_c,alpha_c,baryon_mass,max_speed,max_abs_K,H_l2,M_l2,"
               "em_energy,max_B,div_B_l2,atmosphere_mass_change,atmosphere_energy_change,"
               "limited_cells,rescaled_cells,atmosphere_resets,predictor_rescales,predictor_fallbacks\n";
        record(*s.history, r);
    }
    while (r.time < s.finalTime) {
        double const dt = std::min(grid.stableStep(s.cfl), s.finalTime - r.time);
        if (!(r.time + dt > r.time)) {
            throw std::runtime_error("TOV timestep underflow");
        }
        if (s.balance == Balance::hydrostatic) {
            // Preserve the unmagnetized stationary fluid and metric. The
            // poloidal seed and its energy remain live perturbations.
            grid.stepBalanced(dt, [&](Vector const &x) {
                return equilibrium<Model>(x, star, s);
            });
        } else {
            grid.step(dt);
        }
        r.time += dt;
        ++r.steps;
        if (r.time >= s.finalTime || (s.history && s.outputEvery > 0 && r.steps % s.outputEvery == 0)) {
            r.stats = grid.statistics();
            r.stats.massChange -= start.massChange;
            r.stats.energyChange -= start.energyChange;
            r.stats.atmosphereResets -= start.atmosphereResets;
            r.final = measure(grid, s.length, eos);
            if (s.history) {
                record(*s.history, r);
            }
        }
    }
    return r;
}

Result dispatch(bool magnetized, Profile const &star, Settings const &s) {
    if (s.width < 4 || s.width % 2 != 0) {
        throw std::invalid_argument("TOV requires an even grid.cellsPerAxis of at least four");
    }
    double const extent = s.rotating ? s.rotating->equilibrium().equator : star.radius();
    if (!(s.length > 2 * extent && std::isfinite(s.length))) {
        throw std::invalid_argument("TOV box must contain the entire star and some exterior");
    }
    if (!(s.finalTime > 0 && std::isfinite(s.finalTime))) {
        throw std::invalid_argument("TOV requires a finite positive final time");
    }
    auto const core = star.sample({});
    if (!(s.atmosphere.enabled() && s.atmosphere.density * s.atmosphere.cutoff < core.rho
            && s.atmosphere.pressure < core.pressure)) {
        throw std::invalid_argument("TOV requires a dilute atmosphere below the stellar core");
    }
    constexpr double b = PoloidalSeed::centralField;
    if (magnetized && s.atmosphere.maxMagnetization > 0 &&
        !(s.atmosphere.cutoff * (b * b / s.atmosphere.maxMagnetization) < core.rho)) {
        throw std::invalid_argument("Magnetic atmosphere would reset the TOV core");
    }
    auto solve = [&]<int N>() {
        return magnetized ? runModel<N, grmhd::Coupled>(star, s)
                          : runModel<N, valencia::Coupled>(star, s);
    };
    switch (s.order) {
    case 2:
        return solve.template operator()<2>();
    case 3:
        return solve.template operator()<3>();
    case 4:
        return solve.template operator()<4>();
    default:
        throw std::invalid_argument("TOV requires grid.order 2, 3 or 4");
    }
}

} // namespace

Result evolve(bool magnetized, int width, int order, double length, double finalTime, double cfl,
    valencia::Eos eos, Balance balance) {
    Settings s{width, order, length, finalTime, cfl};
    s.balance = balance;
    return dispatch(magnetized, Profile{eos}, s);
}

} // namespace tov

namespace problems {

void runTov(Run const &run) {
    auto const &opts = getOptions();
    auto const &h = opts.hydro;
    if (h.eos != "ideal" && h.eos != "bsk24") {
        throw std::invalid_argument("TOV requires hydro.eos=ideal or bsk24");
    }
    if (!run.restart.empty()) {
        throw std::invalid_argument("TOV has no checkpoint support");
    }
    bool const magnetic = run.name == "grmhd_tov";
    valencia::Eos const eos{h.gamma, h.eos == "bsk24"};
    tov::Profile const star(eos);
    std::optional<tov::RotatingStar> rotating;
    if (run.name == "grhd_rotating_star") {
        rotating.emplace(h.starOmega, eos);
    }
    fo_ccz4::HistoryFile out(run.name, run.output);
    tov::Settings const s{run.width, run.order, opts.grid.boxLength, run.finalTime, 0.25,
        h.valenciaLimiter, h.shockThreshold, {h.atmosphereDensity, h.atmospherePressure,
            h.atmosphereCutoff, h.maxMagnetization}, run.outputEvery, out.stream(),
        tov::Balance::hydrostatic, rotating ? &*rotating : nullptr};
    auto const r = tov::dispatch(magnetic, star, s);
    out.publish();
    auto const &d = r.final;
    double const dm = d.baryonMass - r.initial.baryonMass;
    std::printf("%.*s steps=%zu t=%.12g", int(run.name.size()), run.name.data(), r.steps, r.time);
    if (rotating) {
        auto const &q = rotating->equilibrium();
        std::printf(" mass=%.12g angular_momentum=%.12g omega=%.12g equatorial_radius=%.12g"
                    " polar_radius=%.12g circumferential_radius=%.12g iterations=%d residual=%.12g",
            q.mass, q.angularMomentum, h.starOmega, q.equator, q.pole, q.circumferentialRadius,
            q.iterations, q.residual);
    } else {
        std::printf(" mass=%.12g areal_radius=%.12g isotropic_radius=%.12g", star.mass(),
            star.arealRadius(), star.radius());
    }
    std::printf(" rho_c=%.12g relative_rho_c_change=%.12g alpha_c=%.12g baryon_mass=%.12g"
                " relative_mass_change=%.12g atmosphere_mass_change=%.12g"
                " corrected_relative_mass_change=%.12g max_speed=%.12g max_abs_K=%.12g"
                " hamiltonian_l2=%.12g momentum_l2=%.12g limited_cells=%zu atmosphere_resets=%zu",
        d.centralDensity, (d.centralDensity - r.initial.centralDensity) /
            r.initial.centralDensity, d.centralLapse, d.baryonMass, dm / r.initial.baryonMass,
        r.stats.massChange, (dm - r.stats.massChange) / r.initial.baryonMass, d.maxSpeed,
        d.maxAbsK, d.hamiltonianL2, d.momentumL2, r.stats.limitedCells, r.stats.atmosphereResets);
    std::printf(" balance=%s rescaled_cells=%zu predictor_rescales=%zu predictor_fallbacks=%zu",
        rotating ? "rotating" : "hydrostatic", r.stats.rescaledCells, r.stats.predictorRescales, r.stats.predictorFallbacks);
    if (eos.hybrid) {
        std::printf(" eos=bsk24 gamma_th=%.12g", eos.gamma);
    }
    if (magnetic) {
        std::printf(" initial_max_B=%.12g max_B=%.12g em_energy=%.12g"
                    " initial_div_B_l2=%.12g div_B_l2=%.12g",
            r.initial.maxField, d.maxField, d.magneticEnergy, r.initial.divBL2, d.divBL2);
    }
    std::printf("\n");
}

} // namespace problems
