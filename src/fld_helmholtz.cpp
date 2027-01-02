// Stationary gray source with independent transport and absorption means.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

#include <helmholtz/device.hpp>
#include <helmholtz/eos.hpp>

#include "constants.hpp"
#include "fld_helmholtz.hpp"
#include "opacities.hpp"

namespace fld {
namespace {
    using Exchange = HelmholtzExchange;

    // GN93hz (10/03/95), relative metal mass fractions, and the same atomic
    // weights as tools/tops/scattering.py. Compile the normalized mixture once.
    constexpr auto metal = [] {
        struct Element {
            int charge;
            double mass;
            int ppm;
        };
        constexpr Element elements[] = {{6, 12.011, 173285}, {7, 14.007, 53152},
            {8, 15.999, 482273}, {10, 20.180, 98668}, {11, 22.990, 1999}, {12, 24.305, 37573},
            {13, 26.982, 3238}, {14, 28.085, 40520}, {15, 30.974, 355}, {16, 32.06, 21142},
            {17, 35.45, 456}, {18, 39.95, 5379}, {19, 39.098, 210}, {20, 40.078, 3734},
            {22, 47.867, 211}, {24, 51.996, 1005}, {25, 54.938, 548}, {26, 55.845, 71794},
            {28, 58.693, 4459}};
        struct Counts {
            double ions, electrons;
        };
        Counts sum{};
        for (auto const& e : elements) {
            sum.ions += e.ppm / e.mass;
            sum.electrons += e.charge * e.ppm / e.mass;
        }
        // The printed fractions sum to 1.000001.
        return Counts{sum.ions / 1000001, sum.electrons / 1000001};
    }();

    bool positive(double x) {
        return x > 0 && std::isfinite(x);
    }

    helmholtz::Composition composition(Exchange::Material const& m) {
        double const x = m.hydrogen, z = m.metals;
        if (!(positive(m.density) && x >= 0 && z >= 0 && x <= 1 - z))
            throw std::invalid_argument("Invalid Helmholtz density or GN93 composition");
        if (z > .1)
            throw std::out_of_range("OPAL Type 1 requires Z <= 0.1");
        double const h = x / 1.0080, he = (1 - z - x) / 4.0026;
        double const ions = h + he + z * metal.ions;
        return {1 / ions, (h + 2 * he + z * metal.electrons) / ions};
    }

    // The EOS probes table endpoints where even an intermediate derivative
    // can trap. As in helmholtz_eos.cpp, restore the calling thread's traps.
    struct Environment {
        std::fenv_t saved;
        Environment() {
            if (std::feholdexcept(&saved))
                throw std::runtime_error("Cannot save the floating-point environment");
        }
        ~Environment() {
            std::fesetenv(&saved);
        }
    };

    helmholtz::TableView const& table() {
        static helmholtz::Eos const eos;
        static auto const view = eos.tableView();
        return view;
    }

    void check(helmholtz::Status status) {
        if (status == helmholtz::Status::out_of_range)
            throw std::out_of_range("State outside the Helmholtz table");
        if (status != helmholtz::Status::success)
            throw std::domain_error("Invalid or unresolved Helmholtz gas state");
    }
}    // namespace

HelmholtzExchange::HelmholtzExchange(Units units, double lightRatio,
    std::optional<MassOpacity> prescribed)
  : units_(units)
  , ratio_(lightRatio)
  , prescribed_(prescribed) {
    if (!(positive(units.length) && positive(units.density) && positive(units.speed) &&
            ratio_ >= 1 && std::isfinite(ratio_)))
        throw std::invalid_argument("Invalid gray Helmholtz units or light speed ratio");
    if (prescribed && !(prescribed->absorption >= 0 && std::isfinite(prescribed->absorption) &&
            prescribed->extinction >= 0 && std::isfinite(prescribed->extinction)))
        throw std::invalid_argument("Invalid prescribed gray mass opacity");
    auto const c = getCgsConstants();
    lightSpeed_ = c.c / units.speed / ratio_;
    emission_ = c.aR / units.density / units.speed / units.speed;
    if (!(positive(lightSpeed_) && positive(emission_)))
        throw std::out_of_range("Unrepresentable gray Helmholtz units");
}

// Density and composition are fixed during a local exchange. The hydro
// density and speed scales are independent of the gravitational code units
// used by opalOpacities(), so convert the CGS mass means explicitly.
struct HelmholtzExchange::Cell {
    HelmholtzExchange const& model;
    Material material;
    helmholtz::Composition plasma;
    double rho, column, scale;

    Cell(HelmholtzExchange const& source, Material m)
      : model(source)
      , material(m)
      , plasma(composition(m))
      , rho(m.density * source.units_.density)
      , column(rho * source.units_.length)
      , scale(m.density / source.units_.speed / source.units_.speed) {
        if (!(positive(rho) && positive(column) && positive(scale)))
            throw std::out_of_range("Unrepresentable gray Helmholtz material");
    }

    State at(double t) const {
        // Gas excludes the photon contribution. Only radiation uses a_R T^4.
        double const x = material.hydrogen, z = material.metals;
        auto const mass = model.prescribed_ ? *model.prescribed_ :
            MassOpacity{topsPlanck(rho, t, x, z), opalRosseland(rho, t, x, z)};
        double const kappa = column * mass.absorption, chi = column * mass.extinction;
        helmholtz::Result result;
        check(helmholtz::evaluate(table(), {t, rho, plasma.abar, plasma.zbar}, result));
        check(helmholtz::validate(result, helmholtz::Component::gas));
        double const t2 = t * t;
        State const state{{scale * result.gas.energy.value, model.emission_ * t2 * t2}, t,
            scale * result.gas.energy.d_temperature, kappa, chi};
        if (!(positive(state.energy.gas) && positive(state.energy.radiation) &&
                positive(state.heatCapacity) && (mass.absorption == 0 || positive(kappa)) &&
                (mass.extinction == 0 || positive(chi))))
            throw std::out_of_range("Unrepresentable gray Helmholtz state");
        return state;
    }
};

HelmholtzExchange::State HelmholtzExchange::equilibrium(
    Material material, double temperature) const {
    if (!positive(temperature))
        throw std::invalid_argument("Helmholtz temperature must be positive");
    Environment const guard;
    return Cell(*this, material).at(temperature);
}

HelmholtzExchange::State HelmholtzExchange::solve(
    Material material, Energy initial, double dt) const {
    if (!(positive(initial.gas) && initial.radiation >= 0 && std::isfinite(initial.radiation) &&
            dt >= 0 && std::isfinite(dt)))
        throw std::invalid_argument("Invalid gray Helmholtz predictor or timestep");

    Environment const guard;
    Cell const cell(*this, material);
    double t;
    check(helmholtz::temperature(table(), cell.rho, initial.gas / cell.scale, cell.plasma,
        helmholtz::Variable::energy, helmholtz::Component::gas, t));
    auto state = cell.at(t);
    double const e0 = initial.radiation;
    if (dt == 0 || state.kappa == 0 || e0 == state.energy.radiation) {
        state.energy = initial;
        return state;
    }

    // Quokka (Wibking & Krumholz 2022, eqs. 26-33) with OctoII's R = c/chat.
    // Eliminate E1 using E1-E0 = w*(B(T)-E0), w = k/(1+k), k = chat*dt*kappa(T).
    // A root between the initial gas and radiation temperatures cannot overshoot
    // equilibrium. Uncovered states are never replaced by a different opacity.
    double const radiationT = std::sqrt(std::sqrt(e0 / emission_));
    double lo = std::min(t, radiationT), hi = std::max(t, radiationT);
    double previousT = t, previousW = 0;
    long double const path = static_cast<long double>(lightSpeed_) * dt;
    for (int iteration = 0; iteration < 80; ++iteration) {
        long double const k = path * state.kappa;
        double const w = k / (1 + k);
        double const b = state.energy.radiation;
        double const delta = b - e0;
        double const heat = state.energy.gas;
        double const transfer = ratio_ * (w * delta);
        double const residual = (heat - initial.gas) + transfer;
        // The inverse EOS has a relative energy tolerance of 1e-12.
        double const tolerance = 2.e-12 * std::max(heat, initial.gas) +
            8 * std::numeric_limits<double>::epsilon() * ratio_ * w * b;
        if (std::abs(residual) <= tolerance) {
            // A small transfer should never feed EOS inversion noise into
            // the gas. For large transfers compute the smaller reservoir
            // directly and balance the increment of the other one.
            double const er = k > 1 ? b - delta / (1 + k) : e0 + w * delta;
            if (ratio_ * er <= heat || std::abs(transfer) < .5 * initial.gas) {
                state.energy = {initial.gas - transfer, er};
            } else {
                state.energy.radiation = e0 - (heat - initial.gas) / ratio_;
            }
            if (!(positive(state.energy.gas) && state.energy.radiation >= 0 &&
                    std::isfinite(state.energy.radiation)))
                throw std::domain_error("Nonphysical gray Helmholtz candidate");
            return state;
        }

        if (residual < 0)
            lo = t;
        else
            hi = t;
        // Exact EOS and blackbody derivatives plus the secant slope of w.
        // The latter costs no additional lookups and is only a step proposal.
        // Temperature-dependent means need not give a monotone residual.
        double const slope = t == previousT ? 0 : (w - previousW) / (t - previousT);
        double const jacobian = state.heatCapacity + ratio_ * (4 * w * b / t + slope * delta);
        double next = jacobian > 0 ? t - residual / jacobian : t;
        if (!(next > lo && next < hi) || iteration % 8 == 7)
            next = std::midpoint(lo, hi);
        if (!(next > lo && next < hi))
            break;
        previousW = w;
        previousT = t;
        t = next;
        state = cell.at(t);
    }
    throw std::runtime_error("Gray Helmholtz exchange did not converge");
}

}    // namespace fld
