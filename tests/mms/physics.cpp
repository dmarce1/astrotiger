#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

#ifdef OCTOII_NUCLEAR
#include "physical_constants.hpp"
#include "burn.hpp"
#endif
#include "euler_state.hpp"
#include "fo_ccz4.hpp"
#include "mhd_state.hpp"
#include "physics.hpp"
#include "radiation_exchange.hpp"
#include "radiation_state.hpp"

namespace manufactured {
namespace {

    using Euler = EulerState<double, 3>;
    using Mhd = MHDState<double, 3>;
    using Light = RadiationState<double>;
    constexpr double gammaGas = 5.0 / 3;
    constexpr double tau = 2 * std::numbers::pi;
    constexpr double pressure0 = 0.08;
    constexpr double grScale = 0.01;

    double prescribedDensity(double phase) {
        return 1 + densityAmplitude * std::cos(tau * phase);
    }

    template <class T>
    T load(In input) {
        T u;
        std::copy(input.begin(), input.end(), u.begin());
        return u;
    }

    void deposit(Out left, Out right, auto const& flux, double invDx) {
        for (std::size_t i = 0; i < left.size(); ++i) {
            double const rate = invDx * flux[i];
            left[i] -= rate;
            right[i] += rate;
        }
    }

#ifdef OCTOII_NUCLEAR
    // Gamma-law thermal energy is also used for the advected entropy tracer.
    void heating(Out gasRate, double rate, double thermal) {
        gasRate[4] += rate;
        if (gasRate.size() == 6) {
            gasRate[5] += rate * std::pow(thermal, 1 / gammaGas - 1) / gammaGas;
        }
    }

#endif

    void gasWave(double rho, double pressure, double a, Out u, Out f) {
        std::array const v{0.12 + 0.035 * std::sin(a), -0.03 * std::cos(a), 0.04 * std::sin(2 * a)};
        std::array const b{0.1, 0.07 + 0.03 * std::cos(a), -0.05 * std::sin(a)};
        double const e = pressure / (gammaGas - 1);
        bool const magnetic = u.size() == 9;
        double totalPressure = pressure, work = 0;
        u[3] = rho;
        u[4] = e;
        for (int i = 0; i < 3; ++i) {
            u[i] = rho * v[i];
            u[4] += 0.5 * u[i] * v[i];
            f[i] = u[i] * v[0];
            if (magnetic) {
                u[5 + i] = b[i];
                u[4] += 0.5 * b[i] * b[i];
                totalPressure += 0.5 * b[i] * b[i];
                f[i] -= b[i] * b[0];
                f[5 + i] = b[i] * v[0] - b[0] * v[i];
                work += v[i] * b[i] * b[0];
            }
        }
        f[0] += totalPressure;
        f[3] = u[0];
        f[4] = (u[4] + totalPressure) * v[0] - work;
        if (!magnetic) {
            u[5] = std::pow(e, 1 / gammaGas);
            f[5] = u[5] * v[0];
        }
    }

    void lightWave(double a, Out u, Out f) {
        u[0] = 0.018 + 0.007 * std::sin(a);
        u[1] = 0.012 * std::cos(a);
        u[2] = -0.015 * std::sin(2 * a);
        u[3] = 0.11 + 0.01 * std::cos(a);
        double const f2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        double const p = (std::sqrt(4 * u[3] * u[3] - 3 * f2) - u[3]) / 3;
        for (int i = 0; i < 3; ++i) {
            f[i] = u[i] * u[0] / (u[3] + p);
        }
        f[0] += p;
        f[3] = u[0];
    }

    // Independent primitive form of the mixed-frame M1 exchange on the reference wave.
    void exactExchange(In gas, In light, double e, Out dg, Out dr) {
        double vf = 0, vv = 0, ff = 0;
        for (int d = 0; d < 3; ++d) {
            double const v = gas[d] / gas[3];
            vf += v * light[d];
            vv += v * v;
            ff += light[d] * light[d];
        }
        double const h = (2 * light[3] + std::sqrt(4 * light[3] * light[3] - 3 * ff)) / 3;
        double const z = 1 - vf / h;
        double const power = (1 + 0.5 * vv) * 0.2 *
            (light[3] - std::pow(e / gas[3], 4) - vf + (1 + vv) * z * (vf - h * vv));
        double const drag = 0.4 * (1 + 0.5 * vv) * z;
        double thermal = power;
        for (int d = 0; d < 3; ++d) {
            double const v = gas[d] / gas[3];
            double const force = drag * light[d] + (power - drag * h) * v;
            dg[d] += force;
            dr[d] -= force;
            thermal -= force * v;
        }
        dg[4] += power;
        dr[3] -= power;
        if (gas.size() == 6) {
            dg[5] += thermal * std::pow(e, 1 / gammaGas - 1) / gammaGas;
        }
    }

#ifdef OCTOII_NUCLEAR
    // The network's physical inputs are mapped from smooth, dimensionless test
    // fields. Valencia uses a comoving heating four-vector and proper burn time.
    void burnRates(In x, In dx, Out dxdt, In u, Out du, Out dheat, double rho, double temperature,
        double lapse, double lorentz, double vx, std::array<double, 3> const& lower, bool gr) {
        double const q = reaction(rho, temperature, x, dxdt);
        for (std::size_t i = 0; i < x.size(); ++i) {
            dxdt[i] = lapse * (dxdt[i] / lorentz - vx * dx[i]);
        }
        if (u.empty()) {
            dheat[0] = lapse * q / 1.e17;
        } else if (gr) {
            constexpr double c = PhysicalConstants::speedOfLight<double>();
            double const energy = lapse * u[3] * q / (c * c);
            du[4] += energy;
            for (int i = 0; i < 3; ++i) {
                du[i] += lower[i] * energy;
            }
        } else {
            heating(du, u[3] * q / 1.e17, temperature * pressure0 * u[3] / (gammaGas - 1));
        }
    }
#endif

}    // namespace

Physics::Physics(std::string const& selection) {
    bool hydro = false, gr = false, radiation = false, nuclear = false;
    std::string_view rest(selection);
    while (true) {
        auto const end = rest.find('+');
        auto const word = rest.substr(0, end);
        auto select = [&](bool& flag) {
            if (flag) {
                throw std::invalid_argument("Repeated physics module: " + std::string(word));
            }
            flag = true;
        };
        if (word == "hydro")
            select(hydro);
        else if (word == "mhd")
            select(magnetic);
        else if (word == "gravity")
            select(poisson);
        else if (word == "gr")
            select(gr);
        else if (word == "radiation")
            select(radiation);
        else if (word == "nuclear")
            select(nuclear);
        else
            throw std::invalid_argument("Unknown or empty physics module: " + std::string(word));
        if (end == rest.npos)
            break;
        rest.remove_prefix(end + 1);
    }
    auto add = [&](std::string_view name, std::size_t n) {
        Block const block{name, fields, n};
        fields += n;
        return block;
    };
    if (hydro || magnetic)
        gas = add(magnetic ? "mhd" : "hydro", magnetic ? 9 : gr ? 5 : 6);
    if (gr)
        metric = add("gr", fo_ccz4::State{}.size());
    if (radiation)
        light = add("radiation", 4);
    if (nuclear) {
#ifdef OCTOII_NUCLEAR
        fuel = add("nuclear", nuclides());
        if (!gas)
            heat = add("thermal", 1);
#else
        throw std::invalid_argument("nuclear requires OCTOII_NUCLEAR_NETWORK, e.g. aprox13");
#endif
    }
}

std::vector<Block> Physics::blocks() const {
    std::vector<Block> result;
    for (auto b : {gas, metric, light, fuel, heat}) {
        if (b)
            result.push_back(b);
    }
    return result;
}

double Physics::density(In state, double phase) const {
    if (!gas)
        return prescribedDensity(phase);
    if (metric)
        return recoverGr(metric(state), gas(state)).rho / grScale;
    return gas(state)[3];
}

void Physics::exact(double phase, double acceleration, Out state, Out flux, Out source) const {
    double const a = tau * phase;
    double const rho = prescribedDensity(phase);
    double const temperature = 1 + 0.035 * std::sin(a);
    double const pressure = pressure0 * rho * temperature;
    auto const u = gas(state), du = gas(source);
    if (metric) {
        exactGr(phase, grScale * rho, grScale * pressure, metric(state), u, metric(flux), gas(flux),
            metric(source), du);
    } else if (gas) {
        gasWave(rho, pressure, a, u, gas(flux));
    }
    if (gas && poisson) {
        du[0] += u[3] * acceleration;
        du[4] += u[0] * acceleration;
    }
    if (light) {
        lightWave(a, light(state), light(flux));
        if (gas && !metric) {
            exactExchange(u, light(state), pressure / (gammaGas - 1), du, light(source));
        }
    }
#ifdef OCTOII_NUCLEAR
    if (fuel) {
        if (heat)
            heat(state)[0] = temperature;
        // Temporarily store the analytic derivative in the zero-flux slots.
        auto const dx = fuel(flux);
        composition(a, fuel(state), dx);
        for (auto& v : dx)
            v *= tau;
        double const lapse = metric ? std::sqrt(1 - 0.04 * std::sin(a)) : 1;
        // On the prescribed wave W = 1 and v = 0 in GR. Project the
        // reference burn independently of the numerical energy coupling.
        auto const rates = fuel(source);
        double const q = reaction(rho, temperature, fuel(state), rates);
        double const velocity = gas && !metric ? 0.12 + 0.035 * std::sin(a) : 0;
        for (std::size_t i = 0; i < rates.size(); ++i) {
            rates[i] = lapse * rates[i] - velocity * dx[i];
        }
        if (heat) {
            heat(source)[0] = lapse * q / 1.e17;
        } else if (metric) {
            constexpr double c = PhysicalConstants::speedOfLight<double>();
            du[4] += lapse * lapse * grScale * rho * q / (c * c);
        } else {
            double const power = rho * q / 1.e17;
            du[4] += power;
            if (!magnetic) {
                du[5] += u[5] * power * (gammaGas - 1) / (pressure * gammaGas);
            }
        }
        std::ranges::fill(dx, 0.0);
    }
#endif
}

void Physics::volume(In state, In gradient, double phase, double acceleration, Out rate) const {
    auto const u = gas(state);
    auto const du = gas(rate);
    if (metric) {
        volumeGr(metric(state), u, metric(gradient), metric(rate), du);
    }
    if (poisson && gas) {
        du[0] += u[3] * acceleration;
        du[4] += u[0] * acceleration;
    }
    if (!metric && gas && (light || fuel)) {
        double const e = magnetic ? load<Mhd>(u).getPressure() / (gammaGas - 1) :
                                    load<Euler>(u).energyResidual(1 / u[3]);
        if (light) {
            auto const r = light(state);
            std::array<double, 9> const ur{u[0], u[1], u[2], u[3], u[4], r[0], r[1], r[2], r[3]};
            double tracer;
            auto const src = radiationExchange(ur, 0.2, 0.4, 1.0, &e, &tracer);
            for (int i = 0; i < 5; ++i)
                du[i] += src[i];
            if (!magnetic)
                du[5] += tracer;
            for (int i = 0; i < 4; ++i)
                light(rate)[i] += src[5 + i];
        }
#ifdef OCTOII_NUCLEAR
        if (fuel) {
            burnRates(fuel(state), fuel(gradient), fuel(rate), u, du, {}, u[3],
                (gammaGas - 1) * e / (u[3] * pressure0), 1, 1, u[0] / u[3], {}, false);
        }
#endif
    }
#ifdef OCTOII_NUCLEAR
    if (fuel && (metric || !gas)) {
        auto const p = metric ? recoverGr(metric(state), u) : GrGas{0, 0, 1, 1, 0, {}};
        burnRates(fuel(state), fuel(gradient), fuel(rate), u, du, heat(rate),
            gas ? p.rho / grScale : prescribedDensity(phase),
            gas ? p.pressure / (p.rho * pressure0) : heat(state)[0], p.lapse, p.lorentz, p.vx,
            p.lowerVelocity, bool(metric));
    }
#endif
}

void Physics::face(In left, In right, double invDx, Out dl, Out dr) const {
    if (metric) {
        faceGr(metric(left), gas(left), metric(right), gas(right), invDx, metric(dl), gas(dl),
            metric(dr), gas(dr));
    } else if (magnetic) {
        deposit(gas(dl), gas(dr),
            solveRiemannProblem(
                load<Mhd>(gas(left)), load<Mhd>(gas(right)), 0, 0.0, RiemannSolver::hll),
            invDx);
    } else if (gas) {
        deposit(gas(dl), gas(dr),
            solveRiemannProblem(load<Euler>(gas(left)), load<Euler>(gas(right)), 0), invDx);
    }
    if (light) {
        deposit(light(dl), light(dr),
            solveRiemannProblem(load<Light>(light(left)), load<Light>(light(right)), 0), invDx);
    }
}

}    // namespace manufactured
