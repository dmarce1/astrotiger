#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "valencia_atmosphere.hpp"

namespace valencia {

void Atmosphere::validate() const {
    if (!std::isfinite(density) || !std::isfinite(pressure)
        || !((density == 0 && pressure == 0) || (density > 0 && pressure > 0))) {
        throw std::invalid_argument("Atmosphere density and pressure must both be zero or positive");
    }
    if (!(cutoff >= 1 && std::isfinite(cutoff))) {
        throw std::invalid_argument("Atmosphere cutoff must be finite and at least one");
    }
    if (!(maxMagnetization >= 0 && std::isfinite(maxMagnetization))
        || (!enabled() && maxMagnetization != 0)) {
        throw std::invalid_argument("A positive magnetization ceiling requires an atmosphere");
    }
}

namespace {

bool allFinite(auto const &values) {
    return std::all_of(values.begin(), values.end(), [](double v) { return std::isfinite(v); });
}

// Lower one component with the physical spatial metric.
double lower(Point const &frame, Vector const &v, int i) {
    auto const &row = frame.metric.g[i];
    return (row[0] * v[0] + row[1] * v[1] + row[2] * v[2]) / frame.phi2;
}

template <class Gas, class Fields>
bool recoverable(fo_ccz4::State const &g, Fields const &u, Eos eos,
    double *pressure, bool allowColdCorrection = false) {
    if (!allFinite(u) || !allFinite(g)) {
        return false;
    }
    try {
        double corrected;
        Gas const gas(g, u, eos, allowColdCorrection ? &corrected : nullptr);
        auto const &v = gas.primitive;
        if constexpr (requires { v.magnetic; }) {
            if (!allFinite(v.magnetic) || !std::isfinite(v.cleaning)) {
                return false;
            }
        }
        if (pressure) {
            *pressure = v.pressure;
        }
        return u[mass] == 0 || (v.rho > 0 && v.pressure > 0 && std::isfinite(v.rho)
            && std::isfinite(v.pressure) && allFinite(v.velocity));
    } catch (std::logic_error const &) {
        return false; // Invalid metric, gamma or inadmissible matter.
    } catch (std::runtime_error const &) {
        return false; // Pressure iteration failed.
    }
}

// Static atmosphere as in Fields et al. (arXiv:2409.10384, p. 4). Here the
// magnetic ceiling bounds Eulerian B^2/rho, and the thermal floor is on p.
template <class Gas, class Fields>
bool apply(fo_ccz4::State const &g, Fields &u, Eos eos, Atmosphere const &a) {
    if (!a.enabled()) {
        return false;
    }
    if (!allFinite(u) || !allFinite(g)) {
        throw std::domain_error("An atmosphere cannot repair nonfinite data");
    }
    // D = rho W bounds rho from above even before primitive recovery. This
    // permits low-D repairs without attempting a solve on invalid matter.
    double const gamma = eos.gamma;
    Point const frame(g, {}, eos);
    double floor = a.density;
    double b2 = 0;
    if constexpr (requires(Gas const &gas) { gas.lowerMagnetic; }) {
        Vector field;
        for (int i = 0; i < 3; ++i) {
            field[i] = u[grmhd::magnetic + i] / frame.volume;
        }
        for (int i = 0; i < 3; ++i) {
            b2 += field[i] * lower(frame, field, i);
        }
        if (a.maxMagnetization > 0) {
            floor = std::max(floor, b2 / a.maxMagnetization);
        }
    }
    double const threshold = a.cutoff * floor;
    if (!std::isfinite(threshold)) {
        throw std::domain_error("Atmosphere density threshold overflow");
    }

    Fields next = u;
    bool reset = u[mass] <= frame.volume * threshold;
    if (!reset) {
        // A fast dilute flow can have large D. Propagate any failure here
        // so that the limiter or timestep controller can handle the interior.
        Gas const gas(g, u, eos, eos.hybrid ? &next[tau] : nullptr);
        auto const &v = gas.primitive;
        reset = v.rho <= threshold;
        if (!reset) {
            if (v.pressure >= a.pressure) {
                if (next[tau] == u[tau]) {
                    return false;
                }
                // A cold correction preserves mass, momentum and field.
                u[tau] = next[tau];
                return true;
            }
            // At fixed rho, v and B, delta(rho h) = gamma delta(p)/(gamma-1).
            // Update only S_i and tau, leaving the mass exactly unchanged.
            double const w = (u[mass] / frame.volume) / v.rho;
            double const dp = frame.volume * (a.pressure - v.pressure);
            double const change = (gamma / (gamma - 1)) * dp * w * w;
            for (int i = 0; i < 3; ++i) {
                next[i] += change * lower(frame, v.velocity, i);
            }
            next[tau] += change - dp;
        }
    }
    if (reset) {
        next[0] = next[1] = next[2] = 0;
        next[mass] = frame.volume * floor;
        auto const c = eos.hybrid ? cold(floor) : Cold{};
        double const thermal = std::max(0., a.pressure - c.pressure) / (gamma - 1);
        next[tau] = frame.volume * (floor * c.epsilon + thermal + 0.5 * b2);
    }
    // Do not publish a gas whose requested pressure is lost in the magnetic
    // energy at machine precision. The caller retains its original state.
    double recovered = 0;
    if (!recoverable<Gas>(g, next, eos, &recovered)) {
        throw std::domain_error("Atmosphere produced an inadmissible Valencia state");
    }
    // Rounding the combined energy and then undoing densitization
    // can leave even a positive recovered pressure below the requested
    // floor. Reapply the missing thermal energy, rounding upward. Limit
    // retries and keep the original state if recovery cannot represent it.
    for (int retry = 0; recovered < a.pressure; ++retry) {
        if (retry == 4) {
            throw std::domain_error("Valencia atmosphere cannot resolve the pressure floor");
        }
        double const missing = (a.pressure - recovered) / (gamma - 1);
        next[tau] = std::nextafter(std::fma(frame.volume, missing, next[tau]),
            std::numeric_limits<double>::infinity());
        if (!recoverable<Gas>(g, next, eos, &recovered)) {
            throw std::domain_error("Valencia atmosphere correction failed recovery");
        }
    }
    if (next == u) {
        return false;
    }
    u = next;
    return true;
}

} // namespace

bool applyAtmosphere(fo_ccz4::State const &g, Conserved &u, Eos eos, Atmosphere const &a) {
    return apply<Point>(g, u, eos, a);
}

bool applyAtmosphere(
    fo_ccz4::State const &g, grmhd::Conserved &u, Eos eos, Atmosphere const &a) {
    return apply<grmhd::Point>(g, u, eos, a);
}

bool admissible(fo_ccz4::State const &g, Conserved const &u, Eos eos,
    double *pressure, bool allowColdCorrection) {
    return recoverable<Point>(g, u, eos, pressure, allowColdCorrection);
}

bool admissible(fo_ccz4::State const &g, grmhd::Conserved const &u, Eos eos,
    double *pressure, bool allowColdCorrection) {
    return recoverable<grmhd::Point>(g, u, eos, pressure, allowColdCorrection);
}

} // namespace valencia
