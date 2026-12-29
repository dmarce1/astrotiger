#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "grmhd.hpp"
#include "hybrid_recovery.hpp"

namespace grmhd {
namespace {

double dot(Vector const &x, Vector const &y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

Vector contract(fo_ccz4::Metric::Matrix const &m, Vector const &x, double scale) {
    return {scale * dot(m[0], x), scale * dot(m[1], x), scale * dot(m[2], x)};
}

struct Solution {
    double inverseW, pressure, bv, inverseInertia;
};

// Mignone & McKinney (2007), Appendix A: solve for y = Q-D, Q = rho h W^2.
// All input energies share the same normalization. sb = S_i B^i.
Solution recover(double d, double excess, double s2, double b2, double sb, double gamma) {
    double const available = excess - 0.5 * b2;
    if (!(available > 0 && b2 >= 0 && s2 >= 0 && std::isfinite(s2))) {
        throw std::domain_error("Invalid GRMHD momentum or insufficient magnetic energy budget");
    }
    // On the physical branch Q >= D W. Since y = tau_fluid + p and
    // 0 < p <= (gamma-1) tau_fluid, the upper endpoint bounds the root.
    double lo = 0, hi = gamma * available;
    double y = hi;
    double const cross2 = std::max(0., b2 * s2 - sb * sb);
    for (int iteration = 0; iteration < 80; ++iteration) {
        double const q = d + y;
        double const inv = 1 / (q + b2);
        double const bv = sb / q;
        double const v2 = (s2 + (2 * q + b2) * bv * bv) * inv * inv;
        double const z = std::sqrt(std::max(0., 1 - v2));
        if (z > 0 && y * z >= d * v2 / (1 + z)) {
            // Kastaun et al., arXiv:2005.01821, Eqs. (28)-(42).
            // p = (gamma-1) rho epsilon. Rationalize 1-1/W for cold flows.
            double const electric2 = cross2 * inv * inv;
            double const fluid = available - 0.5 * electric2;
            double const pressure = (gamma - 1) * (fluid - v2 * (y + d * z / (1 + z)));
            double const residual = y - fluid - pressure;
            if (std::abs(residual) <= 4 * std::numeric_limits<double>::epsilon() * available) {
                if (!(pressure > 0)) {
                    break;
                }
                return {z, pressure, bv, inv};
            }
            if (residual > 0) {
                hi = y;
            } else {
                lo = y;
            }
            // The slope is positive for 1 < gamma <= 2 and Q >= D W.
            double const slope = z * z + (v2 - electric2 * inv)
                * ((2 - gamma) + (gamma - 1) * d / (q * z));
            double const trial = y - residual / slope;
            if (trial > lo && trial < hi) {
                y = trial;
                continue;
            }
        } else {
            // v^2 decreases with Q, so every physical root is above this trial.
            lo = y;
        }
        y = 0.5 * (lo + hi);
        if (!(y > lo && y < hi)) {
            break;
        }
    }
    throw std::domain_error("No physical GRMHD primitive state in the recovery bracket");
}

} // namespace

Conserved fromPrimitive(fo_ccz4::State const &g, Primitive const &v, valencia::Eos eos) {
    double const gamma = eos.gamma;
#ifndef NDEBUG
    if (!std::isfinite(v.cleaning)) {
        throw std::domain_error("Invalid GRMHD cleaning field");
    }
#endif
    if (v.magnetic == Vector{}) {
        auto const u = valencia::fromPrimitive(g, {v.rho, v.velocity, v.pressure}, eos);
        Conserved result{u[0], u[1], u[2], u[mass], u[tau]};
        if (v.cleaning != 0) {
            double const phi = std::exp(g[fo_ccz4::logPhi]);
            double const volume = std::sqrt(fo_ccz4::Metric(g).det) / (phi * phi * phi);
            result[cleaning] = volume * v.cleaning;
        }
        return result;
    }
    if (!(gamma > 1 && gamma <= 2)) {
        throw std::invalid_argument("GRMHD requires 1 < gamma <= 2");
    }
    fo_ccz4::Metric const metric(g);
    double const phi = std::exp(g[fo_ccz4::logPhi]);
    double const inversePhi2 = 1 / (phi * phi);
    double const volume = std::sqrt(metric.det) / (phi * phi * phi);
    auto const lower = contract(metric.g, v.velocity, inversePhi2);
    auto const field = contract(metric.g, v.magnetic, inversePhi2);
    double const v2 = dot(v.velocity, lower);
    if (!(v.rho > 0 && v.pressure > 0 && v2 >= 0 && v2 < 1 && volume > 0
            && std::isfinite(volume))) {
        throw std::domain_error("Inadmissible GRMHD primitives or spatial volume");
    }
    double const w = 1 / std::sqrt(1 - v2);
    double const u2 = w * w * v2;
    double const density = v.rho * w;
    bool const large = valencia::detail::needsEnergyScaling(density, v.pressure);
    double const excess = valencia::detail::fluidExcess(v.rho, v.pressure, w, u2, eos, large);
    double const bv = dot(v.velocity, field);

    // Scale one factor of every magnetic product along with the fluid
    // inertia. B^2 itself need not fit when the magnetic energy B^2/2 does.
    auto const assemble = [&](double scale, double restore) {
        Vector const scaled{scale * field[0], scale * field[1], scale * field[2]};
        double const b2 = dot(v.magnetic, scaled);
        if (!(b2 >= 0 && std::isfinite(b2))) {
            throw std::domain_error("Invalid GRMHD magnetic field");
        }
        double const inertia = scale * density + scale * excess + scale * v.pressure;
        Conserved u;
        for (int i = 0; i < 3; ++i) {
            double const momentum = inertia * lower[i] + (b2 * lower[i] - bv * scaled[i]);
            u[i] = volume * (restore * momentum);
            u[magnetic + i] = volume * v.magnetic[i];
        }
        u[mass] = volume * density;
        double const electric2 = b2 * v2 - (scale * bv) * bv;
        u[tau] = volume * (excess + (0.5 * restore) * (b2 + electric2));
        u[cleaning] = volume * v.cleaning;
        return u;
    };
    // With both field vectors below 2^510 the three products and their
    // electric contribution fit without scaling.
    auto const largeField = [](Vector const &b) {
        return std::max({std::abs(b[0]), std::abs(b[1]), std::abs(b[2])}) >= 0x1p510;
    };
    if (large || largeField(v.magnetic) || largeField(field)) [[unlikely]] {
        auto const u = assemble(0.25, 4.);
        if (!std::isfinite(u[tau])) {
            throw std::domain_error("Unrepresentable GRMHD energy");
        }
        return u;
    }
    return assemble(1., 1.);
}

Point::Point(fo_ccz4::State const &g, Conserved const &u, valencia::Eos eos,
    double *correctedTau)
  : metric(g) {
    double const gamma = eos.gamma;
    if (correctedTau) {
        *correctedTau = u[tau];
    }
    if (!(gamma > 1 && gamma <= 2)) {
        throw std::invalid_argument("GRMHD requires 1 < gamma <= 2");
    }
#ifndef NDEBUG
    if (!std::isfinite(u[cleaning])) {
        throw std::domain_error("Invalid GRMHD cleaning field");
    }
#endif
    if (u[magnetic] == 0 && u[magnetic + 1] == 0 && u[magnetic + 2] == 0) {
        valencia::Point const gas(g, {u[0], u[1], u[2], u[mass], u[tau]}, eos, correctedTau);
        lapse = gas.lapse;
        volume = gas.volume;
        phi2 = gas.phi2;
        energy = gas.energy;
        momentum = gas.momentum;
        raised = gas.raised;
        totalPressure = gas.primitive.pressure;
        primitive = {gas.primitive.rho, gas.primitive.velocity, totalPressure, {},
            u[cleaning] / volume};
        return;
    }
    lapse = std::exp(g[fo_ccz4::logAlpha]);
    double const phi = std::exp(g[fo_ccz4::logPhi]);
    phi2 = phi * phi;
    volume = std::sqrt(metric.det) / (phi2 * phi);
    if (!(volume > 0 && std::isfinite(volume) && lapse > 0 && std::isfinite(lapse))) {
        throw std::domain_error("GRMHD requires a positive finite spatial volume and lapse");
    }
    double const inverseVolume = 1 / volume;
    double const density = u[mass] * inverseVolume;
    double const excess = u[tau] * inverseVolume;
    energy = density + excess;
    if (!(density > 0 && excess > 0 && std::isfinite(energy))) {
        throw std::domain_error("Magnetized GRMHD requires positive density and energy");
    }
    for (int i = 0; i < 3; ++i) {
        momentum[i] = u[i] * inverseVolume;
        primitive.magnetic[i] = u[magnetic + i] * inverseVolume;
    }
    raised = contract(metric.inv, momentum, phi2);
    double const inversePhi2 = 1 / phi2;
    lowerMagnetic = contract(metric.g, primitive.magnetic, inversePhi2);
    primitive.cleaning = u[cleaning] * inverseVolume;

    // Normalize before squaring momenta or forming the cubic invariant |S x B|^2.
    double const unit = std::max(density, excess);
    double const fieldUnit = std::sqrt(unit);
    Vector s, b;
    for (int i = 0; i < 3; ++i) {
        s[i] = momentum[i] / unit;
        b[i] = primitive.magnetic[i] / fieldUnit;
    }
    // With comparable D and tau, S^2/unit may overflow even though
    // S^2/unit^2 is bounded. Scale both factors before the contraction.
    double s2;
    if (unit >= 0x1p1022) [[unlikely]] {
        s2 = dot(s, {raised[0] / unit, raised[1] / unit, raised[2] / unit});
    } else {
        s2 = dot(s, raised) / unit;
    }
    double const b2 = dot(b, lowerMagnetic) / fieldUnit;
    Solution solution;
    if (eos.hybrid) {
        auto const gas = valencia::detail::recoverHybrid<true>(
            gamma, u[mass], volume, unit, excess / unit, s2, b2, dot(s, b));
        gas.correct(energy, volume, correctedTau);
        primitive.rho = gas.rho;
        primitive.pressure = gas.pressure;
        solution = {gas.inverseW, gas.pressure / unit, gas.bv, gas.inverseInertia};
    } else {
        solution = recover(density / unit, excess / unit, s2, b2, dot(s, b), gamma);
        primitive.rho = density * solution.inverseW;
        primitive.pressure = unit * solution.pressure;
    }
    double const z = solution.inverseW;
    magneticVelocity_ = fieldUnit * solution.bv;
    totalPressure = primitive.pressure + 0.5 * unit * (b2 * z * z + solution.bv * solution.bv);
    for (int i = 0; i < 3; ++i) {
        primitive.velocity[i] = (raised[i] / unit + solution.bv * b[i]) * solution.inverseInertia;
        tension[i] = z * z * primitive.magnetic[i] + magneticVelocity_ * primitive.velocity[i];
    }
    lowerTension = contract(metric.g, tension, inversePhi2);
}

// ValenciaDivClean, SpECTRE. Phi is auxiliary and carries no stress energy.
Conserved Point::flux(fo_ccz4::State const &g, Conserved const &u, int axis) const {
    if (axis < 0 || axis >= 3) {
        throw std::invalid_argument("GRMHD flux axis must be 0, 1 or 2");
    }
    double const v = primitive.velocity[axis];
    double const shift = g[fo_ccz4::beta + axis];
    double const transport = lapse * v - shift;
    double const pressure = lapse * volume * totalPressure;
    double const normal = lapse * u[magnetic + axis];
    double const cleaningFlux = lapse * phi2 * u[cleaning];
    Conserved result;
    // A magnetic tension term can exceed double before its cancellation
    // with total pressure, including for a static field along the normal.
    auto const stressFlux = [&](double scale, double restore) {
        double const scaledNormal = scale * normal;
        for (int j = 0; j < 3; ++j) {
            result[j] = (scale * u[j]) * transport - scaledNormal * lowerTension[j];
        }
        result[axis] += scale * pressure;
        for (int j = 0; j < 3; ++j) {
            result[j] *= restore;
        }
        // Match the Valencia work term exactly at zero magnetic field.
        double const work = std::fma(scale * pressure, v, (scale * u[tau]) * transport);
        result[tau] = restore * (work - scaledNormal * magneticVelocity_);
    };
    if (energy >= 0x1p1022 && normal != 0) [[unlikely]] {
        stressFlux(0.25, 4.);
    } else {
        stressFlux(1., 1.);
    }
    for (int j = 0; j < 3; ++j) {
        result[magnetic + j] = u[magnetic + j] * transport - normal * primitive.velocity[j]
            + cleaningFlux * metric.inv[axis][j];
    }
    result[mass] = u[mass] * transport;
    result[cleaning] = normal - shift * u[cleaning];
    return result;
}

} // namespace grmhd
