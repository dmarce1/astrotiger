#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "hybrid_recovery.hpp"
#include "srhd_state.hpp"
#include "valencia.hpp"
#include "valencia_flux.hpp"

namespace valencia {
namespace {

void checkGamma(double gamma) {
    if (!(gamma > 1 && gamma <= 2)) {
        throw std::invalid_argument("Valencia requires 1 < gamma <= 2");
    }
}

void checkAxis(int axis) {
    if (axis < 0 || axis >= 3) {
        throw std::invalid_argument("Valencia flux axis must be 0, 1 or 2");
    }
}

double dot(Vector const &x, Vector const &y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

Vector contract(fo_ccz4::Metric::Matrix const &m, Vector const &x, double scale) {
    return {scale * dot(m[0], x), scale * dot(m[1], x), scale * dot(m[2], x)};
}

// Preserve non-unit conformal determinants at intermediate predictor nodes.
double volumeFactor(double det, double phi) {
    double const volume = std::sqrt(det) / (phi * phi * phi);
    if (!(volume > 0 && std::isfinite(volume))) {
        throw std::domain_error("Valencia requires a positive finite spatial volume factor");
    }
    return volume;
}

} // namespace

Conserved fromPrimitive(fo_ccz4::State const &g, Primitive const &v, Eos eos) {
    double const gamma = eos.gamma;
    checkGamma(gamma);
    fo_ccz4::Metric const metric(g);
    double const phi = std::exp(g[fo_ccz4::logPhi]);
    double const volume = volumeFactor(metric.det, phi);
    if (v.rho == 0 && v.pressure == 0 && v.velocity == Vector{}) {
        return {};
    }
    auto const lower = contract(metric.g, v.velocity, 1 / (phi * phi));
    double const v2 = dot(lower, v.velocity);
    if (!(v.rho > 0 && v.pressure > 0 && v2 >= 0 && v2 < 1)) {
        throw std::domain_error("Valencia requires rho > 0, p > 0 and a subluminal velocity");
    }
    double const w = 1 / std::sqrt(1 - v2);
    double const u2 = w * w * v2;
    double const density = v.rho * w;
    bool const large = detail::needsEnergyScaling(density, v.pressure);
    double const excess = detail::fluidExcess(v.rho, v.pressure, w, u2, eos, large);
    if (large) [[unlikely]] {
        // Each densitized term fits separately, but their sum need not.
        double const quarter = volume * (0.25 * density + 0.25 * excess + 0.25 * v.pressure);
        return {quarter * (4 * lower[0]), quarter * (4 * lower[1]), quarter * (4 * lower[2]),
            volume * density, volume * excess};
    }
    double const inertia = volume * (density + excess + v.pressure);
    return {inertia * lower[0], inertia * lower[1], inertia * lower[2], volume * density,
        volume * excess};
}

Point::Point(fo_ccz4::State const &g, Conserved const &u, Eos eos,
    double *correctedTau)
  : lapse(std::exp(g[fo_ccz4::logAlpha])), metric(g) {
    double const gamma = eos.gamma;
    if (correctedTau) {
        *correctedTau = u[tau];
    }
    checkGamma(gamma);
    if (!(lapse > 0 && std::isfinite(lapse))) {
        throw std::domain_error("Valencia requires a positive finite lapse");
    }
    double const phi = std::exp(g[fo_ccz4::logPhi]);
    phi2 = phi * phi;
    volume = volumeFactor(metric.det, phi);
    if (u == Conserved{}) {
        return;
    }
    double const inverseVolume = 1 / volume;
    for (int i = 0; i < 3; ++i) {
        momentum[i] = u[i] * inverseVolume;
    }
    raised = contract(metric.inv, momentum, phi2);

    // In the Eulerian frame the pressure solve depends only on D, tau and
    // |S| = sqrt(S_i S^i). Protect that norm before SRHD's own safe scaling.
    SRHDState<double, 1> radial;
    radial[1] = u[mass] * inverseVolume;
    radial[2] = u[tau] * inverseVolume;
    energy = radial[1] + radial[2];
    if (!(radial[1] > 0 && radial[2] > 0 && std::isfinite(energy))) {
        throw std::domain_error("Inadmissible Valencia density or energy");
    }
    if (eos.hybrid) {
        double const unit = std::max(radial[1], radial[2]);
        double s2 = 0;
        for (int i = 0; i < 3; ++i) {
            s2 += (momentum[i] / unit) * (raised[i] / unit);
        }
        auto const gas = detail::recoverHybrid<false>(
            gamma, u[mass], volume, unit, radial[2] / unit, s2);
        gas.correct(energy, volume, correctedTau);
        primitive.rho = gas.rho;
        primitive.pressure = gas.pressure;
        for (int i = 0; i < 3; ++i) {
            primitive.velocity[i] = (raised[i] / unit) * gas.inverseInertia;
        }
        acousticWeight_ = gas.acoustic;
        advectiveWeight_ = gas.advective;
        return;
    }
    if (energy < 0x1p-500 || energy > 0x1p500) {
        double ratio2 = 0;
        for (int i = 0; i < 3; ++i) {
            ratio2 += (momentum[i] / energy) * (raised[i] / energy);
        }
        radial[0] = energy * std::sqrt(ratio2);
    } else {
        radial[0] = std::sqrt(dot(momentum, raised));
    }
    auto const gas = radial.primitive(gamma);
    primitive.rho = gas.rho;
    primitive.pressure = gas.pressure;
    // Only ratios enter the velocity and characteristics. For gamma <= 2,
    // p <= (gamma-1) E, so quarter units suffice for E+p and rho h even
    // at the top of the double range. Keep the stored primitives unscaled.
    auto const setKinematics = [&](double scale) {
        double const p = scale * gas.pressure;
        double const rho = scale * gas.rho;
        double const inertia = scale * energy + p;
        for (int i = 0; i < 3; ++i) {
            primitive.velocity[i] = (scale * raised[i]) / inertia;
        }

        // Banyuls et al. (1997), Valencia characteristics. a = c_s^2 / W^2,
        // b = 1 - c_s^2. Evaluate b without cancellation for hot gamma = 2 gas.
        double const thermal = (gamma / (gamma - 1)) * p;
        double const a = gamma * p / inertia;
        double const b = (rho + (2 - gamma) * thermal) / (rho + thermal);
        double const inverse = 1 / (a + b);
        acousticWeight_ = a * inverse;
        advectiveWeight_ = b * inverse;
    };
    if (energy >= 0x1p1022) [[unlikely]] {
        setKinematics(0.25);
    } else {
        setKinematics(1.);
    }
}

Conserved Point::flux(fo_ccz4::State const &g, Conserved const &u, int axis) const {
    checkAxis(axis);
    return detail::pointFlux(*this, u, g[fo_ccz4::beta + axis], axis);
}

Eigenvalues<double, 5> Point::eigenvalues(fo_ccz4::State const &g, int axis) const {
    checkAxis(axis);
    auto const waves = [&]<class Real>() -> Eigenvalues<double, 5> {
        Real const v = primitive.velocity[axis];
        Real const center = v * advectiveWeight_;
        Real const inverseMetric = Real(phi2) * metric.inv[axis][axis];
        Real const width = std::sqrt(acousticWeight_ * std::max(Real(0), inverseMetric - v * center));
        Real const shift = g[fo_ccz4::beta + axis];
        return {double(lapse * (center - width) - shift), double(lapse * v - shift),
            double(lapse * (center + width) - shift)};
    };
    if (detail::wideSpeeds(lapse, phi2, metric.inv[axis][axis])) [[unlikely]] {
        return waves.template operator()<long double>();
    }
    return waves.template operator()<double>();
}

double Point::maxSpeed(fo_ccz4::State const &g, int axis) const {
    auto const waves = eigenvalues(g, axis);
    return std::max(std::abs(waves.lower()), std::abs(waves.upper()));
}

Conserved hll(fo_ccz4::State const &gl, Conserved const &ul, Point const &left,
    fo_ccz4::State const &gr, Conserved const &ur, Point const &right, int axis) {
    auto const l = left.eigenvalues(gl, axis);
    auto const r = right.eigenvalues(gr, axis);
    Conserved result;
    detail::faceFlux(gl, ul, left, gr, ur, right, axis, std::min(l.lower(), r.lower()),
        std::max(l.upper(), r.upper()), [&](std::size_t i, auto f, auto, auto) {
            result[i] = double(f);
        });
    return result;
}

void hllCorrections(fo_ccz4::State const &gl, Conserved const &ul,
    fo_ccz4::State const &gr, Conserved const &ur, Eos eos, int axis,
    Conserved &dl, Conserved &dr) {
    Point const left(gl, ul, eos), right(gr, ur, eos);
    auto const l = left.eigenvalues(gl, axis);
    auto const r = right.eigenvalues(gr, axis);
    detail::faceFlux(gl, ul, left, gr, ur, right, axis, std::min(l.lower(), r.lower()),
        std::max(l.upper(), r.upper()), [&](std::size_t i, auto f, auto fl, auto fr) {
            dl[i] = double(f - fl);
            dr[i] = double(fr - f);
        });
}

} // namespace valencia
