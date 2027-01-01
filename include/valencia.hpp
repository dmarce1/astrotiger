// Valencia GRHD on FO-CCZ4 slices, with gamma-law or BSk24 hybrid gas and G = c = 1.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stddef.h>
#include <stdexcept>
#include <type_traits>

#include "bsk24.hpp"
#include "eigenvalues.hpp"
#include "fo_ccz4.hpp"
#include "fo_ccz4_metric.hpp"

namespace valencia {

using Vector = std::array<double, 3>;
using Conserved = std::array<double, 5>; // sqrt(det gamma) times (S_i, rho W, E - rho W)
inline constexpr int mass = 3, tau = 4;

struct Primitive {
    double rho;
    Vector velocity; // Eulerian, contravariant v^i
    double pressure;
};

// Exact vacuum is the all-zero state. Otherwise rho, p > 0 and 1 < gamma <= 2.
Conserved fromPrimitive(fo_ccz4::State const &g, Primitive const &v, Eos eos);

// Recover once per quadrature point and share the geometry and Eulerian
// projections of the stress tensor among fluxes, sources and backreaction.
struct Point {
    Primitive primitive{};
    double energy{};               // E, including rest mass
    Vector momentum{}, raised{};   // S_i and S^i, without the volume factor
    double lapse, volume, phi2;    // alpha, sqrt(det gamma), phi^2
    fo_ccz4::Metric metric;        // conformal metric

    // Pass correctedTau to permit a cold-floor repair at fixed D and S_i.
    // It receives the densitized tau to use in subsequent flux calculations.
    Point(fo_ccz4::State const &g, Conserved const &u, Eos eos,
        double *correctedTau = nullptr);
    Conserved flux(fo_ccz4::State const &g, Conserved const &u, int axis) const;
    Eigenvalues<double, 5> eigenvalues(fo_ccz4::State const &g, int axis) const;
    // Characteristics in a physical orthonormal Eulerian frame.
    // Only the already recovered fluid's invariant acoustic/advective
    // weights enter. The caller provides its physical normal velocity.
    Eigenvalues<long double, 5> normalEigenvalues(long double normalVelocity) const {
        auto const center = normalVelocity * advectiveWeight_;
        auto const radicand = acousticWeight_ * (1.L - normalVelocity * center);
        if (!(radicand >= 0)) {
            throw std::domain_error("Nonphysical Valencia normal characteristic");
        }
        auto const width = std::sqrt(radicand);
        return {center - width, normalVelocity, center + width};
    }
    double maxSpeed(fo_ccz4::State const &g, int axis) const;

private:
    // In vacuum bound signal propagation by the local light cone.
    double acousticWeight_ = 1, advectiveWeight_ = 0;
};

namespace detail {

// Bound products of up to four factors in the physical fluxes. In the
// extreme tail use the wider exponent range through the face correction.
inline constexpr double fluxLimit = 0x1p250;

inline bool largeFields(auto const &u) {
    unsigned large = 0;
    for (std::size_t i = 0; i < u.size(); ++i) {
        large |= std::abs(u[i]) >= fluxLimit;
    }
    return large != 0;
}

inline bool wideSpeeds(double lapse, double phi2, double inverse) {
    return lapse >= 0x1p500 || phi2 >= 0x1p500 || inverse >= 0x1p500
        || phi2 < 0x1p-500 || inverse < 0x1p-500;
}

// The HLL flux can exceed the storage range even when its differences
// from both physical fluxes fit. Let the caller subtract before narrowing.
template <class Real, class Fields, class Flux, class Store>
void applyHll(Fields const &ul, Fields const &ur, Flux const &fl, Flux const &fr,
    Real lower, Real upper, Store store) {
    if (lower >= 0 || upper <= 0) {
        auto const &upwind = lower >= 0 ? fl : fr;
        for (std::size_t i = 0; i < ul.size(); ++i) {
            store(i, Real(upwind[i]));
        }
        return;
    }
    // On extreme, very asymmetric fans, expand about the nearer flux
    // so a weight close to one cannot erase the other contribution.
    if constexpr (std::is_same_v<Real, long double>) {
        if (-lower > upper) {
            Real const weight = upper / (upper - lower);
            for (std::size_t i = 0; i < ul.size(); ++i) {
                Real const jump = (Real(fl[i]) - fr[i]) + lower * (Real(ur[i]) - ul[i]);
                store(i, std::fma(weight, jump, Real(fr[i])));
            }
            return;
        }
    }
    Real const weight = -lower / (upper - lower);
    for (std::size_t i = 0; i < ul.size(); ++i) {
        Real const jump = (Real(fr[i]) - fl[i]) - upper * (Real(ur[i]) - ul[i]);
        store(i, std::fma(weight, jump, Real(fl[i])));
    }
}

template <class Fields, class Store>
void withHll(Fields const &ul, Fields const &ur, Fields const &fl, Fields const &fr,
    double lower, double upper, Store store) {
    if (lower <= -fluxLimit || upper >= fluxLimit || largeFields(ul) || largeFields(ur)
        || largeFields(fl) || largeFields(fr)) [[unlikely]] {
        applyHll<long double>(ul, ur, fl, fr, lower, upper, store);
    } else {
        applyHll<double>(ul, ur, fl, fr, lower, upper, store);
    }
}

} // namespace detail

// When applying a strong-form DG face correction, reuse both one-sided fluxes.
template <class Fields>
Fields hll(Fields const &ul, Fields const &ur, Fields const &fl, Fields const &fr,
    double lower, double upper) {
    Fields result;
    detail::withHll(ul, ur, fl, fr, lower, upper,
        [&](std::size_t i, auto f) { result[i] = double(f); });
    return result;
}

Conserved hll(fo_ccz4::State const &gl, Conserved const &ul, Point const &left,
    fo_ccz4::State const &gr, Conserved const &ur, Point const &right, int axis);

// Strong-form deviations F* - F_L and F_R - F*, narrowed only after subtraction.
void hllCorrections(fo_ccz4::State const &gl, Conserved const &ul,
    fo_ccz4::State const &gr, Conserved const &ur, Eos eos, int axis,
    Conserved &dl, Conserved &dr);

} // namespace valencia

namespace problems {

struct Run;
void runValencia(Run const &run);

} // namespace problems
