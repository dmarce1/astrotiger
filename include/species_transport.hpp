// Shared host and CUDA arithmetic for the low-order donor sweep and the
// antidiffusive correction. No extra owner data is needed on a shared face.
#pragma once

#include <cmath>

#ifdef __CUDACC__
#define OCTOII_SPECIES_INLINE __host__ __device__ inline
#else
#define OCTOII_SPECIES_INLINE inline
#endif

namespace species::transport {

// Relative safety factors do not bound the sum of independently rounded
// subnormal debits. Re-evaluate in units of 2^-1074 and keep whole units
// toward zero. Splitting the exponent keeps both multiplications finite.
OCTOII_SPECIES_INLINE double product(double a, double b) {
    double const value = a * b;
    if (value == 0 || !(std::abs(value) < 0x1p-1022))
        return value;
    return std::trunc(((a * 0x1p54) * b) * 0x1p1020) * 0x1p-1074;
}

OCTOII_SPECIES_INLINE double ratio(double amount, double total) {
    double const value = amount / total;
    if (!(value > 0 && value < 0x1p-1022))
        return value;
    return std::trunc(((amount * 0x1p54) / total) * 0x1p1020) * 0x1p-1074;
}

OCTOII_SPECIES_INLINE double fraction(double amount, double total, double step) {
    return product(step, ratio(amount, total));
}

OCTOII_SPECIES_INLINE double budget(double available, double out) {
    if (!(out > 0)) return 1.;
    if (!(available > 0)) return 0.;
    double const safe = (1 - 32 * 0x1p-52) * available;
    return out > safe ? ratio(safe, out) : 1.;
}

// The register uses the fine cell's density units. A mortar's non-unit
// weight is the reciprocal of the integer volume ratio. Send only a
// multiple that the coarse cell can also debit or credit exactly.
OCTOII_SPECIES_INLINE double matchCoarse(double fine, double weight) {
    if (!(weight > 0 && weight < 1 && fine != 0 && std::abs(weight * fine) < 0x1p-1022))
        return fine;

    // A subnormal coarse debit can correspond to a normal fine debit.
    // In units of 2^-1074 the latter must be a multiple of both the
    // integer volume ratio and the spacing of the fine values.
    // The volume ratio is a positive int from refinementPower.
    auto const ratio = static_cast<unsigned>(std::round(1. / weight));
    if ((ratio & (ratio - 1)) == 0)
        return product(weight, fine) * ratio;

    double const units = (std::abs(fine) * 0x1p54) * 0x1p1020;
    double const spacing = units > 0x1p53 ? units - std::nextafter(units, 0.) : 1.;
    // Largest power of two dividing the volume ratio.
    unsigned const factor = ratio & (0u - ratio);
    double const step = spacing > factor ? (ratio / factor) * spacing : ratio;
    double matched = std::trunc(units / step) * step;
    // Just below a power of two one more half-step may fit exactly.
    if (spacing > factor && matched + .5 * step < spacing * 0x1p52)
        matched += .5 * step;
    return std::copysign(matched * 0x1p-1074, fine);
}

struct Debits {
    double left, right;
};

OCTOII_SPECIES_INLINE Debits donor(double fl, double fr, double wl, double wr, double x) {
    if (fl == fr) {
        double const q = product(fl, x);
        return {q, q};
    }
    double const l = fl * x, r = fr * x;
    if (std::abs(l) < 0x1p-1022 || std::abs(r) < 0x1p-1022) {
        if (wl > 0 && wl < 1) {
            double const q = matchCoarse(product(fr, x), wl);
            return {wl * q, q};
        }
        if (wr > 0 && wr < 1) {
            double const q = matchCoarse(product(fl, x), wr);
            return {q, wr * q};
        }
        return {product(fl, x), product(fr, x)};
    }
    return {l, r};
}

OCTOII_SPECIES_INLINE double correction(double flux, double theta, double wl, double wr) {
    return matchCoarse(product(flux, theta), wl < wr ? wl : wr);
}

}    // namespace species::transport

#undef OCTOII_SPECIES_INLINE
