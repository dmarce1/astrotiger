/*
 CosmicTiger - A cosmological N-Body code
 Copyright (C) 2026 Dominic C. Marcello
 Adapted for OctoII under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
 */

#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace rockstar {

// ROCKSTAR references: Behroozi, Wechsler & Wu (2013), arXiv:1110.4372v3,
// https://arxiv.org/html/1110.4372v3

namespace detail {

    // Keep the input checks even under -ffast-math.
    inline bool isFinite(double value) {
        static_assert(
            sizeof(double) == sizeof(std::uint64_t) && std::numeric_limits<double>::is_iec559);
        constexpr std::uint64_t kExponentMask = UINT64_C(0x7ff0000000000000);
        return (std::bit_cast<std::uint64_t>(value) & kExponentMask) != kExponentMask;
    }

}    // namespace detail

struct SphericalOverdensity {
    std::size_t count = 0;
    double radius = 0.0;
};

// Behroozi, Wechsler & Wu (2013), Sec. III.5.2: spherical-overdensity masses.
// Use the outermost complete radial shell above the requested mean number density.
// Between particles, M(<r) is constant, so this boundary gives both an integer
// particle mass and exactly the requested mean density. The next shell, if any,
// lies outside this radius. The caller must provide all candidate particles that
// could lie inside the SO boundary; a truncated candidate list cannot establish
// that no further outer crossing exists.
inline SphericalOverdensity sphericalOverdensity(
    std::vector<double> const &sortedRadii, double numberDensity) {
    if (!(numberDensity > 0.0) || !detail::isFinite(numberDensity)) {
        throw std::invalid_argument("SO number density must be finite and positive");
    }
    double previousRadius = 0.0;
    for (double radius : sortedRadii) {
        if (!(radius >= previousRadius) || !detail::isFinite(radius))
            throw std::invalid_argument("SO radii must be finite, nonnegative, and sorted");
        previousRadius = radius;
    }
    // Search inward so no cube roots are needed below the last crossing.
    for (std::size_t n = sortedRadii.size(); n;) {
        double const shellRadius = sortedRadii[n - 1];
        double const densityRadius =
            std::cbrt((double(n) / numberDensity) * (3.0 / (4.0 * std::numbers::pi)));
        if (shellRadius <= densityRadius)
            return {n, densityRadius};
        do {
            --n;
        } while (n && sortedRadii[n - 1] == shellRadius);
    }
    return {};
}

struct VirialOverdensity {
    double matterFraction;
    double critical;
    double meanMatter;
};

// Behroozi, Wechsler & Wu (2013), Secs. III.3 (Eq. (4)) and III.5.2 adopt Bryan & Norman's
// virial density. Bryan & Norman's fits are calibrated for flat matter+Lambda cosmologies and,
// with openMatterOnly=true, open matter-only cosmologies. Including radiation
// in Omega_m(a) is an extrapolation, not a new spherical-collapse fit.
inline VirialOverdensity virialOverdensityFromMatterFraction(
    double matterFraction, bool openMatterOnly = false) {
    if (!(matterFraction > 0.0) || !detail::isFinite(matterFraction)) {
        throw std::invalid_argument("Virial matter fraction must be finite and positive");
    }
    double const offset = matterFraction - 1.0;
    double const linear = openMatterOnly ? 60.0 : 82.0;
    double const quadratic = openMatterOnly ? 32.0 : 39.0;
    double const critical =
        18.0 * std::numbers::pi * std::numbers::pi + linear * offset - quadratic * offset * offset;
    if (!(critical > 0.0) || !detail::isFinite(critical)) {
        throw std::invalid_argument("Virial overdensity is outside the fitted domain");
    }
    return {matterFraction, critical, critical / matterFraction};
}

enum class HaloDensityConvention { bryanNormanFlat, bryanNormanOpen, meanMatter };

/// Choose the applicable Bryan–Norman convention or the mean-matter fallback; reject
/// nonfinite cosmology.
inline HaloDensityConvention haloDensityConvention(double omegaLambda, double omegaCurvature) {
    if (!detail::isFinite(omegaLambda) || !detail::isFinite(omegaCurvature)) {
        throw std::invalid_argument("Halo density cosmology must be finite");
    }
    if (omegaCurvature == 0.0 && omegaLambda >= 0.0) {
        return HaloDensityConvention::bryanNormanFlat;
    }
    if (omegaCurvature > 0.0 && omegaLambda == 0.0) {
        return HaloDensityConvention::bryanNormanOpen;
    }
    return HaloDensityConvention::meanMatter;
}

/// Return the catalogue label for the selected virial-overdensity convention.
inline char const *virialDensityLabel(HaloDensityConvention convention) {
    switch (convention) {
    case HaloDensityConvention::bryanNormanFlat:
        return "bryan_norman_flat";
    case HaloDensityConvention::bryanNormanOpen:
        return "bryan_norman_open";
    case HaloDensityConvention::meanMatter:
        return "200_mean_matter";
    }
    throw std::invalid_argument("Unknown halo density convention");
}

/// Name the mean-matter or critical-density reference used by this convention.
inline char const *soDensityReferenceLabel(HaloDensityConvention convention) {
    return convention == HaloDensityConvention::meanMatter ? "mean_matter" : "critical";
}

struct HaloDensityThresholds {
    double virialMeanMatter;
    double soReferenceMeanMatter;
};

// Keep the existing Bryan-Norman convention in its flat nonnegative-Lambda
// and open Lambda=0 model families. Radiation and Omega_m(a)<0.1 retain the
// historical extrapolation beyond the fit's calibration range. Other models
// use 200 times mean matter density for mvir/rvir and mean matter density for
// the 200/500/2500 thresholds. This explicit catalogue convention remains
// finite at a cosmological turnaround, where critical density vanishes; it
// is not a spherical-collapse prediction for a contracting universe.
inline HaloDensityThresholds haloDensityThresholds(double scaleFactor, double omegaMatter,
    double omegaRadiation, double omegaLambda, double omegaCurvature) {
    if (!(scaleFactor > 0.0) || !detail::isFinite(scaleFactor) || !(omegaMatter > 0.0) ||
        !detail::isFinite(omegaMatter) || !(omegaRadiation >= 0.0) ||
        !detail::isFinite(omegaRadiation)) {
        throw std::invalid_argument("Invalid cosmology for halo density thresholds");
    }
    auto const convention = haloDensityConvention(omegaLambda, omegaCurvature);
    if (convention == HaloDensityConvention::meanMatter) {
        return {200.0, 1.0};
    }
    double const denominator = omegaMatter + omegaRadiation / scaleFactor +
        omegaCurvature * scaleFactor + omegaLambda * scaleFactor * scaleFactor * scaleFactor;
    auto const virial = virialOverdensityFromMatterFraction(
        omegaMatter / denominator, convention == HaloDensityConvention::bryanNormanOpen);
    return {virial.meanMatter, denominator / omegaMatter};
}

namespace detail {

    // Behroozi, Wechsler & Wu (2013), Sec. III.5.4, Eq. (8): dimensionless NFW
    // enclosed-mass function.
    inline double nfwMassIntegral(double radiusRatio) {
        if (radiusRatio < 1.e-3) {
            return radiusRatio * radiusRatio *
                (0.5 +
                    radiusRatio *
                        (-2.0 / 3.0 +
                            radiusRatio *
                                (0.75 +
                                    radiusRatio *
                                        (-0.8 +
                                            radiusRatio * (5.0 / 6.0 - radiusRatio * 6.0 / 7.0)))));
        }
        return std::log1p(radiusRatio) - radiusRatio / (1.0 + radiusRatio);
    }

}    // namespace detail

struct NfwFit {
    // Zero denotes an unresolved fit: fewer than two radial bins, degenerate
    // shells, or a likelihood that does not constrain log c at one sigma
    // inside the search window (see nfwFit). A nonzero scale radius lies
    // within (0, 1] times the outermost fitted radius.
    double scaleRadius = 0.0;
    double density = 0.0;
};

// Behroozi, Wechsler & Wu (2013), Sec. III.5.4: maximum-likelihood NFW fit with equal-mass
// radial bins. The shell-integrated multinomial objective below is our numerical realization.
inline NfwFit nfwFit(std::vector<double> const &sortedRadii) {
    std::size_t const particleCount = sortedRadii.size();
    std::size_t const targetBins = std::min(std::size_t(50), particleCount / 15);
    if (targetBins < 2) {
        return {};
    }
    double previousRadius = 0.0;
    for (double const radius : sortedRadii) {
        if (!(radius >= previousRadius) || !detail::isFinite(radius)) {
            throw std::invalid_argument("NFW radii must be finite, nonnegative, and sorted");
        }
        previousRadius = radius;
    }
    double const outerRadius = sortedRadii.back();
    if (!(outerRadius > 0.0)) {
        return {};
    }
    std::vector<double> boundaries;
    std::vector<std::size_t> counts;
    boundaries.reserve(targetBins + 1);
    counts.reserve(targetBins);
    boundaries.push_back(0.0);
    std::size_t previousCount = 0;
    for (std::size_t bin = 1; bin < targetBins; ++bin) {
        std::size_t const count = bin * particleCount / targetBins;
        // Never split coincident particles or create a zero-width radial bin.
        if (sortedRadii[count - 1] == sortedRadii[count]) {
            continue;
        }
        double const boundary =
            (0.5 * sortedRadii[count - 1] + 0.5 * sortedRadii[count]) / outerRadius;
        if (boundary <= boundaries.back()) {
            continue;
        }
        boundaries.push_back(boundary);
        counts.push_back(count - previousCount);
        previousCount = count;
    }
    boundaries.push_back(1.0);
    counts.push_back(particleCount - previousCount);
    if (counts.size() < 2) {
        return {};
    }
    auto const negativeLogLikelihood = [&](double logConcentration) {
        double const concentration = std::exp(logConcentration);
        double const normalization = detail::nfwMassIntegral(concentration);
        double result = 0.0;
        double innerMass = 0.0;
        for (std::size_t bin = 0; bin < counts.size(); ++bin) {
            double const outerMass = detail::nfwMassIntegral(concentration * boundaries[bin + 1]);
            double const probability = (outerMass - innerMass) / normalization;
            if (!(probability > 0.0)) {
                return std::numeric_limits<double>::infinity();
            }
            result -= double(counts[bin]) / particleCount * std::log(probability);
            innerMass = outerMass;
        }
        return result;
    };
    // Fit the multinomial radial-bin likelihood, including the shell-integrated
    // NFW mass. Sampling density at bin midpoints biases resolved scale radii.
    // The window starts at c = 1 (Rs equal to the outer radius), mirroring
    // reference ROCKSTAR, whose calc_scale_from_bins (nfw.c) keeps Rs strictly
    // inside the binned radial range and reports the clamped value; treating a
    // scale radius outside the fitted profile as unresolved, and the e^16 upper
    // edge, are this project's conventions. Toward c -> 0 every NFW profile
    // tends to M(<r) ~ r^2 (rho ~ 1/r) and the likelihood is asymptotically flat
    // in log c, which let shot noise place Rs arbitrarily far outside the halo.
    // The Klypin limit c >= 2.1626 (Eqs. (5)-(6) of Behroozi, Wechsler & Wu (2013)) is not
    // used as the edge: it expresses the degeneracy of the Vmax inversion, not of the density
    // profile, whose logarithmic slope still runs from -1 to -2 inside the
    // outer radius for 1 <= c < 2.1626. The finite upper edge also bounds
    // work on unresolved/non-NFW profiles.
    constexpr double kMinLogConcentration = 0.0;
    constexpr double kMaxLogConcentration = 16.0;
    constexpr double kGoldenRatio = 0.6180339887498948482;
    double lower = kMinLogConcentration;
    double upper = kMaxLogConcentration;
    double left = upper - kGoldenRatio * (upper - lower);
    double right = lower + kGoldenRatio * (upper - lower);
    double leftValue = negativeLogLikelihood(left);
    double rightValue = negativeLogLikelihood(right);
    for (int iteration = 0; iteration < 96 && upper - lower > 1.e-9; ++iteration) {
        if (leftValue < rightValue) {
            upper = right;
            right = left;
            rightValue = leftValue;
            left = upper - kGoldenRatio * (upper - lower);
            leftValue = negativeLogLikelihood(left);
        } else {
            lower = left;
            left = right;
            leftValue = rightValue;
            right = lower + kGoldenRatio * (upper - lower);
            rightValue = negativeLogLikelihood(right);
        }
    }
    double const logConcentration = 0.5 * (lower + upper);
    double const likelihood = negativeLogLikelihood(logConcentration);
    double const boundaryLikelihood = std::min(
        negativeLogLikelihood(kMinLogConcentration), negativeLogLikelihood(kMaxLogConcentration));
    // Resolution is a statistical statement, not a round-off one.
    // negativeLogLikelihood is the per-particle mean, so particleCount times
    // its rise from the optimum to an edge is half the likelihood-ratio
    // statistic (Wilks 1938); requiring at least one half at both edges
    // places the one-sigma profile-likelihood interval of ln c strictly
    // inside the window. An optimum converged onto an edge, or sitting on a
    // likelihood plateau next to one, is then unresolved even when it lies
    // strictly inside the window. The threshold is a quality knob: lowering
    // it reports more boundary-biased small-halo fits but cannot reintroduce
    // scale radii outside the profile, which the window excludes.
    constexpr double kMinBoundaryLogLikelihoodRise = 0.5;
    double const likelihoodRise = double(particleCount) * (boundaryLikelihood - likelihood);
    if (!detail::isFinite(likelihood) || !(likelihoodRise >= kMinBoundaryLogLikelihoodRise)) {
        return {};
    }
    double const concentration = std::exp(logConcentration);
    double const scaleRadius = outerRadius / concentration;
    double const density = particleCount /
        (4.0 * std::numbers::pi * scaleRadius * scaleRadius * scaleRadius *
            detail::nfwMassIntegral(concentration));
    if (!(scaleRadius > 0.0) || !detail::isFinite(scaleRadius) || !(density > 0.0) ||
        !detail::isFinite(density)) {
        return {};
    }
    return {scaleRadius, density};
}

// Behroozi, Wechsler & Wu (2013), Sec. III.5.4, Eqs. (5)-(8): invert c/f(c) for Rs = Rvir/c.
inline double klypinScaleRadius(
    double maximumCircularVelocity, double virialRadius, double gravitationalMass) {
    if (!(maximumCircularVelocity > 0.0) || !detail::isFinite(maximumCircularVelocity) ||
        !(virialRadius > 0.0) || !detail::isFinite(virialRadius) || !(gravitationalMass > 0.0) ||
        !detail::isFinite(gravitationalMass)) {
        return 0.0;
    }
    // Eq. (6) of Behroozi, Wechsler & Wu (2013), using the root of Eq. (5) at higher precision.
    constexpr double kMaximumRadiusRatio = 2.1625815870646098;
    double const velocityRatio =
        maximumCircularVelocity * maximumCircularVelocity * virialRadius / gravitationalMass;
    if (!detail::isFinite(velocityRatio) || velocityRatio < 1.0 - 1.e-10) {
        return 0.0;
    }
    // For c below Rmax/Rs the maximum inside Rvir lies at the halo boundary;
    // Vmax=Vvir cannot distinguish these low concentrations. Retain that limit.
    if (velocityRatio <= 1.0 + 1.e-10) {
        return virialRadius / kMaximumRadiusRatio;
    }
    double const target =
        velocityRatio * kMaximumRadiusRatio / detail::nfwMassIntegral(kMaximumRadiusRatio);
    if (!detail::isFinite(target)) {
        return 0.0;
    }
    auto const ratio = [](double logConcentration) {
        double const concentration = std::exp(logConcentration);
        return concentration / detail::nfwMassIntegral(concentration);
    };
    double lower = std::log(kMaximumRadiusRatio);
    double upper = lower + 1.0;
    while (upper < 709.0 && ratio(upper) < target) {
        upper = std::min(709.0, upper + 1.0);
    }
    if (ratio(upper) < target) {
        return 0.0;
    }
    for (int iteration = 0; iteration < 96 && upper - lower > 1.e-12; ++iteration) {
        double const middle = 0.5 * (lower + upper);
        if (ratio(middle) < target) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    return virialRadius / std::exp(0.5 * (lower + upper));
}

using Matrix3 = std::array<std::array<double, 3>, 3>;

struct SymmetricEigenpairs {
    // Sorted largest to smallest; vectors[axis][component] is a unit eigenvector.
    std::array<double, 3> values{};
    Matrix3 vectors{};
};

// Three-dimensional specialization of CosmicTiger's math/matrix_eigen.hpp.
// Normalize first, then apply symmetric Jacobi rotations at the largest
// off-diagonal entry. Store orthonormal eigenvectors as rows.
inline SymmetricEigenpairs symmetricEigenpairs(Matrix3 const &matrix) {
    double scale = 0.0;
    for (auto const &row : matrix) {
        for (double v : row) {
            if (!detail::isFinite(v))
                throw std::invalid_argument("Nonfinite halo shape tensor");
            scale = std::max(scale, std::abs(v));
        }
    }
    Matrix3 a{}, vectors{};
    for (int j = 0; j < 3; ++j) {
        vectors[j][j] = 1;
        if (scale > 0) {
            a[j][j] = matrix[j][j] / scale;
            for (int k = 0; k < j; ++k)
                a[j][k] = a[k][j] = 0.5 * (matrix[j][k] / scale + matrix[k][j] / scale);
        }
    }
    for (int iter = 0; iter < 64; ++iter) {
        int p = 0, q = 1;
        double diagonal = 0.0;
        for (int j = 0; j < 3; ++j) {
            diagonal = std::max(diagonal, std::abs(a[j][j]));
            for (int k = j + 1; k < 3; ++k) {
                if (std::abs(a[j][k]) > std::abs(a[p][q])) {
                    p = j;
                    q = k;
                }
            }
        }
        if (std::abs(a[p][q]) <= 8 * std::numeric_limits<double>::epsilon() * diagonal)
            break;

        double const tau = (a[q][q] - a[p][p]) / (2 * a[p][q]);
        double const t = std::copysign(1., tau) / (std::abs(tau) + std::hypot(1., tau));
        double const c = 1. / std::hypot(1., t);
        double const s = c * t;
        a[p][p] -= t * a[p][q];
        a[q][q] += t * a[p][q];
        a[p][q] = a[q][p] = 0;
        auto const rotate = [=](double &x, double &y) {
            double const tmp = c * x - s * y;
            y = s * x + c * y;
            x = tmp;
        };
        int const k = 3 - p - q;
        rotate(a[p][k], a[q][k]);
        a[k][p] = a[p][k];
        a[k][q] = a[q][k];
        for (int j = 0; j < 3; ++j)
            rotate(vectors[p][j], vectors[q][j]);
    }
    SymmetricEigenpairs result;
    for (int j = 0; j < 3; ++j) {
        int k = j;
        double const value = scale * a[j][j];
        if (!detail::isFinite(value))
            throw std::invalid_argument("Nonfinite halo shape eigenvalue");
        while (k > 0 && value > result.values[k - 1]) {
            result.values[k] = result.values[k - 1];
            result.vectors[k] = result.vectors[k - 1];
            --k;
        }
        result.values[k] = value;
        result.vectors[k] = vectors[j];
    }
    return result;
}

}    // namespace rockstar
