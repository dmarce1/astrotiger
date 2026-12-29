// Exact ideal-gas Riemann solution for the Sod shock tube.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <tuple>

struct SodSolver {
    SodSolver(
        double rhoL, double uL, double pL, double rhoR, double uR, double pR, double gamma = 1.4)
      : gamma_{gamma}
      , rhoL_{rhoL}
      , uL_{uL}
      , pL_{pL}
      , rhoR_{rhoR}
      , uR_{uR}
      , pR_{pR} {
        if (!(gamma_ > 1 && rhoL_ > 0 && rhoR_ > 0 && pL_ > 0 && pR_ > 0 &&
                std::isfinite(gamma_) && std::isfinite(rhoL_) && std::isfinite(rhoR_) &&
                std::isfinite(pL_) && std::isfinite(pR_) && std::isfinite(uL_) &&
                std::isfinite(uR_))) {
            throw std::invalid_argument(
                "Expected finite Sod states, positive density and pressure, and gamma > 1");
        }
        // A rarefaction derivative can grow like sqrt(p0/rho)/p, and the
        // pressure estimate contains a product of three state scales.
        // Reserve exponent range for those intermediate values.
        if (std::min({rhoL_, rhoR_, pL_, pR_}) < 0x1p-300 ||
            std::max({rhoL_, rhoR_, pL_, pR_, std::abs(uL_), std::abs(uR_)}) > 0x1p300) {
            computeStarRegion<long double>();
        } else {
            computeStarRegion<double>();
        }
    }

    std::tuple<double, double, double> operator()(double x, double t) const {
        if (t <= 0.0) {
            return x < 0.0 ? std::tie(rhoL_, uL_, pL_) : std::tie(rhoR_, uR_, pR_);
        }
        double const frame = frameVelocity();
        // x/t can round to the drift even beyond a shock. Subtract before
        // division, keeping the residual in range for very small or large t.
        double const xi = frame == 0 || t == 1 ? x / t - frame :
            static_cast<double>(std::fma(-static_cast<long double>(frame), t, x) / t);
        double const left = uL_ - frame, right = uR_ - frame;
        if (isLeftRarefaction_) {
            auto const aL = soundSpeed(rhoL_, pL_);
            double const sHead = left - aL;
            if (xi <= sHead) {
                return std::tie(rhoL_, uL_, pL_);
            }
            double const sTail = pStar_ == 0 ? left + 2 * aL / (gamma_ - 1)
                : uStar_ - pressurePower(aL, pL_, (gamma_ - 1) / (2 * gamma_));
            if (xi < sTail) {
                return fan(rhoL_, left, pL_, aL, xi, 1, frame);
            }
        } else {
            double const sL = left - shockSpeed(rhoL_, pL_);
            if (xi <= sL) {
                return std::tie(rhoL_, uL_, pL_);
            }
        }
        if (isRightRarefaction_) {
            auto const aR = soundSpeed(rhoR_, pR_);
            double const sHead = right + aR;
            if (xi >= sHead) {
                return std::tie(rhoR_, uR_, pR_);
            }
            double const sTail = pStar_ == 0 ? right - 2 * aR / (gamma_ - 1)
                : uStar_ + pressurePower(aR, pR_, (gamma_ - 1) / (2 * gamma_));
            if (xi > sTail) {
                return fan(rhoR_, right, pR_, aR, xi, -1, frame);
            }
        } else {
            double const sR = right + shockSpeed(rhoR_, pR_);
            if (xi >= sR) {
                return std::tie(rhoR_, uR_, pR_);
            }
        }
        if (pStar_ == 0) {
            // In generated vacuum use the similarity speed between the two fan tails.
            return {0, x / t, 0};
        }
        return {xi < uStar_ ? rhoStarL_ : rhoStarR_, frame + uStar_, pStar_};
    }

private:
    // Subtract the shared drift before adding sound speeds or wave jumps.
    // In a cold flow even an entire fan can fit inside one ulp of the drift.
    double frameVelocity() const {
        if (uL_ > 0 && uR_ > 0)
            return std::min(uL_, uR_);
        if (uL_ < 0 && uR_ < 0)
            return std::max(uL_, uR_);
        return 0;
    }

    // An expansion can have a representable dimensional pressure and density
    // even when their ratios to the initial state round to zero.
    static double scaledExp(double scale, double exponent) {
        if (exponent < -700 && scale > 1) {
            return scale * std::exp(static_cast<long double>(exponent));
        }
        return scale * std::exp(exponent);
    }
    static double scaledPower(double scale, double ratio, double exponent) {
        double const power = std::pow(ratio, exponent);
        if (power < std::numeric_limits<double>::min() && scale > 1) {
            return scale * std::pow(static_cast<long double>(ratio), exponent);
        }
        return scale * power;
    }
    double pressurePower(double scale, double reference, double exponent) const {
        double const ratio = pStar_ / reference;
        if (ratio < std::numeric_limits<double>::min()) {
            return scale * std::pow(static_cast<long double>(pStar_) / reference, exponent);
        }
        return scale * std::pow(ratio, exponent);
    }

    std::tuple<double, double, double> fan(
        double rho, double u, double p, double a, double xi, int side, double frame) const {
        double const du = 2 * ((xi - u) + side * a) / (gamma_ + 1);
        // The relative sound-speed change can be smaller than one ulp of 1.
        // Near vacuum the sound speed itself is the better-resolved quantity.
        double const change = -0.5 * (gamma_ - 1) * side * du / a;
        double const exponent = 2 / (gamma_ - 1);
        if (change > -0.5) {
            double const logDensity = exponent * std::log1p(change);
            return {scaledExp(rho, logDensity), frame + (u + du), scaledExp(p, gamma_ * logDensity)};
        }
        // Measure distance from the zero-sound-speed end of the fan. The
        // difference of the rounded fluid speed and xi can have the wrong sign.
        double const vacuumTail = u + side * (2 * a / (gamma_ - 1));
        double const ratio = (gamma_ - 1) / (gamma_ + 1) *
            std::max(0., side * (vacuumTail - xi) / a);
        return {scaledPower(rho, ratio, exponent), frame + (u + du), scaledPower(p, ratio, gamma_ * exponent)};
    }

    static double logRatio(double p, double reference) {
        double const ratio = p / reference;
        return ratio >= std::numeric_limits<double>::min() ? std::log(ratio)
                                                           : std::log(p) - std::log(reference);
    }

    double soundSpeed(double rho, double p) const {
        return std::sqrt(static_cast<long double>(gamma_) * p / rho);
    }
    double shockSpeed(double rho, double p) const {
        // Eliminate p*/p, which can overflow for a strong shock in cold gas.
        return std::sqrt((.5L * (gamma_ + 1) * pStar_ + .5L * (gamma_ - 1) * p) / rho);
    }
    double starDensity(double rho, double p) const {
        if (pStar_ <= p) {
            return pressurePower(rho, p, 1. / gamma_);
        }
        // Use the bounded inverse pressure ratio and form the compression
        // before multiplying it by the dimensional density.
        double const ratio = p / pStar_;
        double const beta = (gamma_ - 1) / (gamma_ + 1);
        return rho * ((1 + beta * ratio) / (beta + ratio));
    }
    template <typename T>
    void computeStarRegion() {
        auto const aL = soundSpeed(rhoL_, pL_);
        auto const aR = soundSpeed(rhoR_, pR_);
        // Muñoz Moncayo et al. (2023), Eq. (54), scaled by the smaller pressure.
        // When both waves expand, their two invariants determine p* directly.
        double const z = (gamma_ - 1) / (2 * gamma_);
        double const jump = uR_ - uL_;
        double const numerator = aL + aR - 0.5 * (gamma_ - 1) * jump;
        if (numerator <= 0) {
            isLeftRarefaction_ = isRightRarefaction_ = true;
            return;
        }
        double const lower = std::min(pL_, pR_);
        // Only the high-pressure side contributes a nonunit pressure ratio.
        // Form numerator - denominator directly to retain the O(gamma-1)
        // difference before raising their ratio to the power 1/z.
        double const highSound = pL_ > pR_ ? aL : aR;
        double const lowSound = pL_ > pR_ ? aR : aL;
        double const logFactor = z * logRatio(lower, std::max(pL_, pR_));
        double const difference = -0.5 * (gamma_ - 1) * jump - highSound * std::expm1(logFactor);
        if (difference <= 0) {
            double const denominator = lowSound + highSound * std::exp(logFactor);
            pStar_ = difference > -0.5 * denominator
                ? scaledExp(lower, std::log1p(difference / denominator) / z)
                : scaledPower(lower, numerator / denominator, 1 / z);
            if (pStar_ == 0) {
                throw std::underflow_error("Nonvacuum Sod pressure underflow");
            }
        } else {
            // At least one wave is a shock. The smaller pressure bounds the root below.
            T const guess = .5L * pL_ + .5L * pR_ -
                .125L * jump * (static_cast<long double>(rhoL_) + rhoR_) * (aL + aR);
            T p = std::max(T(lower), guess);
            for (int i = 0; i < 64; ++i) {
                T dfdpL, dfdpR;
                T const fL = fSide(p, rhoL_, pL_, aL, &dfdpL);
                T const fR = fSide(p, rhoR_, pR_, aR, &dfdpR);
                T const next = std::max(T(lower), p - (fL + fR + jump) / (dfdpL + dfdpR));
                if (std::abs(next - p) <= 1e-12 * next) {
                    pStar_ = next;
                    break;
                }
                if (i == 8 && next - p > p) {
                    // A poor start near zero can cost hundreds of Newton steps.
                    // The increasing, concave residual keeps an upward Newton
                    // step below the root (Muñoz Moncayo et al., §3.1.1).
                    // For separating states both wave terms are nonnegative
                    // at the larger pressure. Bisect to within a factor of two.
                    long double lo = next;
                    long double hi = jump >= 0 ? std::max(pL_, pR_) :
                                                 std::numeric_limits<double>::max();
                    while (lo < hi / 2) {
                        long double const mid = std::sqrt(lo) * std::sqrt(hi);
                        if (fSide(mid, rhoL_, pL_, aL) + fSide(mid, rhoR_, pR_, aR) + jump < 0)
                            lo = mid;
                        else
                            hi = mid;
                    }
                    p = T(lo);
                } else {
                    p = next;
                }
            }
            if (pStar_ == 0) {
                throw std::runtime_error("Sod pressure iteration did not converge");
            }
        }
        double const frame = frameVelocity();
        uStar_ = 0.5 * ((uL_ - frame) + (uR_ - frame)) +
            0.5 * (fSide(T(pStar_), rhoR_, pR_, aR) - fSide(T(pStar_), rhoL_, pL_, aL));
        isLeftRarefaction_ = pStar_ <= pL_;
        isRightRarefaction_ = pStar_ <= pR_;
        rhoStarL_ = starDensity(rhoL_, pL_);
        rhoStarR_ = starDensity(rhoR_, pR_);
    }
    // Only Newton iteration needs the derivative. In particular, avoid
    // another power per rarefaction when recovering the contact velocity.
    template <typename T>
    T fSide(T p, double rho, double p0, double a0, T* dfdp = nullptr) const {
        if (p > p0) {
            T const A = (T(2) / (gamma_ + 1)) / rho;
            T const B = T(gamma_ - 1) / (gamma_ + 1) * p0;
            // The quotient can underflow or overflow even when its root fits.
            T const sqrtTerm = std::sqrt(A) / std::sqrt(p + B);
            if (dfdp) {
                *dfdp = sqrtTerm * (1.0 - 0.5 * (p - p0) / (p + B));
            }
            return (p - p0) * sqrtTerm;
        }
        double const exponent = (gamma_ - 1.0) / (2.0 * gamma_);
        if (dfdp) {
            *dfdp = (1.0 / (T(rho) * a0)) * std::pow(p / p0, exponent - 1.0);
        }
        return 2.0 * a0 / (gamma_ - 1.0) * std::expm1(exponent * logRatio(p, p0));
    }
    double gamma_;                      // Ratio of specific heats.
    double rhoL_, uL_, pL_;             // Initial density, velocity and pressure on the left.
    double rhoR_, uR_, pR_;             // Initial density, velocity and pressure on the right.
    double pStar_{}, uStar_{};          // Contact pressure and velocity relative to the drift.
    double rhoStarL_{}, rhoStarR_{};    // Densities adjacent to the contact.
    bool isLeftRarefaction_{};          // Select the left fan instead of a shock.
    bool isRightRarefaction_{};         // Select the right fan instead of a shock.
};
