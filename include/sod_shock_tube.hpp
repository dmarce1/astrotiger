// Exact ideal-gas Riemann solution for the Sod shock tube.
#pragma once

#include <algorithm>
#include <cmath>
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
        computeStarRegion();
    }

    std::tuple<double, double, double> operator()(double x, double t) const {
        if (t <= 0.0) {
            return x < 0.0 ? std::tie(rhoL_, uL_, pL_) : std::tie(rhoR_, uR_, pR_);
        }
        double const xi = x / t;
        if (isLeftRarefaction_) {
            auto const aL = soundSpeed(rhoL_, pL_);
            double const aStarL = aL * std::pow(pStar_ / pL_, (gamma_ - 1.0) / (2.0 * gamma_));
            double const sHead = uL_ - aL;
            double const sTail = pStar_ == 0 ? uL_ + 2 * aL / (gamma_ - 1) : uStar_ - aStarL;
            if (xi <= sHead) {
                return std::tie(rhoL_, uL_, pL_);
            }
            if (xi < sTail) {
                return fan(rhoL_, uL_, pL_, aL, xi, 1);
            }
        } else {
            double const sL = uL_ - shockSpeed(rhoL_, pL_);
            if (xi <= sL) {
                return std::tie(rhoL_, uL_, pL_);
            }
        }
        if (isRightRarefaction_) {
            auto const aR = soundSpeed(rhoR_, pR_);
            double const aStarR = aR * std::pow(pStar_ / pR_, (gamma_ - 1.0) / (2.0 * gamma_));
            double const sHead = uR_ + aR;
            double const sTail = pStar_ == 0 ? uR_ - 2 * aR / (gamma_ - 1) : uStar_ + aStarR;
            if (xi >= sHead) {
                return std::tie(rhoR_, uR_, pR_);
            }
            if (xi > sTail) {
                return fan(rhoR_, uR_, pR_, aR, xi, -1);
            }
        } else {
            double const sR = uR_ + shockSpeed(rhoR_, pR_);
            if (xi >= sR) {
                return std::tie(rhoR_, uR_, pR_);
            }
        }
        if (pStar_ == 0) {
            // In generated vacuum use the similarity speed between the two fan tails.
            return {0, xi, 0};
        }
        return std::tie(xi < uStar_ ? rhoStarL_ : rhoStarR_, uStar_, pStar_);
    }

private:
    std::tuple<double, double, double> fan(
        double rho, double u, double p, double a, double xi, int side) const {
        double const du = 2 * ((xi - u) + side * a) / (gamma_ + 1);
        // The relative sound-speed change can be smaller than one ulp of 1.
        // Near vacuum the sound speed itself is the better-resolved quantity.
        double const change = -0.5 * (gamma_ - 1) * side * du / a;
        double const exponent = 2 / (gamma_ - 1);
        if (change > -0.5) {
            double const logDensity = exponent * std::log1p(change);
            return {rho * std::exp(logDensity), u + du, p * std::exp(gamma_ * logDensity)};
        }
        // Measure distance from the zero-sound-speed end of the fan. The
        // difference of the rounded fluid speed and xi can have the wrong sign.
        double const vacuumTail = u + side * (2 * a / (gamma_ - 1));
        double const ratio = (gamma_ - 1) / (gamma_ + 1) *
            std::max(0., side * (vacuumTail - xi) / a);
        return {rho * std::pow(ratio, exponent), u + du, p * std::pow(ratio, gamma_ * exponent)};
    }

    static double logRatio(double p, double reference) {
        double const ratio = p / reference;
        return ratio > 0 ? std::log(ratio) : std::log(p) - std::log(reference);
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
            return rho * std::pow(pStar_ / p, 1. / gamma_);
        }
        // Use the bounded inverse pressure ratio and form the compression
        // before multiplying it by the dimensional density.
        double const ratio = p / pStar_;
        double const beta = (gamma_ - 1) / (gamma_ + 1);
        return rho * ((1 + beta * ratio) / (beta + ratio));
    }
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
            pStar_ = lower * (difference > -0.5 * denominator
                ? std::exp(std::log1p(difference / denominator) / z)
                : std::pow(numerator / denominator, 1 / z));
            if (pStar_ == 0) {
                throw std::underflow_error("Nonvacuum Sod pressure underflow");
            }
        } else {
            // At least one wave is a shock. The smaller pressure bounds the root below.
            double const guess = .5L * pL_ + .5L * pR_ -
                .125L * jump * (static_cast<long double>(rhoL_) + rhoR_) * (aL + aR);
            double p = std::max(lower, guess);
            for (int i = 0; i < 64; ++i) {
                double fL, dfdpL, fR, dfdpR;
                fSide(p, rhoL_, pL_, aL, fL, dfdpL);
                fSide(p, rhoR_, pR_, aR, fR, dfdpR);
                double const next = std::max(lower, p - (fL + fR + jump) / (dfdpL + dfdpR));
                if (std::abs(next - p) <= 1e-12 * next) {
                    pStar_ = next;
                    break;
                }
                p = next;
            }
            if (pStar_ == 0) {
                throw std::runtime_error("Sod pressure iteration did not converge");
            }
        }
        uStar_ = 0.5 * (uL_ + uR_) +
            0.5 * (fSideValue(pStar_, rhoR_, pR_, aR) - fSideValue(pStar_, rhoL_, pL_, aL));
        isLeftRarefaction_ = pStar_ <= pL_;
        isRightRarefaction_ = pStar_ <= pR_;
        rhoStarL_ = starDensity(rhoL_, pL_);
        rhoStarR_ = starDensity(rhoR_, pR_);
    }
    void fSide(double p, double rho, double p0, double a0, double& f, double& dfdp) const {
        if (p > p0) {
            double const A = (2. / (gamma_ + 1)) / rho;
            double const B = (gamma_ - 1.0) / (gamma_ + 1.0) * p0;
            // The quotient can underflow or overflow even when its root fits.
            double const sqrtTerm = std::sqrt(A) / std::sqrt(p + B);
            f = (p - p0) * sqrtTerm;
            dfdp = sqrtTerm * (1.0 - 0.5 * (p - p0) / (p + B));
        } else {
            double const exponent = (gamma_ - 1.0) / (2.0 * gamma_);
            f = 2.0 * a0 / (gamma_ - 1.0) * std::expm1(exponent * logRatio(p, p0));
            dfdp = (1.0 / (rho * a0)) * std::pow(p / p0, exponent - 1.0);
        }
    }
    double fSideValue(double p, double rho, double p0, double a0) const {
        double f{}, dummy;
        fSide(p, rho, p0, a0, f, dummy);
        return f;
    }
    double gamma_;                      // Ratio of specific heats.
    double rhoL_, uL_, pL_;             // Initial density, velocity and pressure on the left.
    double rhoR_, uR_, pR_;             // Initial density, velocity and pressure on the right.
    double pStar_{}, uStar_{};          // Pressure and velocity at the contact.
    double rhoStarL_{}, rhoStarR_{};    // Densities adjacent to the contact.
    bool isLeftRarefaction_{};          // Select the left fan instead of a shock.
    bool isRightRarefaction_{};         // Select the right fan instead of a shock.
};
