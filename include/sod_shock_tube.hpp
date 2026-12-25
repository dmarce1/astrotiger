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
        if (!(gamma_ > 1 && rhoL_ > 0 && rhoR_ > 0 && pL_ > 0 && pR_ > 0)) {
            throw std::invalid_argument("Expected positive gas states and gamma > 1");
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
                double const u = 2.0 / (gamma_ + 1.0) * (aL + 0.5 * (gamma_ - 1.0) * uL_ + xi);
                double const a = u - xi;
                double const rho = rhoL_ * std::pow(a / aL, 2.0 / (gamma_ - 1.0));
                double const p = pL_ * std::pow(a / aL, 2.0 * gamma_ / (gamma_ - 1.0));
                return std::tie(rho, u, p);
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
                double const u = 2.0 / (gamma_ + 1.0) * (-aR + 0.5 * (gamma_ - 1.0) * uR_ + xi);
                double const a = -u + xi;
                double const rho = rhoR_ * std::pow(a / aR, 2.0 / (gamma_ - 1.0));
                double const p = pR_ * std::pow(a / aR, 2.0 * gamma_ / (gamma_ - 1.0));
                return std::tie(rho, u, p);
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
    double soundSpeed(double rho, double p) const {
        return std::sqrt(gamma_ * p / rho);
    }
    double shockSpeed(double rho, double p) const {
        double const factor = (pStar_ / p - 1.0);
        double const a = soundSpeed(rho, p);
        return a * std::sqrt(0.5 * (gamma_ + 1.0) / gamma_ * factor + 1.0);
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
        double const denominator = aL * std::pow(lower / pL_, z) + aR * std::pow(lower / pR_, z);
        if (numerator <= denominator) {
            pStar_ = lower * std::pow(numerator / denominator, 1 / z);
            if (pStar_ == 0) {
                throw std::underflow_error("Nonvacuum Sod pressure underflow");
            }
        } else {
            // At least one wave is a shock. The smaller pressure bounds the root below.
            double p =
                std::max(lower, 0.5 * (pL_ + pR_) - 0.125 * jump * (rhoL_ + rhoR_) * (aL + aR));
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
        if (pStar_ > pL_) {    // shock
            double const numerator = pStar_ / pL_ + (gamma_ - 1.0) / (gamma_ + 1.0);
            double const denominator = (gamma_ - 1.0) / (gamma_ + 1.0) * pStar_ / pL_ + 1.0;
            rhoStarL_ = rhoL_ * numerator / denominator;
            isLeftRarefaction_ = false;
        } else {    // rarefaction
            rhoStarL_ = rhoL_ * std::pow(pStar_ / pL_, 1.0 / gamma_);
            isLeftRarefaction_ = true;
        }
        if (pStar_ > pR_) {
            double const numerator = pStar_ / pR_ + (gamma_ - 1.0) / (gamma_ + 1.0);
            double const denominator = (gamma_ - 1.0) / (gamma_ + 1.0) * pStar_ / pR_ + 1.0;
            rhoStarR_ = rhoR_ * numerator / denominator;
            isRightRarefaction_ = false;
        } else {
            rhoStarR_ = rhoR_ * std::pow(pStar_ / pR_, 1.0 / gamma_);
            isRightRarefaction_ = true;
        }
    }
    void fSide(double p, double rho, double p0, double a0, double& f, double& dfdp) const {
        if (p > p0) {
            double const A = 2.0 / ((gamma_ + 1.0) * rho);
            double const B = (gamma_ - 1.0) / (gamma_ + 1.0) * p0;
            double const sqrtTerm = std::sqrt(A / (p + B));
            f = (p - p0) * sqrtTerm;
            dfdp = sqrtTerm * (1.0 - 0.5 * (p - p0) / (p + B));
        } else {
            double const exponent = (gamma_ - 1.0) / (2.0 * gamma_);
            f = 2.0 * a0 / (gamma_ - 1.0) * (std::pow(p / p0, exponent) - 1.0);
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
