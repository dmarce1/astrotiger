#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "constants.hpp"
#include "pn_exchange.hpp"
#include "thermal_root.hpp"

namespace radiation {
namespace {

    struct Row {
        double x, y, upper;
    };

    // Legendre moments of (1-b^2)^2 / (1-b*mu)^3 with uniform angular measure.
    // Differentiating Neumann's integral twice gives the associated Q_l^2
    // recurrence (DLMF 14.12.13 and 14.10.3). Recur backward in ratios to
    // select the decaying solution, avoiding cancellation at small speeds.
    void emission(std::span<Row> rows, double b) {
        rows[0].y = 1;
        rows[1].y = b;
        if (rows.size() == 2) {
            return;
        }
        double const s = std::abs(b);
        auto const previous = [s](double l, double next) {
            return s * (l + 2) / (2 * l + 1 - s * (l - 1) * next);
        };
        // Bracket the unknown tail between zero and |b|. The recurrence
        // maps that interval into itself and is monotone for l >= 2.
        double lo = 0, hi = s;
        for (std::size_t tail = 4; hi - lo > 8 * std::numeric_limits<double>::epsilon() * hi;
            tail *= 2) {
            if (tail > 65536) {
                throw std::runtime_error("P_N angular emission did not converge");
            }
            lo = 0;
            hi = s;
            for (std::size_t l = rows.size() + tail; l-- > rows.size();) {
                lo = previous(l, lo);
                hi = previous(l, hi);
            }
        }
        double ratio = lo;
        for (std::size_t l = rows.size(); l-- > 2;) {
            ratio = previous(l, ratio);
            rows[l].y = std::copysign(ratio, b);
        }
        for (std::size_t l = 2; l < rows.size(); ++l) {
            rows[l].y *= rows[l - 1].y;
        }
    }

    // Solve (I - z M) [X,Y] = [u, emission] with one tridiagonal factorization.
    // M multiplies the angular distribution by mu followed by P_N projection.
    // |z| < 1 gives strict row diagonal dominance at every optical depth.
    void solve(std::span<Row> rows, std::span<double const> u, double unit, double z) {
        rows[0].x = u[0] / unit;
        rows[0].upper = z;
        for (std::size_t l = 1; l < rows.size(); ++l) {
            auto const& prev = rows[l - 1];
            double const lower = z * l / (2. * l + 1);
            double const inverse = 1 / (1 - lower * prev.upper);
            rows[l].upper = (z - lower) * inverse;
            rows[l].x = (u[l] / unit + lower * prev.x) * inverse;
            rows[l].y = (rows[l].y + lower * prev.y) * inverse;
        }
        for (std::size_t l = rows.size() - 1; l-- > 0;) {
            rows[l].x += rows[l].upper * rows[l + 1].x;
            rows[l].y += rows[l].upper * rows[l + 1].y;
        }
    }

}    // namespace

static void solveStage(std::span<double const> u, std::span<double> rate,
    std::array<double, 4> const& gas, double rho, double mu, Opacities opacity, double gamma,
    double diagonalDt, double clight_rsla, std::span<double> stage, std::array<double, 4>* material) {
    if (u.empty() || u.size() != rate.size() || (u.size() == 1 && gas[0] != 0) ||
        gas[1] != 0 || gas[2] != 0 ||
        !(rho > 0 && mu > 0 && gamma > 1 && diagonalDt >= 0 && clight_rsla >= 1 &&
            opacity.kappa >= 0 && opacity.chi >= opacity.scattering &&
            opacity.scattering >= 0 && !opacity.marshak
#ifndef NDEBUG
            && std::isfinite(rho) && std::isfinite(mu) && std::isfinite(gamma) &&
            std::isfinite(diagonalDt) && std::isfinite(clight_rsla) &&
            std::isfinite(opacity.kappa) && std::isfinite(opacity.chi)
#endif
            )) {
        throw std::invalid_argument("Invalid slab P_N material parameters");
    }
    if (opacity.kappa == 0 && opacity.chi == 0) {
        std::fill(rate.begin(), rate.end(), 0.);
        return;
    }
    auto const c = getCodeConstants();
    double const gasUnit = rho * c.c * c.c, unit = gasUnit / clight_rsla;
    double const b0 = gas[0] / (rho * c.c);
    double const heat0 = gas[3] / gasUnit - .5 * b0 * b0;
    if (!(heat0 > 0 && std::abs(b0) < 1 && unit > 0)
#ifndef NDEBUG
        || !std::isfinite(heat0) ||
        !std::all_of(u.begin(), u.end(), [](double x) { return std::isfinite(x); })
#endif
    ) {
        throw std::domain_error("Invalid initial slab material");
    }
    // As in M2 exchange, the coefficient alone can exceed the double
    // exponent range even when multiplying by heat^4 gives a finite source.
    long double const blackbody = opacity.kappa == 0 ? 0 :
        static_cast<long double>(c.aR) / unit *
            sqr(sqr((gamma - 1) * static_cast<long double>(mu) * c.amu / c.kB * sqr(c.c)));
    if (u.size() == 1) {
        // M0 = P0. No momentum exchange or scattering contribution. Eliminate
        // E* = (E + k B*) / (1 + k) using conservation of Eg + R E.
        if (opacity.kappa == 0) {
            rate[0] = 0;
            return;
        }
        double const absorption = c.c / clight_rsla * opacity.kappa;
        double const k = diagonalDt * absorption;
        double const fraction = k > 1 ? 1 / (1 + 1 / k) : k / (1 + k);
        double const heat = thermalRoot(heat0 + fraction * (u[0] / unit), fraction * blackbody);
        double const B = unit * (blackbody * heat * heat * heat * heat);
        // Evaluate the rate directly even at a zero or sub-ulp stage step.
        rate[0] = (k > 1 ? fraction / diagonalDt : absorption / (1 + k)) * (B - u[0]);
        if (material && diagonalDt > 0) {
            stage[0] = u[0] / (1 + k) + fraction * B;
            (*material)[3] = gasUnit * heat;
        }
        return;
    }
    // Keep the common P1-P8 path allocation-free.
    std::array<Row, 9> local;
    std::vector<Row> extra;
    if (u.size() > local.size()) {
        extra.resize(u.size());
    }
    std::span<Row> rows(extra.empty() ? local.data() : extra.data(), u.size());

    // The gas momentum equation leaves one scalar unknown, the velocity
    // increment. Solve it by a safeguarded secant iteration.
    double shift = 0, old = 0, oldResidual = 0;
    double left = -1 - b0, right = 1 - b0;
    for (int iteration = 0; iteration < 64; ++iteration) {
        double const b = b0 + shift;
        double const q = 1 - b * b;
        if (!(q > 0)) {
            throw std::domain_error("Superluminal P_N material");
        }
        double const speed = (c.c / clight_rsla) / std::sqrt(q);
        double const w = speed * diagonalDt * opacity.chi;
        double const k = speed * diagonalDt * opacity.kappa;
        double const inv = 1 / (1 + w);
        emission(rows, b);
        solve(rows, u, unit, w * inv * b);

        // Jiang (2021), eqs. 2-8, projected onto P_l. For a vector V define
        // C(V) = E-bH and J(V) = E-2bH+b^2 Pxx (comoving energy times q).
        // The stage is X/(1+w) + lambda Y. Eliminating its isotropic source
        // in C(stage-u) = k [q B - J(stage)] leaves a positive denominator
        // even in the pure-scattering limit. Conservation then gives a
        // single quartic for the specific gas heat.
        double const px = (rows[0].x + (rows.size() > 2 ? 2 * rows[2].x : 0.)) / 3;
        double const py = (rows[0].y + (rows.size() > 2 ? 2 * rows[2].y : 0.)) / 3;
        double const jx = rows[0].x - 2 * b * rows[1].x + b * b * px;
        double const cy = rows[0].y - b * rows[1].y;
        double const jy = cy - b * (rows[1].y - b * py);
        double const denom = cy + k * jy;
        double const fraction = k * q / denom;
        double const heat =
            thermalRoot(heat0 + .5 * shift * shift + fraction * jx, fraction * cy * blackbody);
        double const B = blackbody * heat * heat * heat * heat;
        // Form lambda / dt and the rate directly. This retains small
        // increments even when the stage rounds to its predictor.
        double const lambdaRate =
            speed * ((opacity.chi - opacity.kappa) * inv * jx + opacity.kappa * q * B) / denom;
        double const drag = speed * opacity.chi * inv;
        // X - u/unit = w/(1+w) b M X. Thus the drag part of the
        // increment X/(1+w) - u/unit is w/(1+w) (b M X - X).
        double const hRate = drag * (b * px - rows[1].x) + lambdaRate * rows[1].y;
        double const residual = shift + diagonalDt * hRate;
        if (std::abs(residual) <=
            32 * std::numeric_limits<double>::epsilon() * std::max(std::abs(b0), std::abs(shift))) {
            rate[0] = unit * (b * hRate + speed * opacity.kappa * q * (cy * B - jx) / denom);
            rate[1] = unit * hRate;
            for (std::size_t l = 2; l < rows.size(); ++l) {
                double const mx =
                    (l * rows[l - 1].x + (l + 1 < rows.size() ? (l + 1.) * rows[l + 1].x : 0.)) /
                    (2. * l + 1);
                rate[l] = unit * (drag * (b * mx - rows[l].x) + lambdaRate * rows[l].y);
            }
            if (material && diagonalDt > 0) {
                if (gas[0] == 0 && u[1] == 0) {
                    // No boost or net force. Retain the directly solved heat
                    // and damped moments even when dt*S rounds to -u.
                    if (opacity.kappa > 0) {
                        stage[0] = u[0] / (1 + k) + unit * (fraction * B);
                        (*material)[3] = gasUnit * heat;
                    }
                    for (std::size_t l = 2; l < rows.size(); ++l) {
                        stage[l] *= inv;
                    }
                } else {
                    // At large optical depth dt*S can round to -u even
                    // with nonzero flux. Use the solved X and Y directly.
                    if (w > 1 || k > 1) {
                        double const lambda = diagonalDt * lambdaRate;
                        for (std::size_t l = k > w ? 1 : 0; l < rows.size(); ++l)
                            stage[l] = unit * (inv * rows[l].x + lambda * rows[l].y);
                        if (k > w) {
                            // The Planck mean can exceed the Rosseland mean.
                            // Then lambda may cancel X_0/(1+w). Instead form
                            // J(stage) using cy + w*jy = (1+w)*q, and solve
                            // J = (1+b^2/3)E - 2b(H - b*u_2/3) for E.
                            double const j = q * jx / denom + fraction * B * jy;
                            double const second = rows.size() > 2 ? stage[2] : 0;
                            stage[0] = (unit * j + 2 * b * (stage[1] - b * second / 3)) /
                                (1 + b * b / 3);
                        }
                    } else {
                        for (std::size_t l = 0; l < rows.size(); ++l)
                            stage[l] += diagonalDt * rate[l];
                    }
                    (*material)[0] -= clight_rsla / c.c * (diagonalDt * rate[1]);
                    double const loss = clight_rsla * (diagonalDt * rate[0]);
                    (*material)[3] = loss > .5 * gas[3] ? gasUnit * (heat + .5 * b * b) :
                                                          gas[3] - loss;
                }
            }
            return;
        }
        if (residual < 0) {
            left = shift;
        } else {
            right = shift;
        }
        double const slope =
            iteration && residual != oldResidual ? (shift - old) / (residual - oldResidual) : 1;
        old = shift;
        oldResidual = residual;
        shift -= slope * residual;
        if (!(left < shift && shift < right)) {
            shift = .5 * (left + right);
        }
    }
    throw std::runtime_error("Implicit P_N material exchange did not converge");
}

void pnStageRate(std::span<double const> u, std::span<double> rate,
    std::array<double, 4> const& gas, double rho, double mu, Opacities opacity, double gamma,
    double diagonalDt, double clight_rsla) {
    solveStage(u, rate, gas, rho, mu, opacity, gamma, diagonalDt, clight_rsla, {}, nullptr);
}

void pnStage(std::span<double> u, std::span<double> rate,
    std::array<double, 4>& gas, double rho, double mu, Opacities opacity, double gamma,
    double diagonalDt, double clight_rsla) {
    solveStage(u, rate, gas, rho, mu, opacity, gamma, diagonalDt, clight_rsla, u, &gas);
}

}    // namespace radiation
