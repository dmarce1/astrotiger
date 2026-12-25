#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <span>
#include <stdexcept>

#include "constants.hpp"
#include "m2_transport.hpp"
#include "radiation_exchange.hpp"

namespace radiation {

void transportM2(std::span<M2 const> input, std::span<M2> output,
    std::array<std::size_t, 3> const shape, double const dx, double const dt, double const chi,
    double const clight_rsla) {
    std::size_t count = 1;
    int dimensions = 0;
    for (auto const n : shape) {
        if (n == 0 || n > input.size() / count) {
            throw std::invalid_argument("Invalid M2 grid shape");
        }
        count *= n;
        dimensions += n > 1;
    }
    std::less<M2 const*> const less;
    if (count != input.size() || count != output.size() ||
        (less(input.data(), output.data() + count) && less(output.data(), input.data() + count)) ||
        !(dx > 0 && dt >= 0 && chi >= 0 && clight_rsla >= 1 && std::isfinite(clight_rsla))) {
        throw std::invalid_argument("Invalid M2 transport parameters");
    }
    double const cdt = getCodeConstants().c * dt / clight_rsla;
    double const courant = cdt / dx;
    double const center = 1 - dimensions * courant;
    if (!(center >= 0)) {
        throw std::invalid_argument("M2 transport exceeds the multidimensional CFL limit");
    }
    // Each face uses (flux_L + flux_R + U_L - U_R)/2. Distribute the two
    // contributions separately so one angular inversion serves all six faces.
    for (std::size_t i = 0; i < count; ++i) {
        for (int f = 0; f < 9; ++f) {
            output[i][f] = center * input[i][f];
        }
    }
    if (dimensions && courant > 0) {
        for (std::size_t i = 0; i < count; ++i) {
            auto const& u = input[i];
            auto const q = closeM2(u);
            std::size_t stride = 1;
            for (int d = 0; d < 3; ++d) {
                auto const n = shape[d];
                if (n == 1) {
                    continue;
                }
                auto const pos = (i / stride) % n;
                auto& minus = output[pos == 0 ? i + (n - 1) * stride : i - stride];
                auto& plus = output[pos + 1 == n ? i - (n - 1) * stride : i + stride];
                M2 const flux = m2Flux(u, q, d);
                for (int f = 0; f < 9; ++f) {
                    minus[f] += 0.5 * courant * (u[f] - flux[f]);
                    plus[f] += 0.5 * courant * (u[f] + flux[f]);
                }
                stride *= n;
            }
        }
    }
    if (chi > 0) {
        // Damping applies to the traceless pressure and all three fluxes.
        double const damping = 1 / (1 + chi * cdt);
        for (auto& u : output) {
            for (int f = 1; f < 9; ++f) {
                u[f] *= damping;
            }
            double const isotropic = (1 - damping) * u[0] / 3;
            u[4] += isotropic;
            u[7] += isotropic;
        }
    }
}

namespace {

    using Vector = std::array<double, 3>;

    double dot(Vector const& x, Vector const& y) {
        return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    }

    Vector contract(M2 const& u, Vector const& b) {
        return {u[4] * b[0] + u[5] * b[1] + u[6] * b[2], u[5] * b[0] + u[7] * b[1] + u[8] * b[2],
            u[6] * b[0] + u[8] * b[1] + (u[0] - u[4] - u[7]) * b[2]};
    }

    // <nn / [gamma (1 - n.beta)]^3> / gamma = I/3 + a STF(beta beta).
    // Integrate in polar angle about beta. Avoid subtracting nearly equal
    // terms at small speeds, where a starts at 4/5.
    double emissionAnisotropy(double const b2) {
        if (b2 < 0.01) {
            return 4.0 / 5 +
                b2 *
                (4.0 / 35 +
                    b2 * (4.0 / 105 + b2 * (4.0 / 231 + b2 * (4.0 / 429 + b2 * (4.0 / 715)))));
        }
        double const b = std::sqrt(b2);
        double const parallel = 2 + (sqr(1 - b2) * std::atanh(b) / b - 1) / b2;
        return (3 * parallel - 1) / (2 * b2);
    }

    // The same angular emission tensor R and Q.beta enter the diagonal
    // solve and the continuous collision rate.
    void pressureTerms(ThirdMoment const& q, Vector const& b, double const b2, auto const& apply) {
        double const a = emissionAnisotropy(b2);
        int f = 4;
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 3; ++j, ++f) {
                double const diag = i == j ? 1.0 / 3 : 0;
                double const r = diag + a * (b[i] * b[j] - b2 * diag);
                double const qb = q(i, j, 0) * b[0] + q(i, j, 1) * b[1] + q(i, j, 2) * b[2];
                apply(f, r, qb);
            }
        }
    }

    // Monotone thermal equation x + a x^4 = total. Newton starts at an upper bound.
    double thermalRoot(double const total, double const a) {
        if (!(total > 0)) {
            throw std::domain_error("Nonpositive thermal energy in M2 exchange");
        }
        if (a == 0) {
            return total;
        }
        double x = std::min(total, std::sqrt(std::sqrt(total / a)));
        for (int i = 0; i < 32; ++i) {
            double const slope = a * x * x * x;
            double const step = (x * (1 + slope) - total) / (1 + 4 * slope);
            x -= step;
            if (std::abs(step) <= 2e-14 * x) {
                return x;
            }
        }
        throw std::runtime_error("M2 thermal solve failed to converge");
    }

}    // namespace

// Return either the updated moments and gas in place, or just the radiation
// rate (updatedGas == nullptr). Both paths use the final closure only once.
static int exchangeM2(M2 const& u, std::array<double, 4> const& gas, double const rho,
    double const mu, Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab, M2& result, std::array<double, 4>* updatedGas) {
    if (!(rho > 0 && mu > 0 && gamma > 1 && dt >= 0 && opacity.kappa >= 0 &&
            opacity.chi >= opacity.scattering && opacity.scattering >= 0 && !opacity.marshak &&
            clight_rsla >= 1 && std::isfinite(clight_rsla))) {
        throw std::invalid_argument("Invalid M2 material parameters");
    }
    if ((dt == 0 && updatedGas) || (opacity.kappa == 0 && opacity.chi == 0)) {
        return 0;
    }
    // Scale as for M1, so conservation gives beta = beta0 + H0 - H directly.
    auto const c = getCodeConstants();
    double const gasUnit = rho * sqr(c.c), radUnit = gasUnit / clight_rsla;
    double const cdt = c.c * dt / clight_rsla;
    double const emission = c.aR / radUnit * sqr(sqr((gamma - 1) * mu * c.amu / c.kB * sqr(c.c)));
    M2 initial;
    for (int f = 0; f < 9; ++f) {
        initial[f] = u[f] / radUnit;
    }
    Vector const b0{gas[0] / (rho * c.c), gas[1] / (rho * c.c), gas[2] / (rho * c.c)};
    double const kinetic = 0.5 * dot(b0, b0);
    double const heat0 = radiationThermalEnergy(gas[3], gasUnit * kinetic, tau, gamma) / gasUnit;
    if (!(heat0 > 0 && kinetic < 0.5)) {
        throw std::domain_error("Invalid initial material in M2 exchange");
    }
    M2 state = initial;
    for (int iteration = 1; iteration <= 64; ++iteration) {
        ThirdMoment const q = slab ? closeM2Slab(state) : closeM2(state);
        Vector const h{state[1], state[2], state[3]};
        Vector b, dh;
        for (int d = 0; d < 3; ++d) {
            dh[d] = h[d] - initial[1 + d];
            b[d] = b0[d] - dh[d];
        }
        double const b2 = dot(b, b);
        if (!(b2 < 1)) {
            throw std::domain_error("Superluminal material in M2 exchange");
        }
        double const lorentz = 1 / std::sqrt(1 - b2);
        double const g = dot(b, h);
        double const w = cdt * lorentz * opacity.chi;
        double const k = cdt * lorentz * opacity.kappa;
        Vector const pb = contract(state, b);
        auto const evaluateRate = [&](double const heat) {
            // Jiang (2021), eq. 6, integrated against 1, n and nn. Evaluate
            // the source directly even when the stage increment rounds to zero.
            // Form E - g - J without subtracting two large energies.
            double const shift =
                ((1 + b2) * g - b2 * state[0] - dot(b, pb)) / (1 - b2);
            double const J = state[0] - g - shift;
            double const B = emission * sqr(sqr(heat));
            double const A = opacity.kappa * B + (opacity.chi - opacity.kappa) * J;
            double const scale = radUnit * (c.c / clight_rsla) * lorentz;
            result[0] = scale * (opacity.kappa * (B - J) - opacity.chi * shift);
            for (int d = 0; d < 3; ++d) {
                result[d + 1] = scale * (A * b[d] - opacity.chi * (h[d] - pb[d]));
            }
            pressureTerms(q, b, b2, [&](int const f, double const r, double const qb) {
                result[f] = scale * (A * r - opacity.chi * (state[f] - qb));
            });
        };
        if (dt == 0) {
            evaluateRate(heat0);
            return 0;
        }
        // Split the extinction with s = |beta|. The lagged angular mass
        // (s + n.beta) I is nonnegative even for a counter-propagating beam.
        double const s = std::sqrt(b2);
        double const denom = 1 + w * (1 + s);
        double const work = dot(b, dh);
        double const available = heat0 + 0.5 * dot(dh, dh);
        double offset, coeff, total;
        if (k == w) {
            // Isotropic comoving emission. Apply the same angular update
            // to E, H and P to keep a cold, attenuating beam on the cone.
            offset = (initial[0] + w * (g + s * state[0])) / denom;
            coeff = emission * (k / denom);
            total = available + work + (w / denom) * (initial[0] - g + s * (initial[0] - state[0]));
        } else {
            // Contract Jiang's gray collision operator (2021, eq. 6):
            // dE - beta.dH = c_hat dt kappa (B - J) / lorentz.
            // Cancel the work algebraically before adding it to cold gas.
            double const base = initial[0] + work;
            double const shift = 2 * g - dot(b, pb);
            offset = (base + k * shift) / (1 + k);
            coeff = emission * (1 - b2) * (k / (1 + k));
            total = available + (k / (1 + k)) * (base - shift);
        }
        double const heat = thermalRoot(total, coeff);
        M2 next;
        next[0] = offset + coeff * sqr(sqr(heat));
        double const weight = k == w ?
            k * emission * sqr(sqr(heat)) :
            next[0] - initial[0] + w * (next[0] - g + s * (next[0] - state[0]));
        for (int d = 0; d < 3; ++d) {
            next[1 + d] = (initial[1 + d] + weight * b[d] + w * (pb[d] + s * h[d])) / denom;
        }
        pressureTerms(q, b, b2, [&](int const f, double const r, double const qb) {
            next[f] = (initial[f] + weight * r + w * (qb + s * state[f])) / denom;
        });
        double change = 0;
        for (int j = 0; j < 9; ++j) {
            change = std::max(change, std::abs(next[j] - state[j]));
        }
        // Accept the already closed state, so unresolved angular states
        // cannot escape from a final iteration or modify the caller's gas.
        if (change <= 2e-13 * std::min(state[0], heat)) {
            if (!updatedGas) {
                evaluateRate(heat);
                return iteration;
            }
            // Difference before converting units. A round trip of an unchanged
            // radiation energy can exceed the entire thermal content of cold gas.
            for (int d = 0; d < 3; ++d) {
                (*updatedGas)[d] -= rho * c.c * dh[d];
            }
            (*updatedGas)[3] += gasUnit * (initial[0] - state[0]);
            for (int j = 0; j < 9; ++j) {
                if (state[j] != initial[j]) {
                    result[j] = state[j] * radUnit;
                }
            }
            if (tau) {
                double const energy = (*updatedGas)[3];
                double const residual = energy - 0.5 * gasUnit * b2;
                *tau = std::pow(residual >= getOptions().hydro.dualEnergy.pressureSwitch * energy ?
                        residual :
                        heat * gasUnit,
                    1 / gamma);
            }
            return iteration;
        }
        state = next;
    }
    throw std::runtime_error("M2 implicit exchange failed to converge");
}

int solveImplicitM2(M2& u, std::array<double, 4>& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const dt, double* tau,
    double const clight_rsla, bool const slab) {
    return exchangeM2(u, gas, rho, mu, opacity, gamma, dt, tau, clight_rsla, slab, u, &gas);
}

M2 m2StageRate(M2 const& u, std::array<double, 4> const& gas, double const rho, double const mu,
    Opacities const opacity, double const gamma, double const diagonalDt, double const clight_rsla,
    bool const slab) {
    M2 rate{};
    exchangeM2(u, gas, rho, mu, opacity, gamma, diagonalDt, nullptr, clight_rsla, slab, rate, nullptr);
    return rate;
}

}    // namespace radiation
