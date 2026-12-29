// Implicit exchange of energy and momentum between gas and radiation.
// Adapted from OctoTiger m1radiation, source_solve.hpp and cpu_kernel.hpp.
// Copyright (c) 2019, 2026 AUTHORS
// Distributed under the Boost Software License, Version 1.0 (LICENSE_1_0.txt).
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <utility>

#include "constants.hpp"
#include "container_arithmetic.hpp"
#include "radiation_node.hpp"
#include "radiation_exchange.hpp"
#include "radiation_state.hpp"
#include "random.hpp"
#include "thermal_root.hpp"

using T = double;
constexpr int kDimensions = 3;

namespace {

using Vector = std::array<T, kDimensions>;
constexpr T kEpsilon = std::numeric_limits<T>::epsilon();

// Use the transport cone's power-of-two scaling for both the initial
// moments and the off-cone probes in the implicit energy solve.
struct MomentNorm {
    T scale, energy2, flux2;

    MomentNorm(T Er, Vector const& F)
      : scale(RadiationState<T>::squareScale(
            std::max({Er, std::abs(F[0]), std::abs(F[1]), std::abs(F[2])})))
      , energy2(sqr(scale * Er))
      , flux2(sqr(scale * F[0]) + sqr(scale * F[1]) + sqr(scale * F[2])) {}

    T discriminantRoot() const {
        return std::sqrt(4 * energy2 - 3 * std::min(energy2, flux2)) / scale;
    }
};

bool causal(T const Er, Vector const& F) {
    if (!std::isfinite(Er) || !std::isfinite(F[0]) || !std::isfinite(F[1]) || !std::isfinite(F[2])) {
        return false;
    }
    MomentNorm const norm(Er, F);
    return norm.flux2 <= (1 + 2e-12) * norm.energy2;
}

struct Trial {
    Vector F;
    T Er, eps;
    T slope;
};

// Solve for R (E, F/c) / (rho c²), R = c/c_hat. With the blackbody energy
// scaled the same way and opacities multiplied by c_hat dt, the physical
// gas equations, momentum elimination and scalar Jacobian are unchanged.
struct ImplicitEqs {
    T er0, eps0;
    Vector f0, beta0;
    T kappa, chi;
    T tempFactor, emission;

    T equilibrium(T const eps) const {
        if (kappa == 0 || emission == 0) {
            return 0;
        }
        T const temp = tempFactor * eps;
        return emission * temp * temp * temp * temp;
    }

    // Bound the absorbing part of the flux mean in the gas frame. The
    // Rosseland extinction used for transport remains unchanged.
    void boundFluxMean(T const scattering, T const initialSpeed2) {
        if (kappa <= chi - scattering) {
            return;
        }
        T const W = (2 * er0 + MomentNorm(er0, f0).discriminantRoot()) / 3;
        T const p = W - er0;
        T const comoving = W - dot(beta0, f0);
        T const Jp = comoving * (comoving / W) / (1 - initialSpeed2);
        T const J = Jp - p;
        T const B = equilibrium(eps0);
        if (B < J) {
            T const f = std::sqrt(std::clamp((Jp / J) * ((J - 3 * p) / J), 0.0, 1.0));
            chi = std::max(chi, scattering + f * (1 - B / J) * kappa);
        }
    }

    // Differentiate the converged momentum equation with respect to Er.
    // Only the projections u = beta.F' and x = (F/W).F' are needed.
    T jacobian(T const dEr, T const f2, T const beta2, T const g, T const lorentz,
        T const W, T const s, T const t, T const B, T const eps, T const exchange) const {
        T const r = g / W;
        T const lambda = W / s;
        T const K = chi * lorentz * t;
        T const inv = 1 / (1 + K + (K * W + dEr));
        T const z = chi * inv, j = z * lorentz;
        T const d1 = lambda * K * inv, d0 = inv + 2 * d1;
        T const m0 = 2 * lambda * r * j, m1 = (W - lambda * r) * j;
        T const m2 = j + W * z * t;
        T const p = beta2 - r, q = r - f2;
        T const a11 = 1 + p * m2, a12 = beta2 * d1 - p * m1;
        T const a21 = q * m2, a22 = 1 + r * d1 - q * m1;
        T const rhs1 = beta2 * d0 + p * m0, rhs2 = r * d0 + q * m0;
        T const det = a11 * a22 - a12 * a21;
        if (std::abs(det) <= 32 * kEpsilon * (1 + std::abs(a11 * a22) + std::abs(a12 * a21))) {
            return 0;
        }
        T const u = (rhs1 * a22 - rhs2 * a12) / det;
        T const x = (rhs2 * a11 - rhs1 * a21) / det;
        T const dW = lambda * (2 - x), dg = u - W * x;
        T const dShift = (1 + beta2) * ((r * dW - dg) * (r - beta2) +
            t * (dg - beta2 * dW + 2 * W * u)) - 2 * u * t * (g - W * beta2);
        T const dB = eps > 0 ? 4 * B * (u - 1) / eps : 0;
        return 1 - u * exchange + lorentz * (kappa * (1 - dB - dg - dShift) + chi * dShift);
    }

    // Mixed-frame M1 four-force, He, Wibking & Krumholz (2024), equations 3–4.
    std::pair<T, bool> residual(T const Er, Trial& y, bool const linearize, int iteration) const {
        y.Er = Er;
        y.slope = 0;
        T const dEr = Er - er0;
        T drag = chi, advect = (4.0 / 3) * drag * Er;
        T work, g, beta2, W, s, t, lorentz, shift;
        for (int n = 0; ; ++n) {
            // Eliminate beta using beta + F = beta0 + f0 in all three directions.
            T const inv = 1 / (1 + drag + advect);
            work = g = beta2 = 0;
            for (int d = 0; d < kDimensions; ++d) {
                y.F[d] = (f0[d] + advect * (beta0[d] + f0[d])) * inv;
                T const du = f0[d] - y.F[d];
                T const beta = beta0[d] + du;
                work += du * (beta0[d] + 0.5 * du);
                g += y.F[d] * beta;
                beta2 += sqr(beta);
            }
            // Extend only the closure to the streaming limit for off-cone
            // bracket probes. Test causality again on the accepted moments.
            MomentNorm const norm(Er, y.F);
            bool const onCone = norm.flux2 <= norm.energy2;
            if (!onCone) {
                g *= (norm.scale * Er) / std::sqrt(norm.flux2);
            }
            s = norm.discriminantRoot();
            W = (2 * Er + s) / 3;
            t = W > 0 ? 1 - g / W : 1;
            lorentz = 1 + 0.5 * beta2;
            shift = (1 + beta2) * t * (g - W * beta2);
            T const nextDrag = chi * lorentz * t;
            T const nextAdvect = nextDrag * W + dEr;
            T const correction = std::abs(nextDrag - drag) * Er +
                std::abs(nextAdvect - advect) * std::sqrt(beta2);
            // The energy residual multiplies the remaining flux error by
            // chi. Resolve the momentum balance even at moving equilibrium.
            // Leave room for cancellation in nearly light-speed states.
            if (correction <= 32 * kEpsilon * (1 + nextDrag) * (Er > 0 ? Er : er0)) {
                y.eps = eps0 - (dEr + work);
                T const B = equilibrium(std::max(y.eps, 0.0));
                T const exchange = kappa * (Er - B - g - shift) + chi * shift;
                T const f = dEr + lorentz * exchange;
                // Test convergence before differentiating the flux equation.
                // In a thin cell the first residual can be the whole exchange.
                // Near a beam an energy tolerance alone can stop off the cone.
                if (std::abs(f) <= 1e-9 * std::min(Er, eps0) &&
                    (std::abs(f) <= 8 * kEpsilon * Er || (iteration > 0 && causal(Er, y.F)))) {
                    return {f, true};
                }
                if (linearize && W > 0 && onCone) {
                    T const f2 = norm.flux2 / sqr(norm.scale * W);
                    y.slope = jacobian(dEr, f2, beta2, g, lorentz, W, s, t, B, y.eps, exchange);
                }
                return {f, false};
            }
            // Nearly light-speed states in testRadiation can need more than 64 iterations.
            if (n == 255) {
                THROW("Implicit radiation flux failed to converge");
            }
            drag = nextDrag;
            advect = nextAdvect;
        }
    }

    // Safeguarded Newton in radiation energy. Expand the local interval
    // towards the physical bounds when the first probe misses the root.
    int solve(Trial& y, T const initialSpeed2) const {
        T const gas = eps0 + 0.5 * initialSpeed2;
        T const top = er0 + gas;
        T lo = 0, hi = top, flo = 0, fhi = 0;
        T Er = er0;
        bool newton = true;
        for (int n = 0; n < 128; ++n) {
            newton = newton && n < 8;
            auto const [f, converged] = residual(Er, y, newton, n);
            if (!std::isfinite(f)) {
                THROW("Nonfinite implicit radiation residual");
            }
            if (converged) {
                return n;
            }
            if (n == 0) {
                T const distance = std::max(2 * std::abs(f), 4 * kEpsilon * er0);
                if (f > 0) {
                    lo = std::max(0.0, er0 - distance);
                } else {
                    hi = std::min(top, er0 + distance);
                }
            }
            if (f < 0) {
                lo = Er;
                flo = f;
                if (hi == Er && hi < top) {
                    hi = std::min(top, hi + (hi - er0));
                }
            } else {
                hi = Er;
                fhi = f;
                if (lo == Er && lo > 0) {
                    lo = std::max(0.0, lo - (er0 - lo));
                }
            }
            if (!(lo < hi)) {
                THROW("Could not bracket implicit radiation energy");
            }
            if (newton && y.slope > 0 && std::isfinite(y.slope)) {
                T const ulp = kEpsilon * Er;
                T const step = std::copysign(std::max(std::abs(f / y.slope), ulp), f);
                T next = Er - step;
                // Avoid cancellation when nearly all radiation is absorbed.
                if (lo == 0 && step < Er + 8 * ulp) {
                    next = std::max(next, std::sqrt(kEpsilon) * Er);
                }
                if (lo < next && next < hi) {
                    Er = next;
                    continue;
                }
            }
            newton = false;
            if (flo == 0 || fhi == 0) {
                Er = flo == 0 ? lo : hi;
                continue;
            }
            Er = lo + 0.5 * (hi - lo);
            if (Er == lo || Er == hi) {
                // No representable interior value. Retain the smaller residual.
                Er = -flo < fhi ? lo : hi;
                if (Er != y.Er) {
                    residual(Er, y, false, n);
                }
                return n + 1;
            }
        }
        THROW("Implicit radiation solver failed to converge");
    }
};

}    // namespace

int solveImplicitRadiation(std::array<T, kDimensions + 1>& uR, std::array<T, kDimensions + 1>& uG,
    T const rho, T const mu, T const kappa, T const chi, T const gamma, T const dt, T* tau,
    T const clight_rsla) {
    return solveImplicitRadiation(uR, uG, rho, mu, Opacities{kappa, chi, 0}, gamma, dt, tau,
        clight_rsla);
}

static void checkExchangeParameters(T mu, Opacities opacity, T gamma, T dt, T clight_rsla) {
    if (!(mu > 0 && gamma > 1 && dt >= 0 && opacity.kappa >= 0 &&
            opacity.chi >= opacity.scattering && opacity.scattering >= 0 &&
            clight_rsla >= 1 && std::isfinite(clight_rsla) && std::isfinite(mu) &&
            std::isfinite(gamma) && std::isfinite(dt) && std::isfinite(opacity.kappa) &&
            std::isfinite(opacity.chi))) {
        THROW("Invalid implicit radiation parameters");
    }
}

static int implicitStage(std::array<T, 4>& uR, std::array<T, 4>& uG, T const rho,
    T const mu, Opacities const opacity, T const gamma, T const dt, T const* tau, T& thermal,
    T const clight_rsla) {
    if (!(rho > 0 && std::isfinite(rho))) {
        THROW("Invalid implicit radiation parameters");
    }
    auto const cons = getCodeConstants();
    T const rhoC2 = rho * sqr(cons.c);
    T const cdt = cons.c * dt / clight_rsla;
    T const radUnit = rhoC2 / clight_rsla;
    ImplicitEqs eqs;
    eqs.er0 = uR[kDimensions] / radUnit;
    for (int d = 0; d < kDimensions; ++d) {
        eqs.f0[d] = uR[d] / radUnit;
        eqs.beta0[d] = uG[d] / (rho * cons.c);
    }
    T const beta2 = dot(eqs.beta0, eqs.beta0);
    T const kinetic = tau ? radiationGasKinetic(uG, rho) : 0.5 * rhoC2 * beta2;
    thermal = radiationThermalEnergy(uG[kDimensions], kinetic, tau, gamma);
    eqs.eps0 = thermal / rhoC2;
    if (!(eqs.er0 > 0 && eqs.eps0 > 0 && beta2 < 1 && causal(eqs.er0, eqs.f0))) {
        THROW("Invalid initial implicit radiation state");
    }
    if (dt == 0 || (opacity.kappa == 0 && opacity.chi == 0)) {
        return 0;
    }
    if (opacity.marshak) {
        // Fixed material, linear emission. There is no gas acceleration.
        if (beta2 != 0) {
            THROW("Marshak exchange requires stationary material");
        }
        stationaryExchange(uR, thermal, opacity, cdt, clight_rsla);
        uG[kDimensions] = thermal;
        return 0;
    }
    auto const solveAtRest = [&] {
        // At rest with no resolved recoil, solve for heat directly. A change smaller
        // than one ulp of Er can still change the gas temperature by orders
        // of magnitude. In stored units, eliminate Er to get
        // x + w R B(x) = heat0 + w R Er0, with w = depth / (1 + depth).
        long double const depth = static_cast<long double>(opacity.kappa) * cdt;
        long double const weight = clight_rsla * (depth / (1 + depth));
        long double const t = static_cast<long double>(gamma - 1) * mu * cons.amu / cons.kB / rho;
        long double const a = weight * cons.aR * t * t * t * t;
        T const heat = radiation::thermalRoot(thermal + weight * uR[kDimensions], a);
        // Recover radiation directly for deep absorption or when a small
        // change in a large gas energy could round away. For strong emission
        // the heat loss is well resolved, so use conservation instead.
        T const transfer = (heat - thermal) / clight_rsla;
        bool const direct = transfer > 0.5 * uR[kDimensions] ||
            (eqs.er0 <= eqs.eps0 && heat > 0.5 * thermal);
        T const energy = direct ?
            uR[kDimensions] / (1 + depth) + a * heat * heat * heat * heat / clight_rsla :
            uR[kDimensions] - transfer;
        if (!(heat > 0 && energy > 0 && std::isfinite(heat) && std::isfinite(energy))) {
            THROW("Unrepresentable implicit radiation solution");
        }
        uR[kDimensions] = energy;
        uG[kDimensions] = heat;
        thermal = heat;
        return 1;
    };
    if (opacity.kappa > 0 && eqs.beta0 == Vector{} && eqs.f0 == Vector{})
        return solveAtRest();
    eqs.kappa = opacity.kappa * cdt;
    eqs.chi = opacity.chi * cdt;
    eqs.tempFactor = (gamma - 1) * mu * cons.amu / cons.kB * sqr(cons.c);
    eqs.emission = cons.aR / radUnit;
    T const scattering = opacity.scattering * cdt;
    eqs.boundFluxMean(scattering, beta2);
    Trial y;
    int n = eqs.solve(y, beta2);
    // Retry from the unchanged input if the moving gas invalidated the
    // initial bound. Scattering still contributes only to the flux mean.
    T const common = eqs.kappa + scattering;
    if (!causal(y.Er, y.F) && eqs.chi < common) {
        eqs.chi = common;
        n += eqs.solve(y, beta2);
    }
    if (!(y.Er > 0 && y.eps > 0 && causal(y.Er, y.F))) {
        THROW("Unphysical implicit radiation solution");
    }
    // Tiny nonzero fluxes take the moving solver, but can leave both
    // radiation moments unchanged to storage precision. With zero recoil
    // the energy equation still reduces to the stationary thermal root.
    if (y.Er == eqs.er0 && eqs.kappa > 0 && eqs.beta0 == Vector{} && y.F == eqs.f0)
        return n + solveAtRest();
    // Do not transfer unit-conversion roundoff to the gas at equilibrium.
    // One radiation ulp can be larger than the entire gas energy.
    RadiationState<T> next(uR);
    for (int d = 0; d < kDimensions; ++d) {
        if (y.F[d] != eqs.f0[d]) {
            next[d] = y.F[d] * radUnit;
        }
    }
    if (y.Er != eqs.er0) {
        next[kDimensions] = y.Er * radUnit;
    }
    // The implicit tolerance allows a small cone overshoot, but the transport
    // eigensystem requires |F| <= E in the actual stored units.
    if (!next.sanityCheck()) {
        T const norm = std::hypot(next[0], next[1], next[2]);
        if (norm > 0) {
            T const factor = (1 - 4 * kEpsilon) * (next[kDimensions] / norm);
            for (int d = 0; d < kDimensions; ++d) {
                next[d] *= factor;
            }
        }
        if (!next.sanityCheck()) {
            THROW("Unrepresentable implicit radiation solution");
        }
    }
    for (int d = 0; d < kDimensions; ++d) {
        uG[d] += clight_rsla * (uR[d] - next[d]) / cons.c;
    }
    uG[kDimensions] += clight_rsla * (uR[kDimensions] - next[kDimensions]);
    uR = next;
    if (y.eps != eqs.eps0) {
        thermal = y.eps * rhoC2;
    }
    return n;
}

int solveImplicitRadiationStage(std::array<T, 4>& uR, std::array<T, 4>& uG, T const rho,
    T const mu, Opacities const opacity, T const gamma, T const dt, T const* tau, T& thermal,
    T const clight_rsla) {
    checkExchangeParameters(mu, opacity, gamma, dt, clight_rsla);
    return implicitStage(uR, uG, rho, mu, opacity, gamma, dt, tau, thermal, clight_rsla);
}

int radiation::detail::solveImplicitNode(std::array<T, 4>& uR, std::array<T, 4>& uG,
    T const rho, T const mu, Opacities const opacity, T const gamma, T const dt, T* tau,
    T const clight_rsla) {
#ifndef NDEBUG
    checkExchangeParameters(mu, opacity, gamma, dt, clight_rsla);
#endif
    T thermal;
    int const n = implicitStage(uR, uG, rho, mu, opacity, gamma, dt, tau, thermal, clight_rsla);
    if (tau && dt != 0 && (opacity.kappa != 0 || opacity.chi != 0)) {
        T const kinetic = radiationGasKinetic(uG, rho);
        *tau = radiationUpdatedTau(uG[kDimensions], kinetic, thermal, gamma);
    }
    return n;
}

int solveImplicitRadiation(std::array<T, kDimensions + 1>& uR, std::array<T, kDimensions + 1>& uG,
    T const rho, T const mu, Opacities const opacity, T const gamma, T const dt, T* tau,
    T const clight_rsla) {
#ifdef NDEBUG
    checkExchangeParameters(mu, opacity, gamma, dt, clight_rsla);
#endif
    return radiation::detail::solveImplicitNode(uR, uG, rho, mu, opacity, gamma, dt, tau, clight_rsla);
}

void testRadiation() {
    auto const cons = getCodeConstants();
    std::cout << getUnits() << "\n";
    std::cout << getCodeConstants() << "\n";
    int ntrial = 100000;
    for (int trialNum = 0; trialNum < ntrial; trialNum++) {
        printf("%i\n", trialNum);
        std::array<T, kDimensions + 1> uR;
        std::array<T, kDimensions + 1> uG;
        T Tr = randomLog(10, 1000000);
        T Tg = Tr * randomLogNormal(1.0, .1);
        auto const v1 = randomUnitVector3D() * rand1();
        auto const v2 = randomUnitVector3D() * rand1();
        uR[kDimensions] = cons.aR * sqr(sqr(Tr));
        T rho = 1.0e-3;
        T mu = 4.0 / 3.0;
        T chi = 1.0;
        T kappa = 1.0;
        T dt = 1.0;
        for (int d = 0; d < kDimensions; d++) {
            uR[d] = v1[d] * uR[kDimensions];
            uG[d] = v2[d] * cons.c * rho;
        }
        constexpr T kGamma = 5.0 / 3.0;
        T const eint = cons.kB * rho * Tg / ((kGamma - 1.0) * mu * cons.amu);
        uG[kDimensions] = eint;
        uG[kDimensions] += 0.5 * sqr(uG[0]) / rho;
        uG[kDimensions] += 0.5 * sqr(uG[1]) / rho;
        uG[kDimensions] += 0.5 * sqr(uG[2]) / rho;
        T f = sqrt(sqr(uR[0]) + sqr(uR[1]) + sqr(uR[2])) / uR[kDimensions];
        printf("Er = %e ", uR[kDimensions]);
        printf("Eg = %e ", uG[kDimensions]);
        printf("Ei = %e ", eint);
        printf("Tr = %e ", Tr);
        printf("Tg = %e ", Tg);
        printf("f = %e\n", f);
        printf("Fr = %e %e %e ", uR[0], uR[1], uR[2]);
        printf("Beta = %e %e %e \n", uG[0] / (rho * cons.c), uG[1] / (rho * cons.c),
            uG[2] / (rho * cons.c));
        solveImplicitRadiation(uR, uG, rho, mu, kappa, chi, kGamma, dt);
    }
}
