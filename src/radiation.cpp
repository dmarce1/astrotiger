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
#include "cuda_radiation_exchange_detail.hpp"
#include "gray_exchange_step.hpp"
#include "radiation_node.hpp"
#include "radiation_exchange.hpp"
#include "radiation_state.hpp"
#include "random.hpp"
#include "thermal_root.hpp"

namespace {
using m1_implicit::causal;
using m1_implicit::ImplicitEqs;
using m1_implicit::kDimensions;
using m1_implicit::kEpsilon;
using m1_implicit::T;
using m1_implicit::Trial;
using m1_implicit::Vector;
}    // namespace

int solveImplicitRadiation(std::array<T, kDimensions + 1>& uR, std::array<T, kDimensions + 1>& uG,
    T const rho, T const mu, T const kappa, T const chi, T const gamma, T const dt, T* tau,
    T const clight_rsla) {
    return solveImplicitRadiation(uR, uG, rho, mu, Opacities{kappa, chi, 0}, gamma, dt, tau,
        clight_rsla);
}

static void checkOpacity(Opacities opacity) {
    if (!(opacity.kappa >= 0 && opacity.chi >= opacity.scattering && opacity.scattering >= 0 &&
            std::isfinite(opacity.kappa) && std::isfinite(opacity.chi))) {
        THROW("Invalid implicit radiation parameters");
    }
}

static void checkExchangeParameters(T mu, Opacities opacity, T gamma, T dt, T clight_rsla) {
    if (!radiation::detail::GrayStage::valid(mu, gamma, dt, clight_rsla)) {
        THROW("Invalid implicit radiation parameters");
    }
    checkOpacity(opacity);
}

static void checkDensity(T rho) {
    if (!(rho > 0 && std::isfinite(rho))) {
        THROW("Invalid implicit radiation parameters");
    }
}

static int implicitStage(std::array<T, 4>& uR, std::array<T, 4>& uG, T const rho,
    T const mu, Opacities const opacity, T const gamma, T const dt, T const* tau, T& thermal,
    T const clight_rsla) {
#ifndef NDEBUG
    checkDensity(rho);
#endif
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
    checkDensity(rho);
    return implicitStage(uR, uG, rho, mu, opacity, gamma, dt, tau, thermal, clight_rsla);
}

static int updateNode(std::array<T, 4>& uR, std::array<T, 4>& uG, T rho, T mu,
    Opacities opacity, T gamma, T dt, T* tau, T clight_rsla) {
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

int radiation::detail::solveImplicitNode(std::array<T, 4>& uR, std::array<T, 4>& uG,
    T const rho, T const mu, Opacities const opacity, T const gamma, T const dt, T* tau,
    T const clight_rsla) {
    checkDensity(rho);
    return updateNode(uR, uG, rho, mu, opacity, gamma, dt, tau, clight_rsla);
}

radiation::detail::M1Step::M1Step(double density, double weight, Opacities coefficients,
    double index, double step, double ratio)
  : rho(density), mu(weight), opacity(coefficients), gamma(index), dt(step), clight_rsla(ratio) {
    checkExchangeParameters(mu, opacity, gamma, dt, clight_rsla);
    checkDensity(rho);
}

radiation::detail::M1Step::M1Step(double density, Opacities coefficients, GrayStage const& stage)
  : rho(density), mu(stage.mu), opacity(coefficients), gamma(stage.gamma),
    dt(stage.dt), clight_rsla(stage.ratio) {
    checkOpacity(opacity);
    checkDensity(rho);
}

int radiation::detail::M1Step::solve(std::array<T, 4>& uR, std::array<T, 4>& uG, T* tau) const {
    return updateNode(uR, uG, rho, mu, opacity, gamma, dt, tau, clight_rsla);
}

int solveImplicitRadiation(std::array<T, kDimensions + 1>& uR, std::array<T, kDimensions + 1>& uG,
    T const rho, T const mu, Opacities const opacity, T const gamma, T const dt, T* tau,
    T const clight_rsla) {
    return radiation::detail::M1Step(rho, mu, opacity, gamma, dt, clight_rsla).solve(uR, uG, tau);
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
