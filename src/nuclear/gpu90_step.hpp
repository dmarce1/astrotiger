// Implicit, screened net90 update of temperature, 89 nuclei and electrons.
// Each lane owns its mutable state. Only rate and EOS tables are shared.
#pragma once

#include <cmath>

#include <helmholtz/device.hpp>

#include "physical_constants.hpp"
#include "gpu90_rates.hpp"
#include "gpu90_solve.hpp"

namespace nuclear::gpu90 {

inline constexpr double theta = 0.7;
inline constexpr double avogadro = PhysicalConstants::avogadro<double>();
inline constexpr double mevPerParticle = PhysicalConstants::molarEnergyPerMev<double>();

HELMHOLTZ_HD HELMHOLTZ_DEVICE_NOINLINE inline void assemble(
    Matrix& phi, double* f, double* fp, double const* y, Rates const& r, double delta) {
    constexpr double ca = 0.5, cp = 0.5, oa = 0.4, op = 0.6, sixth = 1. / 6.;
    for (double& v : phi.values)
        v = 0.;
    for (int i = 2; i <= iso; ++i) {
        f[i] = 0.;
        fp[i] = 0.;
    }
    // myfunc, myfuncprima, and the composition block of phicalc, generated
    // from the same corrected expressions compiled into the CPU provider.
#include "gpu90_rhs.inc"
}

HELMHOLTZ_HD inline bool inTable(double t, double rhoYe) {
    return t >= 1.e7 && t < 1.e11 && rhoYe >= 1.e6 && rhoYe <= 1.e11;
}

HELMHOLTZ_HD HELMHOLTZ_DEVICE_NOINLINE inline bool correction(Data const& d, Scratch& w,
    double rho, double temp, double dt, double cv, double dedYe, double temperatureChange) {
    auto const* y = w.y;
    // Newton iterates can touch the closed upper edge of the rate table.
    double const rhoYe = rho * y[iso];
    if (!(temp >= 1.e7 && temp <= 1.e11 && rhoYe >= 1.e6 && rhoYe <= 1.e11))
        return false;
    auto& r = w.rate;
    ratesAt(d, temp, rho, y[iso], r, r.coulomb);
    auto& phi = w.phi;
    auto* rhs = w.rhs;
    assemble(phi, rhs, w.slope, y, r, dt);

    // The thermodynamic row uses the current ion contribution and the
    // derivative of the electronic energy obtained from Helmholtz.
    double const nakbt = (PhysicalConstants::boltzmann<double>() * temp) * avogadro;
    double const weak = r.dEneutrdYe * y[2] + r.dEaneutrdYe * y[3];
    for (int i = 2; i <= iso; ++i) {
        phi(i, 1) = -dt * w.slope[i];
        phi(1, i) = -d.be[i] * mevPerParticle + nakbt * 1.5;
    }
    phi(1, iso) = phi(1, iso) - nakbt * 1.5 + dedYe + theta * dt * weak;
    phi(1, 2) += theta * r.Eneutr * dt;
    phi(1, 3) += theta * r.Eaneutr * dt;
    for (int i = 2; i <= iso; ++i)
        phi(1, i) += nakbt * r.coulomb[i];
    phi(1, 1) = cv + theta * (dt * (r.dEneutr * y[2] + r.dEaneutr * y[3]));

    // Subtract the losses once, reserving the derivative terms above for
    // the Jacobian. Weak captures act on protons and neutrons separately.
    rhs[1] = -cv * temperatureChange - dt * (r.Eneutr * y[2] + r.Eaneutr * y[3]);
    for (int i = 4; i < iso; ++i)
        rhs[1] -= phi(1, i) * (w.y1[i] - w.y0[i]);
    rhs[1] -= (phi(1, iso) - theta * dt * weak) * (w.y1[iso] - w.y0[iso]);
    rhs[1] -= (phi(1, 2) - theta * dt * r.Eneutr) * (w.y1[2] - w.y0[2]);
    rhs[1] -= (phi(1, 3) - theta * dt * r.Eaneutr) * (w.y1[3] - w.y0[3]);

    for (int i = 1; i <= iso; ++i) {
        double* const row = phi.row(i);
        int const size = i <= border ? iso : Matrix::stride;
        if (i > 1) {
            rhs[i] = dt * (rhs[i] - (w.y1[i] - w.y0[i]) / dt);
            for (int k = 0; k < size; ++k)
                row[k] *= theta;
            phi(i, i) = phi(i, i) + 1. - theta;
        }
        double norm = 0.;
        for (int k = 0; k < size; ++k) {
            double const a = std::abs(row[k]);
            if (a > norm)
                norm = a;
        }
        if (!(norm > 0. && std::isfinite(norm)))
            return false;
        for (int k = 0; k < size; ++k)
            row[k] /= norm;
        rhs[i] /= norm;
    }
    return solve(phi, rhs, w.div);
}

HELMHOLTZ_HD HELMHOLTZ_DEVICE_NOINLINE inline bool step(Data const& d, Scratch& w,
    double rho, double t, double dt, double cv, double dedYe, double const* x,
    double& next, double& heat) {
    double initialYe = 0.;
    for (int i = 2; i < iso; ++i) {
        initialYe += x[i - 2] * d.z[i] / d.a[i];
        w.y1[i] = w.y0[i] = x[i - 2] / d.a[i];
    }
    w.y1[iso] = w.y0[iso] = initialYe;
    next = t;
    double previous = 0.;
    // The reference bridge accepts at least two iterations and strictly
    // fewer than NR_iter (10). A rejected attempt leaves x untouched.
    for (int iter = 1; iter < 10; ++iter) {
        double const temp = t * (1. - theta) + next * theta;
        for (int i = 2; i <= iso; ++i)
            w.y[i] = w.y0[i] * (1. - theta) + w.y1[i] * theta;
        if (!correction(d, w, rho, temp, dt, cv, dedYe, next - t))
            return false;
        double const change = std::abs(w.rhs[1]);
        if (!std::isfinite(change) || (iter > 2 && iter < 9 && change > previous))
            return false;
        previous = change;
        next += w.rhs[1];
        for (int i = 2; i <= iso; ++i) {
            w.y1[i] += w.rhs[i];
            if (w.y1[i] <= 1.e-16)
                w.y1[i] = 0.;
        }
        if (iter >= 2 && change / temp <= 1.e-7)
            break;
        if (iter == 9)
            return false;
    }

    double sum = 0., charge = 0.;
    for (int i = 2; i < iso; ++i) {
        double const partial = w.y1[i] * d.a[i];
        w.trial[i - 2] = partial;
        sum += partial;
        charge += partial * d.z[i] / d.a[i];
    }
    if (!(std::abs(charge - w.y1[iso]) <= 1.e-12 && std::abs(sum - 1.) <= 1.e-12))
        return false;
    double binding = 0.;
    for (int i = 2; i < iso; ++i) {
        w.trial[i - 2] /= sum;
        binding += (w.trial[i - 2] - x[i - 2]) * d.be[i] / d.a[i];
    }
    heat = mevPerParticle * (binding + d.be[iso] * (charge / sum - initialYe))
        - w.rate.Eneutr * dt * w.y[2] - w.rate.Eaneutr * dt * w.y[3];
    return true;
}

}    // namespace nuclear::gpu90
