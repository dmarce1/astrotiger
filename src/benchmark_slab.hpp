// Shared planar and spherical gray fluxes for the radiation benchmark drivers.
#pragma once

#include <array>
#include <cmath>

#include "euler_state.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "radiation_problems.hpp"
#include "radiation_state.hpp"

namespace problems::slab {
using Gas = EulerState<double, 1, RiemannSolver::hllc>;
using M1 = RadiationState<double, 1>;

// Axial symmetry fixes transverse moments through Pii=E and Qijj=Hi.
struct Moment {
    double e, h, p, q = 0;

    radiation::M2 tensor() const {
        return {e, h, 0, 0, p, 0, 0, (e - p) / 2, 0};
    }
    radiation::M3 cubic() const {
        return {e, h, 0, 0, p, 0, 0, (e - p) / 2, 0, q, 0, 0, (h - q) / 2, 0, 0, 0};
    }
    void mirror() {
        h = -h;
        q = -q;
    }
    M1 m1() const {
        return M1({h, e});
    }
};

struct Cell {
    Gas gas;
    Moment u;
    double source;
    double chi;
};

struct Face {
    Gas gas;
    Moment rad;
};

template <int order>
void exchange(Cell& cell, double mu, Opacities opacity, double gamma, double dt, double ratio) {
    auto& g = cell.gas;
    auto& u = cell.u;
    cell.chi = opacity.chi;
    std::array<double, 4> gas{g[0], 0, 0, g[2]};
    if constexpr (order == 3) {
        auto rad = u.cubic();
        radiation::solveImplicitM3(rad, gas, g[1], mu, opacity, gamma, dt, &g[3], ratio, true);
        u = {rad[0], rad[1], rad[4], rad[9]};
    } else if constexpr (order == 2) {
        auto rad = u.tensor();
        radiation::solveImplicitM2(rad, gas, g[1], mu, opacity, gamma, dt, &g[3], ratio, true);
        u = {rad[0], rad[1], rad[4]};
    } else {
        std::array<double, 4> rad{u.h, 0, 0, u.e};
        solveImplicitRadiation(rad, gas, g[1], mu, opacity, gamma, dt, &g[3], ratio);
        u = {rad[3], rad[0], 0};
    }
    g[0] = gas[0];
    g[2] = gas[3];
}

template <int order>
double close(Cell& cell) {
    if constexpr (order == 3) {
        return radiation::closeM3Slab(cell.u.cubic()).r[0];
    } else if constexpr (order == 2) {
        cell.u.q = radiation::closeM2Slab(cell.u.tensor()).q[0];
    } else {
        cell.u.p = cell.u.m1().flux(0)[0];
    }
    return 0;
}

template <int order>
Face face(Cell const& left, Cell const& right, double rl, double rr, double dx, bool moving,
    bool planar) {
    Face f{};
    if (moving) {
        f.gas = solveRiemannProblem(left.gas, right.gas, 0);
    }
    // Retain free transport if either cell is optically thin.
    double const tau = dx * std::min(left.chi, right.chi);
    auto const& a = left.u;
    auto const& b = right.u;
    if constexpr (order >= 2) {
        // Same thick-cell energy jump scaling as the M1 Riemann solver.
        // Apply it to the isotropic part of P as well, preserving the trace.
        double const de = a.e - b.e;
        double jump = de;
        if (tau > 1) {
            double const target = de / sqr(tau);
            // Both intermediate states are the LLF state plus or minus
            // an isotropic correction. Check the one that loses energy.
            double const loss = std::abs(de - target);
            double const e = a.e + b.e + a.h - b.h - loss;
            double const h = a.h + b.h + a.p - b.p;
            double const p = a.p + b.p + a.q - b.q - loss / 3;
            if constexpr (order == 3) {
                Moment reduced{e, h, p, a.q + b.q + rl - rr};
                if (planar) {
                    // At CFL > 1/2 check the incoming half-state U +/- F
                    // which loses isotropic energy. The other gains it.
                    reduced = de > 0 ?
                        Moment{a.e + a.h - loss, a.h + a.p, a.p + a.q - loss / 3, a.q + rl} :
                        Moment{b.e - b.h - loss, b.h - b.p, b.p - b.q - loss / 3, b.q - rr};
                }
                if (radiation::m3Realizable(reduced.cubic(), true)) {
                    jump = target;
                }
            } else if (p > 0 && p < e && sqr(h) < e * p) {
                jump = target;
            }
        }
        f.rad = {0.5 * (a.h + b.h + jump), 0.5 * (a.p + b.p + a.h - b.h),
            0.5 * (a.q + b.q + a.p - b.p + (jump - de) / 3)};
        if constexpr (order == 3) {
            f.rad.q = 0.5 * (rl + rr + a.q - b.q);
        }
    } else {
        auto flux = solveRiemannProblem(a.m1(), b.m1(), 0, tau);
        if (tau > 1 &&
            (a.e + a.h - flux[1] < std::abs(a.h + a.p - flux[0]) ||
                b.e - b.h + flux[1] < std::abs(b.h - b.p + flux[0]))) {
            // Use the unmodified HLL flux on both sides if either
            // intermediate state would fall outside the M1 cone.
            flux = solveRiemannProblem(a.m1(), b.m1(), 0, 0.0);
        }
        f.rad = {flux[1], flux[0], 0};
    }
    return f;
}

// No incident intensity at the exterior of a thermal sphere. A positive
// net flux alone still permits an inward hemisphere. Integrate the
// outgoing intensity for every flux component, in (H, P, Q, R) order.
template <int order>
Face vacuumFace(Moment const& u) {
    Face f{};
    if constexpr (order == 3) {
        auto const flux = radiation::outgoingM3Slab(u.e, u.h, u.p, u.q, 1);
        f.rad = {flux[0], flux[1], flux[2], flux[3]};
    } else if constexpr (order == 2) {
        auto const flux = radiation::outgoingM2Slab(u.e, u.h, u.p, 1);
        f.rad = {flux[0], flux[1], flux[2]};
    } else {
        auto const flux = marshakFlux(u.m1(), 1, 0);
        f.rad = {flux[1], flux[0], 0};
    }
    return f;
}

}    // namespace problems::slab
