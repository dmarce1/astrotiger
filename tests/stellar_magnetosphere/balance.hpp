#pragma once

#include "stellar_magnetosphere.hpp"

namespace stellar {

// Signed additions to exterior K and J. Each comes from the stage equations,
// independently of the end-to-end storage difference. No changes to the state.
struct Balance {
    Exchange conductor, penalty, poles, time;

    template <int Stage>
    void sample(ffe::gr::Mesh const &mesh, int i, int j, double dt, ffe::Fields base,
        ffe::Fields f, ffe::Vector curlE, ffe::Vector ampere, ffe::Vector outputE,
        ffe::Vector poleE, ffe::Vector poleH) {
        using ffe::Vector;
        auto const &g = mesh.point(i, j);
        bool const outer = i + 1 == mesh.grid().radial;
        constexpr double w = Stage == 1 ? 1. : (Stage == 2 ? 0.25 : 2. / 3);
        constexpr double a = 1 - w;
        double const area = mesh.solidAngleStep() * w * ffe::detail::lossWeight<Stage> *
            (i == 0 || outer ? 0.5 : 1.);
        double const weight = area * g.volume();
        auto addElectric = [&](Exchange &q, Vector change) {
            q.energy += weight * dot(g.electric(f), change);
            q.angular += weight * g.c * cross(change, f.b).z;
        };

        Vector const oldE = base.e - f.e;
        Vector const oldB = base.b - f.b;
        Vector de = dt * ampere;
        Vector const db = -dt * curlE;
        if (i == 0) {
            // Equivalent electric increment before the convex blend. At a
            // perfect conductor E_phi=0 and E.B=0, so the ideal current
            // contributes neither work nor axial torque to this difference.
            Vector const enforced = (1 / w) * ((outputE - f.e) - a * oldE);
            addElectric(conductor, enforced - de);
            de = enforced;
        } else if (outer) {
            double const factor = -2 * dt * g.alpha / g.a;
            addElectric(penalty, {0, factor * (f.e.y - f.b.z), factor * (f.e.z + f.b.y)});
        }
        // Q(a*base+w*(f+du)) - a*Q(base) - w*(Q(f)+DQ(f)du)
        // = w*[Q(du) - a*Q(base-f-du)] for either quadratic form.
        auto addQuadratic = [&](double coefficient, Vector e, Vector b) {
            time.energy += coefficient * g.killingEnergy({e, b});
            time.angular += coefficient * g.c * cross(e, b).z;
        };
        addQuadratic(weight, de, db);
        if constexpr (Stage != 1) {
            addQuadratic(-a * weight, oldE - de, oldB - db);
        }

        if (j == 0 || j + 1 == mesh.grid().polar) {
            // Interior polar pairs telescope. At each end the half-turn
            // couples longitude k to k+pi with the same derivative sign.
            double const edge = (j == 0 ? -2 : 2) * dt * area * mesh.polarScale();
            auto const e = g.covector(g.electric(f)), h = g.covector(g.magnetic(f));
            poles.energy += edge * (e.x * poleH.z - h.x * poleE.z);
            poles.angular += edge * (g.density(f.b).y * poleH.z + g.density(f.e).y * poleE.z);
        }
    }
};

}    // namespace stellar
