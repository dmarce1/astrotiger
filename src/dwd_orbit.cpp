#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "amr_gravity.hpp"
#include "amr_ratio.hpp"
#include "binary_components.hpp"
#include "dwd_orbit.hpp"
#include "options.hpp"
#include "scf.hpp"

namespace dwd {
namespace {

    using binary_components::crossZ;
    using binary_components::displacement;
    using binary_components::dot;
    using binary_components::Vec;
    using Field = amr::PeriodicGravity<OrbitMesh>;

    Vec along(Vec const& x, Vec const& v, double t) {
        return {x[0] + t * v[0], x[1] + t * v[1], x[2] + t * v[2]};
    }

    Vec axis(Orbit const& o) {
        double const fraction = o.mass[1] / (o.mass[0] + o.mass[1]);
        return along(o.center[0], displacement(o.center[1], o.center[0]), fraction);
    }

    // One Marcello et al. (2021) section 4.2.1 partition update per endpoint.
    // The previous endpoint predicts the two centers. Freeze the partition for
    // both reductions and the momentum update, without storing per-cell labels.
    binary_components::Partition partition(Orbit const& o, double dt) {
        binary_components::Pair seed;
        for (int s = 0; s < 2; ++s) {
            auto const x = along(o.center[s], o.velocity[s], dt);
            auto const p = along({}, o.velocity[s], o.mass[s]);
            seed[s].add(o.mass[s], x, p);
        }
        binary_components::Orbit const predicted(seed);
        return {predicted, seed,
            along(predicted.center[0], displacement(predicted.center[1], predicted.center[0]),
                o.mass[1] / (o.mass[0] + o.mass[1]))};
    }

    void eachStar(auto& mesh, Field const& field, binary_components::Partition const& owner,
        int single, auto&& visit) {
        double const minimum = 1. / getOptions().hydro.densityUnit;    // Exclude ρ < 1 g/cm³.
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const& [level, box] = mesh.region(p);
            double const h = 1. / (mesh.baseWidth() * amr::refinementPower(level));
            double const volume = h * h * h;
            auto& u = mesh.state(p);
            forEach(box, [&](auto const& j) {
                auto const i = box.flatten(j);
                if (u[3][0][i] < minimum)
                    return;
                Vec x;
                for (int d = 0; d < 3; ++d)
                    x[d] = (j[d] + .5) * h - .5;
                int s = single;
                if (s < 0) {
                    auto const which = owner(x, field.acceleration(p, i));
                    if (which == binary_components::Component::neither)
                        return;
                    s = which == binary_components::Component::donor;
                }
                visit(s, x, u, p, i, h, volume);
            });
        }
    }

    void measure(Orbit& o, OrbitMesh const& mesh, Field const& field,
        binary_components::Partition const& owner) {
        if (!(o.mass[0] + o.mass[1] > 0))
            return;
        int const single = !o.mass[0] ? 1 : !o.mass[1] ? 0 : -1;
        binary_components::Pair stars;
        o.boundMass = {};
        o.peakDensity = {};
        eachStar(mesh, field, owner, single,
            [&](int s, Vec const& x, auto const& u, std::size_t p, std::size_t i, double h,
                double volume) {
                double const rho = u[3][0][i];
                double const dm = rho * volume;
                Vec const momentum{u[0][0][i], u[1][0][i], u[2][0][i]};
                // Gas energy in the previous component rest frame plus the full
                // isolated potential. This is a provisional binding diagnostic
                // while the companion and ejecta still contribute to the field.
                auto const& v = o.velocity[s];
                double const energy =
                    u[4][0][i] - dot(v, momentum) + rho * (.5 * dot(v, v) + field.potential(p, i));
                if (energy < 0)
                    o.boundMass[s] += dm;
                else if (single >= 0)
                    return;
                stars[s].add(dm, x, along({}, momentum, volume));
                // Match PeriodicGravity::visitForces. The P1 contribution
                // to the first mass moment is essential for the torque.
                using Table = DgModeTable<double, 3, OrbitMesh::order, Degree::total>;
                for (int d = 0; d < 3; ++d)
                    stars[s].first[d] += h * volume / 6 * u[3][Table::pairs[d][0].high][i];
                o.peakDensity[s] = std::max(o.peakDensity[s], rho);
            });
        for (int s = 0; s < 2; ++s) {
            o.mass[s] = stars[s].mass;
            o.peakDensity[s] *= getOptions().hydro.densityUnit;
            if (o.mass[s] > 0) {
                o.center[s] = along({}, stars[s].first, 1 / o.mass[s]);
                o.velocity[s] = along({}, stars[s].momentum, 1 / o.mass[s]);
            }
        }
        Vec const r = displacement(o.center[1], o.center[0]);
        o.separation = o.mass[0] && o.mass[1] ? std::sqrt(dot(r, r)) : 0;
        o.omega =
            o.separation ? crossZ(r, displacement(o.velocity[1], o.velocity[0])) / dot(r, r) : 0;
    }

    // Project the leaf acceleration onto the line of centers. Interpolate on
    // the local level, locating neighboring centers in the actual leaf layout.
    bool saddle(Orbit& o, OrbitMesh const& mesh, Field const& field, bool allowPointMass) {
        o.pointMassL1 = false;
        o.l1Density = 0;
        if (!(o.separation > 0))
            return false;
        int const level = mesh.maxLevel();
        int const n = mesh.baseWidth() * amr::refinementPower(level);
        Vec const r = displacement(o.center[1], o.center[0]);
        auto const origin = axis(o);
        auto const locate = [&](Vec const& x) {
            std::array<int, 3> j;
            for (int d = 0; d < 3; ++d)
                j[d] = std::clamp(int((x[d] + .5) * n), 0, n - 1);
            return mesh.locateCell(level, j);
        };
        auto const force = [&](double t) {
            auto const x = along(o.center[0], r, t);
            int const local = mesh.region(locate(x).patch).level;
            int const stride = amr::refinementPower(level - local);
            int const width = n / stride;
            std::array<int, 3> lo;
            Vec fraction;
            for (int d = 0; d < 3; ++d) {
                double const u = (x[d] + .5) * width - .5;
                lo[d] = int(std::floor(u));
                fraction[d] = u - lo[d];
            }
            double f = o.omega * o.omega * ((x[0] - origin[0]) * r[0] + (x[1] - origin[1]) * r[1]);
            for (int k = 0; k < 8; ++k) {
                std::array<int, 3> j;
                double weight = 1;
                for (int d = 0; d < 3; ++d) {
                    int const upper = (k >> d) & 1;
                    j[d] = std::clamp((lo[d] + upper) * stride + stride / 2, 0, n - 1);
                    weight *= upper ? fraction[d] : 1 - fraction[d];
                }
                auto const [p, i] = mesh.locateCell(level, j);
                f += weight * dot(r, field.acceleration(p, i));
            }
            return f;
        };
        double left = .2, right = .8;
        if (!(force(left) < 0 && force(right) > 0)) {
            if (!allowPointMass)
                return false;
            // Explicit coarse-regression fallback. Circular Roche potential
            // in units of separation and total mass, t measured from primary.
            o.pointMassL1 = true;
            left = 0;
            right = 1;
        }
        double const q = o.mass[1] / (o.mass[0] + o.mass[1]);
        for (int iteration = 0; iteration < 24; ++iteration) {
            double const t = .5 * (left + right);
            double const f =
                o.pointMassL1 ? (q - 1) / (t * t) + q / ((1 - t) * (1 - t)) + t - q : force(t);
            (f < 0 ? left : right) = t;
        }
        o.l1 = along(o.center[0], r, .5 * (left + right));
        auto const [p, i] = locate(o.l1);
        o.l1Density = mesh.state(p)[3][0][i] * getOptions().hydro.densityUnit;
        return true;
    }

    void drive(Orbit& o, OrbitMesh& mesh, Field const& field,
        binary_components::Partition const& owner, double dt, double shrinkCmS) {
        // A circular orbit has J_orb ∝ sqrt(a). Target its finite change
        // at da/dt = -shrinkCmS without constraining radial flow or stellar spin.
        double const da = -shrinkCmS * dt / getOptions().hydro.velocityUnit;
        double const q = da / o.separation;
        if (!(q > -1))
            throw std::runtime_error("DWD driving step exceeds the binary separation");
        double const factor = q / (1 + std::sqrt(1 + q));
        Vec const r = displacement(o.center[1], o.center[0]);
        Vec const v = displacement(o.velocity[1], o.velocity[0]);
        Vec const transverse = along(v, r, -dot(v, r) / dot(r, r));
        double const total = o.mass[0] + o.mass[1];
        std::array<Vec, 2> const dv{along({}, transverse, -factor * o.mass[1] / total),
            along({}, transverse, factor * o.mass[0] / total)};
        eachStar(mesh, field, owner, -1,
            [&](int s, Vec const&, auto& u, std::size_t, std::size_t i, double, double) {
                // A Galilean boost on all coefficients leaves local internal
                // energy unchanged, including in nonconstant DG cells.
                for (std::size_t m = 0; m < u[3].size(); ++m) {
                    double work = 0;
                    for (int d = 0; d < 3; ++d) {
                        double const dp = u[3][m][i] * dv[s][d];
                        work += dv[s][d] * (u[d][m][i] + .5 * dp);
                        u[d][m][i] += dp;
                    }
                    u[4][m][i] += work;
                }
            });
        // The same partition moments exactly integrate both source terms.
        for (int s = 0; s < 2; ++s) {
            o.work += o.mass[s] * dot(dv[s], along(o.velocity[s], dv[s], .5));
            o.torque += o.mass[s] * crossZ(o.center[s], dv[s]);
            o.velocity[s] = along(o.velocity[s], dv[s], 1);
        }
        o.omega *= 1 + factor;
    }

}    // namespace

Orbit initialOrbit(scf::Model const& model) {
    Orbit o;
    o.omega = model.omega;
    for (int s = 0; s < 2; ++s) {
        o.mass[s] = model.star[s].mass;
        o.center[s][0] = model.star[s].center;
        o.velocity[s][1] = o.omega * (o.center[s][0] - model.axis);
    }
    o.separation = o.center[1][0] - o.center[0][0];
    o.l1[0] = model.l1.x;
    o.l1Valid = true;
    if (!(o.mass[0] > 0 && o.mass[1] > 0 && o.separation > 0))
        throw std::invalid_argument("DWD orbit requires two separated stars");
    return o;
}

void updateOrbit(Orbit& o, OrbitMesh& mesh, Field const& field, double time, double dt,
    double cutoff, bool allowPointMass, double shrinkCmS) {
    auto const owner = o.mass[0] && o.mass[1] ? partition(o, dt) : binary_components::Partition{};
    measure(o, mesh, field, owner);
    o.l1Valid = saddle(o, mesh, field, allowPointMass);
    if (!o.driving)
        return;
    if (!o.l1Valid)
        throw std::runtime_error("DWD lost the inner saddle during active inspiral");
    if (shrinkCmS == 0 || o.l1Density >= cutoff) {
        o.driving = false;
        o.switchTime = time;
    } else if (dt > 0) {
        drive(o, mesh, field, owner, dt, shrinkCmS);
    }
}

}    // namespace dwd
