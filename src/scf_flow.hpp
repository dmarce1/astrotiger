#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "scf.hpp"
#include "scf_spin.hpp"

namespace scf {

// The spin law lives on circulation surfaces, which are cylinders in the
// axisymmetric limit. Interpolate circulation linearly in squared radius t.
// Then the angular velocity is a+b/t and its centrifugal integral is analytic.
class Flow {
    struct Ring {
        double t = 0, j = 0, integral = 0, delta = 0, offset = 0;
    };
    std::vector<Ring> ring;
    double spacing;
    using V = std::array<double, 3>;
    struct Segment {
        double a, b;
        double rate(double t) const {
            return t > 0 ? a + b / t : a;
        }
        double work(double lo, double hi) const {
            double const d = hi - lo;
            if (!b)
                return .5 * a * a * d;
            return .5 * (a * a * d + 2 * a * b * std::log1p(d / lo) + b * b * d / (hi * lo));
        }
    };

    Segment segment(std::size_t k) const {
        auto const& l = ring[k];
        if (k + 1 == ring.size())
            return {0, l.j};
        auto const& r = ring[k + 1];
        double const a = (r.j - l.j) / (r.t - l.t);
        return {a, l.j - l.t * a};
    }

    std::size_t bin(double t) const {
        if (!(t < ring.back().t))
            return ring.size() - 1;
        return std::size_t(std::sqrt(t) / spacing);
    }

    double rate(double t) const {
        return segment(bin(t)).rate(t);
    }

    // Clebsch coordinates t = D x^2 + y^2/D, beta = atan2(y/D,x).
    // alpha(t) grad beta = (alpha/t)(-y,x,0). The irrotational part
    // is solved weakly against all odd-y, even-z potentials to degree 4.
    static constexpr std::size_t modes = 8;
    using Coeff = std::array<double, modes>;
    using Basis = std::array<V, modes>;
    double D = 1, radius = 1;
    Coeff psi{};

    double labelRadius(double x, double y) const {
        return D * x * x + y * y / D;
    }
    Basis basis(double x, double y, double z) const {
        x /= radius;
        y /= radius;
        z /= radius;
        return {V{0, 1, 0}, V{y, x, 0}, V{2 * x * y, x * x, 0}, V{0, 3 * y * y, 0},
            V{0, z * z, 2 * y * z}, V{3 * x * x * y, x * x * x, 0}, V{y * y * y, 3 * x * y * y, 0},
            V{y * z * z, x * z * z, 2 * x * y * z}};
    }
    static double dot(V a, V b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    V velocityLocal(double x, double y, double z, double orbit) const {
        double const w = rate(labelRadius(x, y)) - orbit;
        V u{-w * y, w * x, 0};
        if (orbit) {
            auto const g = basis(x, y, z);
            for (std::size_t i = 0; i < modes; ++i)
                for (int d = 0; d < 3; ++d)
                    u[d] += psi[i] * g[i][d];
        }
        return u;
    }

    template <class Cells>
    void project(Cells cells, double orbit) {
        std::array<Coeff, modes> matrix{};
        Coeff rhs{};
        cells([&](double x, double y, double z, double dm) {
            auto const g = basis(x, y, z);
            double const w = rate(labelRadius(x, y)) - orbit;
            for (std::size_t i = 0; i < modes; ++i) {
                rhs[i] += dm * w * (y * g[i][0] - x * g[i][1]);
                for (std::size_t j = 0; j <= i; ++j)
                    matrix[i][j] += dm * dot(g[i], g[j]);
            }
        });
        // Cholesky of the mass-weighted potential gradient Gram matrix.
        for (std::size_t i = 0; i < modes; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                double sum = matrix[i][j];
                for (std::size_t k = 0; k < j; ++k)
                    sum -= matrix[i][k] * matrix[j][k];
                if (i == j) {
                    if (!(sum > 1.e-14 * matrix[0][0]))
                        throw std::runtime_error("Unresolved SCF velocity potential");
                    matrix[i][i] = std::sqrt(sum);
                } else
                    matrix[i][j] = sum / matrix[j][j];
            }
            for (std::size_t j = 0; j < i; ++j)
                rhs[i] -= matrix[i][j] * rhs[j];
            rhs[i] /= matrix[i][i];
        }
        for (std::size_t i = modes; i-- > 0;) {
            for (std::size_t j = i + 1; j < modes; ++j)
                rhs[i] -= matrix[j][i] * psi[j];
            psi[i] = rhs[i] / matrix[i][i];
        }
    }

    // B'(alpha)=alpha/t-orbit+delta. Project the residual of the vector
    // Euler equation on the radial direction of each deformed annulus.
    // Remaining horizontal force is 2 alpha'(t) (B' D x-u_y, B' y/D+u_x).
    template <class Cells>
    double bernoulli(Cells cells, double orbit) {
        std::vector<double> weight(ring.size());
        cells([&](double x, double y, double z, double dm) {
            double const t = labelRadius(x, y);
            auto const i = bin(t);
            auto const u = velocityLocal(x, y, z, orbit);
            double const r2 = D * x * D * x + y * y / (D * D);
            ring[i].delta += dm * (D * x * u[1] - y / D * u[0] - r2 * (rate(t) - orbit));
            weight[i] += dm * r2;
        });
        for (std::size_t i = 0; i < ring.size(); ++i) {
            if (weight[i])
                ring[i].delta /= weight[i];
            if (i + 1 < ring.size())
                ring[i + 1].offset = ring[i].offset + ring[i].delta * (ring[i + 1].j - ring[i].j);
        }
        // The quadrupole of the remaining force determines the stretch.
        double residual = 0, norm = 0, error = 0, total = 0;
        cells([&](double x, double y, double z, double dm) {
            double const t = labelRadius(x, y);
            auto const i = bin(t);
            auto const u = velocityLocal(x, y, z, orbit);
            auto const law = segment(i);
            double const b = law.rate(t) - orbit + ring[i].delta;
            double const ex = b * D * x - u[1], ey = b * y / D + u[0];
            double const wt = dm * law.a * law.a;
            residual += wt * b * (D * x * ex - y / D * ey);
            norm += wt * b * b * (D * D * x * x + y * y / (D * D));
            error += 4 * wt * (ex * ex + ey * ey);
            total += dm;
        });
        forceError = std::sqrt(error / total);
        return norm > 0 ? residual / norm : 0.;
    }

public:
    double origin;
    double forceError = 0;
    double stretchError = 0;

    Flow(double center, double h)
      : spacing(h)
      , origin(center) {}

    // Each visit supplies local Cartesian coordinates and mass in the
    // independent quadrant. Include vacuum columns in the area weights.
    template <class Visit>
    void update(detail::SpinLaw const& law, double jUnit, int n, Visit visit) {
        struct Column {
            double weight = 0, mass = 0;
        };
        std::vector<Column> column(2 * n + 2);
        double total = 0;
        visit([&](double x, double y, double dm) {
            double const r = std::sqrt(labelRadius(x, y)) / spacing;
            double const u = std::max(0., r - .5);
            int const i = int(u);
            double const f = u - i;
            column[i].weight += 1 - f;
            column[i].mass += (1 - f) * dm;
            column[i + 1].weight += f;
            column[i + 1].mass += f * dm;
            total += dm;
        });
        // Estimate the column density at annulus midpoints and integrate
        // it with the exact annulus area. This removes Cartesian shell noise
        // at small radii without sorting the 3-D cells.
        double cumulative = 0;
        ring.clear();
        ring.push_back({});
        for (std::size_t i = 0; i < column.size(); ++i) {
            auto const& c = column[i];
            if (c.weight)
                cumulative += (2 * i + 1) * c.mass / c.weight;
            double const r = (i + 1) * spacing;
            ring.push_back({r * r, cumulative, 0});
        }
        while (ring.size() > 2 && ring.back().j == ring[ring.size() - 2].j)
            ring.pop_back();
        if (!(cumulative > 0))
            throw std::runtime_error("Unresolved MESA rotation profile");
        for (auto& r : ring)
            r.j = law.at(r.j / cumulative) * jUnit;
        // Normalize the first moment on the actual SCF mass quadrature.
        double sum = 0;
        visit([&](double x, double y, double dm) {
            if (!dm)
                return;
            double const t = labelRadius(x, y);
            sum += dm * t * rate(t);
        });
        if (!sum)
            throw std::runtime_error("Unresolved MESA angular momentum");
        double const normalize = law.mean * jUnit * total / sum;
        if (!(normalize > 0 && std::isfinite(normalize)))
            throw std::runtime_error("Unresolved MESA angular momentum");
        for (auto& r : ring)
            r.j *= normalize;
        for (std::size_t i = 1; i < ring.size(); ++i) {
            auto const& a = ring[i - 1];
            auto& b = ring[i];
            b.integral = a.integral + segment(i - 1).work(a.t, b.t);
        }
    }

    template <class Visit, class Cells>
    void detached(detail::SpinLaw const& law, double jUnit, int n, Visit visit, Cells cells,
        double orbit, double length, Flow const* previous) {
        radius = length;
        double lnD = previous ? std::log(previous->D) : 0;
        double last = 0, old = 0;
        for (int it = 0; it < 12; ++it) {
            D = std::exp(lnD);
            update(law, jUnit, n, visit);
            project(cells, orbit);
            double const change = bernoulli(cells, orbit);
            stretchError = std::abs(change);
            if (stretchError < 1.e-9 || it == 11)
                return;
            double const slope = it && lnD != old ? (change - last) / (lnD - old) : 1.;
            last = change;
            old = lnD;
            double const d = change / (slope > .1 ? slope : 1.);
            lnD = std::clamp(lnD - std::clamp(d, -.08, .08), -.4, .4);
        }
    }

    V relative(double x, double y, double z, double orbit) const {
        return velocityLocal(x - origin, y, z, orbit);
    }

    double correction(double x, double y, double z, double orbit) const {
        x -= origin;
        double const t = labelRadius(x, y);
        auto const i = bin(t);
        auto const& r = ring[i];
        auto const law = segment(i);
        double const work = r.integral + law.work(r.t, t);
        if (!orbit)
            return work;
        auto const u = velocityLocal(x, y, z, orbit);
        double const w = law.rate(t);
        return work + .5 * t * w * (w - 2 * orbit) + r.offset + r.delta * law.a * (t - r.t) -
            .5 * dot(u, u);
    }
};

}    // namespace scf
