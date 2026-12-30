// Stationary, circular, quasi-isotropic metric on a surface-fitted mesh.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "ffe.hpp"
#include "rotating_star.hpp"

namespace ffe::gr {

struct Grid {
    int radial, polar, azimuth;    // nodes including both ends, polar centers, periodic points
    double outer;                  // quasi-isotropic coordinate radius
};

// ds^2 = -alpha^2 dt^2 + A^2 (dr^2 + r^2 dtheta^2)
//      + C^2 r^2 sin^2(theta) (dphi + beta^phi dt)^2.
struct Metric {
    double lapse = 1, shiftRate = 0, meridian = 1, azimuth = 1;
};

// One sample per meridional node, reused at every longitude and stage.
// Logical s is the radial index. The physical triad coframe is
// (a ds + tilt*b dtheta, b dtheta, c dphi). beta is the physical shift.
struct Point {
    double r, alpha, beta, a, b, c, tilt;

    double volume() const {
        return a * b * c;
    }

    Vector density(Vector v) const {
        return {b * c * (v.x - tilt * v.y), a * c * v.y, a * b * v.z};
    }

    Vector physical(Vector d) const {
        double const inv = 1 / volume();
        return {inv * (a * d.x + tilt * b * d.y), inv * b * d.y, inv * c * d.z};
    }

    Vector covector(Vector v) const {
        return {a * v.x, b * (v.y + tilt * v.x), c * v.z};
    }

    Vector electric(Fields f) const {
        return {alpha * f.e.x - beta * f.b.y, alpha * f.e.y + beta * f.b.x, alpha * f.e.z};
    }

    Vector magnetic(Fields f) const {
        return {alpha * f.b.x + beta * f.e.y, alpha * f.b.y - beta * f.e.x, alpha * f.b.z};
    }

    double killingEnergy(Fields f) const {
        return alpha * energy(f) - beta * cross(f.e, f.b).z;
    }
};

class Mesh {
    Grid grid_;
    std::vector<Point> metric_;
    double dt_, thetaScale_, phiScale_;
    double equatorShift_, equatorLightRate_;

public:
    // surface(theta) and sample(r,theta) run only at initialization.
    Mesh(Grid grid, auto surface, auto sample)
      : grid_(grid) {
        auto const [nr, nt, np, outer] = grid;
        if (nr < 3 || nt < 6 || np < 6 || np % 2 || !(outer > 0 && std::isfinite(outer)) ||
            std::size_t(nr) * nt > std::vector<Fields>().max_size() / np) {
            throw std::invalid_argument("Invalid 3D FFE grid (need even Nphi)");
        }
        // Centered angular differences fitted to the dipole harmonics
        // sin(2 theta) and exp(i phi). Both remain second-order consistent.
        thetaScale_ = 1 / std::sin(2 * std::numbers::pi / nt);
        phiScale_ = 0.5 / std::sin(2 * std::numbers::pi / np);
        // Even polar counts straddle the equator. Check that limiting
        // latitude separately when the conductor speed is prescribed.
        double const equator = surface(std::numbers::pi / 2);
        if (!(equator > 0 && equator < outer)) {
            throw std::invalid_argument("Outer boundary must enclose the equator");
        }
        Metric const eq = sample(equator, std::numbers::pi / 2);
        equatorShift_ = eq.shiftRate;
        equatorLightRate_ = eq.lapse / (equator * eq.azimuth);
        std::vector<double> radii(nt);
        for (int j = 0; j < nt; ++j) {
            radii[j] = surface(theta(j));
            if (!(radii[j] > 0 && radii[j] < outer)) {
                throw std::invalid_argument("Outer boundary must enclose the entire star");
            }
        }
        metric_.resize(std::size_t(nr) * nt);
        double maxRate = 0;
        for (int j = 0; j < nt; ++j) {
            double const angle = theta(j), sine = std::sin(angle);
            double const dr = (outer - radii[j]) / (nr - 1);
            double const slope =
                thetaScale_ * (radii[std::min(j + 1, nt - 1)] - radii[std::max(j - 1, 0)]);
            for (int i = 0; i < nr; ++i) {
                double const r = i == nr - 1 ? outer : radii[j] + i * dr;
                Metric const m = sample(r, angle);
                double const c = m.azimuth * r * sine;
                double const tilt = slope * (1 - double(i) / (nr - 1)) / r;
                Point const g{
                    r, m.lapse, c * m.shiftRate, dr * m.meridian, r * m.meridian, c, tilt};
                if (!(g.alpha > 0 && g.a > 0 && g.c > 0 && g.volume() > 0 &&
                        std::isfinite(g.volume()) && std::isfinite(g.beta))) {
                    throw std::invalid_argument("Invalid stationary FFE metric");
                }
                metric_[std::size_t(i) * nt + j] = g;
                // Sum the directional coordinate light-speed bounds.
                double const rate =
                    g.alpha * (std::sqrt(1 + tilt * tilt) / g.a + 2 * thetaScale_ / g.b) +
                    2 * phiScale_ * (g.alpha + std::abs(g.beta)) / g.c;
                maxRate = std::max(maxRate, rate);
            }
        }
        dt_ = 0.35 / maxRate;
        if (!(dt_ > 0 && std::isfinite(dt_))) {
            throw std::invalid_argument("Unrepresentable FFE time step");
        }
    }

    bool timelikeEquator(double omega) const {
        return std::abs(omega + equatorShift_) < equatorLightRate_;
    }

    Grid grid() const {
        return grid_;
    }

    Point const &point(int i, int j) const {
        assert(i >= 0 && i < grid_.radial && j >= 0 && j < grid_.polar);
        return metric_[std::size_t(i) * grid_.polar + j];
    }

    double theta(int j) const {
        return (j + 0.5) * (std::numbers::pi / grid_.polar);
    }

    double phi(int k) const {
        return k * (2 * std::numbers::pi / grid_.azimuth);
    }

    double solidAngleStep() const {
        return 2 * std::numbers::pi * std::numbers::pi / grid_.polar / grid_.azimuth;
    }

    double maxStep() const {
        return dt_;
    }

    double polarScale() const {
        return thetaScale_;
    }

    double azimuthScale() const {
        return phiScale_;
    }
};

// On y=0 the x and y basis vectors are respectively meridional and
// azimuthal. The conformal factor must be undone before taking lengths.
inline Metric stellarMetric(tov::RotatingStar const &star, double r, double theta) {
    double const x = r * std::sin(theta);
    auto const u = star.sample({x, 0, r * std::cos(theta)}).geometry;
    double const scale = std::exp(-u[fo_ccz4::logPhi]);
    return {std::exp(u[fo_ccz4::logAlpha]), u[fo_ccz4::beta + 1] / x,
        scale * std::sqrt(u[fo_ccz4::metric(0, 0)]), scale * std::sqrt(u[fo_ccz4::metric(1, 1)])};
}

inline Mesh rotatingMesh(Grid grid, tov::RotatingStar const &star) {
    double const equator = star.equilibrium().equator;
    if (!(grid.outer > equator)) {
        throw std::invalid_argument("Outer radius must exceed the stellar equator");
    }
    auto surface = [&](double theta) {
        // RotatingStar::sample clips the disconnected centrifugal branch.
        // Bracket the first vacuum point along each ray of the actual model.
        double const s = std::sin(theta), c = std::cos(theta);
        double lo = 0, hi = equator;
        for (int iteration = 0; iteration < 46; ++iteration) {
            double const r = 0.5 * (lo + hi);
            if (star.sample({r * s, 0, r * c}).rho > 0) {
                lo = r;
            } else {
                hi = r;
            }
        }
        return hi;
    };
    return Mesh(
        grid, surface, [&](double r, double theta) { return stellarMetric(star, r, theta); });
}

inline Mesh flatMesh(Grid grid, double radius) {
    return Mesh(grid, [=](double) { return radius; }, [](double, double) { return Metric{}; });
}

}    // namespace ffe::gr
