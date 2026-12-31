// Local current exchange between a GR exterior and an outward-oriented tube.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ffe_gr.hpp"
#include "polar_cap_gap.hpp"

namespace ffe::gr::gap {

namespace kinetic = radiation::gap;
inline constexpr double fourPi = 4 * std::numbers::pi;

struct Units {
    double lengthCm, fieldGauss;

    double seconds() const {
        return lengthCm / kinetic::c;
    }
    double energyErg() const {
        return fieldGauss * fieldGauss * lengthCm * lengthCm * lengthCm / fourPi;
    }
    double density() const {
        return fieldGauss / (fourPi * lengthCm);
    }
    double current(double area) const {
        return area * kinetic::c * density();
    }

    void validate() const {
        if (!(lengthCm > 0 && fieldGauss > 0 && energyErg() > 0 && std::isfinite(energyErg()))) {
            throw std::invalid_argument("Invalid gap units");
        }
    }
};

struct Cell {
    int i, j, k;
};

struct Drive {
    double seconds{}, properSeconds{}, requiredCurrent{}, corotation{}, magnetic{};
    double area{}, length{}, parallel{}, curvatureRadius{};
};

// Signed statC and mean statC per coordinate second, redshifted statV,
// integrated redshifted erg except pair count and exteriorWork (code units).
struct Return {
    double charge{}, current{}, voltage{}, supplied{}, returned{}, escaped{};
    double photonsIn{}, photonsOut{}, pairs{}, work{}, driver{}, storage{};
    double heat{}, suppliedCharge{}, returnedCharge{}, escapedCharge{};
    double exteriorWork{}, fieldChange{};
};

struct Axis {
    Vector s;              // Outward unit tangent, including at a south pole
    double signedField;    // B.s

    static Axis from(Point const &g, Vector b) {
        double const normal = b.x - g.tilt * b.y;
        double const field = std::copysign(std::sqrt(dot(b, b)), normal);
        if (!(std::abs(normal) > 0 && std::abs(field) > 0)) {
            throw std::domain_error("Gap requires a pole-crossing field");
        }
        Vector const s = (1 / field) * b;
        if (std::abs(g.beta * s.z) > 1.e-12 * g.alpha) {
            throw std::domain_error("Longitudinal shift outside static tube model");
        }
        return {s, field};
    }

    // d(E.s)/dt in the absence of parallel current, including the
    // rotation of the basis ds/dt = -curl(E)_perp / (B.s).
    double demand(Fields f, Vector curlE, Vector curlH) const {
        Vector const perpendicular = f.e - dot(f.e, s) * s;
        return dot(s, curlH) - dot(perpendicular, curlE) / signedField;
    }
};

// Discrete divergence of the corotation field on the same mesh used for
// Maxwell. Its azimuthal contravariant component vanishes identically.
inline double corotation(Magnetosphere const &m, Cell cell, double omega) {
    auto const &mesh = m.mesh();
    auto const [i, j, k] = cell;
    auto const grid = mesh.grid();
    auto const density = [&](int r, int t, int p) {
        auto const &g = mesh.point(r, t);
        double const speed = (omega * g.c + g.beta) / g.alpha;
        auto const b = m.fields(r, t, p).b;
        return g.density({speed * b.y, -speed * b.x, 0});
    };
    int const across = (k + grid.azimuth / 2) % grid.azimuth;
    auto const low = j == 0 ? density(i, j, across) : density(i, j - 1, k);
    auto const high = j + 1 == grid.polar ? density(i, j, across) : density(i, j + 1, k);
    return (.5 * (density(i + 1, j, k).x - density(i - 1, j, k).x) +
               mesh.polarScale() * (high.y - low.y)) /
        mesh.point(i, j).volume();
}

// One user-identified open flux element per full interior radial zone.
// Freeze geometry and Gauss background over the local experiment.
struct Site {
    Cell cell;
    Units units;
    Drive initial;
    double lapse;
    std::size_t index;
    Magnetosphere const *owner;

    Site(Magnetosphere const &m, Cell where, Units scale, double omega, double curvatureRadius)
      : cell(where)
      , units(scale)
      , owner(&m) {
        scale.validate();
        auto const &mesh = m.mesh();
        auto const grid = mesh.grid();
        auto const [i, j, k] = where;
        if (!(i > 0 && i < grid.radial - 1 && j >= 0 && j < grid.polar && k >= 0 &&
                k < grid.azimuth && curvatureRadius > 0 && std::isfinite(omega))) {
            throw std::invalid_argument("Invalid gap site or curvature");
        }
        index = (std::size_t(i) * grid.polar + j) * grid.azimuth + k;
        auto const &g = mesh.point(i, j);
        Fields const f = m.fields(i, j, k);
        auto const [s, field] = Axis::from(g, f.b);
        double const length = g.a / (s.x - g.tilt * s.y);
        double const area = mesh.solidAngleStep() * g.volume() / length;
        lapse = g.alpha;
        initial.length = length * scale.lengthCm;
        initial.area = area * scale.lengthCm * scale.lengthCm;
        initial.magnetic = field * scale.fieldGauss;
        initial.parallel = dot(f.e, s) * scale.fieldGauss;
        initial.curvatureRadius = curvatureRadius;
        initial.corotation = corotation(m, where, omega) * scale.density();
        if (!(std::abs(omega * g.c + g.beta) < lapse && initial.area > 0 &&
                std::isfinite(initial.area * initial.length))) {
            throw std::invalid_argument("Invalid local corotation or tube volume");
        }
    }

    Drive sample(double dt, Fields f, Axis axis, Vector ce, Vector ch) const {
        Drive d = initial;
        d.seconds = dt * units.seconds();
        d.properSeconds = lapse * d.seconds;
        d.magnetic = axis.signedField * units.fieldGauss;
        d.parallel = dot(f.e, axis.s) * units.fieldGauss;
        d.requiredCurrent = units.current(d.area) * axis.demand(f, ce, ch);
        return d;
    }

    double resolved(double field) const {
        return lapse * initial.area * initial.length * field * field / (2 * fourPi);
    }
};

inline double surfaceField(Drive const &d, std::vector<kinetic::Particle> const &p) {
    // Integral of the CIC Gauss solution. Choose its free constant
    // so the link mean initially equals the resolved parallel field.
    double offset = .5 * d.corotation * d.length;
    for (auto const &a : p) {
        offset -= kinetic::e * static_cast<int>(a.sign) * a.weight * (1 - a.s / d.length) / d.area;
    }
    return d.parallel + fourPi * offset;
}

class Tube {
    kinetic::Tube tube_;
    std::size_t links_;
    unsigned steps_;
    double energy_;
    double supplied_{}, suppliedCharge_{};

    static kinetic::Tube make(Site const &site, std::size_t links, std::vector<kinetic::Particle> p) {
        auto const &d = site.initial;
        if (!links) {
            throw std::invalid_argument("Zero gap links");
        }
        auto mesh = kinetic::Geometry::uniform(links, d.length / links, d.area, d.corotation);
        std::ranges::fill(mesh.lapse, site.lapse);
        return {std::move(mesh), surfaceField(d, p), std::move(p)};
    }

public:
    Tube(Site const &site, std::size_t links, unsigned substeps,
        std::vector<kinetic::Particle> initial = {})
      : tube_(make(site, links, std::move(initial)))
      , links_(links)
      , steps_(substeps)
      , energy_(tube_.fieldEnergy() + tube_.inventory().energy) {
        if (!steps_) {
            throw std::invalid_argument("Zero gap substeps");
        }
    }

    double maxStep(Site const &site) const {
        return steps_ * (site.initial.length / links_) / (kinetic::c * site.lapse) /
            site.units.seconds();
    }

    void supply(kinetic::Sign sign, double weight, kinetic::Momentum p) {
        supplied_ += tube_.supply(sign, weight, p);
        suppliedCharge_ += kinetic::e * static_cast<int>(sign) * weight;
    }

    kinetic::Tube const &state() const {
        return tube_;
    }

    Return advance(Drive const &d) {
        Return out{};
        double const alpha = d.properSeconds / d.seconds;
        double const dt = d.seconds / steps_;
        for (unsigned n = 0; n < steps_; ++n) {
            auto const x = tube_.advance(dt, d.requiredCurrent);
            auto const q = tube_.transported();
            for (std::size_t link = 1; link <= links_; ++link) {
                out.current += q[link];
            }
            out.driver += x.driver;
            out.work += x.work;
            out.returned += x.returned.energy;
            out.escaped += x.escaped.energy;
            out.returnedCharge += x.returned.charge();
            out.escapedCharge += x.escaped.charge();
            out.heat += x.returned.energy -
                alpha * kinetic::rest * (x.returned.electrons + x.returned.positrons);
        }
        out.current /= links_ * d.seconds;
        out.voltage = tube_.voltage();
        auto const after = tube_.inventory();
        out.charge = after.charge();
        out.supplied = std::exchange(supplied_, 0.);
        out.suppliedCharge = std::exchange(suppliedCharge_, 0.);
        double const energy = tube_.fieldEnergy() + after.energy;
        out.storage = energy - std::exchange(energy_, energy);
        return out;    // The volume policy subtracts the resolved field change once.
    }
};

}    // namespace ffe::gr::gap
