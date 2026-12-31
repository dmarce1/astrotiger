// One-pass observer for a rigidly rotating emission pattern in flat spacetime.
#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "physical_constants.hpp"

namespace pulsar::observer {

constexpr double tau = 2 * std::numbers::pi;
constexpr double c = PhysicalConstants::speedOfLight<double>();

struct Vec {
    double x, y, z;

    Vec operator*(double a) const { return {a * x, a * y, a * z}; }
    Vec operator+(Vec b) const { return {x + b.x, y + b.y, z + b.z}; }
    Vec operator-(Vec b) const { return {x - b.x, y - b.y, z - b.z}; }
};

inline double dot(Vec a, Vec b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

inline Vec cross(Vec a, Vec b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

struct Stokes {
    double i, q, u, v;
    bool unknown = false;

    void add(Stokes const &s, double fraction = 1) {
        i += fraction * s.i;
        q += fraction * s.q;
        u += fraction * s.u;
        v += fraction * s.v;
        unknown |= s.unknown;
    }
};

struct Packet {
    Vec r, n, axis;   // event in lab cm, photon direction, positive-Q basis
    double phase, hz, width;
    Stokes energy;
    bool corotating;
};

// Boost a photon four-vector and its transverse polarization four-vector.
// Remove the time component of the latter with a null gauge shift.
inline void boost(Packet &p, Vec beta) {
    double const b2 = dot(beta, beta);
    if (!(b2 < 1)) {
        throw std::domain_error("Corotation at or outside the light cylinder");
    }
    double const g = 1 / std::sqrt(1 - b2);
    double const d = g * (1 + dot(beta, p.n));
    Vec const k = p.n + beta * (g * (1 + d) / (g + 1));
    if (!p.energy.unknown) {
        p.axis = p.axis - (p.n + beta * (g / (g + 1))) * (g * dot(beta, p.axis) / d);
    }
    p.n = k * (1 / d);
    p.hz *= d;
    p.width *= d;
    p.energy.i *= d;
    p.energy.q *= d;
    p.energy.u *= d;
    p.energy.v *= d;
    p.corotating = false;
    assert(std::abs(dot(p.n, p.n) - 1) < 1.e-7);
}

// North along projected spin, second axis n x north. At either pole
// assign azimuth zero and use +x as the declared reference meridian.
inline void toSky(Packet &p, double rho) {
    Vec const east = rho == 0 ? Vec{0, std::copysign(1., p.n.z), 0}
                              : Vec{p.n.y / rho, -p.n.x / rho, 0};
    double const a = dot(p.axis, cross(east, p.n));
    double const b = dot(p.axis, east);
    double const cs = a * a - b * b, sn = 2 * a * b;
    double const q = p.energy.q;
    p.energy.q = cs * q - sn * p.energy.u;
    p.energy.u = sn * q + cs * p.energy.u;
}

inline double wrap(double x) {
    return x - std::floor(x);
}

struct Geometry {
    double period, exposure, distance, radius, inclination;
    int angles, phases, bands;
    double low, high;
};

struct Budget {
    double input = 0, lab = 0, blocked = 0, sky = 0, selected = 0;
    double below = 0, band = 0, above = 0;
};

class Projection {
    static int index(double unit, int count) {
        return std::clamp(static_cast<int>(unit * count), 0, count - 1);
    }

    void addBand(int phase, int j, Stokes const &s, double f) {
        spectra[phase * grid.bands + j].add(s, f);
        budget.band += f * s.i;
    }

    void spectrum(int phase, Packet const &p) {
        auto const &s = p.energy;
        auto const bin = [&](double hz) {
            return int(std::upper_bound(edges.begin(), edges.end(), hz) - edges.begin()) - 1;
        };
        double const lo = p.hz - .5 * p.width, hi = p.hz + .5 * p.width;
        if (hi == lo) {
            int const j = bin(p.hz);
            if (j < 0) {
                budget.below += s.i;
            } else if (j == grid.bands) {
                budget.above += s.i;
            } else {
                addBand(phase, j, s, 1);
            }
            return;
        }
        // Conservatively redistribute a finite top-hat band in linear Hz.
        double const span = hi - lo;
        budget.below += s.i * (std::clamp(grid.low, lo, hi) - lo) / span;
        budget.above += s.i * (hi - std::clamp(grid.high, lo, hi)) / span;
        for (int j = std::max(0, bin(lo)); j < grid.bands && edges[j] < hi; ++j) {
            double const overlap = std::min(edges[j + 1], hi) - std::max(edges[j], lo);
            addBand(phase, j, s, overlap / span);
        }
    }

public:
    Geometry const grid;
    int const view;
    std::vector<double> edges;
    std::vector<Stokes> sky, spectra;
    Budget budget;

    explicit Projection(Geometry g)
      : grid(g), view(index(.5 * (1 + std::cos(g.inclination * tau / 360)), g.angles)),
        edges(g.bands + 1), sky(g.angles * g.phases), spectra(g.phases * g.bands) {
        edges.front() = g.low;
        edges.back() = g.high;
        for (int j = 1; j < g.bands; ++j) {
            edges[j] = std::exp(std::lerp(std::log(g.low), std::log(g.high), double(j) / g.bands));
        }
        for (int j = 0; j < g.bands; ++j) {
            if (!(edges[j] < edges[j + 1])) {
                throw std::invalid_argument("Indistinguishable spectral edges");
            }
        }
    }

    void observe(Packet p) {
        budget.input += p.energy.i;
        double const wavelength = c * grid.period;
        if (p.corotating) {
            boost(p, Vec{-p.r.y, p.r.x, 0} * (tau / wavelength));
        }
        budget.lab += p.energy.i;
        double const along = dot(p.r, p.n);
        if (along < 0) {
            Vec const impact = cross(p.r, p.n);
            if (dot(impact, impact) <= grid.radius * grid.radius) {
                budget.blocked += p.energy.i;
                return;
            }
        }
        double const rho = std::sqrt(p.n.x * p.n.x + p.n.y * p.n.y);
        double const az = rho == 0 ? 0 : std::atan2(p.n.y, p.n.x);
        int const phase = index(wrap(p.phase - az / tau - along / wavelength), grid.phases);
        int const angle = index(.5 * (1 + p.n.z), grid.angles);
        if (!p.energy.unknown) {
            toSky(p, rho);
        }
        budget.sky += p.energy.i;
        sky[angle * grid.phases + phase].add(p.energy);
        if (angle == view) {
            budget.selected += p.energy.i;
            spectrum(phase, p);
        }
    }

    double solidAngle() const { return 2 * tau / grid.angles; }
    double fluxFactor() const {
        return grid.phases / (solidAngle() * grid.exposure * grid.distance * grid.distance);
    }
};

}    // namespace pulsar::observer
