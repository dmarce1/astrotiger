// Three-dimensional initial data and analytic references for the FV driver.
// The parent profile supplies all z-invariant data, including the planar tubes.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include "hydro_problems.hpp"
#include "literature_hydro.hpp"

namespace problems::literature_hydro {

// Exact volume of the intersection of the unit cube and X+Y+Z < cut.
// Reflect about the midpoint to avoid differencing nearly equal large volumes.
inline double tetrahedronFraction(double cut) {
    double const x = std::clamp(std::min(cut, 3 - cut), 0., 1.5);
    double const a = std::max(0., x - 1);
    double const f = (x * x * x - 3 * a * a * a) / 6;
    return cut < 1.5 ? f : 1 - f;
}

// Sutherland (2010), Table 19. The cold solution is regularized at the
// upstream pressure used in the planar AstroTiger problem.
template <class State>
State sphericalNoh(double x, double y, double z, double t) {
    x -= 0.5;
    y -= 0.5;
    z -= 0.5;
    double const r = std::sqrt(x * x + y * y + z * z);
    if (r < t / 3) {
        return gas<State>(64, 0, 0, 64. / 3);
    }
    if (r == 0) {
        return gas<State>(1, 0, 0, kNohPressure);
    }
    double const ratio = 1 + t / r;
    return gas<State>(ratio * ratio, -x / r, -y / r, kNohPressure, -z / r);
}

// The other two coordinates vary over the boundary face. The normal
// velocity is everywhere supersonic on the six faces until the shock exits.
template <class State>
State nohFace(Domain const& d, int axis, int side, int line, int plane, double t) {
    State result{};
    double const q = d.dx / (2 * std::numbers::sqrt3);
    for (double da : {-q, q}) {
        for (double db : {-q, q}) {
            double const normal = side < 0 ? 0 : 1;
            double const a = (line + 0.5) * d.dx + da;
            double const b = (plane + 0.5) * d.dx + db;
            double const x = axis == 0 ? normal : a;
            double const y = axis == 0 ? a : (axis == 1 ? normal : b);
            double const z = axis == 2 ? normal : b;
            result += 0.25 * sphericalNoh<State>(x, y, z, t).flux(axis);
        }
    }
    return result;
}

template <class Sample>
auto volumeAverage(Domain const& d, int i, int j, int k, Sample const& sample) {
    double const h = d.dx;
    return average(d.x0 + i * h, d.x0 + (i + 1) * h, [&](double x) {
        return average(d.y0 + j * h, d.y0 + (j + 1) * h, [&](double y) {
            return average(k * d.dz, (k + 1) * d.dz, [&](double z) { return sample(x, y, z); });
        });
    });
}

// The transverse basis vectors are (1,0,1)/sqrt(2) and (0,1,0). Scale both
// transverse coordinates equally for a periodic tilted tube in a cubic box.
template <class State>
State tiltedVortex(bool greshoCase, double x, double y, double z, double t) {
    constexpr double root = std::numbers::sqrt2;
    double const length = greshoCase ? 1 : 10;
    double const drift = greshoCase ? 0 : t;
    double const X = std::remainder(x + z - length - drift, length);
    double const Y = root * std::remainder(y - 0.5 * length - drift, length);
    if (greshoCase) {
        return greshoProfile({X + 0.5, Y + 0.5}, [](double rho, double u, double v, double p) {
            return gas<State>(rho, u / root, v, p, u / root);
        });
    }
    double const w = 5 / (2 * pi) * std::exp(0.5 * (1 - X * X - Y * Y));
    double const temp = 1 - State::kGammaMinusOne * w * w / (2 * State::kGamma);
    double const rho = std::pow(temp, State::kInverseGammaMinusOne);
    double const u = 0.5 - Y * w / root;
    return gas<State>(rho, u, 1 + X * w, rho * temp, u);
}

template <class State>
State volumeProfile(Domain const& d, int i, int j, int k, double time = 0) {
    static_assert(State::kFields == 6);
    if (d.name == "noh") {
        return volumeAverage(d, i, j, k, [&](double x, double y, double z) {
            return sphericalNoh<State>(x, y, z, time);
        });
    }
    if (d.name == "gresho" || d.name == "isentropic_vortex") {
        bool const stationary = d.name == "gresho";
        return volumeAverage(d, i, j, k, [&](double x, double y, double z) {
            return tiltedVortex<State>(stationary, x, y, z, time);
        });
    }
    if (d.name == "kelvin_helmholtz") {
        return volumeAverage(d, i, j, k, [](double x, double y, double z) {
            return kelvinHelmholtzProfile({x, y}, [z](double rho, double vx, double vy, double p) {
                return gas<State>(rho, vx, vy * std::cos(2 * pi * z), p);
            });
        });
    }
    if (d.name == "rayleigh_taylor") {
        return volumeAverage(d, i, j, k, [&](double x, double y, double z) {
            auto const base = rayleighTaylor({d.ripples * x, y}, 0.0025 * (1 - std::cos(2 * pi * z)));
            return gas<State>(base.getDensity(), 0, base[1] / base.getDensity(), base.getPressure());
        });
    }
    if (d.acoustic()) {
        double const drift = d.name == "acoustic_standing" ? -1 : 0;
        double const sign = d.name == "acoustic_left" ? -1 : 1;
        return volumeAverage(d, i, j, k, [&](double x, double y, double z) {
            double const s = d.waveCoordinate(x, y, z) - (drift + sign) * time;
            double const delta = 1.e-6 * std::sin(2 * pi * s);
            double const u = (drift + sign * delta) / sqrt3;
            return gas<State>(1 + delta, u, u, 0.6 + delta, u);
        });
    }
    if (d.square()) {
        bool const slow = d.name == "advected_square_slow";
        double const u = slow ? 1 : 142.3, v = slow ? -1 : -31.4;
        double const fraction = squareOverlap(d.x(i), d.dx, u * time) *
            squareOverlap(d.y(j), d.dx, v * time) * squareOverlap(d.z(k), d.dx, time);
        return gas<State>(1 + 3 * fraction, u, v, 2.5, 1);
    }
    if (d.name == "implosion") {
        double const f = tetrahedronFraction(0.5 * d.nx - (i + j + k));
        return f * gas<State>(0.125, 0, 0, 0.14) + (1 - f) * gas<State>(1, 0, 0, 1);
    }
    return profile<State>(d, i, j, time);
}

template <class State>
State cellProfile(Domain const& d, int i, int j, int k, double time = 0) {
    if constexpr (State::kFields == 6) {
        return volumeProfile<State>(d, i, j, k, time);
    } else {
        return profile<State>(d, i, j, time);
    }
}

}    // namespace problems::literature_hydro
