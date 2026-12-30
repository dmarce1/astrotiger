// FV1 optical data on the Cartesian leaves of the fixed 2:1 hierarchy.
// Match opticalRun in src/volume_radiation.cpp, including its reduced clock.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <type_traits>

#include "volume_radiation.hpp"

namespace problems::volume {

template <class U>
struct AmrOptics {
    bool crossing, single, oneBeam;
    Box box;
    Point origin;
    std::array<bool, 3> periodic;

    AmrOptics(std::string_view key, std::string_view mode, int n)
      : crossing(key == "crossing_beams")
      , single(key == "single_shadow")
      , oneBeam(mode == "one_beam")
      , box(domain(crossing, n))
      , origin(crossing ? Point{} : Point{-.5, -.3, -.3})
      , periodic{crossing, false, true} {
        if ((!crossing && !single && key != "double_shadow") ||
            (single && std::is_same_v<U, M4>) || (!mode.empty() && !(crossing && oneBeam)))
            throw std::invalid_argument("Unsupported adaptive Cartesian light source or mode");

        double const angle = (crossing ? 45. : single ? 0. : 14.) * std::numbers::pi / 180;
        double const c = std::cos(angle), s = std::sin(angle);
        up = plane::beam<U>(c, s);
        down = plane::beam<U>(crossing ? -c : c, crossing ? s : -s);
    }

    // pos is the global cell index at level, not the index in its block.
    double opacity(Index const &pos, int level) const {
        if (crossing)
            return 0;
        double const scale = level ? .5 : 1.;
        double const x = origin[0] + (pos[0] + .5) * (scale * box.h[0]);
        double const y = origin[1] + (pos[1] + .5) * (scale * box.h[1]);
        double const z = origin[2] + (pos[2] + .5) * (scale * box.h[2]);
        return plane::cloud(x, std::hypot(y, z));
    }

    // Physical faces only. f is the positive-axis flux of the interior
    // state. Return the outward numerical flux, with injection negative.
    U face(Index const &pos, int level, int d, int sign, U const &a, U const &f) const {
        U out{};
        double const c = up[1], s = up[2];
        if (crossing && sign < 0) {
            if constexpr (std::is_same_v<U, M1>)
                out = plane::outgoingY(a, -1);
            // Integrate both top hats over the actual x-z inlet face,
            // including apertures straddling a coarse/fine interface.
            int const n = box.n[0] << level;
            double const x = (pos[0] + .5) / n;
            double const z = (pos[2] + .5) / n;
            double const h = level ? .5 * box.h[0] : box.h[0];
            double const window = plane::aperture(z, h, .5);
            add(out, -s * window * plane::aperture(x, h, .25), up);
            if (!oneBeam)
                add(out, -s * window * plane::aperture(x, h, .75), down);
        } else if (!crossing && d == 0 && sign < 0) {
            add(out, -c, up);
            if (!single)
                add(out, -c, down);
        } else if (!crossing && d == 1) {
            // A single ray is tangential. A ray pair has one incident
            // direction and one escaping direction on each y boundary.
            if (!single) {
                double const escape = std::clamp(.5 * (s * a[0] + sign * a[2]), 0., s * a[0]);
                add(out, -s, sign > 0 ? down : up);
                if constexpr (std::is_same_v<U, M1>) {
                    if (a[0] > 0)
                        add(out, escape / a[0], a);
                } else {
                    add(out, escape, sign > 0 ? up : down);
                }
            }
        } else {
            add(out, sign, f);
        }
        return out;
    }

    // dt is the reduced step. Return the two positive density losses
    // separately, before multiplication by the clock ratio and leaf volume.
    std::array<double, 2> source(U &u, double dt, double chi) const {
        double absorbed = 0;
        if (!crossing) {
            double const before = u[0];
            double const denominator = 1 + dt * chi;
            for (double &value : u)
                value /= denominator;
            absorbed = before - u[0];
        }
        double const underflow = plane::clearUnderflow(u);
        if (!(u[0] >= 0))
            throw std::runtime_error("Negative 3D beam energy");
        plane::align(u, up, down, crossing || single ? 0 : 1);
        return {absorbed, underflow};
    }

private:
    U up, down;

    static Box domain(bool crossing, int n) {
        if (n < 4 || n > 64)
            throw std::invalid_argument("Adaptive Cartesian optics requires width 4-64");
        int const m = (3 * n + 2) / 5;
        return crossing ? Box({n, 4 * n, n}, {1, 4, 1}) : Box({n, m, m}, {1, .6, .6});
    }
};

}    // namespace problems::volume
