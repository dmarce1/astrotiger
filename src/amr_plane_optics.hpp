// FV1 physical faces and local sources from evolvePlane. Each owner uses
// global indices at the leaf level. The driver handles internal faces,
// including periodic x for crossing beams, and sums the two level ledgers.
#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <tuple>

#include "options.hpp"
#include "problems.hpp"
#include "radiation_plane.hpp"

namespace problems::plane {

// Energy densities, before multiplication by that level's cell area.
struct Ledger {
    long double incoming = 0, outgoing = 0, absorbed = 0, underflow = 0;
};

template <class State>
struct Optics {
    bool line, crossing, single, shadow;
    int nx, ny;
    double end;

    explicit Optics(Run const &run) :
        Optics(run.name, run.width, run.finalTime / getOptions().radiation.clightRsla,
            getOptions().run.mode) {}

    // Localities can also construct from the driver's explicit wire values.
    Optics(std::string_view name, int width, double reducedEnd, std::string_view mode) :
        line(name.starts_with("line_source")), crossing(name.starts_with("crossing_beams")),
        single(name.starts_with("single_shadow")), shadow(!line && !crossing), nx(width),
        end(reducedEnd), oneBeam_(mode == "one_beam") {
        if (!(line || crossing || single || name.starts_with("double_shadow")) ||
            (!mode.empty() && !(crossing && oneBeam_)))
            throw std::invalid_argument("Unknown planar radiation problem or mode");
        if (nx <= 0 || nx > 16384)
            throw std::invalid_argument("Invalid planar grid width");
        ny = line ? nx : crossing ? 4 * nx : (3 * nx + 2) / 5;
        dx_ = (line ? 4. : 1.) / nx;
        dy_ = (shadow ? .6 : 4.) / ny;
        double const angle = (crossing ? 45. : single ? 0. : 14.) * std::numbers::pi / 180;
        c_ = std::cos(angle);
        s_ = std::sin(angle);
        up_ = beam<State>(c_, s_);
        down_ = beam<State>(crossing ? -c_ : c_, crossing ? s_ : -s_);
    }

    double dx(int level) const { return level ? .5 * dx_ : dx_; }
    double dy(int level) const { return level ? .5 * dy_ : dy_; }

    double x(int i, int level) const {
        return (i + .5 - (crossing ? 0. : .5 * (nx << level))) * dx(level);
    }

    double y(int j, int level) const {
        return (j + .5 - (crossing ? 0. : .5 * (ny << level))) * dy(level);
    }

    State initial(int i, int j, int level) const {
        State a{};
        if (!line) return a;
        // Each quadrant contributes a quarter of the unit impulse, even
        // if the four leaves touching the origin have unequal areas.
        int const n = nx << level;
        int const lo = (n - 1) / 2, hi = n / 2;
        if (i < lo || i > hi || j < lo || j > hi) return a;
        a[0] = (lo == hi ? 1. : .25) / (dx(level) * dy(level));
        if constexpr (std::tuple_size_v<State> > 4) {
            a[4] = a[7] = a[0] / 3;
            if constexpr (std::tuple_size_v<State> == 25)
                radiation::setIsotropicFourth(a);
        }
        return a;
    }

    // f is the unsigned coordinate flux. Keep the two closed-face adds
    // separate, in the same order as on the native uniform grid.
    void boundary(State &next, State const &u, State const &f, int i, int, int level,
        int axis, int sign, double lambda, Ledger &balance) const {
        if (line) {
            balance.outgoing += .5 * lambda * (u[0] + sign * f[0]);
            return;
        }
        add(next, .5 * lambda, u);
        add(next, .5 * sign * lambda, f);
        if (sign < 0 && (crossing || !axis)) {
            if constexpr (std::tuple_size_v<State> == 4) {
                // The M1 inlet can also lose light (Kanno, Harada & Hanawa
                // 2013, Eqs. 24-29). Both higher-order beams point upward.
                if (crossing) {
                    auto const escape = outgoingY(u, -1);
                    add(next, -lambda, escape);
                    balance.outgoing += lambda * escape[0];
                }
            }
            double const first = crossing ? s_ * aperture(x(i, level), dx(level), .25) : c_;
            double const second = crossing ?
                (oneBeam_ ? 0. : s_ * aperture(x(i, level), dx(level), .75)) :
                (single ? 0. : c_);
            add(next, lambda * first, up_);
            add(next, lambda * second, down_);
            balance.incoming += lambda * (first + second);
        } else if (shadow && axis) {
            // Jiang, Stone & Davis (2014), Sec. 5.8. On the transverse
            // edges only the inward member of the +/-14 degree pair enters.
            if (single) return;
            double const escape = std::clamp(.5 * (s_ * u[0] + sign * u[2]), 0., s_ * u[0]);
            add(next, lambda * s_, sign > 0 ? down_ : up_);
            if constexpr (std::tuple_size_v<State> > 4)
                add(next, -lambda * escape, sign > 0 ? up_ : down_);
            else if (u[0] > 0)
                add(next, -lambda * escape / u[0], u);
            balance.incoming += lambda * s_;
            balance.outgoing += lambda * escape;
        } else {
            add(next, -sign * lambda, f);
            balance.outgoing += sign * lambda * f[0];
        }
    }

    void source(State &next, int i, int j, int level, double dt, Ledger &balance) const {
        if (line) {
            scatter(next, dt);
        } else {
            if (shadow) {
                double const depth = dt * cloud(x(i, level), y(j, level));
                for (double &moment : next) moment /= 1 + depth;
                balance.absorbed += depth * next[0];
            }
            if (!(next[0] >= 0)) throw std::runtime_error("Negative beam energy");
            if (crossing) balance.underflow += clearUnderflow(next);
            if (!single) align(next, up_, down_, crossing ? 0 : 1);
        }
        // A nonrealizable tentative state vetoes the distributed step.
        if (!(std::isfinite(next[0]) &&
                std::hypot(next[1], next[2]) <= (1 + 1e-11) * next[0]))
            throw std::runtime_error("Invalid planar radiation state");
    }

    double reference(int i, int j, int level) const {
        double const px = x(i, level), py = y(j, level);
        if (line) return std::hypot(px, py);
        if (shadow) return cloud(px, py);
        if (py > s_ * end) return 0.;
        return aperture(px - py, dx(level), .25) +
            (oneBeam_ ? 0. : aperture(px + py, dx(level), .75));
    }

  private:
    bool oneBeam_;
    double dx_, dy_, c_, s_;
    State up_, down_;
};

}    // namespace problems::plane
