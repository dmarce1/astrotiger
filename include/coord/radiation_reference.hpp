// Gray M1 transport on static charts. All three angular components are Cartesian.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "coord/modal.hpp"
#include "dg/dg_declarations.hpp"
#include "m2_closure.hpp"
#include "radiation_state.hpp"

namespace coord::radiation {

// Raw volume moments and their time-integrated changes in the order (E, F/c).
// Use the accepted RK weights and the physical measure exactly once.
struct Budget {
    using Amount = std::array<long double, 4>;
    Amount initial{}, final{}, boundary{}, source{}, floor{}, remap{};

    void accept(std::array<double, 4> const &out, std::array<double, 4> const &in) {
        for (int f = 0; f < 4; ++f) {
            boundary[f] += out[f];
            source[f] += in[f];
        }
    }

    Amount residual() const {
        Amount r;
        for (int f = 0; f < 4; ++f)
            r[f] = final[f] - initial[f] + boundary[f] - source[f] - floor[f] - remap[f];
        return r;
    }
};

template <int D>
class GrayM1 {
    static_assert(1 <= D && D <= 3);
    double c_, ratio_, speed_;

public:
    static constexpr int fields = 4;
    using State = std::array<double, fields>;

    explicit GrayM1(double c, double ratio = 1)
      : c_(c)
      , ratio_(ratio) {
        if (!(c > 0 && std::isfinite(c) && ratio >= 1 && std::isfinite(ratio)))
            throw std::invalid_argument("Invalid M1 speed of light or reduction factor");
        speed_ = c / ratio;
        if (speed_ == 0) throw std::invalid_argument("M1 transport speed underflow");
    }

    // Physical radiation energy and momentum. Under reduced light speed the
    // gas instead exchanges equal and opposite amounts with invariant(q).
    Budget::Amount physical(Budget::Amount q) const {
        for (int f = 1; f < fields; ++f) q[f] /= c_;
        return q;
    }

    Budget::Amount invariant(Budget::Amount q) const {
        q = physical(q);
        for (auto &v : q) v *= ratio_;
        return q;
    }

    static bool realizable(State const &u) { return classify(u) == Cone::inside; }

    // Levermore closure contracted with a unit normal (zero padded to 3D).
    // P/E = (s-1) I/3 + 3 f f^T/(2+s), f = H/E. Normalize before squaring.
    State normalFlux(State const &u, Point<D> const &n) const {
        assert(realizable(u));
        assert(std::abs(geometry_detail::magnitude<D>(n) - 1) <
            32 * std::numeric_limits<double>::epsilon());
        if (u[0] == 0) return {};
        double f2 = 0, hn = 0;
        for (int a = 0; a < 3; ++a) {
            double const f = u[a + 1] / u[0];
            f2 += f * f;
            if (a < D) hn += u[a + 1] * n[a];
        }
        double const s = std::sqrt(4 - 3 * std::min(f2, 1.));
        double const isotropic = ((s - 1) / 3) * u[0];
        double const beta = (3 / (2 + s)) * (hn / u[0]);
        State result;
        result[0] = speed_ * hn;
        for (int a = 0; a < 3; ++a) {
            double const p = a < D ? isotropic * n[a] : 0.;
            result[a + 1] = speed_ * (p + beta * u[a + 1]);
        }
        return result;
    }

    State flux(State const &u, int axis) const {
        assert(axis >= 0 && axis < D);
        Point<D> n{};
        n[axis] = 1;
        return normalFlux(u, n);
    }

    // Optically thin global Lax-Friedrichs. The mortar owns dA and both signs.
    State riemann(State const &l, State const &r, Point<D> const &n) const {
        auto left = normalFlux(l, n);
        auto const right = normalFlux(r, n);
        for (int f = 0; f < fields; ++f)
            left[f] = (0.5 * left[f] + 0.5 * right[f]) + speed_ * (0.5 * l[f] - 0.5 * r[f]);
        return left;
    }

    double rate(State const &, Metric<D> const &g) const {
        double sum = 0;
        for (auto const &row : g.G) sum += geometry_detail::magnitude<D>(row);
        return speed_ * sum / (2 * g.J);
    }

    // Stream the existing Bernstein controls, including mixed terms. A single
    // contraction about the J-weighted mean bounds the entire polynomial and
    // all subface traces by convexity. A failed mean requires stage rollback.
    template <int N>
    static double limit(modal::Element<D, N> const &cell,
        typename modal::Element<D, N>::template Modes<State> &u) {
        auto const mean = cell.mean(u);
        if (!realizable(mean)) return -1;
        if constexpr (N == 1) return 1;
        // OctoII's analytic cone intersection expects (H,E) and a strictly
        // positive energy. Collapse to the mean if only roundoff admits it.
        using Native = RadiationState<double, 3>;
        double theta = 1;
        dg_detail::visitValues<double, D, N, Degree::total, dg_detail::BasisMatrices<N>::bernstein,
            fields>([&](int f, int k) { return u[k][f]; }, [&](auto const &slice) {
            State const control{slice[0][0], slice[1][0], slice[2][0], slice[3][0]};
            auto const status = classify(control);
            if (status == Cone::invalid) theta = -1;
            if (theta <= 0 || status != Cone::outside) return;
            Native const anchor({mean[1], mean[2], mean[3], mean[0]});
            Native const node({control[1], control[2], control[3], control[0]});
            theta = anchor.realizable() ?
                std::min(theta, findPositivityPreservingTheta(anchor, node)) : 0.;
        });
        if (theta >= 0 && theta < 1) cell.scale(u, mean, theta);
        return theta;
    }

private:
    enum class Cone { inside, outside, invalid };

    // This is a limiter decision. A finite exterior control can be contracted,
    // but even zero scaling propagates a NaN from an invalid control.
    static Cone classify(State const &u) {
        if (!(std::isfinite(u[0]) && std::isfinite(u[1]) &&
                std::isfinite(u[2]) && std::isfinite(u[3])))
            return Cone::invalid;
        double const h = std::hypot(u[1], u[2], u[3]);
        return u[0] >= (1 - ::radiation::kMomentRoundoff<double>) * h ?
            Cone::inside : Cone::outside;
    }
};

}    // namespace coord::radiation
