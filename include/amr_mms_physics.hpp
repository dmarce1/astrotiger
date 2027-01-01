// Local RK1 operators for the periodic manufactured solutions in mms_run.cpp.
// The analytic forcing and the independently integrated errors follow the
// verification procedure in Salari and Knupp, SAND2000-1444.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#include "mms_study.hpp"
#include "options.hpp"
#include "radiation_state.hpp"
#include "transverse_shocks.hpp"

namespace amr::mms_physics {

// Profile construction transforms the same seeded noise at every level.
// Keep just one immutable set of Fourier coefficients per locality.
inline mms::Profile const& profile() {
    static mms::Profile const exact;
    return exact;
}

template <mms::Mode mode>
class Physics {
    static constexpr bool gas = mode != mms::Mode::radiation;
    static constexpr bool rad = mode != mms::Mode::hydro;
    static constexpr int offset = gas ? 6 : 0;
    using Gas = EulerStateHLLC<double, 3>;
    using Rad = RadiationState<double, 3>;

public:
    // Only active fields travel. Tau immediately follows gas energy.
    using State = std::array<double, offset + (rad ? 4 : 0)>;
    using Speeds = std::array<double, gas && rad ? 6 : 3>;

private:
    struct Phase {
        double c, s;
        explicit Phase(double angle)
          : c(std::cos(angle)), s(std::sin(angle)) {}
    };

    struct NoExchange {};
    [[no_unique_address]] std::conditional_t<gas && rad, mms::ImplicitExchange, NoExchange> solve_;
    static constexpr double turn = 2 * std::numbers::pi;
    double dx_, depth_, scale_, syncThreshold_;
    std::vector<Phase> phases_;

    static Gas fluid(State const& u) requires(gas) {
        return Gas({u[0], u[1], u[2], u[3], u[4], u[5]});
    }

    static Rad light(State const& u) requires(rad) {
        return Rad({u[offset], u[offset + 1], u[offset + 2], u[offset + 3]});
    }

    // The order-one solver uses Lobatto endpoints in each dimension.
    // Sample the time-dependent source at the explicit stage, not the
    // endpoint of the subsequent backward Euler exchange.
    State nodeForcing(int i, int j, int k, Phase const& t) const {
        auto const& exact = profile();
        State value;
        auto const& x = phases_[6 * i];
        auto const& y = phases_[6 * j];
        auto const& z = phases_[6 * k];
        auto const sample = exact.evaluate({t.c, x.c, y.c, z.c}, {t.s, x.s, y.s, z.s});
        if constexpr (!rad) {
            auto const source = mms::hydroForcing(sample);
            for (int f = 0; f < 6; ++f) value[f] = source[f];
        } else {
            double tau;
            auto const source = mms::forcing(sample, gas, gas ? &tau : nullptr, scale_);
            if constexpr (gas) {
                for (int f = 0; f < 5; ++f) value[f] = source[f];
                value[5] = tau;
            }
            for (int f = 0; f < 4; ++f) value[offset + f] = source[5 + f];
        }
        return value;
    }

public:
    // mesh() coalesces only along x. Slide two yz planes through a patch,
    // retaining the endpoint at 2*pi and the original Lobatto node order.
    // These values belong to one trial at its explicit stage time.
    void forEachSource(auto const& box, double time, auto const& visit) const {
        constexpr auto rule = Quadrature::gaussLobatto;
        constexpr int count = kNodeSize<3, 1, rule>;
        static_assert(count == 8);
        Phase const t(turn * time);
        int const ny = int(box.span(1)), nz = int(box.span(2));
        int const stride = nz + 1;
        constexpr int maxSide = 4;
        constexpr int planeSize = (maxSide + 1) * (maxSide + 1);
        assert(ny > 0 && ny <= maxSide && nz > 0 && nz <= maxSide);
        std::array<State, 2 * planeSize> planes;
        State *lo = planes.data();
        State *hi = lo + planeSize;
        auto const fill = [&](State *plane, int x) {
            for (int j = 0; j <= ny; ++j)
                for (int k = 0; k <= nz; ++k)
                    plane[j * stride + k] = nodeForcing(x, box.lowerBound(1) + j,
                        box.lowerBound(2) + k, t);
        };
        fill(lo, box.lowerBound(0));
        for (int x = box.lowerBound(0); x < box.upperBound(0); ++x) {
            fill(hi, x + 1);
            for (int j = 0; j < ny; ++j) {
                for (int k = 0; k < nz; ++k) {
                    int const b = j * stride + k;
                    State result;
                    for (std::size_t f = 0; f < result.size(); ++f) {
                        std::array<double, count> const nodes{
                            lo[b][f], lo[b + 1][f], lo[b + stride][f], lo[b + stride + 1][f],
                            hi[b][f], hi[b + 1][f], hi[b + stride][f], hi[b + stride + 1][f]};
                        result[f] = dgAnalyze<double, 3, 1, rule>(nodes)[0];
                    }
                    visit(result);
                }
            }
            std::swap(lo, hi);
        }
    }

    explicit Physics(int width)
      : dx_(1.0 / width)
      , depth_(gas && rad ? mms::kChi / width : 0.)
      , scale_(rad ? 1 / getOptions().radiation.clightRsla : 1.)
      , syncThreshold_(gas ? 2 * getOptions().hydro.dualEnergy.updateSwitch : 0.) {
        // One endpoint and five interior Gauss phases per coordinate,
        // reused on all axes. Keep the final endpoint as 2 pi, not zero.
        phases_.reserve(6 * width + 1);
        for (int i = 0; i < width; ++i) {
            phases_.emplace_back(turn * (double(i) / width));
            for (double node : mms::measurementRule<1>().nodes)
                phases_.emplace_back(turn * dx_ * (i + (1 + node) / 2));
        }
        phases_.emplace_back(turn);
    }

    State initial(int i, int j, int k) const {
        auto const primitive = profile().valuesAt(
            {(i + .5) * dx_, (j + .5) * dx_, (k + .5) * dx_}, 0.);
        auto const u = mms::conservedValues(primitive);
        State result;
        if constexpr (gas) {
            std::copy_n(u.begin(), 5, result.begin());
            result[5] = Gas::entropyTracer(primitive[4]);
        }
        if constexpr (rad) std::copy_n(u.begin() + 5, 4, result.begin() + offset);
        return result;
    }

    Speeds speeds(State const& u) const {
        Speeds result;
        auto const bound = [](auto const& waves) {
            return std::max(std::abs(waves.lower()), std::abs(waves.upper()));
        };
        if constexpr (gas) {
            auto const g = fluid(u);
            auto const a = g.acoustics();
            for (int d = 0; d < 3; ++d) result[d] = bound(g.eigenvalues(d, a));
        }
        if constexpr (rad) {
            auto const r = light(u);
            for (int d = 0; d < 3; ++d)
                result[(gas ? 3 : 0) + d] = bound(r.eigenvalues(d));
        }
        return result;
    }

    // Apply to globally reduced directional maxima on the finest level.
    // The manufactured time derivative is sampled at full speed even for RSLA.
    double step(Speeds const& maximum) const {
        double const dt = dx_ / (maximum[0] + maximum[1] + maximum[2]);
        if constexpr (gas && rad)
            return std::min(dt, dx_ / (maximum[3] + maximum[4] + maximum[5]));
        return dt;
    }

    State flux(State const& left, State const& right, int axis) const {
        return faceFlux(left, right, axis, depth_, scale_);
    }

    static State faceFlux(State const& left, State const& right, int axis, double depth, double scale) {
        State result;
        if constexpr (gas) {
            auto const l = fluid(left);
            auto const r = fluid(right);
            // A transverse switch would require sharing flags across the
            // neighboring faces. Check every oriented pair, including seams.
            if (strongTransverseShock(l, r, axis))
                throw std::runtime_error("Transverse shock in smooth AMR MMS");
            auto const f = solveRiemannProblem(l, r, axis);
            std::copy_n(f.begin(), 6, result.begin());
        }
        if constexpr (rad) {
            auto const f = solveRiemannProblem(light(left), light(right), axis, depth);
            for (int a = 0; a < 4; ++a) result[offset + a] = scale * f[a];
        }
        return result;
    }

    // The transport increment already contains dt/dx. A false result
    // requests collective rollback, leaving the original state untouched.
    bool update(State& out, State const& old, State const& increment,
        State const& source, double dt) const {
        for (std::size_t f = 0; f < out.size(); ++f)
            out[f] = old[f] + (increment[f] + dt * source[f]);
        if constexpr (gas) {
            auto const g = fluid(out);
            if (!g.sanityCheck()) return false;
            // Certify the native 27-cell entropy switch without another
            // halo. Every provisional E_g is bounded by 2 and every thermal
            // residual exceeds switch * 2, before any implicit exchange.
            double const thermal = g.energyResidual(1 / g.getDensity());
            if (!(g.getEnergy() <= 2 && thermal > syncThreshold_))
                throw std::runtime_error("AMR MMS left the smooth entropy regime");
            out[5] = Gas::entropyTracer(thermal);
        }
        if constexpr (rad) {
            if (!light(out).realizable()) return false;
            if constexpr (gas) {
                mms::Fields u{out[0], out[1], out[2], out[3], out[4],
                    out[6], out[7], out[8], out[9]};
                solve_(u, dt, &out[5]);
                std::copy_n(u.begin(), 5, out.begin());
                std::copy_n(u.begin() + 5, 4, out.begin() + offset);
                if (!light(out).realizable() || !fluid(out).sanityCheck()) return false;
            }
        }
#ifndef NDEBUG
        for (double value : out)
            if (!std::isfinite(value)) throw std::runtime_error("Nonfinite AMR MMS state");
#endif
        return true;
    }

    // Same independent tensor Gauss rule as mms::measure<1> (DLMF 3.5(v)).
    // Sum physical volume contributions. The owner folds partial sums
    // before taking roots. The auxiliary gas tracer is never a tenth norm.
    void measure(State const& u, int i, int j, int k, double time,
        mms::Fields& error2, mms::Fields& reference2) const {
        auto const& exact = profile();
        auto const& w = mms::measurementRule<1>().weights;
        double const jacobian = dx_ * dx_ * dx_ / 8;
        Phase const t(turn * time);
        for (int a = 0; a < 5; ++a) {
            auto const& x = phases_[6 * i + 1 + a];
            for (int b = 0; b < 5; ++b) {
                auto const& y = phases_[6 * j + 1 + b];
                for (int c = 0; c < 5; ++c) {
                    auto const& z = phases_[6 * k + 1 + c];
                    auto const ref = mms::conservedValues(
                        exact.values({t.c, x.c, y.c, z.c}, {t.s, x.s, y.s, z.s}));
                    double const weight = jacobian * w[a] * w[b] * w[c];
                    for (int f = gas ? 0 : 5; f < (rad ? 9 : 5); ++f) {
                        double const value = u[f < 5 ? f : offset + f - 5];
                        double const delta = value - ref[f];
                        error2[f] += weight * delta * delta;
                        reference2[f] += weight * ref[f] * ref[f];
                    }
                }
            }
        }
    }
};

}    // namespace amr::mms_physics
