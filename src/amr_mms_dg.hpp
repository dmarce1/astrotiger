// Smooth manufactured solutions. Use the native mms_run.cpp quadratures,
// Kennedy & Carpenter IMEX stages and physical exchange rates. See also
// Salari & Knupp, SAND2000-1444, for the independent error measurement.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "amr_mms_physics.hpp"
#include "amr_transfer.hpp"
#include "dg/dg_m1.hpp"
#include "dg/dg_transforms.hpp"
#include "imex_runge_kutta.hpp"
#include "runge_kutta.hpp"

namespace amr::mms_physics {

template <mms::Mode M, int O>
class Dg {
    static constexpr bool gas = M != mms::Mode::radiation;
    static constexpr bool rad = M != mms::Mode::hydro;
    static constexpr int offset = gas ? 6 : 0;
    static constexpr auto rule = Quadrature::gaussLobatto;
    static constexpr int n = kNodeSize<1, O, rule>;
    static constexpr int points = n * n * n;
    using Gas = EulerStateHLLC<double, 3>;
    using Light = RadiationState<double, 3>;
    using Point = typename Physics<M>::State;
    using Modes = std::array<double, kModeSize<3, O>>;
    using Edge = std::array<double, kModeSize<2, O>>;
    template <int N>
    using Samples = std::array<std::array<double, N>, Point{}.size()>;

public:
    static constexpr bool coupled = gas && rad;
    static constexpr int fields = Point{}.size();
    using RK = std::conditional_t<coupled, ImexTransport<O>, typename RungeKutta<double, O>::type>;
    using Speeds = typename Physics<M>::Speeds;
    using State = std::array<Modes, fields>;
    using Trace = std::array<Edge, fields>;
    using Exchange = std::array<Modes, 5>;

private:
    struct Phase {
        double c, s;
        explicit Phase(double x)
          : c(std::cos(2 * std::numbers::pi * x)), s(std::sin(2 * std::numbers::pi * x)) {}
    };

    struct Empty {};
    [[no_unique_address]] std::conditional_t<coupled, mms::ImplicitExchange, Empty> implicit_;
    double dx_, scale_, depth_, threshold_;
    std::vector<Phase> phases_, measure_;

    static Gas fluid(auto const &v, int q) requires(gas) {
        return Gas({v[0][q], v[1][q], v[2][q], v[3][q], v[4][q], v[5][q]});
    }

    static Light light(auto const &v, int q) requires(rad) {
        return Light({v[offset][q], v[offset + 1][q], v[offset + 2][q], v[offset + 3][q]});
    }

    static Samples<points> nodes(State const &u) {
        Samples<points> v;
        for (int f = 0; f < fields; ++f) v[f] = dgSynthesize<double, 3, O, rule>(u[f]);
        return v;
    }

public:
    explicit Dg(int width)
      : dx_(1. / width)
      , scale_(rad ? 1 / getOptions().radiation.clightRsla : 1.)
      , depth_(coupled ? mms::kChi / width : 0.)
      , threshold_(gas ? 2 * getOptions().hydro.dualEnergy.updateSwitch : 0.) {
        phases_.reserve(width * n);
        measure_.reserve(width * 5);
        for (int i = 0; i < width; ++i) {
            for (int q = 0; q < n; ++q) {
                auto const x = getQuadraturePoint<double, 1, O, rule>(q)[0];
                phases_.emplace_back(dx_ * (i + .5 * (1 + x)));
            }
            for (double x : mms::measurementRule<O>().nodes)
                measure_.emplace_back(dx_ * (i + .5 * (1 + x)));
        }
    }

    State initial(int i, int j, int k) const {
        constexpr int size = kNodeSize<3, O, Quadrature::gaussLegendre>;
        Samples<size> v;
        auto const &exact = profile();
        for (int q = 0; q < size; ++q) {
            auto const x = getQuadraturePoint<double, 3, O>(q);
            auto const p = exact.valuesAt({dx_ * (i + .5 + .5 * x[0]),
                dx_ * (j + .5 + .5 * x[1]), dx_ * (k + .5 + .5 * x[2])}, 0.);
            auto const u = mms::conservedValues(p);
            if constexpr (gas) {
                for (int f = 0; f < 5; ++f) v[f][q] = u[f];
                v[5][q] = Gas::entropyTracer(p[4]);
            }
            if constexpr (rad)
                for (int f = 0; f < 4; ++f) v[offset + f][q] = u[5 + f];
        }
        State result;
        for (int f = 0; f < fields; ++f) result[f] = dgAnalyze<double, 3, O>(v[f]);
        return result;
    }

    static Speeds bounds(Samples<points> const &v) {
        Speeds result{};
        for (int q = 0; q < points; ++q) {
            auto const add = [&](int i, auto const &wave) {
                result[i] = std::max({result[i], std::abs(wave.lower()), std::abs(wave.upper())});
            };
            if constexpr (gas) {
                auto const g = fluid(v, q);
                auto const a = g.acoustics();
                for (int d = 0; d < 3; ++d) add(d, g.eigenvalues(d, a));
            }
            if constexpr (rad) {
                auto const r = light(v, q);
                for (int d = 0; d < 3; ++d) add((gas ? 3 : 0) + d, r.eigenvalues(d));
            }
        }
        return result;
    }

    static Speeds speeds(State const &u) { return bounds(nodes(u)); }

    double step(Speeds const &v) const {
        auto const dt = [&](int i) {
            return dx_ * RK::cfl() / ((2 * O - 1) * (v[i] + v[i + 1] + v[i + 2]));
        };
        if constexpr (coupled) return std::min(dt(0), dt(3));
        return dt(0);
    }

    // Apply the gas impulse, work and tracer. The radiation increment is
    // opposite with the reduced light speed factor (He et al. 2024, Eq. 26).
    void exchange(State &u, Exchange const &rate, double weight) const requires(coupled) {
        if (weight == 0) return;
        double const reduced = weight * scale_;
        for (int f = 0; f < 5; ++f) {
            for (int m = 0; m < kModeSize<3, O>; ++m) {
                u[f < 3 ? f : f + 1][m] += weight * rate[f][m];
                if (f < 4) u[6 + f][m] -= reduced * rate[f][m];
            }
        }
    }

    // Reuse the native M1 Bernstein bound. A bad mean vetoes the
    // step, while an outlying control contracts only the higher modes.
    static bool admissible(State &u) {
        if constexpr (rad) {
            if (!light(u, 0).realizable()) return false;
            auto const read = [&](int f, int m) { return u[offset + f][m]; };
            auto const bound = dgM1MinimumTheta<double, 3, O>(read);
            if (bound.interior) return true;
            double theta = bound.theta;
            if (theta != 1) {
                dg_detail::m1Controls<double, 3, O, Degree::total>(
                    [&](int f, int m) { return m ? theta * read(f, m) : read(f, m); },
                    [&](auto const &c) { if (!c.realizable()) theta = 0; });
            }
            auto const scale = [&](double a) {
                for (int f = offset; f < fields; ++f)
                    for (int m = 1; m < kModeSize<3, O>; ++m) u[f][m] *= a;
            };
            if (theta != 1) scale(theta);
            auto const v = nodes(u);
            for (int q = 0; q < points; ++q)
                if (!light(v, q).realizable()) {
                    scale(0);
                    break;
                }
        }
        return true;
    }

    bool solve(State &u, Exchange &rate, double diagonal, double dt) const requires(coupled) {
        if (!admissible(u)) return false;
        auto v = nodes(u);
        for (int q = 0; q < points; ++q) {
            if (!fluid(v, q).sanityCheck()) return false;
            mms::Fields y;
            for (int f = 0; f < 9; ++f) y[f] = v[f < 5 ? f : f + 1][q];
            double tauRate;
            auto const r = implicit_.stageRate(y, diagonal * dt, v[5][q], tauRate);
            for (int f = 0; f < 4; ++f) v[f][q] = dt * r[f == 3 ? 4 : f];
            v[4][q] = dt * tauRate;
        }
        for (int f = 0; f < 5; ++f) rate[f] = dgAnalyze<double, 3, O, rule>(v[f]);
        exchange(u, rate, diagonal);
        return true;
    }

    // Directional weak derivatives have no constant coefficient. Each
    // lower mode indexes the corresponding nonconstant test function.
    void volume(State &du, State const &u, double dt) const {
        auto const v = nodes(u);
        Samples<points> flux;
        du = {};
        for (int d = 0; d < 3; ++d) {
            for (int q = 0; q < points; ++q) {
                if constexpr (gas) {
                    auto const g = fluid(v, q).flux(d);
                    for (int f = 0; f < 6; ++f) flux[f][q] = g[f];
                }
                if constexpr (rad) {
                    auto const r = light(v, q).flux(d);
                    for (int f = 0; f < 4; ++f) flux[offset + f][q] = r[f];
                }
            }
            for (int f = 0; f < fields; ++f) {
                double const a = 2 * (f < offset ? dt : dt * scale_) / dx_;
                auto const dv = dgAnalyzeDerivative<double, 3, O, rule>(d, flux[f]);
                auto const &pairs = DgModeTable<double, 3, O>::pairs[d];
                for (int m = 0; m < kDerivativeSize<3, O>; ++m)
                    du[f][pairs[m].high] += a * dv[m];
            }
        }
    }

    static Trace trace(State const &u, int axis, int side) {
        Trace t;
        for (int f = 0; f < fields; ++f)
            t[f] = dgTrace<double, 3, O>(dg::toFace(axis, side), u[f]);
        return t;
    }

    // Common fine mortar, then mass-adjoint projection including the
    // subface Jacobian once. See Schaal et al. (2015) sections 4.2-4.3.
    Trace flux(Trace const &left, Trace const &right, int axis, int lc, int rc, std::size_t *active = nullptr) const {
        constexpr int size = kNodeSize<2, O, rule>;
        Samples<size> l, r;
        for (int f = 0; f < fields; ++f) {
            l[f] = dgSynthesize<double, 2, O, rule>(lc < 0 ? left[f] : prolong<2, O>(left[f], lc));
            r[f] = dgSynthesize<double, 2, O, rule>(rc < 0 ? right[f] : prolong<2, O>(right[f], rc));
        }
        if (active && l != r) ++*active;
        for (int q = 0; q < size; ++q) {
            Point a, b;
            for (int f = 0; f < fields; ++f) {
                a[f] = l[f][q];
                b[f] = r[f][q];
            }
            auto const value = Physics<M>::faceFlux(a, b, axis, depth_, scale_);
            for (int f = 0; f < fields; ++f) l[f][q] = value[f];
        }
        Trace out;
        for (int f = 0; f < fields; ++f) out[f] = dgAnalyze<double, 2, O, rule>(l[f]);
        return out;
    }

    void lift(State &du, Trace const &t, int axis, int side, int child, double dt) const {
        double const a = -side * 2 * dt / dx_;
        for (int f = 0; f < fields; ++f) {
            auto const dv = dgLift<double, 3, O>(dg::toFace(axis, side),
                child < 0 ? t[f] : restrictChild<2, O>(t[f], child));
            for (int m = 0; m < kModeSize<3, O>; ++m) du[f][m] += a * dv[m];
        }
    }

    void force(State &du, int i, int j, int k, double time, double dt) const {
        Samples<points> v;
        Phase const t(time);
        auto const &exact = profile();
        for (int q = 0; q < points; ++q) {
            auto const &x = phases_[n * i + q / (n * n)];
            auto const &y = phases_[n * j + q / n % n];
            auto const &z = phases_[n * k + q % n];
            auto const p = exact.evaluate({t.c, x.c, y.c, z.c}, {t.s, x.s, y.s, z.s});
            if constexpr (!rad) {
                auto const source = mms::hydroForcing(p);
                for (int f = 0; f < fields; ++f) v[f][q] = source[f];
            } else {
                double tau;
                auto const source = mms::forcing(p, gas, gas ? &tau : nullptr, scale_);
                if constexpr (gas) {
                    for (int f = 0; f < 5; ++f) v[f][q] = source[f];
                    v[5][q] = tau;
                }
                for (int f = 0; f < 4; ++f) v[offset + f][q] = source[5 + f];
            }
        }
        for (int f = 0; f < fields; ++f) {
            auto const mode = dgAnalyze<double, 3, O, rule>(v[f]);
            for (int m = 0; m < kModeSize<3, O>; ++m) du[f][m] += dt * mode[m];
        }
    }

    // As in FV1, every mean energy <= 2 certifies the same dual-energy
    // switch on all 27 neighbors. Synchronize tau at nodes before projection.
    bool finish(State &u, Speeds *next) const {
        auto v = nodes(u);
        if constexpr (gas)
            if (!(u[4][0] <= 2)) throw std::runtime_error("MMS left smooth energy range");
        for (int q = 0; q < points; ++q) {
            if constexpr (gas) {
                auto const g = fluid(v, q);
                if (!g.sanityCheck()) return false;
                double const thermal = g.energyResidual(1 / g.getDensity());
                if (!(thermal > threshold_)) throw std::runtime_error("MMS left smooth entropy range");
                v[5][q] = Gas::entropyTracer(thermal);
            }
        }
        if constexpr (gas) {
            auto &tau = u[5];
            tau = dgAnalyze<double, 3, O, rule>(v[5]);
            double const theta = Gas::positiveTheta(tau[0], dgBernsteinMinimum<double, 3, O>(tau));
            if (theta != 1)
                for (int m = 1; m < kModeSize<3, O>; ++m) tau[m] *= theta;
        }
        if (next) {
            auto const speeds = bounds(v);
            for (std::size_t d = 0; d < speeds.size(); ++d)
                (*next)[d] = std::max((*next)[d], speeds[d]);
        }
        return true;
    }

    void measure(State const &u, int i, int j, int k, double time,
        mms::Fields &error, mms::Fields &reference) const {
        auto const &exact = profile();
        auto const &rule5 = mms::measurementRule<O>();
        Phase const t(time);
        double const jac = dx_ * dx_ * dx_ / 8;
        auto const &w = rule5.weights;
        for (int q = 0; q < 125; ++q) {
            auto const &x = measure_[5 * i + q / 25];
            auto const &y = measure_[5 * j + q / 5 % 5];
            auto const &z = measure_[5 * k + q % 5];
            auto const ref = mms::conservedValues(
                exact.values({t.c, x.c, y.c, z.c}, {t.s, x.s, y.s, z.s}));
            double const weight = jac * w[q / 25] * w[q / 5 % 5] * w[q % 5];
            for (int f = gas ? 0 : 5; f < (rad ? 9 : 5); ++f) {
                auto const &field = u[f < 5 ? f : offset + f - 5];
                double value = 0;
                for (int m = 0; m < kModeSize<3, O>; ++m)
                    value += rule5.basis[q][m] * field[m];
                double const delta = value - ref[f];
                error[f] += weight * delta * delta;
                reference[f] += weight * ref[f] * ref[f];
            }
        }
    }
};

}    // namespace amr::mms_physics
