// Cell-local backward CK predictor for gray absorption and emission.
// Dimensionless radiation U, total gas energy g and momentum b, rho=c=1.
// The equilibrium blackbody energy is .01 when g-b^2/2=.04.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "implicit_ader.hpp"
#include "pn.hpp"

namespace experiment::thermal {

constexpr double heat = .04;
constexpr double light = .01;
constexpr double coefficient = light / (heat * heat * heat * heat);

template <int p>
struct Jet : std::array<double, p> {
    Jet(double x = 0)
      : std::array<double, p>{x} {}

    friend Jet operator+(Jet a, Jet const& b) {
        for (int i = 0; i < p; ++i) {
            a[i] += b[i];
        }
        return a;
    }

    friend Jet operator-(Jet a, Jet const& b) {
        for (int i = 0; i < p; ++i) {
            a[i] -= b[i];
        }
        return a;
    }

    friend Jet operator*(double c, Jet a) {
        for (auto& x : a) {
            x *= c;
        }
        return a;
    }

    friend Jet operator*(Jet const& a, Jet const& b) {
        Jet x;
        for (int i = 0; i < p; ++i) {
            for (int j = 0; j <= i; ++j) {
                x[i] = std::fma(a[j], b[i - j], x[i]);
            }
        }
        return x;
    }
};

template <int p>
Jet<p> lorentz(Jet<p> const& b2) {
    // (1-b^2) Gamma' = (b^2)' Gamma/2.
    Jet<p> factor(1 / std::sqrt(1 - b2[0]));
    for (int i = 1; i < p; ++i) {
        for (int j = 1; j <= i; ++j) {
            factor[i] = std::fma((i - .5 * j) * b2[j], factor[i - j], factor[i]);
        }
        factor[i] /= i * (1 - b2[0]);
    }
    return factor;
}

// Legendre projection of (1-b^2)^2/(1-b*mu)^3. Integrate the binomial
// series analytically. Odd powers start at l for odd l, even at l for even l.
constexpr double moment(int l, int k) {
    double x = .5 * (k + 1) * (k + 2);
    for (int j = 0; j < l; ++j) {
        x *= double(k - j) / (k + l + 1 - 2 * j);
    }
    // k! / ((k-l)!! (k+l+1)!!)
    for (int j = l; j < k; j += 2) {
        x *= double(k - j - 1) / (k + 1 - j);
    }
    return x;
}

template <int l, int p>
Jet<p> project(Jet<p> const& b2, Jet<p> const& power) {
    // Include through b^(l+12). Even the third derivative of the
    // omitted tail is negligible for the small velocities studied here.
    static constexpr auto series = [] {
        std::array<double, 7> c;
        for (int j = 0; j <= 12; j += 2) {
            c[j / 2] = moment(l, l + j) - (j ? 2 * moment(l, l + j - 2) : 0) +
                (j >= 4 ? moment(l, l + j - 4) : 0);
        }
        return c;
    }();
    Jet<p> v(series[6]);
    for (int j = 5; j >= 0; --j) {
        v = b2 * v + series[j];
    }
    return power * v;
}

template <int p, int n>
using Radiation = std::array<Jet<p>, n + 1>;

// Minus the dimensionless radiation source divided by optical depth.
// Absorption only. At fixed total energy and momentum the thermal rate
// at rest is 1+4 B/theta and the drag rate is 1+4 B/3.
template <int p, int n>
Radiation<p, n> loss(Radiation<p, n> const& u, Jet<p> const& g, Jet<p> const& b) {
    if (!(std::abs(b[0]) < .03 && g[0] > .5 * b[0] * b[0])) {
        throw std::domain_error("CK state outside the small-speed thermal experiment");
    }
    auto const b2 = b * b;
    auto const theta = g - .5 * b2;
    auto const square = theta * theta;
    auto const blackbody = coefficient * (square * square);
    auto const speed = lorentz(b2);
    Radiation<p, n> y;
    y[0] = 1;
    y[1] = b;
    if constexpr (n >= 2) {
        y[2] = project<2>(b2, b2);
    }
    if constexpr (n >= 3) {
        y[3] = project<3>(b2, b2 * b);
    }
    if constexpr (n >= 4) {
        y[4] = project<4>(b2, b2 * b2);
    }
    static_assert(n >= 1 && n <= 4);
    for (int l = 0; l <= n; ++l) {
        Jet<p> a;
        if (l > 0) {
            a = double(l) * u[l - 1];
        }
        if (l < n) {
            a = a + (l + 1.) * u[l + 1];
        }
        y[l] = speed * (u[l] - b * ((1. / (2 * l + 1)) * a) - blackbody * y[l]);
    }
    return y;
}

// Solve (j+1) v[j+1] = h*v[j] + f[j], sum(v[0..p])=u. The pth
// coefficient is only used for that sum. Eliminate backwards through
// the tails sum(v[j..p]) to avoid any growing powers of optical depth.
template <int p>
struct Relaxation {
    double slope;
    Jet<p> inverse, fraction;

    Relaxation(double z, double rate)
      : slope(rate) {
        double next = 1;
        for (int j = p - 1; j >= 0; --j) {
            inverse[j] = 1 / (z * rate + (j + 1) * next);
            fraction[j] = (j + 1) * next * inverse[j];
            next = fraction[j];
        }
    }

    Jet<p> solve(double u, Jet<p> f) const {
        double c = 0;
        for (int j = p - 1; j >= 0; --j) {
            c = ((j + 1) * c - f[j]) * inverse[j];
            f[j] = c;
        }
        for (int j = 0; j < p; ++j) {
            f[j] = std::fma(fraction[j], u, f[j]);
            u -= f[j];
        }
        return f;
    }
};

// Optional diagnostics. No record or counter per grid cell.
struct Work {
    int split = 0;
    int extra = 0;
    int peak = 1;

    void add(int count, bool retried) {
        ++split;
        extra += count - 1 + int(retried);
        peak = std::max(peak, count);
    }
};

// g and b are in slots n+1 and n+2. The angular arrays hold U0..Un.
template <int p, int n>
class ThermalStep {
    using DG = DgNodal<double, 1, p>;
    using Ray = Moments<n>;
    using Polynomial = Radiation<p, n>;
    using Trace = std::array<Polynomial, p>;
    using Volume = typename DG::Volume;

public:
    using Cell = std::array<Volume, n + 3>;

    ThermalStep(double courant, double depth, double dx = 0)
      : scale_(2 * courant)
      , z_(depth)
      , span_(p > 1 && dx > 0 ? -std::expm1(-alpha * depth) : 0.)
      , budget_(span_ > 0 ? span_ / (alpha * 1.25 * dx * std::pow(depth / dx, 1. / p)) : 0.)
      , tolerance_(budget_ > 1 ? std::pow(dx, p) : 0.)
      , thermal_(depth, 1 + 4 * light / heat)
      , drag_(depth, 1 + 4 * light / 3)
      , angular_(depth, 1) {}

    int limit() const {
        return std::max(1, int(std::ceil(budget_)));
    }

    // Independent checks of the predictor before applying face lifts.
    double estimate(Cell const& state) const {
        return meanError(state, predict(state).u);
    }

    // Fixed counts are used only for the independent stability controls.
    void advance(std::span<Cell> cells, Work* work = nullptr, int fixed = 0) const {
        if (cells.empty()) {
            return;
        }
        auto local = [&](Cell& state) {
            int count = fixed;
            if (fixed <= 1) {
                auto trial = predict(state);
                if (fixed || budget_ <= 1) {
                    return trial;
                }
                count = pieces(meanError(state, trial.u));
                if (count == 1) {
                    return trial;
                }
            }
            if (work) {
                work->add(count, !fixed);
            }
            return composite(state, count);
        };
        Prediction first = local(cells.front());
        if (cells.size() == 1) {
            connect(first, first);
        } else {
            auto previous = local(cells[1]);
            connect(first, previous);
            for (std::size_t i = 2; i < cells.size(); ++i) {
                auto current = local(cells[i]);
                connect(previous, current);
                finish(previous, cells[i - 1]);
                previous = current;
            }
            connect(previous, first);
            finish(previous, cells.back());
        }
        finish(first, cells.front());
    }

private:
    static constexpr double alpha = 2. / (p + 1);

    struct Prediction {
        Trace u{}, gradient{};
        double finalDepth;
        Ray left{}, right{};
        std::array<Volume, n + 1> lifts{};
    };

    double scale_, z_, span_, budget_, tolerance_;
    Relaxation<p> thermal_, drag_, angular_;

    // Embedded estimate for the radiation time mean. The backward CK
    // polynomial through degree p sums to the given initial value. Its
    // degree-p coefficient is missing from the mean used by the flux.
    // Recover it by ordered subtraction, including transport and source.
    static double meanError(Cell const& state, Trace const& trace) {
        double maximum = 0;
        for (int i = 0; i < p; ++i) {
            double const scale = std::max(light, std::abs(state[0][i]));
            double node = 0;
            for (int l = 0; l <= n; ++l) {
                double tail = state[l][i];
                for (double const term : trace[i][l]) {
                    tail -= term;
                }
                if (!std::isfinite(tail)) {
                    throw std::domain_error("Nonfinite thermal predictor coefficient");
                }
                node = std::max(node, (2 * l + 1) * tail * tail);
            }
            maximum = std::max(maximum, node / (scale * scale));
        }
        return std::sqrt(maximum) / (p + 1);
    }

    // The target for a time mean on the unit slab is dx^p. The full
    // update multiplies the flux by dt. Keep the existing graded work
    // limit even if the estimate would call for finer subdivision.
    int pieces(double error) const {
        if (error <= tolerance_) {
            return 1;
        }
        double const ratio = error / tolerance_;
        double const count = p == 4 ? std::sqrt(std::sqrt(ratio)) :
            p == 3 ? std::cbrt(ratio) : std::sqrt(ratio);
        return int(std::ceil(std::min(budget_, count)));
    }

    // Positive dt*div(AU). With no source the shifted old-time CK
    // polynomial solves this recurrence exactly since D^p vanishes.
    void gradients(Prediction& data) const {
        for (int j = 0; j < p; ++j) {
            for (int l = 0; l <= n; ++l) {
                Volume a;
                for (int i = 0; i < p; ++i) {
                    auto const& u = data.u[i];
                    double const left = l ? l * u[l - 1][j] : 0;
                    double const right = l < n ? (l + 1) * u[l + 1][j] : 0;
                    a[i] = left + right;
                }
                auto const d = DG::strongDerivative(0, a);
                double const factor = scale_ / (2 * l + 1);
                for (int i = 0; i < p; ++i) {
                    data.gradient[i][l][j] = factor * d[i];
                }
            }
        }
    }

    // Total energy and total momentum have no source. Eliminate the
    // material coefficients by their exact conservation equations.
    static Jet<p> total(double initial, Jet<p> const& gradient) {
        Jet<p> v(initial);
        for (int j = 0; j < p; ++j) {
            double const d = gradient[j] / (j + 1);
            v[0] -= d;
            if (j + 1 < p) {
                v[j + 1] = d;
            }
        }
        return v;
    }

    // The diagonal rates only precondition the fixed point. Re-evaluate
    // the nonlinear source, including products of lower jets, every pass.
    template <bool correct>
    void solve(Prediction& data, Cell const& old, Cell* result) const {
        for (int it = 0; it < 64; ++it) {
            if constexpr (!correct) {
                gradients(data);
            }
            double change = 0;
            for (int i = 0; i < p; ++i) {
                auto& u = data.u[i];
                auto const& grad = data.gradient[i];
                auto rhs = [&](int l) { return old[l][i] + data.lifts[l][i]; };
                auto const energy = total(old[n + 1][i] + rhs(0), grad[0]);
                auto const momentum = total(old[n + 2][i] + rhs(1), grad[1]);
                Polynomial nonlinear;
                if (z_ > 0) {
                    nonlinear = loss<p, n>(u, energy - u[0], momentum - u[1]);
                }
                for (int l = 0; l <= n; ++l) {
                    auto const& relax = l == 0 ? thermal_ : l == 1 ? drag_ : angular_;
                    auto const force = grad[l] + z_ * (nonlinear[l] - relax.slope * u[l]);
                    auto const updated = relax.solve(rhs(l), force);
                    for (int j = 0; j < p; ++j) {
                        double const delta = updated[j] - u[l][j];
                        change += delta * delta;
                    }
                    u[l] = updated;
                }
                if constexpr (correct) {
                    (*result)[n + 1][i] = energy[0] - u[0][0];
                    (*result)[n + 2][i] = momentum[0] - u[1][0];
                }
            }
            if (!std::isfinite(change)) {
                throw std::domain_error("Nonfinite thermal predictor iteration");
            }
            if (change < 1.e-32) {
                return;
            }
        }
        throw std::runtime_error("Nonlinear CK failed to converge");
    }

    Prediction predict(Cell const& old) const {
        Prediction data;
        data.finalDepth = z_;
        for (int l = 0; l <= n; ++l) {
            for (int i = 0; i < p; ++i) {
                data.u[i][l][0] = old[l][i];
            }
        }
        solve<false>(data, old, nullptr);
        for (int l = 0; l <= n; ++l) {
            Volume mean{};
            for (int i = 0; i < p; ++i) {
                for (int j = 0; j < p; ++j) {
                    mean[i] += data.u[i][l][j] / (j + 1);
                }
            }
            data.left[l] = DG::trace(0, mean)[0];
            data.right[l] = DG::trace(1, mean)[0];
        }
        return data;
    }

    ThermalStep interval(double depth) const {
        return ThermalStep(.5 * scale_ * (depth / z_), depth);
    }

    Prediction composite(Cell& state, int count) const {
        // The transformed interval is uniform in exp(-alpha*tau).
        // Stream the intervals in order without storing their history.
        Ray left{}, right{};
        double start = 0;
        for (int j = 1; j < count; ++j) {
            double const end = -std::log1p(-span_ * j / count) / alpha;
            auto const part = interval(end - start);
            start = end;
            auto const data = part.predict(state);
            double const weight = part.z_ / z_;
            for (int l = 0; l <= n; ++l) {
                left[l] = std::fma(weight, data.left[l], left[l]);
                right[l] = std::fma(weight, data.right[l], right[l]);
            }
            // Advance the conserved totals by the same local volume
            // integral as the traces. Face lifts are applied just once.
            for (int i = 0; i < p; ++i) {
                for (int l = 0; l < 2; ++l) {
                    auto& gas = state[n + 1 + l][i];
                    gas = total(gas + state[l][i], data.gradient[i][l])[0] - data.u[i][l][0];
                }
                for (int l = 0; l <= n; ++l) {
                    state[l][i] = data.u[i][l][0];
                }
            }
        }
        auto const last = interval(z_ - start);
        auto data = last.predict(state);
        double const weight = last.z_ / z_;
        for (int l = 0; l <= n; ++l) {
            data.left[l] = std::fma(weight, data.left[l], left[l]);
            data.right[l] = std::fma(weight, data.right[l], right[l]);
        }
        return data;
    }

    void connect(Prediction& a, Prediction& b) const {
        auto const flux = solveRiemannProblem(a.right, b.left, 0);
        auto const fa = a.right.flux(0), fb = b.left.flux(0);
        for (int l = 0; l <= n; ++l) {
            auto const x = DG::lift(1, {scale_ * (fa[l] - flux[l])});
            auto const y = DG::lift(0, {scale_ * (flux[l] - fb[l])});
            for (int i = 0; i < p; ++i) {
                a.lifts[l][i] += x[i];
                b.lifts[l][i] += y[i];
            }
        }
    }

    void finish(Prediction& data, Cell& old) const {
        // One local re-solve with both lifts, holding the predictor
        // gradients fixed. No nonlinear iteration across faces.
        Cell result;
        // Adjacent cells may finish on different final intervals.
        // The lifts above always carry the full global step weight.
        if (data.finalDepth == z_) {
            solve<true>(data, old, &result);
        } else {
            interval(data.finalDepth).template solve<true>(data, old, &result);
        }
        for (int l = 0; l <= n; ++l) {
            for (int i = 0; i < p; ++i) {
                result[l][i] = data.u[i][l][0];
            }
        }
        old = result;
    }
};

}    // namespace experiment::thermal
