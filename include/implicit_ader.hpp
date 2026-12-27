// Experimental two-endpoint Taylor ADER for linear transport with a local source.
// See benchmark/implicit_ader/README.md for the equations and limitations.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "dg/dg_nodal.hpp"

namespace implicit_ader {

// r = (t-t_n)/dt. A[k] denotes the r^k coefficient of -dt * div(flux).
// Re-expand A(1-s) in powers of s at the end of the step. A term entering
// through a time derivative of the source needs only degrees 0..N-2.
constexpr int shiftFactor(int k, int j) {
    return (j % 2 ? -1 : 1) * binco(k, j);
}

// S(u) = -chi*u. Eliminate all the backward derivatives once per step.
// The known parts of the endpoint equation accumulate into a single scalar
// per spatial node, without retaining the time slices or forming a matrix.
template <int N>
class LinearDecay {
    static_assert(N >= 1);
    double z_;
    double inverse_;
    std::array<double, N - 1> weight_{};

public:
    using History = double;

    explicit LinearDecay(double z)
      : z_(z) {
        if (!(z >= 0 && std::isfinite(z))) {
            throw std::invalid_argument("Invalid relaxation depth");
        }
        // (j+1) v[j+1] = z*v[j] - A_end[j] in backward time.
        // Propagate the weights of z*sum v[j]/(j+1) back through this recurrence.
        double g = 0;
        for (int j = N - 2; j >= 0; --j) {
            g = z * (1.0 / (j + 2) + g) / (j + 1);
            for (int k = j; k < N - 1; ++k) {
                weight_[k] += shiftFactor(k, j) * g;
            }
        }
        inverse_ = 1 / (1 + z * (1 + g));
    }

    double forward(History& correction, int k, double u, double transport) const {
        correction += weight_[k] * transport;
        return -z_ * u;
    }

    double solve(double rhs, History correction) const {
        return (rhs + correction) * inverse_;
    }
};

// One-dimensional Gauss DG. State must have a linear physical flux and
// linear Riemann flux so that both commute with the time average. Only
// component zero has a source. P1State stores its moments as (F, E).
template <int N, typename State, typename Source = LinearDecay<N>>
class Step {
    static_assert(N >= 1);
    static constexpr int fields = State::fieldCount();
    double scale_;
    Source source_;

public:
    using DG = DgNodal<double, 1, N>;
    using Cell = std::array<typename DG::Volume, fields>;

    struct Prediction {
        Cell rhs;
        std::array<typename Source::History, N> history{};
        State left, right;
    };

    Step(double dtOverDx, Source source)
      : scale_(2 * dtOverDx)
      , source_(source) {}

    // CK at the old endpoint. Coefficients already contain dt^k / k!.
    // The strong derivative uses this cell alone, including in mixed terms.
    Prediction predict(Cell const& u) const {
        Prediction p;
        p.rhs = u;
        Cell q = u;
        Cell average{};
        for (int k = 0; k < N; ++k) {
            double const factor = 1.0 / (k + 1);
            Cell flux;
            for (int i = 0; i < N; ++i) {
                State point;
                for (int f = 0; f < fields; ++f) {
                    point[f] = q[f][i];
                    average[f][i] += factor * point[f];
                }
                auto const value = point.flux(0);
                for (int f = 0; f < fields; ++f) {
                    flux[f][i] = value[f];
                }
            }
            for (int f = 0; f < fields; ++f) {
                auto const gradient = DG::strongDerivative(0, flux[f]);
                for (int i = 0; i < N; ++i) {
                    double const a = -scale_ * gradient[i];
                    p.rhs[f][i] += factor * a;
                    if (k + 1 < N) {
                        double const b = f == 0 ? source_.forward(p.history[i], k, q[f][i], a) : 0;
                        q[f][i] = factor * (a + b);
                    }
                }
            }
        }
        for (int f = 0; f < fields; ++f) {
            p.left[f] = DG::trace(0, average[f])[0];
            p.right[f] = DG::trace(1, average[f])[0];
        }
        return p;
    }

    // With no face corrections this gives the cell-local time solution.
    // In the conservative step the numerical flux enters before the solve.
    Cell endpoint(Prediction const& p) const {
        Cell result = p.rhs;
        for (int i = 0; i < N; ++i) {
            result[0][i] = source_.solve(p.rhs[0][i], p.history[i]);
        }
        return result;
    }

    // Use constant scratch independent of the grid size. Defer the first
    // cell until its periodic neighbor has been predicted.
    void advance(std::span<Cell> cells) const {
        if (cells.empty()) {
            return;
        }
        auto first = predict(cells.front());
        if (cells.size() > 1) {
            auto previous = predict(cells[1]);
            connect(first, previous);
            for (std::size_t i = 2; i < cells.size(); ++i) {
                auto current = predict(cells[i]);
                connect(previous, current);
                cells[i - 1] = endpoint(previous);
                previous = current;
            }
            connect(previous, first);
            cells.back() = endpoint(previous);
        } else {
            connect(first, first);
        }
        cells.front() = endpoint(first);
    }

private:
    void connect(Prediction& left, Prediction& right) const {
        auto const shared = solveRiemannProblem(left.right, right.left, 0);
        correct(left, 1, left.right.flux(0), shared);
        correct(right, 0, right.left.flux(0), shared);
    }

    void correct(Prediction& p, int side, State const& physical, State const& numerical) const {
        double const scale = side == 0 ? scale_ : -scale_;
        for (int f = 0; f < fields; ++f) {
            auto const lift = DG::lift(side, {scale * (numerical[f] - physical[f])});
            for (int i = 0; i < N; ++i) {
                p.rhs[f][i] += lift[i];
            }
        }
    }
};

}    // namespace implicit_ader
