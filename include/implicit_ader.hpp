// Cell-local CK predictor. N time orders, N spatial Gauss points. The
// production RK solvers do not use this experiment.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>

#include "dg/dg_nodal.hpp"

namespace implicit_ader {

// Re-expand the pure forward coefficient t^m in s=1-t. No source is
// evaluated at the old endpoint.
constexpr int shiftFactor(int m, int j) {
    return (j % 2 ? -1 : 1) * binco(m, j);
}

// Linear flux F and stationary scattering -Z u/dt. Build the endpoint
// and time-average maps once for the whole grid. D = dt d/dx is nilpotent
// on this cell's degree N-1 polynomial, so only D^0,...,D^(N-1) occur.
template <int N, typename State>
class LinearDecay {
    static constexpr int fields = State::fieldCount();
    using Vector = std::array<double, fields>;
    using Matrix = std::array<Vector, fields>;
    std::array<Matrix, N> endpoint_{}, mean_{};
    Vector inverse_{};

    static Vector flux(Vector const& v) {
        State point;
        for (int f = 0; f < fields; ++f) {
            point[f] = v[f];
        }
        return point.flux(0);
    }

    // Homogeneous solution of (j+1) r[j+1] = z r[j], normalized
    // to unit sum. Scale from the large end for optically thick cells.
    using Coefficients = std::array<double, N + 1>;
    static Coefficients weights(double z) {
        Coefficients a{};
        double sum = 1;
        if (z <= N) {
            a[0] = 1;
            for (int j = 1; j <= N; ++j) {
                a[j] = a[j - 1] * (z / j);
                sum += a[j];
            }
        } else {
            a[N] = 1;
            for (int j = N; j > 0; --j) {
                a[j - 1] = a[j] * (j / z);
                sum += a[j - 1];
            }
        }
        for (auto& x : a) {
            x /= sum;
        }
        return a;
    }

public:
    explicit LinearDecay(double depth) {
        if (!(depth >= 0 && std::isfinite(depth))) {
            throw std::invalid_argument("Invalid relaxation depth");
        }
        auto const free = weights(0), damped = weights(depth);
        inverse_.fill(damped[0]);
        inverse_[State::kEnergyIndex] = 1;

        for (int input = 0; input < fields; ++input) {
            // W_m = (-F)^m/m! applied to a unit input. For each power of D,
            // R(s) = V(s) - W_m (1-s)^m contains every source-dependent term.
            Vector w{};
            w[input] = 1;
            std::array<Vector, N> previous{};
            for (int m = 0; m < N; ++m) {
                // (j+1) R_{m,j+1} = F R_{m-1,j} + Z V_{m,j}. Solve a
                // particular recurrence in the direction with bounded growth.
                std::array<Vector, N> transport;
                for (int j = 0; j < N; ++j) {
                    transport[j] = flux(previous[j]);
                }
                for (int f = 0; f < fields; ++f) {
                    bool const energy = f == State::kEnergyIndex;
                    double const z = energy ? 0 : depth;
                    auto const& a = energy ? free : damped;
                    Coefficients r{};
                    double sum = 0;
                    if (z <= N) {
                        for (int j = 0; j < N; ++j) {
                            double const v = r[j] + shiftFactor(m, j) * w[f];
                            r[j + 1] = (transport[j][f] + z * v) / (j + 1);
                            sum += r[j + 1];
                        }
                    } else {
                        for (int j = N - 1; j >= 0; --j) {
                            r[j] = ((j + 1) * r[j + 1] - transport[j][f]) / z -
                                shiftFactor(m, j) * w[f];
                            sum += r[j];
                        }
                    }
                    // Add the homogeneous solution that makes R(1)=0.
                    for (int j = 0; j <= N; ++j) {
                        r[j] -= sum * a[j];
                    }
                    double mean = z <= N ? w[f] / (m + 1) : 0.;
                    for (int j = 0; j < N; ++j) {
                        previous[j][f] = r[j];
                        // For large z, recover V from the recurrence to avoid
                        // cancellation between the free wave and its correction.
                        double const v = z <= N ? r[j] + shiftFactor(m, j) * w[f] :
                                                  ((j + 1) * r[j + 1] - transport[j][f]) / z;
                        if (j == 0) {
                            endpoint_[m][f][input] = v;
                        }
                        mean += (z <= N ? r[j] : v) / (j + 1);
                    }
                    mean_[m][f][input] = mean;
                }
                if (m + 1 < N) {
                    w = flux(w);
                    for (auto& x : w) {
                        x /= -(m + 1);
                    }
                }
            }
        }
    }

    void predict(auto const& initial, double scale, auto& endpoint, auto& mean) const {
        using DG = DgNodal<double, 1, N>;
        for (int g = 0; g < fields; ++g) {
            auto v = initial[g];
            for (int m = 0; m < N; ++m) {
                for (int f = 0; f < fields; ++f) {
                    double const a = endpoint_[m][f][g], b = mean_[m][f][g];
                    if (a == 0 && b == 0) {
                        continue;
                    }
                    for (int i = 0; i < N; ++i) {
                        endpoint[f][i] = std::fma(a, v[i], endpoint[f][i]);
                        mean[f][i] = std::fma(b, v[i], mean[f][i]);
                    }
                }
                if (m + 1 < N) {
                    v = DG::strongDerivative(0, v);
                    for (auto& x : v) {
                        x *= scale;
                    }
                }
            }
        }
    }

    // Keep predictor gradients fixed during face correction. The undamped
    // energy sees the entire lift, and drag sees the local source inverse.
    double correct(int f, double local, double lift) const {
        return local + inverse_[f] * lift;
    }
};

template <int N, typename State, typename Predictor = LinearDecay<N, State>>
class Step {
    static_assert(N >= 1);
    static constexpr int fields = State::fieldCount();
    double scale_;
    Predictor predictor_;

public:
    using DG = DgNodal<double, 1, N>;
    using Cell = std::array<typename DG::Volume, fields>;

    struct Prediction {
        Cell local{};
        State left, right;
    };

    Step(double dtOverDx, double depth)
      : scale_(2 * dtOverDx)
      , predictor_(depth) {}

    Prediction predict(Cell const& u) const {
        Prediction p;
        Cell average{};
        predictor_.predict(u, scale_, p.local, average);
        for (int f = 0; f < fields; ++f) {
            p.left[f] = DG::trace(0, average[f])[0];
            p.right[f] = DG::trace(1, average[f])[0];
        }
        return p;
    }

    Cell endpoint(Prediction const& p) const {
        return p.local;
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
                p.local[f][i] = predictor_.correct(f, p.local[f][i], lift[i]);
            }
        }
    }
};

}    // namespace implicit_ader
