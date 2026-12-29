// Local space-time predictor for the LGL nodal DG solver.
#pragma once

#include <array>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#include "nodal_hydro.hpp"

namespace nodal::detail {

template <int D, int N>
struct AderPredictor {
    template <typename V>
    using Element = std::array<State<D, V>, ipow(N, D)>;

    using Time = DgNodal<double, 1, N, Quadrature::gaussLegendre>;
    static constexpr auto weights = [] {
        auto w = Time::weights;
        for (double &v : w) {
            v *= 0.5;
        }
        return w;
    }();

    // Average the time interpolant of the flux over subinterval s of m.
    // The Gauss rule on the mapped interval integrates every basis polynomial
    // exactly. Individual entries can be negative, but the row sums to one.
    static constexpr std::array<double, N> intervalWeights(int s, int m) {
        std::array<double, N> row{};
        for (int k = 0; k < N; ++k) {
            double const x = (2.0 * s + 1 + Time::nodes[k]) / m - 1;
            for (int i = 0; i < N; ++i) {
                double term = weights[k];
                for (int j = 0; j < N; ++j) {
                    if (i != j) {
                        term *= (x - Time::nodes[j]) / (Time::nodes[i] - Time::nodes[j]);
                    }
                }
                row[i] += term;
            }
        }
        return row;
    }

private:
    // Weak time solve on [-1,1], Dumbser et al., arXiv:1406.7416, Eq. (14).
    // The mappings of time and space leave a common factor dt/h.
    static constexpr auto integral = [] {
        using A = dg_detail::NodalMatrices<N, Quadrature::gaussLegendre>;
        auto matrix = dg_detail::multiply(A::liftRight, A::right);
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                matrix[i][j] -= A::weak[i][j];
            }
        }
        return dg_detail::inverse(matrix);
    }();

    // Subtract the constant part before differentiating, just as in
    // the conservative DG target. Visit stride-one lines first.
    template <typename V>
    static void differentiate(Element<V> &result, std::array<State<D, V>, N> const &flux,
        int start, int stride) {
        for (int f = 0; f < State<D, V>::kFields; ++f) {
            std::array<V, N> values;
            for (int k = 0; k < N; ++k) {
                values[k] = flux[k][f] - flux[0][f];
            }
            auto const derivative = Line<N, V>::strongDerivative(0, values);
            for (int k = 0; k < N; ++k) {
                if (stride == 1) {
                    result[start + k][f] = derivative[k];
                } else {
                    result[start + k * stride][f] += derivative[k];
                }
            }
        }
    }

public:
    // Input and output may alias. For planar Q3, accumulate the first
    // derivative in each consumed row. Keep the other fluxes transposed in
    // the old divergence scratch so both directions share one gas recovery.
    template <typename V>
    static void divergence(Element<V> const &u, Element<V> &result) {
        using LineFlux = std::array<State<D, V>, N>;
        if constexpr (D == 2 && N == 4) {
            std::array<LineFlux, N> columns;
            for (int i = 0; i < N; ++i) {
                LineFlux row;
                for (int j = 0; j < N; ++j) {
                    auto const flux = u[i * N + j].planarFluxes();
                    columns[j][i] = flux[0];
                    row[j] = flux[1];
                }
                differentiate<V>(result, row, i * N, 1);
            }
            for (int j = 0; j < N; ++j) {
                differentiate<V>(result, columns[j], j, N);
            }
        } else {
            Element<V> scratch;
            FluxCorrection<D, N>::forEachLine([&](int axis, int start, int stride) {
                LineFlux flux;
                for (int k = 0; k < N; ++k) {
                    flux[k] = u[start + k * stride].flux(axis);
                }
                differentiate<V>(scratch, flux, start, stride);
            });
            result = scratch;
        }
    }

    template <typename V>
    static auto predict(Element<V> const &initial, double dtOverH, size_t &fallbacks)
        -> std::array<Element<V>, N> {
        std::array<Element<V>, N> q;
        auto const uniform = [&] {
            for (size_t i = 1; i < initial.size(); ++i) {
                for (int f = 0; f < State<D, V>::kFields; ++f) {
                    if (!sx::all_of(initial[i][f] == initial[0][f])) {
                        return false;
                    }
                }
            }
            return true;
        };
        if (N == 1 || uniform()) {
            q.fill(initial);
            return q;
        }

        decltype(V{} > 0.0) failed(false);
        for (int sweep = 1; sweep < N; ++sweep) {
            if (sweep == 1) {
                // Sweep one starts constant in time. Integrate its divergence exactly.
                // Use the first time slice as scratch, writing it last.
                divergence<V>(initial, q[0]);
                for (int t = N - 1; t >= 0; --t) {
                    double const scale = dtOverH * (1 + Time::nodes[t]);
                    for (size_t i = 0; i < initial.size(); ++i) {
                        for (int f = 0; f < State<D, V>::kFields; ++f) {
                            q[t][i][f] =
                                dg_detail::multiplyAdd(-scale, q[0][i][f], initial[i][f]);
                        }
                    }
                }
            } else {
                // Reuse each time slice for its divergence. The time solve
                // then needs only a single column of scratch per field.
                for (auto &slice : q) {
                    divergence<V>(slice, slice);
                }
                for (size_t i = 0; i < initial.size(); ++i) {
                    for (int f = 0; f < State<D, V>::kFields; ++f) {
                        std::array<V, N> column;
                        for (int t = 0; t < N; ++t) {
                            column[t] = q[t][i][f];
                        }
                        for (int t = 0; t < N; ++t) {
                            auto const &row = dg_detail::coefficients<double, integral>[t];
                            q[t][i][f] = dg_detail::multiplyAdd(
                                -dtOverH, dg_detail::dot(row, column.data()), initial[i][f]);
                        }
                    }
                }
            }

            // A failed lane keeps its original spatial polynomial at every
            // time node, including in all subsequent flux evaluations.
            for (auto const &slice : q) {
                for (auto const &u : slice) {
                    double constexpr max = std::numeric_limits<double>::max();
                    auto const valid = u.getDensity() > 0 && u.getDensity() <= max &&
                        u.getTau() > 0 && u.getTau() <= max && u.getEnergy() <= max;
                    V const irho = 1.0 / select(valid, u.getDensity(), V(1));
                    failed |= !(valid && u.energyResidual(irho) > 0);
                }
            }
            if (sx::any_of(failed)) {
                for (auto &slice : q) {
                    for (size_t i = 0; i < initial.size(); ++i) {
                        for (int f = 0; f < State<D, V>::kFields; ++f) {
                            sx::where(failed, slice[i][f]) = initial[i][f];
                        }
                    }
                }
                if (sx::all_of(failed)) {
                    break;
                }
            }
        }
        fallbacks += sx::popcount(failed);
        return q;
    }
};

}    // namespace nodal::detail
