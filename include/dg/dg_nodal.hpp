// N-point collocation on [-1,1]. The mass is the diagonal quadrature mass.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <tuple>

#include "dg/dg_sweep.hpp"

namespace dg_detail {

template <int N, Quadrature rule>
struct NodalMatrices {
    using Q = QuadratureMatrices<N, N, rule>;
    using Grid = Rule<N, rule>;
    using Basis = BasisMatrices<N>;

    static constexpr auto toSubcell = multiply(Basis::subcell, Q::analysis);
    static constexpr auto fromSubcell = multiply(Q::synthesis, inverse(Basis::subcell));
    static constexpr auto toBernstein = multiply(Basis::bernstein, Q::analysis);
    static constexpr auto fromBernstein = multiply(Q::synthesis, inverse(Basis::bernstein));

    static constexpr auto strong = [] {
        Matrix<N> d{};
        for (int i = 0; i < N; ++i) {
            for (int k = 1; k < N; ++k) {
                d[i][k] = legendreDerivative(k, Grid::nodes[i]);
            }
        }
        return multiply(d, Q::analysis);
    }();

    static constexpr auto weak = [] {
        Matrix<N> d{};
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                d[i][j] = strong[j][i] * Grid::weights[j] / Grid::weights[i];
            }
        }
        return d;
    }();

    // Interpolate in the normal direction at all N+1 uniform subcell faces.
    static constexpr auto interfaces = [] {
        Matrix<N + 1, N> values{};
        for (int i = 0; i <= N; ++i) {
            for (int k = 0; k < N; ++k) {
                values[i][k] = legendre(k, 2.0L * i / N - 1);
            }
        }
        auto result = multiply(values, Q::analysis);
        if constexpr (rule == Quadrature::gaussLobatto) {
            result.front() = {};
            result.back() = {};
            result.front().front() = 1;
            result.back().back() = 1;
        }
        return result;
    }();

    static constexpr Matrix<1, N> left{interfaces.front()};
    static constexpr Matrix<1, N> right{interfaces.back()};
    static constexpr auto lift = [](auto const& trace) {
        Matrix<N, 1> result{};
        for (int i = 0; i < N; ++i) {
            result[i][0] = trace[0][i] / Grid::weights[i];
        }
        return result;
    };
    static constexpr auto liftLeft = lift(left);
    static constexpr auto liftRight = lift(right);
    static constexpr auto projectedLeft = multiply(toSubcell, liftLeft);
    static constexpr auto projectedRight = multiply(toSubcell, liftRight);
    static constexpr auto projectedWeak = multiply(toSubcell, weak);
};

}    // namespace dg_detail

template <typename T, int D, int N, Quadrature rule = Quadrature::gaussLegendre>
struct DgNodal {
    static_assert(D >= 0 && N > 0);
    using Volume = std::array<T, kSquareSize<D, N>>;
    using Face = std::array<T, kSquareSize<(D > 0 ? D - 1 : 0), N>>;
    using Interfaces = std::array<T, (N + 1) * std::tuple_size_v<Face>>;

    static constexpr auto nodes = dg_detail::narrow<T>(dg_detail::Rule<N, rule>::nodes);
    static constexpr auto weights = dg_detail::narrow<T>(dg_detail::Rule<N, rule>::weights);

private:
    using Q = dg_detail::QuadratureMatrices<N, N, rule>;
    using A = dg_detail::NodalMatrices<N, rule>;
    using Scalar = dg_detail::Scalar<T>;
    template <Placement p>
    using Input = dg_detail::BufferInput<p, T, kSquareSize<D, N>>;

    template <auto const& matrix, Placement p>
    static decltype(auto) transform(Input<p> data) {
        return dg_detail::mapBuffer<p, T, kSquareSize<D, N>>(
            data, dg_detail::tensorMap<D, matrix, T>);
    }

    template <auto const& matrix, Placement p, bool zeroSum = false>
    static decltype(auto) derivative(dg::Axis axis, Input<p> data) {
        return dg_detail::mapBuffer<p, T, kSquareSize<D, N>>(
            data, [axis](T const* input, T* output) {
                dg_detail::axisSweep<D, N, matrix, zeroSum>(axis, input, output);
            });
    }

    template <auto const& left, auto const& right>
    static Volume liftFace(dg::Face face, Face const& data) {
        Volume result;
        dg::Axis const axis = dg::face2axis(face);
        if (dg::face2sign(face) < 0) {
            dg_detail::axisSweep<D, N, left>(axis, data.data(), result.data());
        } else {
            dg_detail::axisSweep<D, N, right>(axis, data.data(), result.data());
        }
        return result;
    }

    // Quadrature products need no table of N^D weights.
    template <bool invert = false>
    static Scalar weight(int i) {
        static constexpr auto factors = [] {
            auto result = weights;
            if constexpr (invert) {
                for (auto& w : result) {
                    w = Scalar(1) / w;
                }
            }
            return result;
        }();
        Scalar w = 1;
        for (int d = 0; d < D; ++d) {
            w *= factors[i % N];
            i /= N;
        }
        return w;
    }

    template <bool invert, Placement p>
    static decltype(auto) scale(Input<p> data) {
        return dg_detail::mapBuffer<p, T, kSquareSize<D, N>>(data, [](T const* input, T* output) {
            for (int i = 0; i < kSquareSize<D, N>; ++i) {
                output[i] = weight<invert>(i) * input[i];
            }
        });
    }

public:
    template <Placement p = Placement::outOfPlace>
    static decltype(auto) toLegendre(Input<p> data) {
        return transform<Q::analysis, p>(data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) fromLegendre(Input<p> data) {
        return transform<Q::synthesis, p>(data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) toBernstein(Input<p> data) {
        return transform<A::toBernstein, p>(data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) fromBernstein(Input<p> data) {
        return transform<A::fromBernstein, p>(data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) toSubcell(Input<p> data) {
        return transform<A::toSubcell, p>(data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) fromSubcell(Input<p> data) {
        return transform<A::fromSubcell, p>(data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) mass(Input<p> data) {
        return scale<false, p>(data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) inverseMass(Input<p> data) {
        return scale<true, p>(data);
    }

    static T mean(Volume const& data) {
        // Preserve constants exactly, even when individual weighted samples
        // would underflow or the quadrature weights round to slightly above one.
        using std::experimental::where;
        decltype(data[0] == data[0]) constant(true);
        for (size_t i = 1; i < data.size(); ++i) {
            constant = constant && data[i] == data[0];
            if (std::experimental::none_of(constant)) {
                break;
            }
        }
        if (std::experimental::all_of(constant)) {
            return data[0];
        }
        constexpr Scalar inverseVolume = Scalar(1) / ipow(2, D);
        T sum(0);
        for (int i = 0; i < kSquareSize<D, N>; ++i) {
            T value = data[i];
            where(constant, value) = T(0);
            sum += (weight(i) * inverseVolume) * value;
        }
        // A subnormal mean can survive even when its weighted samples
        // individually round to zero. Retry just those lanes at a scale
        // that lifts the smallest sample into the normal range.
        using std::abs;
        auto tiny = !constant && abs(sum) < std::numeric_limits<Scalar>::min();
        if (std::experimental::any_of(tiny)) [[unlikely]] {
            constexpr Scalar eps = std::numeric_limits<Scalar>::epsilon();
            T scaled(0);
            for (int i = 0; i < kSquareSize<D, N>; ++i) {
                // Cancellation of large numbers is not underflow.
                tiny = tiny && abs(data[i]) < Scalar(1);
                if (std::experimental::none_of(tiny)) {
                    break;
                }
                T sample(0);
                where(tiny, sample) = data[i];
                scaled += (weight(i) * inverseVolume) * (sample * (Scalar(1) / eps));
            }
            where(tiny, sum) = scaled * eps;
        }
        where(constant, sum) = data[0];
        return sum;
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) strongDerivative(dg::Axis axis, Input<p> data) {
        return derivative<A::strong, p, true>(axis, data);
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) weakDerivative(dg::Axis axis, Input<p> data) {
        return derivative<A::weak, p>(axis, data);
    }

    static Face trace(dg::Face face, Volume const& data) {
        Face result;
        dg::Axis const axis = dg::face2axis(face);
        if (dg::face2sign(face) < 0) {
            dg_detail::axisSweep<D, N, A::left>(axis, data.data(), result.data());
        } else {
            dg_detail::axisSweep<D, N, A::right>(axis, data.data(), result.data());
        }
        return result;
    }

    static Volume lift(dg::Face face, Face const& data) {
        return liftFace<A::liftLeft, A::liftRight>(face, data);
    }

    // Markert et al. (2023), Eqs. (41), (48) and (A6)–(A10).
    static Interfaces subcellTraces(dg::Axis axis, Volume const& data) {
        Interfaces result;
        T const* input = data.data();
        for (int d = D - 1; d >= 0; --d) {
            if (d != axis) {
                dg_detail::axisSweep<D, N, A::toSubcell>(d, input, result.data());
                input = result.data();
            }
        }
        dg_detail::axisSweep<D, N, A::interfaces>(axis, input, result.data());
        return result;
    }

    template <Placement p = Placement::outOfPlace>
    static decltype(auto) projectedDerivative(dg::Axis axis, Input<p> flux) {
        return dg_detail::mapBuffer<p, T, kSquareSize<D, N>>(
            flux, [axis](T const* input, T* output) {
                dg_detail::axisSweep<D, N, A::projectedWeak>(axis, input, output);
                for (int d = D - 1; d >= 0; --d) {
                    if (d != axis) {
                        dg_detail::axisSweep<D, N, A::toSubcell>(d, output, output);
                    }
                }
            });
    }

    // Tangential reconstruction and projection cancel for face averages.
    static Volume projectedLift(dg::Face face, Face const& averages) {
        return liftFace<A::projectedLeft, A::projectedRight>(face, averages);
    }

    static Volume fluxDifference(dg::Axis axis, Interfaces const& flux) {
        assert(axis >= 0 && axis < D);
        Volume result;
        int const stride = ipow(N, D - 1 - axis);
        for (int b = 0; b < ipow(N, int(axis)); ++b) {
            for (int j = 0; j < N * stride; ++j) {
                int const i = b * (N + 1) * stride + j;
                result[b * N * stride + j] = flux[i + stride] - flux[i];
            }
        }
        return result;
    }

    static T variation(dg::Axis axis, Volume const& data) {
        assert(axis >= 0 && axis < D);
        using std::abs;
        int const stride = ipow(N, D - 1 - axis);
        T sum(0);
        for (int b = 0; b < ipow(N, int(axis)); ++b) {
            for (int j = 0; j < stride; ++j) {
                int const start = b * N * stride + j;
                dg_detail::strongLine<A::strong>(data.data() + start, stride, [&](int i, T slope) {
                    sum += weight(start + i * stride) * abs(slope);
                });
            }
        }
        return sum;
    }

    static void rescale(Volume& data, T const& average, T beta) {
        using std::fma;
        T const bias = (T(1) - beta) * average;
        for (auto& x : data) {
            // A fixed point must survive rounding of the separate bias.
            std::experimental::where(x != average, x) = fma(beta, x, bias);
        }
    }
};
