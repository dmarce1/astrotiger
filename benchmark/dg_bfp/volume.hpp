#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "dg/dg_transforms.hpp"
#include "fused.hpp"
#include "optimized.hpp"

namespace fused_dg {
inline constexpr int order = 3;
inline constexpr auto rule = Quadrature::gaussLobatto;
using Matrices = typename DgKernels<double, 2, order, rule>::Q;
inline constexpr int width = Matrices::synthesis.size();

template <int D>
inline constexpr int modes = kModeSize<D, order>;
template <int D>
inline constexpr int outputs = kDerivativeSize<D, order>;

enum class Policy { scalar, separate, fused, exact, optimized, guarded, specialized };
template <Policy P>
using Value = std::conditional_t<P == Policy::scalar, double, Block>;

template <Policy P, auto const& matrix>
inline auto const rows = [] {
    if constexpr (P == Policy::scalar) {
        return dg_detail::coefficients<double, matrix>;
    } else {
        std::array<std::array<Weight, matrix[0].size()>, matrix.size()> result{};
        for (std::size_t j = 0; j < matrix.size(); ++j) {
            for (std::size_t k = 0; k < matrix[j].size(); ++k) {
                result[j][k] = weight(static_cast<double>(matrix[j][k]));
            }
        }
        return result;
    }
}();

// A baseline with the same rounded weights and a separate rounding after
// every block product and addition, as in the earlier arithmetic probe.
inline Block times(Block const& x, Weight a) {
    Block w;
    w.exponent = a.e;
    w.mantissa.fill(a.m);
    return x * w;
}

template <Policy P, bool synthesis, std::size_t N>
Value<P> applyRow(std::array<Value<P> const*, N> const& x, auto const& w) {
    if constexpr (synthesis && N == 1) {
        return *x[0];    // The zeroth Legendre polynomial is identically one.
    } else if constexpr (P == Policy::scalar) {
        double y = w[0] * *x[0];
        for (std::size_t k = 1; k < N; ++k) {
            y = std::fma(w[k], *x[k], y);
        }
        return y;
    } else if constexpr (P == Policy::separate) {
        Block y = synthesis ? *x[0] : times(*x[0], w[0]);
        for (std::size_t k = 1; k < N; ++k) {
            if (synthesis && w[k].e == -30 && w[k].m == (1 << 30)) {
                y += *x[k];
            } else if (synthesis && w[k].e == -30 && w[k].m == -(1 << 30)) {
                y -= *x[k];
            } else {
                y += times(*x[k], w[k]);
            }
        }
        return y;
    } else if constexpr (P == Policy::exact) {
        return exact(x, w.data());
    } else {
        return fused(x, w.data());
    }
}

// Pairing depends on these exact identities before coefficient quantization.
static_assert(order == 3 && width == 4);
static_assert([] {
    auto const& w = Matrices::synthesis;
    for (int i = 0; i < width; ++i) {
        if (w[i][0] != 1 || w[i][1] != -w[width - 1 - i][1] || w[i][2] != w[width - 1 - i][2]) {
            return false;
        }
    }
    return w[3][1] == 1 && w[3][2] == 1;
}());

// Verify the binary64 inputs round strictly inside the selected bins.
// A change to the quadrature or normalization must revisit the fixed rows.
template <bool derivative, bool odd>
consteval bool checkWeights() {
    constexpr auto w = optimized::weights<derivative, odd>;
    constexpr auto row = derivative ? Matrices::derivative[odd] : Matrices::analysis[odd];
    for (int j = 0; j < width; ++j) {
        auto const a = w[j == 1 || j == 2];
        double const scaled = double(row[j]) * double(std::int64_t(1) << -a.e);
        double const delta = scaled - (odd && j < 2 ? -a.m : a.m);
        if (a.m < (1 << 30) || !(delta > -0.5 && delta < 0.5)) {
            return false;
        }
    }
    return true;
}
static_assert(checkWeights<false, false>() && checkWeights<false, true>() &&
    checkWeights<true, false>() && checkWeights<true, true>());

// Same graded slices and axis order as expandTotal.
template <Policy P, int D, bool defer = false>
[[gnu::always_inline]] inline void expandLines(Value<P> const* input, auto& partial) {
    using Lines = dg_detail::ModeLines<D, order, Degree::total>;
    dg_detail::forEachLine(std::make_integer_sequence<int, Lines::count>{}, [&]<int j>() {
        constexpr int length = Lines::length(0, j);
        std::array<Value<P> const*, length> x;
        for (int k = 0; k < length; ++k) {
            x[k] = input + Lines::template index<0>(j, k);
        }
        auto const& w = rows<P, Matrices::synthesis>;
        if constexpr (length > 1 &&
            (P == Policy::optimized || P == Policy::guarded || P == Policy::specialized)) {
            optimized::pair<true, length, P == Policy::guarded, P == Policy::specialized>(
                partial[0][j], partial[3][j], x, w[0].data(), w[3].data());
            optimized::pair<false, length, P == Policy::guarded, P == Policy::specialized, defer>(
                partial[1][j], partial[2][j], x, w[1].data(), w[2].data());
        } else {
            for (int i = 0; i < width; ++i) {
                partial[i][j] = applyRow<P, true>(x, w[i]);
            }
        }
    });
}

template <Policy P, int D>
void synthesize(Value<P> const* input, Value<P>* output) {
    using Lines = dg_detail::ModeLines<D, order, Degree::total>;
    std::array<std::array<Value<P>, Lines::count>, width> partial;
    expandLines<P, D>(input, partial);
    for (int i = 0; i < width; ++i) {
        if constexpr (D == 1) {
            output[i] = partial[i][0];
        } else {
            synthesize<P, D - 1>(partial[i].data(), output + i * ipow(width, D - 1));
        }
    }
}

template <Policy P, int D, bool normal, bool defer = false>
[[gnu::always_inline]] inline void contractLines(auto const& read, Value<P>* output) {
    using Lines = dg_detail::ModeLines<D, order - 1, Degree::total>;
    for (int j = 0; j < Lines::count; ++j) {
        std::array<Value<P> const*, width> x;
        for (int i = 0; i < width; ++i) {
            x[i] = read(i, j);
        }
        for (int k = 0; k < Lines::length(0, j); ++k) {
            auto const& row =
                normal ? rows<P, Matrices::derivative>[k] : rows<P, Matrices::analysis>[k];
            auto& target = output[Lines::template index<0>(j, k)];
            if constexpr (P == Policy::specialized) {
                if (k == 0) {
                    optimized::projectFixed<normal, false, defer && !normal>(target, x, row.data());
                } else {
                    optimized::projectFixed<normal, true>(target, x, row.data());
                }
            } else if constexpr (P == Policy::optimized || P == Policy::guarded) {
                optimized::projectRow<P == Policy::guarded>(target, x, row.data());
            } else {
                target = applyRow<P, false>(x, row);
            }
        }
    }
}

// Contract the trailing axes first. The last contraction applies the weak
// derivative in axis 0, using the unmodified Lobatto quadrature weights.
template <Policy P, int D, bool normal = true>
void project(Value<P> const* input, Value<P>* output) {
    using Lines = dg_detail::ModeLines<D, order - 1, Degree::total>;
    constexpr int count = Lines::count;
    std::array<Value<P>, D == 1 ? 0 : width * count> partial;
    if constexpr (D > 1) {
        for (int i = 0; i < width; ++i) {
            project<P, D - 1, false>(input + i * ipow(width, D - 1), partial.data() + i * count);
        }
        input = partial.data();
    }
    contractLines<P, D, normal>([&](int i, int j) { return input + j + i * count; }, output);
}

// One scratch slice per axis, initialized once for the entire field. A
// child consumes its input completely before overwriting the same slice
// with the shorter projected prefix. Only four nodal blocks are live.
template <int D>
struct Stream {
    using Lines = dg_detail::ModeLines<D, order, Degree::total>;
    std::array<std::array<Block, Lines::count>, width> slice;
    struct Leaf {};
    [[no_unique_address]] std::conditional_t<D == 1, Leaf, Stream<D - 1>> child;

    template <bool normal = true>
    void apply(Block const* input, Block* output) {
        constexpr auto p = Policy::specialized;
        expandLines<p, D, true>(input, slice);
        if constexpr (D == 1) {
            static_assert(!normal && Lines::count == 1 && outputs<1> == 2);
            std::array<Block const*, width> x;
            for (int i = 0; i < width; ++i) {
                optimized::squareHalf(slice[i][0]);
                x[i] = &slice[i][0];
            }
            auto const& w = rows<p, Matrices::analysis>;
            optimized::projectFlux(output[0], output[1], x, w[0].data(), w[1].data());
        } else {
            static_assert(outputs<D - 1> <= Lines::count);
            for (auto& row : slice) {
                child.template apply<false>(row.data(), row.data());
            }
            contractLines<p, D, normal, true>([&](int i, int j) { return &slice[i][j]; }, output);
        }
    }
};

template <Policy P, int D>
auto volume(std::array<Value<P>, modes<D>> const& input) {
    std::array<Value<P>, kNodeSize<D, order, rule>> nodes;
    synthesize<P, D>(input.data(), nodes.data());
    for (auto& x : nodes) {
        if constexpr (P == Policy::scalar) {
            x = x * x * 0.5;
        } else if constexpr (P == Policy::guarded || P == Policy::specialized) {
            optimized::squareHalf(x);
        } else {
            optimized::genericFlux(x);
        }
    }
    std::array<Value<P>, outputs<D>> result;
    project<P, D>(nodes.data(), result.data());
    return result;
}

}    // namespace fused_dg
