// Modal operators. All coefficients and modal index maps are computed at compile time.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <span>
#include <utility>

#include "dg/dg_sweep.hpp"
#include "dg/dg_tables.hpp"

namespace stdx = std::experimental;

namespace dg_detail {

// Dispatch once so the stride, offsets and face factors are constants in the kernel.
template <int count, int first = 0>
[[gnu::always_inline]] inline void withIndex(int index, auto const& apply) {
    if constexpr (count == 1) {
        apply.template operator()<first>();
    } else if (index < first + count / 2) {
        withIndex<count / 2, first>(index, apply);
    } else {
        withIndex<count - count / 2, first + count / 2>(index, apply);
    }
}

// A compact slice has shorter lines at higher tangential powers.
// A constant line index exposes both the length and graded offsets to the compiler.
template <int... j>
[[gnu::always_inline]] inline void forEachLine(std::integer_sequence<int, j...>, auto const& body) {
    (body.template operator()<j>(), ...);
}

// Read the compact modes before writing the first output plane. This is
// safe even when the in-place output overwrites the input. Keep increasing
// modal order so Bernstein controls agree with the streaming reductions.
template <int D, int N, auto const& matrix, typename T>
[[gnu::always_inline]] inline void expandTotal(T const* input, T* output) {
    using Lines = ModeLines<D, N, Degree::total>;
    constexpr int width = matrix.size();
    std::array<std::array<T, Lines::count>, width> partial;
    using Indices = std::make_integer_sequence<int, Lines::count>;
    forEachLine(Indices{}, [&]<int j> [[gnu::always_inline]] () {
        constexpr int length = Lines::length(0, j);
#pragma GCC unroll 8
        for (int i = 0; i < width; ++i) {
            auto const& row = coefficients<T, matrix>[i];
            T value = input[Lines::template index<0>(j, 0)];
            for (int k = 1; k < length; ++k) {
                T const x = input[Lines::template index<0>(j, k)];
                if (row[k] == 1) {
                    value += x;
                } else if (row[k] == -1) {
                    value -= x;
                } else if (row[k] != 0) {
                    value = multiplyAdd(row[k], x, value);
                }
            }
            partial[i][j] = value;
        }
    });
    auto const emit = [&] [[gnu::always_inline]] (int i) {
        if constexpr (D == 1) {
            output[i] = partial[i][0];
        } else {
            constexpr int stride = ipow(width, D - 1);
            expandTotal<D - 1, N, matrix>(partial[i].data(), output + i * stride);
        }
    };
    if constexpr (width > N) {
#pragma GCC unroll 8
        for (int i = 0; i < width; ++i) {
            emit(i);
        }
    } else {
        for (int i = 0; i < width; ++i) {
            emit(i);
        }
    }
}

// Stream one coordinate at a time, retaining only the remaining modal slice.
// Fields travel together when streaming Bernstein controls to the M1 limiter.
template <typename T, int D, int N, Degree degree, auto const& matrix, int fields>
void visitValues(auto const& read, auto const& emit) {
    using Lines = ModeLines<D, N, degree>;
    auto const& rows = coefficients<T, matrix>;
    for (auto const& row : rows) {
        std::array<std::array<T, Lines::count>, fields> slice;
        for (int j = 0; j < Lines::count; ++j) {
            int const length = Lines::length(0, j);
            for (int f = 0; f < fields; ++f) {
                T value = read(f, Lines::template index<0>(j, 0));
                for (int k = 1; k < length; ++k) {
                    value = multiplyAdd(row[k], read(f, Lines::template index<0>(j, k)), value);
                }
                slice[f][j] = value;
            }
        }
        if constexpr (D == 1) {
            emit(slice);
        } else {
            visitValues<T, D - 1, N, degree, matrix, fields>(
                [&](int f, int j) { return slice[f][j]; }, emit);
        }
    }
}

template <int D, int N, Degree degree, auto const& matrix, typename T>
void expand(T const* input, T* output) {
    constexpr int width = matrix.size();
    if constexpr (degree == Degree::tensor) {
#pragma GCC unroll 4
        for (int d = 0; d < D; ++d) {
            sweep<matrix>(ipow(width, d), ipow(N, D - 1 - d), d == 0 ? input : output, output);
        }
    } else {
        expandTotal<D, N, matrix>(input, output);
    }
}

// The quadrature rows include a factor of 1/2. Collect all D
// factors on the innermost line so the outer sums can use unit weights.
// Scaling before summing also keeps a constant field near max() finite.
template <auto const& matrix, int denominator>
inline constexpr auto analysisRows = [] {
    auto rows = matrix;
    for (auto& row : rows) {
        for (auto& entry : row) {
            entry *= 2.0L / denominator;
        }
    }
    return rows;
}();

// Contract each trailing block to its graded prefix before processing this
// coordinate. The normal derivative uses the same indexing with one less degree.
template <int D, int limit, auto const& analysis, auto const& normal,
    bool normalize = false, int dimensions = D, typename T>
[[gnu::always_inline]] inline void contractTotal(T const* input, T* output, int axis) {
    using Lines = ModeLines<D, limit, Degree::total>;
    constexpr int width = analysis[0].size();
    constexpr int count = Lines::count;
    // Recursive calls write into their parent's scratch. Only a top-level
    // one-dimensional transform may overwrite the line it is reading.
    constexpr bool readInput = D == 1 && D < dimensions;
    std::array<T, readInput ? 0 : width * count> partial;
    if constexpr (D == 1 && !readInput) {
        // Keep SIMD elements intact. A bulk copy can split a single pack
        // into multiple stores and force a reload from the stack.
#pragma GCC unroll 8
        for (int i = 0; i < width; ++i) {
            partial[i] = input[i];
        }
    } else if constexpr (D > 1) {
        constexpr int stride = ipow(width, D - 1);
        for (int i = 0; i < width; ++i) {
            contractTotal<D - 1, limit, analysis, normal, normalize, dimensions>(
                input + i * stride, partial.data() + i * count, axis - 1);
        }
    }
    using Indices = std::make_integer_sequence<int, count>;
    forEachLine(Indices{}, [&]<int j> [[gnu::always_inline]] () {
        constexpr int length = Lines::length(0, j);
#pragma GCC unroll 8
        for (int k = 0; k < length; ++k) {
            auto const* x = (readInput ? input : partial.data()) + j;
            if constexpr (normalize) {
                constexpr int denominator = D == 1 ? ipow(2, dimensions) : 1;
                auto const& row = axis == 0 ? coefficients<T, analysisRows<normal, denominator>>[k] :
                                              coefficients<T, analysisRows<analysis, denominator>>[k];
                T value = row[0] * x[0];
#pragma GCC unroll 8
                for (int i = 1; i < width; ++i) {
                    T const sample = x[i * count];
                    if (row[i] == 1) {
                        value += sample;
                    } else if (row[i] == -1) {
                        value -= sample;
                    } else {
                        value = multiplyAdd(row[i], sample, value);
                    }
                }
                output[Lines::template index<0>(j, k)] = value;
            } else {
                auto const& row =
                    axis == 0 ? coefficients<T, normal>[k] : coefficients<T, analysis>[k];
                output[Lines::template index<0>(j, k)] = dot(row, x, count);
            }
        }
    });
}

template <int D, int N, Degree degree, auto const& analysis, auto const& normal = analysis,
    typename T>
void contract(T const* input, T* output, int axis = -1) {
    constexpr int width = analysis[0].size();
    constexpr int reduced = normal.size();
    if constexpr (degree == Degree::total) {
        contractTotal<D, reduced, analysis, normal>(input, output, axis);
    } else if constexpr (D == 1) {
        sweep<normal>(1, 1, input, output);
    } else if constexpr (width == N && reduced == N) {
        tensorMap<D, analysis>(input, output);
    } else {
        // Contract the differentiated axis first. Only disjoint overintegrated
        // multidimensional contractions need more storage than their result.
        int const first = axis < 0 ? D - 1 : axis;
        auto const apply = [&](T* work) {
            axisSweep<D, width, normal>(first, input, work);
            int stride = 1;
            for (int d = D - 1; d >= 0; --d) {
                if (d == first) {
                    stride *= reduced;
                    continue;
                }
                int const blocks = first < d ? reduced * ipow(width, d - 1) : ipow(width, d);
                bool const last = d == 0 || (first == 0 && d == 1);
                sweep<analysis>(blocks, stride, work, last ? output : work);
                stride *= N;
            }
        };
        if constexpr (width > N) {
            if (input != output) {
                std::array<T, reduced * ipow(width, D - 1)> scratch;
                apply(scratch.data());
                return;
            }
        }
        apply(output);
    }
}

template <int N>
struct Basis : BasisMatrices<N> {
    using B = BasisMatrices<N>;
    // Project t^j directly onto the shifted Legendre basis. Inverting the
    // alternating Taylor coefficients loses precision at high orders.
    // Hairer & Zbinden (2013), Appendix A, (A.1) and (A.4).
    static constexpr auto fromTaylor = [] {
        Matrix<N> result{};
        for (int j = 0; j < N; ++j) {
            long double moment = 1.L / (j + 1);
            result[0][j] = moment;
            for (int k = 1; k <= j; ++k) {
                moment = moment * (j - k + 1) / (j + k + 1);
                result[k][j] = (2 * k + 1) * moment;
            }
        }
        return result;
    }();
    static constexpr auto fromBernstein = inverse(B::bernstein);
    static constexpr auto fromSubcell = inverse(B::subcell);
    static constexpr auto bernsteinToSubcell = multiply(B::subcell, fromBernstein);
    static constexpr auto subcellToBernstein = multiply(B::bernstein, fromSubcell);
};

}    // namespace dg_detail

template <typename T, int D, int N, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total>
struct DgKernels {
    static_assert(D > 0 && N > 0);
    using Q = dg_detail::QuadratureMatrices<N, N + int(rule == Quadrature::gaussLobatto), rule>;
    using Nodes = std::array<T, kNodeSize<D, N, rule>>;
    static constexpr int modes = kModeSize<D, N, degree>;

    static void analyze(
        Nodes const& input, std::span<T> output, Placement placement = Placement::outOfPlace) {
        assert(dg_detail::validPlacement(placement, input, output, modes, input.size()));
        if constexpr (degree == Degree::total && rule == Quadrature::gaussLobatto) {
            dg_detail::contractTotal<D, N, Q::analysis, Q::analysis, true>(
                input.data(), output.data(), -1);
        } else {
            dg_detail::contract<D, N, degree, Q::analysis>(input.data(), output.data());
        }
    }

    [[gnu::always_inline]] static inline void synthesize(std::span<T const, modes> input, Nodes& output,
        Placement placement = Placement::outOfPlace) {
        assert(dg_detail::validPlacement(placement, input, output, output.size(), output.size()));
        dg_detail::expand<D, N, degree, Q::synthesis>(input.data(), output.data());
    }

    static void derivative(dg::Axis axis, Nodes const& input, std::span<T> output,
        Placement placement = Placement::outOfPlace) {
        assert(axis >= 0 && axis < D);
        assert(dg_detail::validPlacement(
            placement, input, output, kDerivativeSize<D, N, degree>, input.size()));
        if constexpr (N > 1) {
            if constexpr (degree == Degree::total && rule == Quadrature::gaussLegendre) {
                dg_detail::withIndex<D>(axis, [&]<int normal>() {
                    dg_detail::contractTotal<D, N - 1, Q::analysis, Q::derivative, true>(
                        input.data(), output.data(), normal);
                });
            } else {
                dg_detail::contract<D, N, degree, Q::analysis, Q::derivative>(
                    input.data(), output.data(), axis);
            }
        }
    }
};

template <typename T, int D, int N, Degree degree = Degree::total>
struct DgModalKernels {
    static_assert(D > 0 && N > 0);
    using Lines = dg_detail::ModeLines<D, N, degree>;
    using Basis = dg_detail::Basis<N>;
    using Grid = std::array<T, kSquareSize<D, N>>;
    using Modes = std::array<T, kModeSize<D, N, degree>>;
    using Input = std::span<T const, kModeSize<D, N, degree>>;

    // Keep a loop over equal-length tensor lines. Compact lines need constant
    // offsets so the compiler can remove the lookup into the graded index map.
    template <int axis>
    [[gnu::always_inline]] static inline void forModeLines(auto const& body) {
        if constexpr (Lines::full) {
            for (int j = 0; j < Lines::count; ++j) {
                body(j, N);
            }
        } else {
            using Indices = std::make_integer_sequence<int, Lines::count>;
            dg_detail::forEachLine(Indices{}, [&]<int j> [[gnu::always_inline]] () {
                body(j, Lines::length(axis, j));
            });
        }
    }

    // ModeLines maps each face entry and normal power to a volume mode
    // in either the tensor grid or the compact graded layout.
    // Unroll the short face loops so the compiler can fold the mode offsets.
    // Trace reads forward and lift reads backward to protect the shared prefix.
    [[gnu::always_inline]] static inline void trace(
        dg::Face face, Modes const& input, std::span<T, Lines::count> output) {
        assert(face >= 0 && face < 2 * D);
        assert(input.data() == output.data() || dg_detail::disjoint(input, output, output.size()));
        auto const apply = [&]<int f> [[gnu::always_inline]] () {
            constexpr int axis = dg::face2axis(f);
            constexpr int sign = dg::face2sign(f);
#pragma GCC unroll 10
            for (int j = 0; j < Lines::count; ++j) {
                T value = input[Lines::template index<axis>(j, 0)];
                for (int k = 1; k < Lines::length(axis, j); ++k) {
                    T const term = input[Lines::template index<axis>(j, k)];
                    if (k % 2 && sign < 0) {
                        value -= term;
                    } else {
                        value += term;
                    }
                }
                output[j] = value;
            }
        };
        if constexpr (degree == Degree::tensor) {
            if (face == 2 * D - 1) {
                apply.template operator()<2 * D - 1>();
            } else {
                dg_detail::withIndex<2 * D - 1>(face, apply);
            }
        } else {
            dg_detail::withIndex<2 * D>(face, apply);
        }
    }

    [[gnu::always_inline]] static inline void lift(
        dg::Face face, std::span<T const, Lines::count> input, Modes& output) {
        assert(face >= 0 && face < 2 * D);
        assert(input.data() == output.data() || dg_detail::disjoint(input, output, output.size()));
        auto const apply = [&]<int f> [[gnu::always_inline]] () {
            constexpr int axis = dg::face2axis(f);
            constexpr int sign = dg::face2sign(f);
#pragma GCC unroll 10
            for (int j = Lines::count - 1; j >= 0; --j) {
                constexpr int stride = ipow(N, D - 1 - axis);
                int const first = Lines::full ? j + (j / stride) * (N - 1) * stride :
                                                Lines::template index<axis>(j, 0);
                T* const line = output.data() + first;
                T const value = input[j];
                for (int k = 0; k < N; ++k) {
                    if (k >= Lines::length(axis, j)) {
                        break;
                    }
                    auto const factor = dg_detail::Scalar<T>(k + 0.5);
                    T& target =
                        Lines::full ? line[k * stride] : output[Lines::template index<axis>(j, k)];
                    target = (k % 2 && sign < 0 ? -factor : factor) * value;
                }
            }
        };
        if (face == 2 * D - 1) {
            apply.template operator()<2 * D - 1>();
        } else {
            dg_detail::withIndex<2 * D - 1>(face, apply);
        }
    }

    static void legendre2Bernstein(
        Input input, Grid& output, Placement placement = Placement::outOfPlace) {
        assert(dg_detail::validPlacement(placement, input, output, output.size(), output.size()));
        dg_detail::expand<D, N, degree, Basis::bernstein>(input.data(), output.data());
    }

    static void bernstein2Legendre(
        Grid const& input, std::span<T> output, Placement placement = Placement::outOfPlace) {
        assert(dg_detail::validPlacement(placement, input, output, Input::extent, input.size()));
        dg_detail::contract<D, N, degree, Basis::fromBernstein>(input.data(), output.data());
    }

    static void legendre2Subcell(
        Input input, Grid& output, Placement placement = Placement::outOfPlace) {
        assert(dg_detail::validPlacement(placement, input, output, output.size(), output.size()));
        dg_detail::expand<D, N, degree, Basis::subcell>(input.data(), output.data());
    }

    static void subcell2Legendre(
        Grid const& input, std::span<T> output, Placement placement = Placement::outOfPlace) {
        assert(dg_detail::validPlacement(placement, input, output, Input::extent, input.size()));
        dg_detail::contract<D, N, degree, Basis::fromSubcell>(input.data(), output.data());
    }

    static T bernsteinMinimum(Input input) {
        using std::min;
        T result(std::numeric_limits<dg_detail::Scalar<T>>::infinity());
        dg_detail::visitValues<T, D, N, degree, Basis::bernstein, 1>(
            [&](int, int i) { return input[i]; },
            [&](auto const& value) { result = min(result, value[0][0]); });
        return result;
    }

    template <auto const& matrix>
    [[gnu::always_inline]] static inline void changeTaylor(
        Modes const& input, Modes& output, Placement placement) {
        assert(dg_detail::validPlacement(placement, input, output, output.size(), output.size()));
        auto const& rows = dg_detail::coefficients<T, matrix>;
        // Upper triangular maps can overwrite a line from low to high. Only
        // the first sweep needs to copy singleton lines to a separate output.
        using Axes = std::make_integer_sequence<int, D>;
        dg_detail::forEachLine(Axes{}, [&]<int d> [[gnu::always_inline]] () {
            // Preserve the axis order of the original tensor and compact sweeps.
            constexpr int axis = Lines::full ? D - 1 - d : d;
            auto const& source = d == 0 ? input : output;
            forModeLines<axis>([&] [[gnu::always_inline]] (int j, int length) {
                if (d != 0 && length == 1) {
                    return;
                }
#pragma GCC unroll 8
                for (int i = 0; i < length; ++i) {
                    int const m = Lines::template index<axis>(j, i);
                    T value = rows[i][i] * source[m];
                    for (int k = i + 1; k < length; ++k) {
                        value = dg_detail::multiplyAdd(
                            rows[i][k], source[Lines::template index<axis>(j, k)], value);
                    }
                    output[m] = value;
                }
            });
        });
    }

    static void legendre2Taylor(
        Modes const& input, Modes& output, Placement placement = Placement::outOfPlace) {
        changeTaylor<Basis::taylor>(input, output, placement);
    }

    static void taylor2Legendre(
        Modes const& input, Modes& output, Placement placement = Placement::outOfPlace) {
        changeTaylor<Basis::fromTaylor>(input, output, placement);
    }
};
