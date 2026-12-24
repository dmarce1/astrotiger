#pragma once

#include <array>
#include <cstddef>
#include <span>

#include "dg/dg_declarations.hpp"
#include "dg/dg_layout.hpp"
#include "dg/dg_nodal.hpp"
#include "dg/dg_tables.hpp"

namespace dg_detail {

// A single named return lets GCC write directly into the caller's buffer.
template <typename Result>
[[gnu::always_inline]] inline Result makeResult(auto const& fill) {
    Result result;
    fill(result);
    return result;
}

}    // namespace dg_detail

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total>
[[gnu::flatten]] auto& dgAnalyzeInPlace(std::array<T, kNodeSize<dimensions, order, rule>>& data) {
    if constexpr (dimensions > 0) {
        DgKernels<T, dimensions, order, rule, degree>::analyze(data, data, Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total>
auto& dgAnalyzeDerivativeInPlace(
    dg::Axis const axis, std::array<T, kNodeSize<dimensions, order, rule>>& data) {
    DgKernels<T, dimensions, order, rule, degree>::derivative(axis, data, data, Placement::inPlace);
    return data;
}

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total>
[[gnu::flatten]] auto& dgSynthesizeInPlace(std::array<T, kNodeSize<dimensions, order, rule>>& data) {
    if constexpr (dimensions > 0) {
        DgKernels<T, dimensions, order, rule, degree>::synthesize(
            std::span(data).template first<kModeSize<dimensions, order, degree>>(), data,
            Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto& dgTraceInPlace(dg::Face const face, std::array<T, kModeSize<dimensions, order, degree>>& data) {
    DgModalKernels<T, dimensions, order, degree>::trace(face, data,
        std::span(data).template first<kModeSize<dimensions - 1, order, degree>>());
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
[[gnu::always_inline]] inline auto& dgLiftInPlace(
    dg::Face const face, std::array<T, kModeSize<dimensions, order, degree>>& data) {
    DgModalKernels<T, dimensions, order, degree>::lift(face,
        std::span(data).template first<kModeSize<dimensions - 1, order, degree>>(), data);
    return data;
}

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total, Placement placement = Placement::outOfPlace>
[[gnu::flatten]] decltype(auto) dgAnalyze(
    dg_detail::BufferInput<placement, T, kNodeSize<dimensions, order, rule>> input) {
    if constexpr (placement == Placement::inPlace) {
        return dgAnalyzeInPlace<T, dimensions, order, rule, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kModeSize<dimensions, order, degree>> output;
        DgKernels<T, dimensions, order, rule, degree>::analyze(input, output);
        return output;
    }
}

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total, Placement placement = Placement::outOfPlace>
decltype(auto) dgAnalyzeDerivative(
    dg::Axis const axis, dg_detail::BufferInput<placement, T, kNodeSize<dimensions, order, rule>> input) {
    if constexpr (placement == Placement::inPlace) {
        return dgAnalyzeDerivativeInPlace<T, dimensions, order, rule, degree>(axis, input);
    } else {
        std::array<T, kDerivativeSize<dimensions, order, degree>> output;
        if constexpr (order > 1) {
            DgKernels<T, dimensions, order, rule, degree>::derivative(axis, input, output);
        }
        return output;
    }
}

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total, Placement placement = Placement::outOfPlace>
[[gnu::always_inline, gnu::flatten]] inline decltype(auto) dgSynthesize(
    dg_detail::BufferInput<placement, T, kModeSize<dimensions, order, degree>,
        kNodeSize<dimensions, order, rule>> input) {
    if constexpr (placement == Placement::inPlace) {
        return dgSynthesizeInPlace<T, dimensions, order, rule, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        using Kernels = DgKernels<T, dimensions, order, rule, degree>;
        return dg_detail::makeResult<typename Kernels::Nodes>([&](auto& output) {
            Kernels::synthesize(input, output);
        });
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
[[gnu::always_inline]] inline auto dgTrace(
    dg::Face const face, std::array<T, kModeSize<dimensions, order, degree>> const& input) {
    std::array<T, kModeSize<dimensions - 1, order, degree>> output;
    DgModalKernels<T, dimensions, order, degree>::trace(face, input, output);
    return output;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
[[gnu::always_inline]] inline auto dgLift(
    dg::Face const face, std::array<T, kModeSize<dimensions - 1, order, degree>> const& input) {
    std::array<T, kModeSize<dimensions, order, degree>> output;
    DgModalKernels<T, dimensions, order, degree>::lift(face, input, output);
    return output;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto& dgLegendre2BernsteinInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::legendre2Bernstein(
            std::span(data).template first<kModeSize<dimensions, order, degree>>(), data,
            Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto& dgBernstein2LegendreInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::bernstein2Legendre(
            data, data, Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
[[gnu::flatten]] auto& dgLegendre2TaylorInPlace(
    std::array<T, kModeSize<dimensions, order, degree>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::legendre2Taylor(
            data, data, Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
[[gnu::flatten]] auto& dgTaylor2LegendreInPlace(
    std::array<T, kModeSize<dimensions, order, degree>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::taylor2Legendre(
            data, data, Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
T dgBernsteinMinimum(std::span<T const, kModeSize<dimensions, order, degree>> input) {
    if constexpr (dimensions == 0) {
        return input[0];
    } else {
        return DgModalKernels<T, dimensions, order, degree>::bernsteinMinimum(input);
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgLegendre2Bernstein(dg_detail::BufferInput<placement, T,
    kModeSize<dimensions, order, degree>, kSquareSize<dimensions, order>>
        input) {
    if constexpr (placement == Placement::inPlace) {
        return dgLegendre2BernsteinInPlace<T, dimensions, order, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        using Kernels = DgModalKernels<T, dimensions, order, degree>;
        return dg_detail::makeResult<typename Kernels::Grid>([&](auto& output) {
            Kernels::legendre2Bernstein(input, output);
        });
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgBernstein2Legendre(
    dg_detail::BufferInput<placement, T, kSquareSize<dimensions, order>> input) {
    if constexpr (placement == Placement::inPlace) {
        return dgBernstein2LegendreInPlace<T, dimensions, order, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kModeSize<dimensions, order, degree>> output;
        DgModalKernels<T, dimensions, order, degree>::bernstein2Legendre(input, output);
        return output;
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgLegendre2Taylor(
    dg_detail::BufferInput<placement, T, kModeSize<dimensions, order, degree>> input) {
    if constexpr (placement == Placement::inPlace) {
        return dgLegendre2TaylorInPlace<T, dimensions, order, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kModeSize<dimensions, order, degree>> output;
        DgModalKernels<T, dimensions, order, degree>::legendre2Taylor(input, output);
        return output;
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgTaylor2Legendre(
    dg_detail::BufferInput<placement, T, kModeSize<dimensions, order, degree>> input) {
    if constexpr (placement == Placement::inPlace) {
        return dgTaylor2LegendreInPlace<T, dimensions, order, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kModeSize<dimensions, order, degree>> output;
        DgModalKernels<T, dimensions, order, degree>::taylor2Legendre(input, output);
        return output;
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto& dgLegendre2SubcellInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::legendre2Subcell(
            std::span(data).template first<kModeSize<dimensions, order, degree>>(), data,
            Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto& dgSubcell2LegendreInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::subcell2Legendre(
            data, data, Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgLegendre2Subcell(dg_detail::BufferInput<placement, T,
    kModeSize<dimensions, order, degree>, kSquareSize<dimensions, order>>
        input) {
    if constexpr (placement == Placement::inPlace) {
        return dgLegendre2SubcellInPlace<T, dimensions, order, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kSquareSize<dimensions, order>> output;
        DgModalKernels<T, dimensions, order, degree>::legendre2Subcell(input, output);
        return output;
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgSubcell2Legendre(
    dg_detail::BufferInput<placement, T, kSquareSize<dimensions, order>> input) {
    if constexpr (placement == Placement::inPlace) {
        return dgSubcell2LegendreInPlace<T, dimensions, order, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kModeSize<dimensions, order, degree>> output;
        DgModalKernels<T, dimensions, order, degree>::subcell2Legendre(input, output);
        return output;
    }
}


template <typename T, int dimensions, int order, Placement placement = Placement::outOfPlace>
decltype(auto) dgBernstein2Subcell(
    dg_detail::BufferInput<placement, T, kSquareSize<dimensions, order>> input) {
    return dg_detail::mapBuffer<placement, T, kSquareSize<dimensions, order>>(input,
        dg_detail::tensorMap<dimensions, dg_detail::Basis<order>::bernsteinToSubcell, T>);
}

template <typename T, int dimensions, int order, Placement placement = Placement::outOfPlace>
decltype(auto) dgSubcell2Bernstein(
    dg_detail::BufferInput<placement, T, kSquareSize<dimensions, order>> input) {
    return dg_detail::mapBuffer<placement, T, kSquareSize<dimensions, order>>(input,
        dg_detail::tensorMap<dimensions, dg_detail::Basis<order>::subcellToBernstein, T>);
}

template <typename T, int dimensions, int order>
auto& dgBernstein2SubcellInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    return dgBernstein2Subcell<T, dimensions, order, Placement::inPlace>(data);
}

template <typename T, int dimensions, int order>
auto& dgSubcell2BernsteinInPlace(std::array<T, kSquareSize<dimensions, order>>& data) {
    return dgSubcell2Bernstein<T, dimensions, order, Placement::inPlace>(data);
}

// Compatibility for callers using the original lift names.
template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto dgTraceInverse(
    dg::Face const face, std::array<T, kModeSize<dimensions - 1, order, degree>> const& input) {
    return dgLift<T, dimensions, order, degree>(face, input);
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto& dgTraceInverseInPlace(
    dg::Face const face, std::array<T, kModeSize<dimensions, order, degree>>& data) {
    return dgLiftInPlace<T, dimensions, order, degree>(face, data);
}
