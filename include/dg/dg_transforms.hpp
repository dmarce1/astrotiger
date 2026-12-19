#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <type_traits>

#include "dg/dg_declarations.hpp"
#include "dg/dg_layout.hpp"
#include "dg/dg_tables.hpp"

namespace dg_detail {

template <Placement placement, typename T, size_t size, size_t capacity = size>
using Input = std::conditional_t<placement == Placement::inPlace, std::array<T, capacity>&,
    std::array<T, size> const&>;

}    // namespace dg_detail

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total>
auto& dgAnalyzeInPlace(std::array<T, kNodeSize<dimensions, order, rule>>& data) {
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
auto& dgSynthesizeInPlace(std::array<T, kNodeSize<dimensions, order, rule>>& data) {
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
auto& dgLiftInPlace(dg::Face const face, std::array<T, kModeSize<dimensions, order, degree>>& data) {
    DgModalKernels<T, dimensions, order, degree>::lift(face,
        std::span(data).template first<kModeSize<dimensions - 1, order, degree>>(), data);
    return data;
}

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre,
    Degree degree = Degree::total, Placement placement = Placement::outOfPlace>
decltype(auto) dgAnalyze(dg_detail::Input<placement, T, kNodeSize<dimensions, order, rule>> input) {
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
    dg::Axis const axis, dg_detail::Input<placement, T, kNodeSize<dimensions, order, rule>> input) {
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
decltype(auto) dgSynthesize(dg_detail::Input<placement, T, kModeSize<dimensions, order, degree>,
    kNodeSize<dimensions, order, rule>>
        input) {
    if constexpr (placement == Placement::inPlace) {
        return dgSynthesizeInPlace<T, dimensions, order, rule, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kNodeSize<dimensions, order, rule>> output;
        DgKernels<T, dimensions, order, rule, degree>::synthesize(input, output);
        return output;
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto dgTrace(dg::Face const face, std::array<T, kModeSize<dimensions, order, degree>> const& input) {
    std::array<T, kModeSize<dimensions - 1, order, degree>> output;
    DgModalKernels<T, dimensions, order, degree>::trace(face, input, output);
    return output;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto dgLift(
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
auto& dgLegendre2TaylorInPlace(std::array<T, kModeSize<dimensions, order, degree>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::legendre2Taylor(
            data, data, Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
auto& dgTaylor2LegendreInPlace(std::array<T, kModeSize<dimensions, order, degree>>& data) {
    if constexpr (dimensions > 0) {
        DgModalKernels<T, dimensions, order, degree>::taylor2Legendre(
            data, data, Placement::inPlace);
    }
    return data;
}

template <typename T, int dimensions, int order>
T dgBernsteinMinimum(std::span<T const, kModeSize<dimensions, order>> input) {
    if constexpr (dimensions == 0) {
        return input[0];
    } else {
        return DgModalKernels<T, dimensions, order, Degree::total>::bernsteinMinimum(input);
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgLegendre2Bernstein(dg_detail::Input<placement, T,
    kModeSize<dimensions, order, degree>, kSquareSize<dimensions, order>>
        input) {
    if constexpr (placement == Placement::inPlace) {
        return dgLegendre2BernsteinInPlace<T, dimensions, order, degree>(input);
    } else if constexpr (dimensions == 0) {
        return std::array<T, 1>{input[0]};
    } else {
        std::array<T, kSquareSize<dimensions, order>> output;
        DgModalKernels<T, dimensions, order, degree>::legendre2Bernstein(input, output);
        return output;
    }
}

template <typename T, int dimensions, int order, Degree degree = Degree::total,
    Placement placement = Placement::outOfPlace>
decltype(auto) dgBernstein2Legendre(
    dg_detail::Input<placement, T, kSquareSize<dimensions, order>> input) {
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
    dg_detail::Input<placement, T, kModeSize<dimensions, order, degree>> input) {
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
    dg_detail::Input<placement, T, kModeSize<dimensions, order, degree>> input) {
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
