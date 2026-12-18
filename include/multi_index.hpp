// Iterate multidimensional boxes and convert coordinates to row-major offsets.
#pragma once

#include <array>
#include <cassert>
#include <cstddef>
#include <iterator>
#include <ostream>
#include <type_traits>

#include "box.hpp"
#include "container_arithmetic.hpp"

template <auto firstArgument, auto secondArgument = firstArgument>
struct MultiIndex {
    // Accept either MultiIndex<extent, dimensions> or a pair of LiteralBox bounds.
    static constexpr auto kExteriorBox = [] {
        if constexpr (std::is_integral_v<decltype(firstArgument)>) {
            return Box<secondArgument, int>(firstArgument);
        } else {
            return Box(firstArgument);
        }
    }();
    static constexpr auto kInteriorBox = [] {
        if constexpr (std::is_integral_v<decltype(firstArgument)>) {
            return kExteriorBox;
        } else {
            return Box(secondArgument);
        }
    }();
    static constexpr int kDimensionCount = kExteriorBox.kDimensionCount;
    using Point = typename decltype(kExteriorBox)::Point;
    using Coordinate = typename Point::value_type;

    MultiIndex() = default;
    MultiIndex(MultiIndex const&) = default;
    MultiIndex(MultiIndex&&) = default;
    MultiIndex& operator=(MultiIndex const&) = default;
    MultiIndex& operator=(MultiIndex&&) = default;
    constexpr MultiIndex(Point const& other)
      : indexValues_(other) {}
    constexpr MultiIndex& operator++() {
        for (int dim = kDimensionCount - 1; dim >= 0; --dim) {
            if (++indexValues_[dim] != kInteriorBox.upperBound(dim)) {
                return *this;
            }
            indexValues_[dim] = kInteriorBox.lowerBound(dim);
        }
        *this = end();
        return *this;
    }
    static constexpr Point strides() {
        Point strides;
        Coordinate stride = 1;
        for (int dimensionIndex = kDimensionCount - 1; dimensionIndex >= 0; --dimensionIndex) {
            strides[dimensionIndex] = stride;
            stride *= kExteriorBox.span(dimensionIndex);
        }
        return strides;
    }
    constexpr MultiIndex operator++(int) {
        auto const rc = *this;
        ++*this;
        return rc;
    }
    constexpr operator Coordinate() const {
        if constexpr (kDimensionCount == 0) {
            return atEnd_;
        }
        return kExteriorBox.flatten(indexValues_);
    }
    constexpr Coordinate operator[](int i) const {
        return indexValues_[i];
    }
    constexpr Coordinate& operator[](int i) {
        return indexValues_[i];
    }
    constexpr operator Point() const {
        return indexValues_;
    }
    static constexpr auto begin() {
        if constexpr (kInteriorBox.empty()) {
            return end();
        }
        Point index;
        for (int d = 0; d < kDimensionCount; ++d) {
            index[d] = kInteriorBox.lowerBound(d);
        }
        return MultiIndex(index);
    }
    static constexpr auto end() {
        Point index;
        for (int d = 0; d < kDimensionCount; ++d) {
            index[d] = kInteriorBox.upperBound(d);
        }
        MultiIndex result(index);
        if constexpr (kDimensionCount == 0) {
            result.atEnd_ = true;
        }
        return result;
    }
    static constexpr Coordinate count() {
        return kInteriorBox.volume();
    }
    static constexpr int size() {
        return kDimensionCount;
    }
    friend std::ostream& operator<<(std::ostream& os, MultiIndex const& I) {
        os << "(";
        for (int d = 0; d < kDimensionCount; d++) {
            os << I.indexValues_[d];
            if (d + 1 < kDimensionCount) {
                os << ", ";
            }
        }
        os << ")";
        return os;
    }

private:
    Point indexValues_;    // Coordinates in the exterior box.
    // A point has no axis on which to store the one-past-end coordinate.
    struct NoFlag {};
    [[no_unique_address]] std::conditional_t<kDimensionCount == 0, bool, NoFlag> atEnd_{};
};

template <auto outerBox, auto innerBox>
struct CanDoArithmetic<MultiIndex<outerBox, innerBox>> {
    static constexpr bool value = true;
};

template <auto outerBox, auto innerBox = outerBox>
constexpr auto createMultiIndexMap() {
    using IndexType = MultiIndex<outerBox, innerBox>;
    constexpr auto kCount = IndexType::count();
    std::array<IndexType, kCount> map;
    size_t i = 0;
    forEach(IndexType::kInteriorBox, [&](auto const& index) { map[i++] = IndexType(index); });
    return map;
}

template <auto outerBox, typename InputIt, typename OutputIt>
void reverseMultiIndexData(InputIt srcBegin, [[maybe_unused]] InputIt srcEnd, OutputIt dstBegin) {
    using IndexType = MultiIndex<outerBox>;
    static constexpr int kDimensions = IndexType::kDimensionCount;
    assert(std::distance(srcBegin, srcEnd) == IndexType::count());
    using Coordinate = typename IndexType::Coordinate;
    constexpr auto kSpan = IndexType::kExteriorBox.span();
    forEach(IndexType::kExteriorBox, [&](auto const& index) {
        Coordinate reversed = 0;
        for (int d = kDimensions - 1; d >= 0; --d) {
            reversed = reversed * kSpan[d] + (index[d] - IndexType::kExteriorBox.lowerBound(d));
        }
        *(dstBegin + reversed) = *srcBegin++;
    });
}
