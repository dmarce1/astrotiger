// Iterate multidimensional ranges and convert coordinates to row-major offsets.
#pragma once

#include <cassert>
#include <iterator>
#include <ostream>

#include "container_arithmetic.hpp"
#include "range.hpp"

template <auto firstArgument, auto secondArgument = firstArgument>
struct MultiIndex {
    static constexpr auto initializeDimensionCount() {
        if constexpr (std::is_integral<decltype(firstArgument)>::value) {
            return secondArgument;
        } else {
            return firstArgument.kDimensionCount;
        }
    }
    static constexpr int kDimensionCount = initializeDimensionCount();
    static constexpr auto initializeInteriorRange() {
        if constexpr (std::is_integral<decltype(firstArgument)>::value) {
            return Range<int, kDimensionCount>{
                repeat<kDimensionCount>(0), repeat<kDimensionCount>(firstArgument)};
        } else {
            return secondArgument;
        }
    }
    static constexpr auto initializeExteriorRange() {
        if constexpr (std::is_integral<decltype(firstArgument)>::value) {
            return Range<int, kDimensionCount>{
                repeat<kDimensionCount>(0), repeat<kDimensionCount>(firstArgument)};
        } else {
            return firstArgument;
        }
    }
    static constexpr Range<int, kDimensionCount> kInteriorRange = initializeInteriorRange();
    static constexpr Range<int, kDimensionCount> kExteriorRange = initializeExteriorRange();
    MultiIndex() = default;
    MultiIndex(MultiIndex const&) = default;
    MultiIndex(MultiIndex&&) = default;
    MultiIndex& operator=(MultiIndex const&) = default;
    MultiIndex& operator=(MultiIndex&&) = default;
    constexpr MultiIndex(std::array<int, kDimensionCount> const& other)
      : indexValues_(other) {}
    constexpr MultiIndex& operator++() {
        int dim = kDimensionCount - 1;
        while (++indexValues_[dim] == kInteriorRange.end[dim]) {
            if (dim == 0) {
                indexValues_ = kInteriorRange.end;
                return *this;
            }
            indexValues_[dim] = kInteriorRange.begin[dim];
            dim--;
        }
        return *this;
    }
    static constexpr std::array<int, kDimensionCount> strides() {
        std::array<int, kDimensionCount> strides;
        int stride = 1;
        for (int dimensionIndex = kDimensionCount - 1; dimensionIndex >= 0; --dimensionIndex) {
            strides[dimensionIndex] = stride;
            stride *= kExteriorRange.end[dimensionIndex] - kExteriorRange.begin[dimensionIndex];
        }
        return strides;
    }
    constexpr MultiIndex operator++(int) {
        auto const rc = *this;
        ++*this;
        return rc;
    }
    constexpr operator int() const {
        if constexpr (kDimensionCount) {
            static constexpr auto kSpan = rangeSpan(kExteriorRange);
            int i = indexValues_[0] - kExteriorRange.begin[0];
            for (int d = 1; d < kDimensionCount; d++) {
                i = i * kSpan[d] + indexValues_[d] - kExteriorRange.begin[d];
            }
            return i;
        } else {
            return 0;
        }
    }
    constexpr int operator[](int i) const {
        return indexValues_[i];
    }
    constexpr int& operator[](int i) {
        return indexValues_[i];
    }
    constexpr operator std::array<int, kDimensionCount>() const {
        return indexValues_;
    }
    static constexpr auto begin() {
        return MultiIndex(count() ? kInteriorRange.begin : kInteriorRange.end);
    }
    static constexpr auto end() {
        return MultiIndex(kInteriorRange.end);
    }
    static constexpr int count() {
        return rangeVolume(kInteriorRange);
    }
    static constexpr int size() {
        return kDimensionCount;
    }
    friend std::ostream& operator<<(std::ostream& os, MultiIndex const& I) {
        os << "(";
        for (int d = 0; d < kDimensionCount; d++) {
            os << std::to_string(I.indexValues_[d]);
            if (d + 1 < kDimensionCount) {
                os << ", ";
            }
        }
        os << ")";
        return os;
    }

private:
    std::array<int, kDimensionCount> indexValues_;    // Coordinates in the exterior index range.
};

template <auto outerRange, auto innerRange>
struct CanDoArithmetic<MultiIndex<outerRange, innerRange>> {
    static constexpr bool value = true;
};

template <auto outerRange, auto innerRange = outerRange>
constexpr auto createMultiIndexMap() {
    using IndexType = MultiIndex<outerRange, innerRange>;
    constexpr int kCount = IndexType::count();
    std::array<IndexType, kCount> map;
    IndexType I = IndexType::begin();
    for (int i = 0; i < kCount; i++) {
        map[i] = I;
        I++;
    }
    return map;
}

template <auto outerRange, typename InputIt, typename OutputIt>
void reverseMultiIndexData(InputIt srcBegin, InputIt srcEnd, OutputIt dstBegin) {
    using IndexType = MultiIndex<outerRange>;
    static constexpr int kDimensions = IndexType::kDimensionCount;
    static constexpr int kCount = IndexType::count();
    assert(std::distance(srcBegin, srcEnd) == kCount);
    constexpr auto kSpan = rangeSpan(IndexType::kExteriorRange);
    auto idx = IndexType::begin();
    for (int linear = 0; linear < kCount; ++linear, ++idx) {
        int reversed = 0;
        for (int d = kDimensions - 1; d >= 0; --d) {
            reversed = reversed * kSpan[d] + idx[d] - IndexType::kExteriorRange.begin[d];
        }
        *(dstBegin + reversed) = *(srcBegin + linear);
    }
}
