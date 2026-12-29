#pragma once

#include <array>
#include <cstdint>

namespace fld::detail {

// Composite bounds the owner cell count below UINT32_MAX and the number
// of cells across the domain at each level by 32768. Store the factors,
// not a rounded physical width or a scalar offset multiplied by stride.
struct OwnerPatch {
    std::uint32_t endCell;
    std::uint16_t across;

    long double volume(double length) const {
        long double const h = static_cast<long double>(length) / across;
        return h * h * h;
    }
};

struct DonorRow {
    std::uint32_t peer, source, destination;
    bool last;
    std::uint8_t depth;
};

// The volume fraction at depth k is 1 / children^k. Repeat the original
// long-double divisions in the same order for non-dyadic refinement.
constexpr int maxDepth = 14;
inline auto restrictionWeights(int children, int depth) {
    std::array<long double, maxDepth + 1> weights{1.L};
    for (int i = 1; i <= depth; ++i)
        weights[i] = weights[i - 1] / children;
    return weights;
}

}    // namespace fld::detail
