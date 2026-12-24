// Directional shock flags for HLLC on a periodic Cartesian mesh.
#pragma once

#include <array>
#include <cstddef>
#include <experimental/simd>
#include <vector>

template <typename T>
auto strongPressureJump(T const &left, T const &right) {
    return left < T(0.5f) * right || right < T(0.5f) * left;
}

template <int D>
class TransverseShocks {
    // One bit per shock normal. Smooth stages need no flag array.
    std::vector<unsigned char> flags_;
    std::array<size_t, D> strides_{};
    size_t width_ = 0;

public:
    // Inspect each forward difference once, including the periodic seam.
    // The pressure ratio test is scale free. Require compression to exclude
    // rarefactions and static pressure gradients.
    void detect(size_t width, size_t count, auto const &pressure, auto velocity) {
        flags_.clear();
        width_ = width;
        size_t stride = 1;
        for (int d = D - 1; d >= 0; --d) {
            strides_[d] = stride;
            size_t const span = width * stride;
            for (size_t base = 0; base < count; base += span) {
                for (size_t i = base; i < base + span; ++i) {
                    size_t const j = i + stride < base + span ? i + stride : i + stride - span;
                    if (strongPressureJump(pressure[i], pressure[j]) &&
                        velocity(i, d) > velocity(j, d)) {
                        if (flags_.empty()) {
                            flags_.resize(count);
                        }
                        flags_[i] |= 1u << d;
                        flags_[j] |= 1u << d;
                    }
                }
            }
            stride = span;
        }
    }

    // A face sees transverse jumps touching either adjacent cell. The
    // normal jump across this face alone must not suppress its contact.
    template <typename V>
    auto face(size_t cell, int axis, int side = 1) const {
        using Mask = decltype(V{} < V{});
        if (flags_.empty()) {
            return Mask(false);
        }
        size_t const stride = strides_[axis];
        size_t const span = width_ * stride;
        // Packs stay within a single row, so one remainder covers all lanes.
        size_t const offset = cell % span;
        auto const marked = [&](size_t lane) {
            size_t const i = cell + lane;
            size_t const j = side > 0 ? i + stride - (offset + lane >= span - stride ? span : 0) :
                                        i + (offset + lane < stride ? span : 0) - stride;
            return ((flags_[i] | flags_[j]) & ~(1u << axis)) != 0;
        };
        if constexpr (std::experimental::is_simd_v<V>) {
            Mask mask(false);
            for (size_t lane = 0; lane < V::size(); ++lane) {
                mask[lane] = marked(lane);
            }
            return mask;
        } else {
            return marked(0);
        }
    }
};
