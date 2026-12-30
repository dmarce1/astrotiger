// HLLC shock normals from FV means. Strides and extents are independent
// so x-fastest native meshes and z-fastest Cartesian patches can share it.
#pragma once

#include <cstddef>
#include <vector>

#include "transverse_shocks.hpp"

// A curved front can compress in both coordinate directions. On a
// compressing planar FV face let the normal HLLC pressure blend decide,
// even if the same front also triggered the transverse stencil. Keep the
// two-wave flux along the front, including pressure-balanced contacts.
template <class State>
State solveFVRiemannProblem(State const &left, State const &right, int axis, bool transverse) {
    if constexpr (State::kFields == 5) {
        if (transverse) {
            auto const l = left.acoustics();
            auto const r = right.acoustics();
            transverse = !strongCompression(l.inverseDensity * left[axis],
                r.inverseDensity * right[axis], l.sound, r.sound);
        }
    }
    return solveRiemannProblem(left, right, axis, transverse);
}

class FVShocks {
    std::vector<unsigned char> flags_;
    std::size_t count_ = 0;

public:
    void reset(std::size_t count) {
        count_ = count;
        flags_.clear();
    }

    unsigned normals(std::size_t i) const { return flags_.empty() ? 0 : flags_[i]; }

    void mark(std::size_t i, unsigned bits) {
        if (flags_.empty()) flags_.resize(count_);
        flags_[i] |= bits;
    }

    bool face(std::size_t i, std::size_t j, int axis) const {
        return !flags_.empty() && ((flags_[i] | flags_[j]) & ~(1u << axis));
    }

    // 'at' takes a block-local index. Allocate the one-byte-per-cell
    // scratch lazily, and only wrap ends that share a periodic face.
    void scan(std::size_t offset, std::size_t count, int axis, std::size_t width,
        std::size_t stride, bool periodic, auto const &at) {
        if (width < 2) return;
        std::size_t const span = width * stride;
        std::size_t const interior = span - stride;
        auto const check = [&](std::size_t i, std::size_t j) {
            if (strongTransverseShock(at(i), at(j), axis)) {
                mark(offset + i, 1u << axis);
                mark(offset + j, 1u << axis);
            }
        };
        for (std::size_t base = 0; base < count; base += span) {
            for (std::size_t i = base; i < base + interior; ++i) check(i, i + stride);
            if (periodic)
                for (std::size_t i = base; i < base + stride; ++i) check(i + interior, i);
        }
    }
};
