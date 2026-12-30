// Directional shock flags for HLLC on a Cartesian mesh.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <numbers>
#include <type_traits>
#include <vector>

template <typename T>
auto strongPressureJump(T const &left, T const &right, T const &inverseRatio = T(0.5f)) {
    return left < inverseRatio * right || right < inverseRatio * left;
}

// Rigid rotation has equal normal velocities even across a steep pressure
// gradient. Resolve compression on the local acoustic scale before switching
// fluxes, so rounding the same velocity in two ways cannot mimic a shock.
template <typename T>
auto strongCompression(T const &vL, T const &vR, T const &aL, T const &aR) {
    using std::max;
    return vL - vR > T(0.06f) * max(aL, aR);
}

// Compare ordered cell means, including across a patch or locality boundary.
// Only take acoustic square roots for a candidate pressure jump.
template <typename T>
bool strongTransverseShock(T pL, T rhoL, T mL, T pR, T rhoR, T mR, T gamma) {
    return strongPressureJump(pL, pR, T(std::numbers::sqrt2 / 2)) &&
        strongCompression(mL / rhoL, mR / rhoR, std::sqrt(gamma * pL / rhoL),
            std::sqrt(gamma * pR / rhoR));
}

template <typename State>
bool strongTransverseShock(State const &left, State const &right, int axis) {
    return strongTransverseShock(left.getPressure(), left.getDensity(), left.getMomentum(axis),
        right.getPressure(), right.getDensity(), right.getMomentum(axis), State::kGamma);
}

template <int D>
class TransverseShocks {
    // One bit per shock normal. Smooth stages need no flag array.
    std::vector<unsigned char> flags_;
    std::array<size_t, D> strides_{};
    size_t width_ = 0;

public:
    bool empty() const {
        return flags_.empty();
    }

    // Inspect each forward difference once, wrapping only periodic axes.
    // The pressure ratio test is scale free. Require compression to exclude
    // rarefactions and static pressure gradients.
    void detect(size_t width, size_t count, auto const &pressure, auto velocity, auto sound,
        unsigned physicalAxes = 0) {
        // A pressure rise greater than twofold over two interfaces implies
        // at least one ratio above sqrt(2). Use that threshold only for
        // transverse damping. The normal flux has its own pressure test.
        using Scalar = std::remove_cvref_t<decltype(pressure[0])>;
        constexpr Scalar inverseRatio = Scalar(std::numbers::sqrt2 / 2);
        flags_.clear();
        width_ = width;
        size_t stride = 1;
        for (int d = D - 1; d >= 0; --d) {
            strides_[d] = stride;
            size_t const span = width * stride;
            size_t const limit = span - ((physicalAxes & (1u << d)) ? stride : 0);
            for (size_t base = 0; base < count; base += span) {
                for (size_t i = base; i < base + limit; ++i) {
                    size_t const j = i + stride < base + span ? i + stride : i + stride - span;
                    if (strongPressureJump(pressure[i], pressure[j], inverseRatio) &&
                        strongCompression(velocity(i, d), velocity(j, d), sound(i), sound(j))) {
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

    // An element face sees transverse jumps touching either adjacent cell.
    // Internal subcell faces (side zero) use just their containing element.
    template <typename V>
    auto face(size_t cell, int axis, int side = 1) const {
        using Mask = decltype(V{} < V{});
        if (flags_.empty()) {
            return Mask(false);
        }
        size_t const stride = strides_[axis];
        size_t const span = width_ * stride;
        // Packs stay within a single row, so one remainder covers all lanes.
        size_t const offset = side == 0 ? 0 : cell % span;
        auto const marked = [&](size_t lane) {
            size_t const i = cell + lane;
            unsigned bits = flags_[i];
            if (side > 0) {
                bits |= flags_[i + stride - (offset + lane >= span - stride ? span : 0)];
            } else if (side < 0) {
                bits |= flags_[i + (offset + lane < stride ? span : 0) - stride];
            }
            return (bits & ~(1u << axis)) != 0;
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
