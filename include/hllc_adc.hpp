// Simon & Mandal (2018), sections 6.3–8. Cartesian 2D HLLC antidiffusion control.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <ratio>
#include <vector>

template <typename T, bool widen = false>
struct AdcWeight {
    T omega = T(1);
};

// Each face uses the minimum pressure ratio on the four orthogonal
// interfaces touching its two cells. Precompute two minima per cell.
// With widening enabled, retain the existing acoustic bounds across
// a strong normal compression, without forcing all fields to HLLE.
template <typename Scalar = double, typename Power = std::ratio<3>, bool widen = false>
class HllcAdc {
    static_assert(Power::num > 0);
    static Scalar weight(Scalar ratio) {
        if constexpr (Power::num == 3 && Power::den == 1) {
            return ratio * ratio * ratio;
        } else {
            return std::pow(ratio, Scalar(Power::num) / Scalar(Power::den));
        }
    }

    std::vector<std::array<Scalar, 2>> weights_;
    size_t width_ = 0;

public:
    template <typename Sound = std::nullptr_t>
    void detect(size_t width, size_t count, auto const &pressure, auto, Sound = nullptr,
        unsigned physicalAxes = 0) {
        width_ = width;
        weights_.assign(count, {Scalar(1), Scalar(1)});
        for (int d = 0; d < 2; ++d) {
            size_t const stride = d == 0 ? width : 1;
            size_t const span = width * stride;
            size_t const limit = span - ((physicalAxes & (1u << d)) ? stride : 0);
            for (size_t base = 0; base < count; base += span) {
                for (size_t i = base; i < base + limit; ++i) {
                    size_t const j = i + stride < base + span ? i + stride : i + stride - span;
                    Scalar const ratio = std::min(pressure[i], pressure[j]) /
                        std::max(pressure[i], pressure[j]);
                    Scalar const omega = weight(ratio);
                    for (size_t const cell : {i, j}) {
                        auto &w = weights_[cell][1 - d];
                        w = std::min(w, omega);
                    }
                }
            }
        }
    }

    template <typename V>
    AdcWeight<V, widen> face(size_t cell, int axis, int side = 1) const {
        size_t const stride = axis == 0 ? width_ : 1;
        size_t const span = stride * width_;
        size_t const offset = side == 0 ? 0 : cell % span;
        auto const value = [&](size_t lane) {
            size_t const i = cell + lane;
            if (side == 0) {
                return weights_[i][axis];
            }
            size_t const pos = offset + lane;
            size_t const j = side > 0 ? i + stride - (pos >= span - stride ? span : 0)
                                      : i + (pos < stride ? span : 0) - stride;
            return std::min(weights_[i][axis], weights_[j][axis]);
        };
        if constexpr (std::experimental::is_simd_v<V>) {
            return {V(value)};
        } else {
            return {V(value(0))};
        }
    }
};
