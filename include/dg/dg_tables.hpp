#pragma once

#include <array>
#include <cstddef>
#include <numeric>

#include "dg/dg_sweep.hpp"

namespace dg_detail {

// Rank a weak composition first by total power, then lexicographically.
template <size_t D>
constexpr int gradedIndex(std::array<int, D> const& powers) {
    int left = std::accumulate(powers.begin(), powers.end(), 0);
    int index = left == 0 ? 0 : binco(left + int(D) - 1, int(D));
    for (int d = 0; d + 1 < int(D); ++d) {
        for (int k = 0; k < powers[d]; ++k) {
            int const rest = int(D) - d - 2;
            index += binco(left - k + rest, rest);
        }
        left -= powers[d];
    }
    return index;
}

template <int D, int N>
inline constexpr auto gradedPowers = [] {
    std::array<std::array<int, D>, kTriangleSize<D, N>> result{};
    std::array<int, D> powers{};
    int index = 0;
    auto const fill = [&](auto const& self, int axis, int left) -> void {
        if (axis == D) {
            if (left == 0) {
                result[index++] = powers;
            }
            return;
        }
        for (int i = 0; i <= left; ++i) {
            powers[axis] = i;
            self(self, axis + 1, left - i);
        }
    };
    for (int sum = 0; sum < N; ++sum) {
        fill(fill, 0, sum);
    }
    return result;
}();

// Fix the tangential powers. The remaining modes form one (possibly short) line.
template <int D, int N, Degree degree>
struct ModeLines {
    static constexpr int count = kModeSize<D - 1, N, degree>;
    static constexpr bool full = kModeSize<D, N, degree> == kSquareSize<D, N>;
    static constexpr auto compact = [] {
        constexpr int faceModes = full ? 0 : count;
        struct Line {
            int length;
            std::array<int, N> index;
        };
        std::array<std::array<Line, faceModes>, D> lines{};
        for (int d = 0; d < D; ++d) {
            for (int j = 0; j < faceModes; ++j) {
                auto const& face = gradedPowers<D - 1, N>[j];
                auto& line = lines[d][j];
                line.length = N - std::accumulate(face.begin(), face.end(), 0);
                for (int k = 0; k < line.length; ++k) {
                    std::array<int, D> p{};
                    for (int a = 0; a < D; ++a) {
                        p[a] = a == d ? k : face[a - int(a > d)];
                    }
                    line.index[k] = gradedIndex(p);
                }
            }
        }
        return lines;
    }();

    static constexpr int length(int axis, int j) {
        if constexpr (full) {
            return N;
        } else {
            return compact[axis][j].length;
        }
    }

    template <int axis>
    static constexpr int index(int j, int k) {
        if constexpr (full) {
            // In the leading direction an entire face is contiguous.
            if constexpr (axis == 0) {
                return k * count + j;
            }
            constexpr int stride = ipow(N, D - 1 - axis);
            return (j / stride * N + k) * stride + j % stride;
        } else {
            return compact[axis][j].index[k];
        }
    }
};

}    // namespace dg_detail

template <typename T, int D, int N>
struct DgModeTable<T, D, N, Degree::total> {
    static constexpr int lowIndex(dg::Axis, int j) {
        return j;
    }

    static constexpr auto pairs = [] {
        constexpr int count = kDerivativeSize<D, N>;
        std::array<std::array<DgModePair<T>, count>, D> result{};
        for (int d = 0; d < D; ++d) {
            for (int j = 0; j < count; ++j) {
                auto powers = dg_detail::gradedPowers<D, N>[j];
                int const power = powers[d]++;
                result[d][j] = {dg_detail::gradedIndex(powers), T(1) / T(2 * power + 1)};
            }
        }
        return result;
    }();

    static constexpr auto directionCount = [] {
        std::array<int, kModeSize<D, N>> result{};
        for (auto const& row : pairs) {
            for (auto const& pair : row) {
                ++result[pair.high];
            }
        }
        return result;
    }();
};

template <typename T, int dimensions, int order, Quadrature rule = Quadrature::gaussLegendre>
constexpr std::array<T, dimensions> getQuadraturePoint(int flatIndex) {
    constexpr int width = order + int(rule == Quadrature::gaussLobatto);
    static constexpr auto x = dg_detail::narrow<T>(dg_detail::Rule<width, rule>::nodes);
    std::array<T, dimensions> result;
    for (int d = dimensions - 1; d >= 0; --d) {
        result[d] = x[flatIndex % width];
        flatIndex /= width;
    }
    return result;
}
