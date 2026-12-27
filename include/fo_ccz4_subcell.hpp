// Pointwise finite-difference subcells for the quasilinear FO-CCZ4 equations.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

#include "fo_ccz4.hpp"

namespace fo_ccz4::subcell {

inline constexpr int dg = 4;
inline constexpr int fd = 2 * (dg - 1) + 1;

struct Derivatives {
    double minus, plus;
};

// Hamilton-Jacobi WENO3. Reconstruct the one-sided derivatives of u,
// not a fictitious conservative flux A(u)u. The two second-order
// candidates use ideal weights 1/3 and 2/3. Work in undivided differences.
inline Derivatives weno(double ll, double l, double u, double r, double rr, double invH) {
    double const a = l - ll, b = u - l, c = r - u, d = rr - r;
    double const center = 0.5 * (b + c);
    auto square = [](double x) { return x * x; };
    double const scale = square(b) + square(c);
    double const eps = 1.e-30 + 1.e-6 * scale;
    double const smooth = square(c - b);
    auto weight = [=](double second) {
        double const other = square(second);
        double const tau = other - smooth;
        // Z-type weights with power two. Use a common denominator to
        // avoid a division for each of the two candidate stencils.
        double const x = square(other + eps);
        double const y = square(smooth + eps);
        double const t = square(tau);
        double const w0 = (x + t) * y;
        return w0 / (w0 + 2 * (y + t) * x);
    };
    return {invH * (center + 0.5 * weight(b - a) * ((b - a) - (c - b))),
        invH * (center + 0.5 * weight(d - c) * ((c - b) - (d - c)))};
}

// Cubic point transfer at a DG/FD interface. Both sides store point
// values. Normal extrapolation and transverse interpolation must have
// O(h^4) errors, since the evolution operator divides the error by h.
struct Cubic {
    int first{};
    std::array<double, dg> weights{};

    template <std::size_t N>
    constexpr Cubic(std::array<double, N> const &nodes, double x) {
        static_assert(N == dg || N == fd);
        if constexpr (N == fd) {
            first = std::clamp(int(x * fd + 0.5) - 2, 0, fd - dg);
        }
        for (int i = 0; i < dg; ++i) {
            double const xi = nodes[first + i];
            weights[i] = 1;
            for (int j = 0; j < dg; ++j) {
                if (j != i) {
                    double const xj = nodes[first + j];
                    weights[i] *= (x - xj) / (xi - xj);
                }
            }
        }
    }
};

inline constexpr auto centers = [] {
    std::array<double, fd> x{};
    for (int i = 0; i < fd; ++i) {
        x[i] = (i + 0.5) / fd;
    }
    return x;
}();

constexpr std::array<int, 3> strides(int n) {
    return {n * n, n, 1};
}

// A face has matching physical extent on both elements, but the two
// tangential point sets differ. Interpolate one index at a time, reusing
// a single pair of planes for all faces. The FD side needs two layers of
// DG samples. The DG side needs only the exterior trace from the FD side.
inline void interpolate(State &out, State const *in, int stride, Cubic const &poly) {
    in += stride * poly.first;
    for (std::size_t f = 0; f < out.size(); ++f) {
        out[f] = poly.weights[0] * in[0][f] + poly.weights[1] * in[stride][f]
            + poly.weights[2] * in[2 * stride][f] + poly.weights[3] * in[3 * stride][f];
    }
}

template <std::size_t From, std::size_t To>
void transfer(State *ghost, State *work, State const *source, int axis, int side,
    std::array<double, From> const &x, std::array<double, To> const &target) {
    constexpr auto stride = strides(int(From));
    int const s = stride[axis], t = stride[(axis + 1) % 3], v = stride[(axis + 2) % 3];
    auto *tmp = work + fd * fd;
    for (int layer = 0; layer < (To == fd ? 2 : 1); ++layer) {
        Cubic const normal(x, side > 0 ? target[layer] : target[To - 1 - layer]);
        for (int i = 0; i < int(From); ++i) {
            for (int j = 0; j < int(From); ++j) {
                interpolate(work[i * From + j], source + i * t + j * v, s, normal);
            }
        }
        for (int i = 0; i < int(To); ++i) {
            Cubic const along(x, target[i]);
            for (int j = 0; j < int(From); ++j) {
                interpolate(tmp[i * From + j], work + j, From, along);
            }
        }
        for (int j = 0; j < int(To); ++j) {
            Cubic const across(x, target[j]);
            for (int i = 0; i < int(To); ++i) {
                interpolate(ghost[(layer * To + i) * To + j], tmp + i * From, 1, across);
            }
        }
    }
}

} // namespace fo_ccz4::subcell
