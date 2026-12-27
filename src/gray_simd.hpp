// Antipodal quadrature for gray M2 through M4 entropy fits.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <numbers>
#include <numeric>

namespace radiation::gray::angular {

namespace stdx = std::experimental;

// Select the widest native pack dividing this angular row. A single odd
// half-rule uses the scalar ABI. No masked or repeated quadrature nodes.
using Native = stdx::native_simd<double>;
template <std::size_t count>
using Pack = stdx::resize_simd_t<std::gcd(count, Native::size()), Native>;

template <typename V>
struct Pair {
    V even, odd, hEven, hOdd;
};

// The masses are w/(a +/- b)^4. Factor their difference to retain tiny
// fluxes, then form the derivative weights with the same reciprocal.
template <typename V>
[[gnu::always_inline]] inline Pair<V> massPair(V const a, V const b, V const weight) {
    V const inverse = 1 / ((a + b) * (a - b));
    V const square = inverse * inverse;
    V const factor = 2 * weight * (square * square);
    V const sum = a * a + b * b, cross = 2 * a * b;
    V const even = factor * (sum * sum + cross * cross);
    V const odd = -2 * factor * sum * cross;
    V const derivative = 4 * inverse;
    return {even, odd, derivative * (a * even - b * odd), derivative * (a * odd - b * even)};
}

// Keep only the two one-dimensional rules. Contiguous azimuths form a
// pack and share the same latitude, radius and weight.
template <std::size_t n>
struct Ring {
    std::array<double, 2 * n> cosine, sine;

    Ring() {
        for (std::size_t j = 0; j < 2 * n; ++j) {
            double const phi = (j + 0.5) * std::numbers::pi / n;
            cosine[j] = std::cos(phi);
            sine[j] = std::sin(phi);
        }
    }

    std::array<double, 2> operator[](std::size_t i) const {
        return {cosine[i], sine[i]};
    }
};

template <std::size_t n>
inline Ring<n> const ring;

template <typename Rule, typename V, bool polarX = false, std::size_t N>
bool sphere(std::array<typename V::value_type, N> const& alpha, auto const& accumulate) {
    constexpr auto n = Rule::nodes.size();
    static_assert((N == 9 || N == 16 || N == 25) && (2 * n) % V::size() == 0);
    for (std::size_t i = n / 2; i < n; ++i) {
        double const mu = Rule::nodes[i];
        double const radius = std::sqrt(1 - mu * mu);
        double const weight = Rule::weights[i] / (4 * n);
        for (std::size_t j = 0; j < 2 * n; j += V::size()) {
            V const first = radius * V(&ring<n>.cosine[j], stdx::element_aligned);
            V const second = radius * V(&ring<n>.sine[j], stdx::element_aligned);
            V const x = polarX ? V(mu) : first;
            V const y = polarX ? first : second;
            V const z = polarX ? second : V(mu);
            V const xx = x * x, xy = x * y, xz = x * z, yy = y * y, yz = y * z;
            // M2 groups the six even entries first. M3 and M4 use degree order.
            constexpr int q = N == 9 ? 1 : 4;
            constexpr int f = N == 9 ? 6 : 1;
            std::array<V, N> m;
            if constexpr (N == 9) {
                m = {1, xx, xy, xz, yy, yz, x, y, z};
            } else {
                m = {1, x, y, z, xx, xy, xz, yy, yz, xx * x, xx * y, xx * z, yy * x,
                    xy * z, yy * y, yy * z};
            }
            V a = std::inner_product(
                m.begin() + q, m.begin() + q + 5, alpha.begin() + q, V(alpha[0]));
            V b = x * alpha[f] + y * alpha[f + 1] + z * alpha[f + 2];
            if constexpr (N >= 16) {
                b = std::inner_product(m.begin() + 9, m.begin() + 16, alpha.begin() + 9, b);
            }
            if constexpr (N == 25) {
                for (int k = 0; k < 7; ++k) {
                    m[16 + k] = x * m[9 + k];
                }
                m[23] = yy * yy;
                m[24] = yy * yz;
                a = std::inner_product(m.begin() + 16, m.end(), alpha.begin() + 16, a);
            }
            if (!stdx::all_of(a > stdx::abs(b))) {
                return false;
            }
            accumulate(m, massPair(a, b, V(weight)));
        }
    }
    return true;
}

// Both slab fits and outgoing hemispheres use the positive half rule.
// Mapping the full rule to [0,1] resolves the jump at the equator.
template <typename Rule, bool mapped>
inline constexpr auto polar = [] {
    constexpr auto count = mapped ? Rule::nodes.size() : Rule::nodes.size() / 2;
    std::array<std::array<double, count>, 2> result;
    for (std::size_t i = 0; i < count; ++i) {
        auto const j = mapped ? i : i + count;
        result[0][i] = mapped ? .5 * (1 + Rule::nodes[j]) : Rule::nodes[j];
        result[1][i] = (mapped ? .25 : .5) * Rule::weights[j];
    }
    return result;
}();

// The slab Hessian is Hankel. Its 2N-1 entries and the closing moment
// share the same powers of mu as the N fitted moments.
template <typename Rule, typename V = Pack<Rule::nodes.size() / 2>, std::size_t N,
    std::size_t H>
bool slab(std::array<double, N> const& alpha, std::array<double, N + 1>& moments,
    std::array<double, H>& gram) {
    constexpr auto count = Rule::nodes.size() / 2;
    static_assert((N >= 3 && N <= 5) && count % V::size() == 0);
    auto const& rule = polar<Rule, false>;
    std::array<V, N + 1> u{};
    // The axial correction may request the derivative of the closing moment as well.
    static_assert(H == 2 * N - 1 || H == 2 * N);
    std::array<V, H> h{};
    for (std::size_t i = 0; i < count; i += V::size()) {
        V const x(&rule[0][i], stdx::element_aligned);
        V const x2 = x * x, x4 = x2 * x2;
        V even = alpha[0] + x2 * alpha[2];
        if constexpr (N == 5) {
            even += x4 * alpha[4];
        }
        V odd = alpha[1];
        if constexpr (N >= 4) {
            odd += x2 * alpha[3];
        }
        odd *= x;
        if (!stdx::all_of(even > stdx::abs(odd))) {
            return false;
        }
        auto const p = massPair(even, odd, V(&rule[1][i], stdx::element_aligned));
        V const flux = x * p.odd, hx = x * p.hOdd;
        u[0] += p.even;
        u[1] += flux;
        u[2] += x2 * p.even;
        u[3] += x2 * flux;
        h[0] += p.hEven;
        h[1] += hx;
        h[2] += x2 * p.hEven;
        h[3] += x2 * hx;
        h[4] += x4 * p.hEven;
        if constexpr (H == 6) {
            h[5] += x4 * hx;
        }
        if constexpr (N >= 4) {
            V const x6 = x4 * x2;
            u[4] += x4 * p.even;
            h[5] += x4 * hx;
            h[6] += x6 * p.hEven;
            if constexpr (H >= 8) {
                h[7] += x6 * hx;
            }
            if constexpr (N == 5) {
                u[5] += x4 * flux;
                V const x8 = x4 * x4;
                h[8] += x8 * p.hEven;
                if constexpr (H == 10) {
                    h[9] += x8 * hx;
                }
            }
        }
    }
    for (std::size_t i = 0; i < u.size(); ++i) {
        moments[i] = stdx::reduce(u[i]);
    }
    for (std::size_t i = 0; i < h.size(); ++i) {
        gram[i] = stdx::reduce(h[i]);
    }
    return true;
}

}    // namespace radiation::gray::angular
