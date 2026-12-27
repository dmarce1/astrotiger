// Shared gray and groupwise angular collision integrals.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>

#if defined(__AVX512VL__) && defined(__GNUC__)
#include <immintrin.h>
#endif

#include "m3_closure.hpp"
#include "m4_closure.hpp"
#include "simd.hpp"
#include "util.hpp"

namespace radiation::moment_detail {

using Vector = std::array<double, 3>;

// Fields within a band are independent. Keep the sums over frequency
// groups in their original order, including the material heat balance.
template <std::size_t N>
inline void normalize(std::array<double, N>& initial, std::array<double, N> const& input, double unit) {
    // Let the compiler choose the division width for the nine M2 fields.
    if constexpr (N == M2{}.size()) {
        for (std::size_t f = 0; f < N; ++f)
            initial[f] = input[f] / unit;
    } else {
        cell_simd::forEachPack<double, N>([&]<typename V>(std::size_t f) {
            cell_simd::store(&initial[f], cell_simd::load<V>(&input[f]) / unit);
        });
    }
}

struct MomentChange {
    double maximum = 0;
    bool within = true;
};

// On the first iteration compare each component to its own scale. A
// shear can be resolved even when its change is smaller than one ulp of E.
template <std::size_t N>
inline MomentChange compareMoments(std::array<double, N> const& next,
    std::array<double, N> const& current, bool first) {
    constexpr double relative = 8 * std::numeric_limits<double>::epsilon();
    MomentChange change;
    auto const compare = [&]<typename V>(std::size_t f) {
        using std::abs;
        V const old = cell_simd::load<V>(&current[f]);
        V const diff = abs(cell_simd::load<V>(&next[f]) - old);
        V const tolerance = first ? relative * abs(old) : V(2e-14 * next[0]);
        change.within &= std::experimental::all_of(diff <= tolerance);
        if constexpr (std::experimental::is_simd_v<V>)
            change.maximum = std::max(change.maximum, hmax(diff));
        else
            change.maximum = std::max(change.maximum, diff);
    };
    if constexpr (N == 4) {
#if defined(__AVX512VL__) && defined(__GNUC__)
        __m256d const value = _mm256_loadu_pd(next.data());
        __m256d const old = _mm256_loadu_pd(current.data());
        __m256d const sign = _mm256_set1_pd(-0.);
        __m256d const diff = _mm256_andnot_pd(sign, _mm256_sub_pd(value, old));
        // Keeping the multiply packed lets GCC use a memory broadcast
        // for E instead of broadcasting a scalar product.
        __m256d const tolerance = first ?
            _mm256_mul_pd(_mm256_set1_pd(relative), _mm256_andnot_pd(sign, old)) :
            _mm256_maskz_mul_pd(0xF, _mm256_set1_pd(2e-14), _mm256_set1_pd(next[0]));
        for (std::size_t i = 0; i < 4; ++i)
            change.maximum = std::max(change.maximum, diff[i]);
        // A failed lane includes unordered inputs, just as in diff <= tolerance.
        change.within = _mm256_cmp_pd_mask(diff, tolerance, _CMP_NLE_UQ) == 0;
#else
        // Without AVX-512VL the compiler can vectorize across M1 bands.
        for (std::size_t f = 0; f < N; ++f)
            compare.template operator()<double>(f);
#endif
    } else {
        cell_simd::forEachPack<double, N>(compare);
    }
    return change;
}

// Difference before converting units. Preserve the original bit pattern
// for stationary fields, including signed zeros and very small shears.
template <bool SplitM2, std::size_t N>
inline void finishExchangeImpl(std::array<double, N>& result, std::array<double, N> const& input,
    std::array<double, N> const& initial, std::array<double, N> const& state, double unit,
    double dt, bool rate) {
    if constexpr (N == M2{}.size()) {
        if (rate) {
            for (std::size_t f = 0; f < N; ++f)
                result[f] = (state[f] - initial[f]) * unit / dt;
            return;
        }
    }
    auto const finish = [&]<typename V>(std::size_t f) {
        using std::experimental::where;
        V const base = cell_simd::load<V>(&initial[f]);
        V value = cell_simd::load<V>(&state[f]);
        if (rate) {
            value = (value - base) * unit / dt;
        } else {
            auto const unchanged = value == base;
            where(unchanged, value) = 0.;
            value *= unit;
            where(unchanged, value) = cell_simd::load<V>(&input[f]);
        }
        if constexpr (SplitM2) {
            return value;
        } else if constexpr (N == M2{}.size() && std::experimental::is_simd_v<V>) {
            for (std::size_t i = 0; i < V::size(); ++i)
                result[f + i] = value[i];
        } else {
            cell_simd::store(&result[f], value);
        }
    };
    if constexpr (SplitM2) {
        static_assert(N == M2{}.size());
        // Keep the update's broadcast at most four lanes wide. A typed
        // assignment lets the compiler vectorize the rate loop across bands.
        M2 updated;
        cell_simd::forEachPack<double, 4>([&]<typename V>(std::size_t f) {
            cell_simd::store(&updated[f], finish.template operator()<V>(f));
            cell_simd::store(&updated[f + 4], finish.template operator()<V>(f + 4));
        });
        updated[8] = finish.template operator()<double>(8);
        result = updated;
    } else {
        cell_simd::forEachPack<double, N>(finish);
    }
}

// Choose the pack width before branching on rate. A full-width broadcast
// in a runtime M2 update can otherwise leak into the stiff-rate loop.
template <std::size_t N>
#if defined(__GNUC__)
[[gnu::always_inline]]
#endif
inline void finishExchange(std::array<double, N>& result, std::array<double, N> const& input,
    std::array<double, N> const& initial, std::array<double, N> const& state, double unit,
    double dt, bool rate) {
#if defined(__GNUC__)
    if constexpr (N == M2{}.size()) {
        if (!__builtin_constant_p(rate)) {
            finishExchangeImpl<true>(result, input, initial, state, unit, dt, rate);
            return;
        }
    }
#endif
    finishExchangeImpl<false>(result, input, initial, state, unit, dt, rate);
}

inline double dot(Vector const& x, Vector const& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

// In specific units the fourth power can vanish or overflow while
// the blackbody energy is representable. Apply its weight first.
inline double weightedFourth(double a, double x) {
    return a * x * x * x * x;
}

Vector contract(auto const& u, Vector const& b) {
    return {u[4] * b[0] + u[5] * b[1] + u[6] * b[2], u[5] * b[0] + u[7] * b[1] + u[8] * b[2],
        u[6] * b[0] + u[8] * b[1] + (u[0] - u[4] - u[7]) * b[2]};
}

inline auto closeForExchange(M2 const& u, bool const slab) {
    struct Closure {
        ThirdMoment q;
    };
    return Closure{slab ? closeM2Slab(u) : closeM2(u)};
}

inline auto closeForExchange(M3 const& u, bool const slab) {
    struct Closure {
        ThirdMoment q;
        FourthMoment r;
    };
    return Closure{thirdMoment(u), slab ? closeM3Slab(u) : closeM3(u)};
}

inline auto closeForExchange(M4 const& u, bool const slab) {
    struct Closure {
        ThirdMoment q;
        FourthMoment r;
        FifthMoment s;
    };
    return Closure{thirdMoment(u), fourthMoment(u), slab ? closeM4Slab(u) : closeM4(u)};
}

// Moments of 1/[gamma^4 (1 - n.beta)^3]. Polar integration gives
// <nn> = I/3 + a STF(beta beta) and <mu^3> = |beta| (2a - 1).
// With <n_i n_j n_j> = beta_i, the cubic coefficient is (5a - 4)/beta².
struct Anisotropy {
    double quadratic, cubic;
};

inline Anisotropy emissionAnisotropy(double const b2) {
    if (b2 < 0.01) {
        double delta = std::fma(b2, 4.0 / 715, 4.0 / 429);
        delta = std::fma(b2, delta, 4.0 / 231);
        delta = std::fma(b2, delta, 4.0 / 105);
        delta = std::fma(b2, delta, 4.0 / 35);
        return {std::fma(b2, delta, 4.0 / 5), 5 * delta};
    }
    double const b = std::sqrt(b2);
    double const parallel = 2 + (sqr(1 - b2) * std::atanh(b) / b - 1) / b2;
    double const a = (3 * parallel - 1) / (2 * b2);
    return {a, (5 * a - 4) / b2};
}

// For the same emission weight, let A_l = <P_l(mu)>. Integration by
// parts with (1-mu^2) P'_3(mu)/(1-|beta| mu)^2 gives
// 7 A_3 = |beta| (2 A_4 + 5 A_2). Expand A_4/|beta|^4 near rest.
inline double quarticAnisotropy(double b2, double a, double cubic) {
    if (b2 < 0.01) {
        double value = std::fma(b2, 120.0 / 2431, 32.0 / 429);
        value = std::fma(b2, value, 120.0 / 1001);
        value = std::fma(b2, value, 16.0 / 77);
        return std::fma(b2, value, 8.0 / 21);
    }
    return (7 * cubic - 5 * a) / (2 * b2);
}

// Both the stage solve and continuous rate need the emission tensor
// and the next higher angular moment contracted with beta.
void angularTerms(auto const& closure, Vector const& b, double const b2, auto const& apply) {
    auto const [a, cubic] = emissionAnisotropy(b2);
    auto const& q = closure.q;
    int f = 4;
    for (int i = 0; i < 2; ++i) {
        for (int j = i; j < 3; ++j, ++f) {
            double const diag = i == j ? 1.0 / 3 : 0;
            double const r = diag + a * (b[i] * b[j] - b2 * diag);
            double const qb = q(i, j, 0) * b[0] + q(i, j, 1) * b[1] + q(i, j, 2) * b[2];
            apply(f, r, qb);
        }
    }
    if constexpr (requires { closure.r; }) {
        auto const& r = closure.r;
        // Retain xxx, xxy, xxz, xyy, xyz, yyy, yyz. The three
        // components with two z indices follow from the H equations.
        for (int i = 0; i < 2; ++i) {
            for (int j = i; j < 2; ++j) {
                for (int k = j; k < 3; ++k, ++f) {
                    double const trace =
                        (i == j ? b[k] : 0) + (i == k ? b[j] : 0) + (j == k ? b[i] : 0);
                    double const t = (1 - a) * trace + cubic * b[i] * b[j] * b[k];
                    double const rb =
                        r(i, j, k, 0) * b[0] + r(i, j, k, 1) * b[1] + r(i, j, k, 2) * b[2];
                    apply(f, t, rb);
                }
            }
        }
    }
    if constexpr (requires { closure.s; }) {
        // c bbbb + d sum(bb I) + e sum(I I). Tracing twice gives the
        // pressure and energy, fixing the coefficients d and e.
        double const c = quarticAnisotropy(b2, a, cubic);
        double const d = (a - b2 * c) / 7;
        double const e = ((1 - b2 * a) / 3 - b2 * d) / 5;
        auto const& s = closure.s;
        auto const emit = [&](int i, int j, int k, int l, double emission) {
            double const sb = s(i, j, k, l, 0) * b[0] + s(i, j, k, l, 1) * b[1] +
                s(i, j, k, l, 2) * b[2];
            apply(f++, emission, sb);
        };
        double const xx = b[0] * b[0], xy = b[0] * b[1], xz = b[0] * b[2];
        double const yy = b[1] * b[1], yz = b[1] * b[2];
        emit(0, 0, 0, 0, 3 * e + xx * (6 * d + c * xx));
        emit(0, 0, 0, 1, xy * (3 * d + c * xx));
        emit(0, 0, 0, 2, xz * (3 * d + c * xx));
        emit(0, 0, 1, 1, e + d * (xx + yy) + c * xx * yy);
        emit(0, 0, 1, 2, yz * (d + c * xx));
        emit(0, 1, 1, 1, xy * (3 * d + c * yy));
        emit(0, 1, 1, 2, xz * (d + c * yy));
        emit(1, 1, 1, 1, 3 * e + yy * (6 * d + c * yy));
        emit(1, 1, 1, 2, yz * (3 * d + c * yy));
    }
}

}    // namespace radiation::moment_detail
