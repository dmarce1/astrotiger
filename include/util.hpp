// Scalar and array helpers shared by the generator and solver.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

#define THROW(msg)                                                                              \
    throw std::runtime_error(static_cast<std::ostringstream&&>(                                 \
        std::ostringstream() << msg << " [File: " << __FILE__ << ", Line: " << __LINE__ << "]") \
            .str())

namespace math {
using std::abs;
using std::copysign;
using std::max;
using std::min;
}    // namespace math

void enableFPE();
void disableFPE();

template <int extent, typename T>
inline constexpr auto repeat(T const& value) {
    std::array<T, extent> a;
    for (int n = 0; n < extent; n++) {
        a[n] = value;
    }
    return a;
}

template <int extent, typename T>
inline constexpr auto insert(T const& value, int i, std::array<T, extent - 1> const& A0) {
    std::array<T, extent> A1;
    std::copy_n(A0.begin(), i, A1.begin());
    A1[i] = value;
    std::copy(A0.begin() + i, A0.end(), A1.begin() + (i + 1));
    return A1;
}

template <typename T>
inline constexpr T ipow(T x, int n) {
    static constexpr T kOne = T(1);
    auto exponent = static_cast<unsigned>(n);
    if (n < 0) {
        if constexpr (std::is_integral_v<T>) {
            if (x == 0)
                throw std::domain_error("Zero raised to a negative integer power");
        }
        x = kOne / x;
        exponent = 0u - exponent;    // Also defined for INT_MIN.
    }
    auto const multiply = [](T& value, T const& factor) {
        if constexpr (std::is_integral_v<T> && !std::is_same_v<T, bool>) {
            if (__builtin_mul_overflow(value, factor, &value))
                throw std::overflow_error("Integer power exceeds the result type");
        } else {
            value *= factor;
        }
    };
    T result = kOne;
    while (exponent) {
        if (exponent & 1) {
            multiply(result, x);
        }
        exponent >>= 1;
        if (exponent) {
            multiply(x, x);
        }
    }
    return result;
}

template <typename T>
inline constexpr T binco(T n, T k) {
    static constexpr T kOne = T(1);
    if constexpr (std::is_integral_v<T>) {
        if (k == 0) {
            return kOne;
        }
        if (k < 0)
            return T(0);
        if constexpr (std::is_signed_v<T>) {
            if (n < 0) {
                // C(n,k) = (-1)^k C(k-n-1,k). Form the upper argument
                // without negating the minimum signed integer.
                using U = std::make_unsigned_t<T>;
                U const top = U(k) + U(-(n + 1));
                U const magnitude = binco(top, U(k));
                T result;
                if (k % 2 ? __builtin_sub_overflow(0, magnitude, &result) :
                            __builtin_add_overflow(0, magnitude, &result))
                    throw std::overflow_error("Binomial coefficient exceeds the result type");
                return result;
            }
        }
        if (k > n)
            return T(0);
        k = std::min(k, T(n - k));
    } else if constexpr (std::is_floating_point_v<T>) {
        if (!std::isfinite(n) || !std::isfinite(k)) {
            throw std::domain_error("Nonfinite binomial argument");
        }
        if (k < 0 && std::trunc(k) == k)
            return T(0);
        // Symmetry only applies to whole arguments. Avoid passing through
        // the much larger central coefficient on the way to a small result.
        if (n >= 0 && std::trunc(n) == n && std::trunc(k) == k) {
            if (k > n) {
                return T(0);
            }
            k = std::min(k, n - k);
        }
        // Beyond the last consecutive integer, ++i can round back to i.
        // Check after symmetry so large n with a small complement still works.
        constexpr T last = std::numeric_limits<T>::radix / std::numeric_limits<T>::epsilon();
        if (k >= last) {
            throw std::overflow_error("Binomial index exceeds consecutive integer range");
        }
        // For fractional n, symmetry cannot avoid a large middle term.
        // Pair the positive numerators in increasing order with 1,...,m
        // (DLMF 1.2.6). The remaining ratios have magnitude below one.
        if (n > 0 && k > n / 2 && std::trunc(k) == k && std::trunc(n) != n) {
            T const m = std::min(k, std::ceil(n));
            T result = kOne;
            for (T i = kOne; i <= m; ++i)
                result *= (n - (m - i)) / i;
            for (T i = m + kOne; i <= k; ++i)
                result *= (n - (i - kOne)) / i;
            return result;
        }
    }
    T result = kOne;
    for (T i = kOne; i <= k; ++i) {
        T const factor = n - (i - kOne);
        if constexpr (std::is_integral_v<T>) {
            // After cancellation the remaining denominator divides result exactly.
            T const common = std::gcd(factor, i);
            result /= i / common;
            T const multiplier = factor / common;
            if (result > std::numeric_limits<T>::max() / multiplier) {
                throw std::overflow_error("Binomial coefficient exceeds the result type");
            }
            result *= multiplier;
        } else {
            result *= factor / i;
        }
    }
    return result;
}

template <typename T>
inline constexpr T factorial(int n) {
    if (n < 0) {
        throw std::domain_error("Negative factorial argument");
    }
    T result(1);
    for (int i = 2; i <= n; ++i) {
        if constexpr (std::is_integral_v<T>) {
            if (result > std::numeric_limits<T>::max() / i) {
                throw std::overflow_error("Factorial exceeds the result type");
            }
        }
        result *= T(i);
    }
    return result;
}

template <typename T>
inline constexpr T sqr(T r) {
    if constexpr (std::is_integral_v<T>)
        return ipow(r, 2);
    else
        return r * r;
}

template <typename T>
inline constexpr T sign(T number) {
    static constexpr T kZero = T(0);
    static constexpr T kOne = T(1);
    if (number > kZero) {
        return +kOne;
    } else if (number < kZero) {
        return -kOne;
    } else {
        return kZero;
    }
}

inline constexpr int nonepow(int k) {
    return 1 - 2 * (k & 1);
}

template <typename T, int dimensions>
inline constexpr std::array<T, dimensions> zeroArray() {
    std::array<T, dimensions> u;
    u.fill(T(0));
    return u;
}

template <int dimensions>
inline constexpr std::array<int, dimensions> unit(int d) {
    auto u = zeroArray<int, dimensions>();
    u[d] = 1;
    return u;
}

template <typename T, typename = void>
struct ElementType {
    using type = T;
};

template <typename T>
struct ElementType<T, std::void_t<typename T::value_type>> {
    using type = typename ElementType<typename T::value_type>::type;
};

template <typename T, size_t extent>
constexpr std::array<T, extent> makeFilledArray(T const& value) {
    std::array<T, extent> arr{};
    arr.fill(value);
    return arr;
}

void installFpeHandler();

void toFile(std::string const& content, std::filesystem::path const& filePath);

template <typename V>
inline V safeDiv(V const& num, V const& den) {
    using T = ElementType<V>::type;
    constexpr T kTiny = T(sqrt(std::numeric_limits<T>::min()));
    using std::copysign;
    return num / (den + copysign(V(kTiny), den));
}

template <typename TypeA, typename TypeX, typename TypeC>
TypeX clamp(TypeA const& a, TypeX const& x, TypeC const& c) {
    using namespace math;
    auto const tmp = min(c, x);
    return max(a, tmp);
}
