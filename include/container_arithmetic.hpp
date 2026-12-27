// Elementwise arithmetic and vector operations for state containers.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "util.hpp"

template <typename T>
struct CanDoArithmetic {
    static constexpr bool value = false;
};

template <typename T, auto extent>
struct CanDoArithmetic<std::array<T, extent>> {
    static constexpr bool value = true;
};

template <typename T, typename std::enable_if<CanDoArithmetic<T>::value, int>::type = 0>
inline constexpr T& operator+=(T& A, T const& B) {
    int const cnt = A.size();
    for (int i = 0; i < cnt; i++) {
        A[i] += B[i];
    }
    return A;
}

template <typename T, typename std::enable_if<CanDoArithmetic<T>::value, int>::type = 0>
inline constexpr T& operator-=(T& A, T const& B) {
    int const cnt = A.size();
    for (int i = 0; i < cnt; i++) {
        A[i] -= B[i];
    }
    return A;
}

template <typename T, typename std::enable_if<CanDoArithmetic<T>::value, int>::type = 0>
inline constexpr T& operator*=(T& A, T const& B) {
    int const cnt = A.size();
    for (int i = 0; i < cnt; i++) {
        A[i] *= B[i];
    }
    return A;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T& operator/=(T& A, T const& B) {
    int const cnt = A.size();
    for (int i = 0; i < cnt; i++) {
        A[i] /= B[i];
    }
    return A;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T& operator%=(T& A, T const& B) {
    int const cnt = A.size();
    for (int i = 0; i < cnt; i++) {
        A[i] %= B[i];
    }
    return A;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator+(T const& A) {
    return A;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator-(T const& A) {
    auto B = A;
    for (auto& b : B) {
        b = -b;
    }
    return B;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator+(T const& A, T const& B) {
    auto C = A;
    C += B;
    return C;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator-(T const& A, T const& B) {
    auto C = A;
    C -= B;
    return C;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator*(T const& A, T const& B) {
    auto C = A;
    C *= B;
    return C;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator/(T const& A, T const& B) {
    auto C = A;
    C /= B;
    return C;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator%(T const& A, T const& B) {
    auto C = A;
    C %= B;
    return C;
}

namespace container_detail {

// Converting a scalar to the element type first can turn a divisor into zero.
template <typename T, typename S>
concept MixedScale = std::is_arithmetic_v<T> && std::is_arithmetic_v<S> &&
    !std::is_same_v<T, S> && (std::is_integral_v<T> || !std::is_same_v<T, decltype(T{} * S{})>);

}    // namespace container_detail

template <typename T, size_t N, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto& operator*=(std::array<T, N>& a, S scale) {
    for (auto& x : a) {
        x *= scale;
    }
    return a;
}

template <typename T, size_t N, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto& operator/=(std::array<T, N>& a, S scale) {
    for (auto& x : a) {
        x /= scale;
    }
    return a;
}

template <typename T, size_t N, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto operator*(std::array<T, N> const& a, S scale) {
    std::array<decltype(T{} * scale), N> result;
    for (size_t i = 0; i < N; ++i) {
        result[i] = a[i] * scale;
    }
    return result;
}

template <typename T, size_t N, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto operator*(S scale, std::array<T, N> const& a) {
    return a * scale;
}

template <typename T, size_t N, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto operator/(std::array<T, N> const& a, S scale) {
    std::array<decltype(T{} / scale), N> result;
    for (size_t i = 0; i < N; ++i) {
        result[i] = a[i] / scale;
    }
    return result;
}

template <typename T, typename std::enable_if<CanDoArithmetic<T>::value, int>::type = 0>
inline constexpr T& operator*=(T& A, typename T::value_type const b) {
    int const cnt = A.size();
    for (int i = 0; i < cnt; i++) {
        A[i] *= b;
    }
    return A;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T& operator/=(T& A, typename T::value_type const b) {
    int const cnt = A.size();
    for (int i = 0; i < cnt; i++) {
        A[i] /= b;
    }
    return A;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator*(T const& A, typename T::value_type const& b) {
    auto C = A;
    C *= b;
    return C;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator*(typename T::value_type const& a, T const& B) {
    return B * a;
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr T operator/(T const& A, typename T::value_type const& b) {
    auto C = A;
    C /= b;
    return C;
}

namespace container_detail {

template <typename T>
constexpr T checkedEntry(auto value) {
    if (value < std::numeric_limits<T>::lowest() || value > std::numeric_limits<T>::max()) {
        throw std::overflow_error("Integer entry out of range");
    }
    return static_cast<T>(value);
}

// The operand types alone do not determine the destination width. In
// particular, two short entries promote to int before multiplication.
template <typename Result, typename L, typename R>
constexpr decltype(auto) entryProduct(L const& x, R const& y) {
    if constexpr (std::is_integral_v<L> && std::is_integral_v<R> &&
        !std::is_same_v<Result, bool>) {
        Result value;
        if (__builtin_mul_overflow(x, y, &value))
            throw std::overflow_error("Integer product out of range");
        return value;
    } else {
        return x * y;
    }
}

// Signed 128 bits hold every product of standard integers except for
// large unsigned times unsigned, which cannot cancel. Track carries past
// that width until the whole dot product has been accumulated.
template <typename Result>
constexpr Result integerDot(std::size_t count, auto left, auto right) {
    __int128_t sum = 0;
    std::ptrdiff_t carry = 0;
    for (std::size_t k = 0; k < count; ++k) {
        auto const term = entryProduct<__int128_t>(left(k), right(k));
        if (__builtin_add_overflow(sum, term, &sum))
            carry += term < 0 ? -1 : 1;
    }
    if (carry != 0)
        throw std::overflow_error("Integer product out of range");
    return checkedEntry<Result>(sum);
}

}    // namespace container_detail

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr auto dot(T const& a, T const& b) {
    // Promote small integer products, but keep owning storage for
    // vector-valued entries whose product is a lazy expression.
    using Value = typename T::value_type;
    if constexpr (std::is_integral_v<Value>) {
        // Two unsigned 16-bit operands promote to signed int, which cannot
        // even represent their maximum product. Widen before multiplying.
        using Sum = std::conditional_t<sizeof(Value) == sizeof(std::uint16_t),
            std::int64_t, decltype(a[0] * b[0])>;
        return container_detail::integerDot<Sum>(a.size(),
            [&](std::size_t i) { return a[i]; }, [&](std::size_t i) { return b[i]; });
    } else {
        if (a.size() == 0) {
            return Value{};
        }
        Value sum = a[0] * b[0];
        for (size_t d = 1; d < a.size(); ++d) {
            sum += a[d] * b[d];
        }
        return sum;
    }
}

namespace container_detail {

// Scale before squaring. Keep one scale per SIMD lane and replace zero
// divisors by one, so the zero vector keeps its length and direction.
template <typename V>
inline constexpr V divisor(V x) {
    using Scalar = typename ElementType<V>::type;
    if constexpr (std::is_arithmetic_v<V>) {
        return x == 0 || std::isinf(x) ? 1 : x;
    } else {
        where((x == V(0)) | (x == V(std::numeric_limits<Scalar>::infinity())), x) = V(1);
        return x;
    }
}

template <typename T>
inline constexpr auto normScale(T const& a) {
    using std::abs;
    using std::max;
    using std::sqrt;
    using V = decltype(sqrt(typename T::value_type(0)));
    V scale(0);
    for (auto const& x : a) {
        scale = max(scale, abs(V(x)));
    }
    return divisor(scale);
}

}    // namespace container_detail

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr auto norm(T const& a) {
    using std::sqrt;
    auto const scale = container_detail::normScale(a);
    decltype(scale * scale) sum(0);
    for (auto const& x : a) {
        auto const scaled = x / scale;
        sum += scaled * scaled;
    }
    return scale * sqrt(sum);
}

template <typename T, std::enable_if_t<CanDoArithmetic<T>::value, int> = 0>
inline constexpr auto normalize(T const& a) {
    using std::sqrt;
    if constexpr (std::is_integral_v<typename T::value_type>) {
        std::array<double, T{}.size()> promoted;
        std::copy(a.begin(), a.end(), promoted.begin());
        return normalize(promoted);
    } else {
        auto unit = a / container_detail::normScale(a);
        unit /= container_detail::divisor(sqrt(dot(unit, unit)));
        return unit;
    }
}
