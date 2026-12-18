// Scalar and array helpers shared by the generator and solver.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <filesystem>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <valarray>

#define THROW(msg)                                                                              \
    throw std::runtime_error(static_cast<std::ostringstream&&>(                                 \
        std::ostringstream() << msg << " [File: " << __FILE__ << ", Line: " << __LINE__ << "]") \
            .str())

namespace math {
using std::abs;
using std::copysign;
using std::max;
using std::min;

// Hold the arrays by reference and the short-lived expression nodes by value.
template <typename T, typename X, typename Y>
struct ValarrayFma {
    using value_type = T;
    template <typename V>
    using Operand = std::conditional_t<std::same_as<V, std::valarray<T>>, V const&, V>;

    T a;
    Operand<X> x;
    Operand<Y> y;

    size_t size() const {
        return x.size();
    }
    T operator[](size_t i) const {
        using std::fma;
        return fma(a, x[i], y[i]);
    }
};

template <typename V, typename T>
concept ValarrayOperand = std::convertible_to<V const&, std::valarray<T>> &&
    requires(V const& v, size_t i) {
        v.size();
        v[i];
    };

template <typename T, ValarrayOperand<T> X, ValarrayOperand<T> Y>
auto fma(T const& a, X const& x, Y const& y) {
    using Expression = ValarrayFma<T, X, Y>;
#ifdef __GLIBCXX__
    // Let libstdc++ evaluate the entire expression during valarray assignment.
    return std::_Expr<Expression, T>(Expression{a, x, y});
#else
    Expression const expression{a, x, y};
    std::valarray<T> result(expression.size());
    for (size_t i = 0; i < result.size(); ++i) {
        result[i] = expression[i];
    }
    return result;
#endif
}
}    // namespace math

void enableFPE();
void disableFPE();
bool writeList(std::string const&, std::string const&, std::string const&);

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
    if (n >= 0) {
        T xm = x;
        T xn = kOne;
        while (n) {
            if (n & 1) {
                xn *= xm;
            }
            n >>= 1;
            if (n) {
                xm *= xm;
            }
        }
        return xn;
    } else {
        return kOne / ipow(x, -n);
    }
}

template <typename T>
inline constexpr T binco(T n, T k) {
    static constexpr T kOne = T(1);
    T num = kOne;
    T den = kOne;
    for (int i = 1; i <= k; i++) {
        num *= T(n + 1 - i);
        den *= T(i);
    }
    return num / den;
}

template <typename T>
inline constexpr T factorial(int n) {
    static constexpr T kOne = T(1);
    if (n <= 1) {
        return kOne;
    } else {
        return T(n) * factorial<T>(n - 1);
    }
}

template <typename T>
inline constexpr T sqr(T r) {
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

template <typename T>
concept HasSize = requires(T const& t) {
    { t.size() } -> std::convertible_to<size_t>;
};

template <typename T>
auto allocateLike(T const& arg)
    requires HasSize<T>
{
    return T(arg.size());
}

template <typename T>
auto allocateLike(T const& arg)
    requires(!HasSize<T>)
{
    return arg;
}

template <typename T>
std::valarray<T> max(std::valarray<T> x, std::valarray<T> const& y) {
    std::valarray<bool> const mask = y > x;
    x[mask] = std::valarray<T>(y[mask]);
    return x;
}

template <typename T>
std::valarray<T> max(std::valarray<T> x, T const& y) {
    std::valarray<bool> const mask = y > x;
    x[mask] = y;
    return x;
}

template <typename T>
std::valarray<T> max(T const& x, std::valarray<T> y) {
    std::valarray<bool> const mask = y < x;
    y[mask] = x;
    return y;
}

template <typename T>
std::valarray<T> min(std::valarray<T> x, std::valarray<T> const& y) {
    std::valarray<bool> const mask = y < x;
    x[mask] = std::valarray<T>(y[mask]);
    return x;
}

template <typename T>
std::valarray<T> min(std::valarray<T> x, T const& y) {
    std::valarray<bool> const mask = y < x;
    x[mask] = y;
    return x;
}

template <typename T>
std::valarray<T> min(T const& x, std::valarray<T> y) {
    std::valarray<bool> const mask = y > x;
    y[mask] = x;
    return y;
}

template <typename T>
std::valarray<T> copysign(std::valarray<T> x, std::valarray<T> const& y) {
    x = std::abs(x);
    std::valarray<bool> const neg = y < T(0);
    x[neg] = -std::valarray<T>(x[neg]);
    return x;
}

template <typename T>
std::valarray<T> copysign(std::valarray<T> x, T const& y) {
    x = std::abs(x);
    return (y < T(0)) ? -x : x;
}

template <typename T>
std::valarray<T> copysign(T const& x, std::valarray<T> y) {
    std::valarray<bool> const neg = y < T(0);
    y = std::abs(x);
    y[neg] = -std::valarray<T>(y[neg]);
    return y;
}

template <typename V>
inline V safeDiv(V const& num, V const& den) {
    using T = ElementType<V>::type;
    constexpr T kTiny = T(sqrt(std::numeric_limits<T>::min()));
    return num / (den + copysign(kTiny, den));
}

template <typename TypeA, typename TypeX, typename TypeC>
TypeX clamp(TypeA const& a, TypeX const& x, TypeC const& c) {
    using namespace math;
    auto const tmp = min(c, x);
    return max(a, tmp);
}
