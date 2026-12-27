#include <cmath>
#include <cstdio>
#include <experimental/simd>
#include <limits>

namespace {

template <class T>
bool check(T delta) {
    using V = std::experimental::native_simd<T>;
    using std::fma;
    // Round-to-nearest gives (1+d)*(1-d) -> 1. Only explicit fusion
    // should preserve the residual -d^2. Force runtime inputs, leaving
    // the product itself free to contract if the flags regress.
    T const volatile left = 1 + delta, right = 1 - delta;
    T const a = left, b = right;
    T const residual = -delta * delta;
    if (a * b - 1 != 0 || fma(a, b, T(-1)) != residual) {
        std::fputs("Unexpected scalar contraction or FMA rounding\n", stderr);
        return false;
    }
    V const x(a), y(b);
    if (!all_of(x * y - V(1) == V(0)) || !all_of(fma(x, y, V(-1)) == V(residual))) {
        std::fputs("Unexpected SIMD contraction or FMA rounding\n", stderr);
        return false;
    }

    T const volatile nan = std::numeric_limits<T>::quiet_NaN();
    T const volatile negativeZero = -T(0);
    T const volatile smallest = std::numeric_limits<T>::min();
    T const volatile half = smallest * T(0.5);
    if (std::isfinite(nan) || !std::signbit(negativeZero) || half + half != smallest) {
        std::fputs("Finite checks, signed zero or gradual underflow lost\n", stderr);
        return false;
    }
    // An ordered sum must not be reassociated into large + (-large + 1).
    T const volatile large = T(1) / (delta * delta);
    T const first = large, second = -large;
    if ((first + second) + 1 != 1 || first + (second + 1) != 0) {
        std::fputs("Reduction order changed\n", stderr);
        return false;
    }
    return true;
}

}    // namespace

int main() {
    return check(0x1p-13f) && check(0x1p-27) ? 0 : 1;
}
