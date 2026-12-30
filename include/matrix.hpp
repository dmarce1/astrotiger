// Fixed-size matrix arithmetic, factorizations and linear solves.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stacktrace>
#include <stdexcept>
#include <string>
#include <system_error>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include "matrix_core.hpp"

namespace matrix_detail {

using container_detail::checkedEntry;

template <bool subtract, typename T>
constexpr void luUpdate(T& entry, T const& lower, T const& upper) {
    if constexpr (std::is_floating_point_v<T>) {
        // Fuse only at the overflow boundary. An ordinary rounded
        // product can be essential to reproducing an exact zero pivot.
        T const a = std::abs(lower), b = std::abs(upper);
        if ((a > 0x1p60 || b > 0x1p60) && a > 1 && b >= std::numeric_limits<T>::max() / a) {
            entry = std::fma(subtract ? -lower : lower, upper, entry);
            return;
        }
    }
    if constexpr (subtract)
        entry -= lower * upper;
    else
        entry += lower * upper;
}

// Fraction-free Gauss-Jordan (Bareiss) on [A | I]. Each update divides
// exactly by the previous pivot. Store signed 64-bit minors and widen
// before subtracting their products to avoid intermediate overflow.
template <typename Determinant, typename T, int extent>
constexpr Determinant integerInverse(SquareMatrix<T, extent>& A) {
    using Word = std::int64_t;
    using Wide = __int128_t;
    std::array<std::array<Word, 2 * extent>, extent> work{};
    for (int r = 0; r < extent; ++r) {
        for (int c = 0; c < extent; ++c) {
            work[r][c] = checkedEntry<Word>(Wide(A(r, c)));
        }
        work[r][extent + r] = 1;
    }
    Word previous = 1;
    int sign = 1;
    for (int i = 0; i < extent; ++i) {
        int k = i;
        while (k < extent && work[k][i] == 0) {
            ++k;
        }
        if (k == extent) {
            return 0;
        }
        if (k != i) {
            std::swap(work[k], work[i]);
            sign = -sign;
        }
        Wide const pivot = work[i][i];
        for (int r = 0; r < extent; ++r) {
            if (r == i) {
                continue;
            }
            Wide const factor = work[r][i];
            for (int c = i + 1; c < 2 * extent; ++c) {
                Wide const value = pivot * work[r][c] - factor * work[i][c];
                work[r][c] = checkedEntry<Word>(value / previous);
            }
        }
        previous = work[i][i];
    }
    // An integer matrix has an integer inverse exactly when |det| = 1.
    if (previous != 1 && previous != -1) {
        throw std::domain_error("Matrix inverse requires fractional entries");
    }
    auto const det = checkedEntry<Determinant>(Wide(sign) * previous);
    for (int r = 0; r < extent; ++r) {
        for (int c = 0; c < extent; ++c) {
            A(r, c) = checkedEntry<T>(Wide(previous) * work[r][extent + c]);
        }
    }
    return det;
}

}    // namespace matrix_detail

template <typename T, int extent>
    requires std::is_integral_v<T>
constexpr T matrixInverseAndDeterminant(SquareMatrix<T, extent>& A) {
    return matrix_detail::integerInverse<T>(A);
}

namespace matrix_detail {

// Keep the exponent separate through pivot products and cofactor sums.
// Intermediate factors can overflow or underflow in either order, even
// for a determinant of one. Ordinary magnitudes need no rescaling.
template <typename T>
struct ScaledDeterminant {
    T fraction;
    std::int64_t exponent = 0;

    constexpr T normalize(T x) {
        T const magnitude = std::abs(x);
        // Two such factors and their sum stay in range even for float.
        if ((magnitude > T(0x1p32) || (magnitude != 0 && magnitude < T(0x1p-32))) &&
            std::isfinite(x)) {
            int shift = 0;
            x = std::frexp(x, &shift);
            exponent += shift;
        }
        return x;
    }

    constexpr void multiply(T x) {
        if constexpr (std::is_floating_point_v<T>) {
            x = normalize(x);
            fraction = normalize(fraction * x);
        } else {
            fraction *= x;
        }
    }

    constexpr T value(std::int64_t scale = 0) const {
        if constexpr (std::is_floating_point_v<T>) {
            // An exponent outside this interval already gives zero or
            // infinity. Bound the conversion to ldexp's int argument.
            constexpr std::int64_t limit = 2 * std::numeric_limits<T>::max_exponent;
            if (exponent != scale)
                return std::ldexp(fraction, int(std::clamp(exponent - scale, -limit, limit)));
        }
        return fraction;
    }

    constexpr void add(ScaledDeterminant term) {
        if (term.fraction == 0)
            return;
        if (fraction == 0) {
            *this = term;
            return;
        }
        auto const scale = std::max(exponent, term.exponent);
        fraction = value(scale) + term.value(scale);
        exponent = scale;
        fraction = normalize(fraction);
    }
};

// Kahan's compensated ad - bc (Jeannerod, Louvet & Muller, 2013).
// Align the two product exponents before subtracting. Dividing either
// column by a pivot first can lose the entire other column.
template <typename T>
constexpr ScaledDeterminant<T> determinant2(SquareMatrix<T, 2> const &m) {
    ScaledDeterminant<T> ad{1}, bc{1};
    T a = ad.normalize(m(0, 0)), b = bc.normalize(m(0, 1));
    T const c = bc.normalize(m(1, 0)), d = ad.normalize(m(1, 1));
    if (b == 0 || c == 0) {
        ad.fraction = ad.normalize(a * d);
        return ad;
    }
    if (a == 0 || d == 0) {
        bc.fraction = bc.normalize(-b * c);
        return bc;
    }
    if (ad.exponent < bc.exponent) {
        a = std::ldexp(a, int(ad.exponent - bc.exponent));
        ad.exponent = bc.exponent;
    } else if (ad.exponent > bc.exponent) {
        b = std::ldexp(b, int(bc.exponent - ad.exponent));
    }
    T const rounded = b * c;
    ad.fraction = ad.normalize(std::fma(a, d, -rounded) + std::fma(-b, c, rounded));
    return ad;
}

// Reserve exponent headroom for products and successive pivot ratios.
// This is a range check on the input, not a condition number estimate.
template <typename T>
inline constexpr bool canWiden = std::is_floating_point_v<T> &&
    std::numeric_limits<T>::max_exponent < std::numeric_limits<long double>::max_exponent;

template <int factors, typename T, int rows, int columns>
constexpr bool needsWideRange(Matrix<T, rows, columns> const& a) {
    constexpr T limit = ipow(T(2), (std::numeric_limits<T>::max_exponent - 1) / factors);
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < columns; ++j) {
            T const x = std::abs(a(i, j));
            if (x > limit || (x != 0 && x < 1 / limit))
                return true;
        }
    }
    return false;
}

// Inverse-only callers do not need the pivot product. It can overflow or
// underflow even on a scaled orthogonal matrix with a finite inverse.
template <bool determinant, typename T, int extent>
constexpr T pivotedInverse(SquareMatrix<T, extent>& A) {
    constexpr T kZero(0), kOne(1);
    ScaledDeterminant<T> det{kOne};
    if constexpr (extent == 2 && std::is_floating_point_v<T>) {
        det = determinant2(A);
        if (det.fraction == kZero)
            return kZero;
        auto const divide = [&](T x) {
            if (x == kZero)
                return x;
            if (!det.exponent)
                return x / det.fraction;
            int shift = 0;
            T const fraction = std::frexp(x, &shift);
            return std::ldexp(fraction / det.fraction, shift - int(det.exponent));
        };
        if (A(0, 1) == kZero || A(1, 0) == kZero) {
            // Avoid rounding the diagonal through the determinant.
            A(0, 0) = kOne / A(0, 0);
            A(1, 1) = kOne / A(1, 1);
        } else {
            T const a = A(0, 0);
            A(0, 0) = divide(A(1, 1));
            A(1, 1) = divide(a);
        }
        A(0, 1) = divide(-A(0, 1));
        A(1, 0) = divide(-A(1, 0));
        return determinant ? det.value() : kOne;
    }
    if constexpr (extent > 2 && canWiden<T>) {
        // A pivot row can contain both h and 1/h. Their ratio may not
        // fit until the next pivot cancels the extra factor. Preserve
        // the original entries, including tiny ones in large columns.
        if (needsWideRange<2 * extent>(A)) {
            SquareMatrix<long double, extent> wide;
            std::copy(A.begin(), A.end(), wide.begin());
            auto const result = pivotedInverse<determinant>(wide);
            if (result != 0)
                std::copy(wide.begin(), wide.end(), A.begin());
            return static_cast<T>(result);
        }
    }
    auto D = SquareMatrix<T, extent>::identity();
    for (int i = 0; i < extent; ++i) {
        int k = i;
        for (int r = i + 1; r < extent; ++r) {
            using std::abs;
            if (abs(A(r, i)) > abs(A(k, i))) {
                k = r;
            }
        }
        T const pivot = A(k, i);
        if (pivot == kZero) {
            return kZero;
        }
        if (k != i) {
            for (int j = 0; j < extent; ++j) {
                std::swap(A(i, j), A(k, j));
                std::swap(D(i, j), D(k, j));
            }
            if constexpr (determinant) {
                det.fraction = -det.fraction;
            }
        }
        // Divide directly so equal columns give an exact unit multiplier.
        // Only the trailing columns of A are read in subsequent iterations.
        for (int j = i + 1; j < extent; ++j)
            A(i, j) /= pivot;
        for (int j = 0; j < extent; ++j)
            D(i, j) /= pivot;
        if constexpr (determinant) {
            det.multiply(pivot);
        }
        for (int r = 0; r < extent; ++r) {
            if (r == i) {
                continue;
            }
            T const f = A(r, i);
            for (int j = i + 1; j < extent; ++j)
                A(r, j) -= f * A(i, j);
            for (int j = 0; j < extent; ++j)
                D(r, j) -= f * D(i, j);
        }
    }
    A = D;
    return det.value();
}

}    // namespace matrix_detail

template <typename T, int extent>
    requires (!std::is_integral_v<T>)
constexpr T matrixInverseAndDeterminant(SquareMatrix<T, extent>& A) {
    return matrix_detail::pivotedInverse<true>(A);
}

template <typename Type, int matrixSize>
Type matrixTrace(SquareMatrix<Type, matrixSize> const& A) {
    if constexpr (matrixSize == 0)
        return Type(0);
    if constexpr (std::is_integral_v<Type>) {
        // The number of entries fits int, so standard integer traces fit
        // in a signed 128-bit accumulator, even for uint64_t entries.
        __int128_t sum = 0;
        for (int i = 0; i < matrixSize; ++i)
            sum += A(i, i);
        return matrix_detail::checkedEntry<Type>(sum);
    }
    Type sum = A(0, 0);
    for (int i = 1; i < matrixSize; i++) {
        sum += A(i, i);
    }
    return sum;
}

template <typename Type, int rows, int columns>
constexpr Matrix<Type, columns, rows> matrixTranspose(Matrix<Type, rows, columns> const& B) {
    Matrix<Type, columns, rows> A;
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < columns; c++) {
            A(c, r) = B(r, c);
        }
    }
    return A;
}

template <typename Type, int matrixSize>
constexpr SquareMatrix<Type, matrixSize - 1> subMatrix(
    SquareMatrix<Type, matrixSize> const& A, int row, int col) {
    assert(0 <= row && row < matrixSize);
    assert(0 <= col && col < matrixSize);
    SquareMatrix<Type, matrixSize - 1> M;
    for (int r = 0; r < matrixSize - 1; ++r) {
        int const sourceRow = r + (r >= row);
        for (int c = 0; c < matrixSize - 1; ++c) {
            M(r, c) = A(sourceRow, c + (c >= col));
        }
    }
    return M;
}

namespace matrix_detail {

// Keep minors scaled until the outermost expansion is complete.
template <typename T, int extent>
constexpr ScaledDeterminant<T> floatingMinor(SquareMatrix<T, extent> const& a) {
    if constexpr (extent == 1) {
        ScaledDeterminant<T> result{1};
        result.multiply(a(0, 0));
        return result;
    } else if constexpr (extent == 2) {
        return determinant2(a);
    } else {
        ScaledDeterminant<T> sum{0};
        for (int c = 0; c < extent; ++c) {
            if (a(0, c) == 0)
                continue;
            auto term = floatingMinor(subMatrix(a, 0, c));
            term.multiply(c % 2 ? -a(0, c) : a(0, c));
            sum.add(term);
        }
        return sum;
    }
}

// Keep the entire cofactor expansion wide. A minor or a product may
// exceed the entry type even when the requested determinant fits.
template <typename T, int extent>
constexpr __int128_t integerMinor(SquareMatrix<T, extent> const& a, bool negate = false) {
    using Wide = __int128_t;
    if constexpr (extent == 1) {
        return negate ? -Wide(a(0, 0)) : Wide(a(0, 0));
    } else if constexpr (extent == 2) {
        // Even the two products of uint64_t entries can exceed signed Wide.
        using Product = std::conditional_t<std::is_signed_v<T>, Wide, __uint128_t>;
        Product const x = Product(a(0, 0)) * a(1, 1);
        Product const y = Product(a(0, 1)) * a(1, 0);
        Wide result;
        if (__builtin_sub_overflow(negate ? y : x, negate ? x : y, &result))
            throw std::overflow_error("Integer matrix minor out of range");
        return result;
    } else {
        Wide result = 0;
        for (int c = 0; c < extent; ++c) {
            if (a(0, c) == 0)
                continue;
            Wide const minor = integerMinor(subMatrix(a, 0, c), negate != (c % 2 != 0));
            Wide term;
            if (__builtin_mul_overflow(a(0, c), minor, &term) ||
                __builtin_add_overflow(result, term, &result))
                throw std::overflow_error("Integer matrix minor out of range");
        }
        return result;
    }
}

}    // namespace matrix_detail

template <typename T, int extent>
constexpr T matrixDeterminant(SquareMatrix<T, extent> const& A);

template <typename T, int extent>
constexpr T matrixCofactor(SquareMatrix<T, extent> const& A, int r, int c) {
    if constexpr (extent > 1 && std::is_integral_v<T>) {
        return matrix_detail::checkedEntry<T>(
            matrix_detail::integerMinor(subMatrix(A, r, c), (r + c) % 2 != 0));
    } else if constexpr (extent > 1) {
        if ((r + c) % 2 == 0) {
            return matrixDeterminant(subMatrix(A, r, c));
        } else {
            return -matrixDeterminant(subMatrix(A, r, c));
        }
    } else {
        return T(1);    // The determinant of the empty minor.
    }
}

template <typename T, int extent>
constexpr SquareMatrix<T, extent> matrixCofactor(SquareMatrix<T, extent> const& A) {
    SquareMatrix<T, extent> C;
    for (int r = 0; r < extent; r++) {
        for (int c = 0; c < extent; c++) {
            C(r, c) = matrixCofactor(A, r, c);
        }
    }
    return C;
}

template <typename T, int extent>
constexpr T matrixDeterminant(SquareMatrix<T, extent> const& A) {
    if constexpr (extent == 0) {
        return T(1);
    } else if constexpr (std::is_integral_v<T>) {
        return matrix_detail::checkedEntry<T>(matrix_detail::integerMinor(A));
    } else if constexpr (extent > 1 && std::is_floating_point_v<T>) {
        return matrix_detail::floatingMinor(A).value();
    } else if constexpr (extent > 1) {
        T sum = A(0, 0) * matrixCofactor(A, 0, 0);
        for (int c = 1; c < extent; c++) {
            T cof = matrixCofactor(A, 0, c);
            T const tmp = A(0, c) * cof;
            sum += tmp;
        }
        return sum;
    } else {
        return A(0, 0);
    }
}

template <typename T, int extent>
constexpr SquareMatrix<T, extent> matrixAdjoint(SquareMatrix<T, extent> const& A) {
    return matrixTranspose(matrixCofactor(A));
}

template <typename T, int extent>
constexpr auto matrixInverse(SquareMatrix<T, extent> const& A) {
    if constexpr (std::is_integral_v<T>) {
        auto inverse = A;
        // An unsigned permutation can have determinant -1.
        if (!matrix_detail::integerInverse<int>(inverse)) {
            throw std::domain_error("Singular integer matrix");
        }
        return inverse;
    } else if constexpr (std::is_floating_point_v<T>) {
        auto inverse = A;
        if (!matrix_detail::pivotedInverse<false>(inverse)) {
            throw std::domain_error("Singular matrix");
        }
        return inverse;
    } else {
        T const det = matrixDeterminant(A);
        auto const adj = matrixAdjoint(A);
        return adj / det;
    }
}

template <typename Type, int blockRows, int blockColumns, int innerSize, int extent>
Matrix<Type, blockRows * innerSize, blockColumns * extent> matrixKroneckerProduct(
    Matrix<Type, blockRows, blockColumns> const& A, Matrix<Type, innerSize, extent> const& B) {
    Matrix<Type, blockRows * innerSize, blockColumns * extent> C;
    for (int p = 0; p < blockRows; p++) {
        for (int q = 0; q < blockColumns; q++) {
            for (int m = 0; m < innerSize; m++) {
                for (int n = 0; n < extent; n++) {
                    C(p * innerSize + m, q * extent + n) =
                        container_detail::entryProduct<Type>(A(p, q), B(m, n));
                }
            }
        }
    }
    return C;
}

template <typename T, int extent>
void matrixQRDecomposition(
    SquareMatrix<T, extent> const& A, SquareMatrix<T, extent>& Q, SquareMatrix<T, extent>& R) {
    R = A;
    Q = SquareMatrix<T, extent>::identity();
    for (int j = 0; j < extent; j++) {
        for (int i = j + 1; i < extent; i++) {
            T const x = R(j, j), y = R(i, j);
            if (y == T(0)) {
                continue;
            }
            if constexpr (std::is_integral_v<T>) {
                if (x != 0) {
                    throw std::domain_error("QR rotation requires fractional entries");
                }
                // An exchange is exactly orthogonal even for unsigned entries.
                for (int k = 0; k < extent; ++k) {
                    std::swap(R(i, k), R(j, k));
                    std::swap(Q(k, i), Q(k, j));
                }
            } else {
                // A rounded subnormal length loses the direction. Normalize
                // first, then restore the original scale only on the diagonal.
                T const scale = std::max(std::abs(x), std::abs(y));
                T const u = x / scale, v = y / scale;
                T const length = std::sqrt(u * u + v * v);
                T const c = u / length, s = v / length;
                auto const rotate = [&](T& a, T& b) {
                    T const first = c * a + s * b;
                    b = c * b - s * a;
                    a = first;
                };
                // Apply G to two rows of R and G^T to two columns of Q.
                R(j, j) = scale * length;
                R(i, j) = T(0);
                for (int k = j + 1; k < extent; ++k) {
                    rotate(R(j, k), R(i, k));
                }
                for (int k = 0; k < extent; ++k) {
                    rotate(Q(k, j), Q(k, i));
                }
            }
        }
    }
}

namespace matrix_detail {

// Doolittle's inner products let the complete entry cancel before it
// is stored. Reverse both indices to reconstruct in place from L and U.
template <bool decompose, typename T, int extent>
constexpr void luByEntry(SquareMatrix<T, extent>& a) {
    for (int r = 0; r < extent; ++r) {
        int const i = decompose ? r : extent - 1 - r;
        if constexpr (decompose) {
            if (i > 0 && a(i - 1, i - 1) == 0)
                throw std::domain_error("Zero pivot in unpivoted LU decomposition");
        }
        for (int c = 0; c < extent; ++c) {
            int const j = decompose ? c : extent - 1 - c;
            int const n = std::min(i, j);
            if constexpr (std::is_integral_v<T>) {
                auto const lower = [&](int k) { return !decompose && k == i ? T(1) : a(i, k); };
                auto const upper = [&](int k) { return a(k, j); };
                if constexpr (decompose) {
                    auto const sum = container_detail::integerDot<__int128_t>(n, lower, upper);
                    __int128_t value;
                    if (__builtin_sub_overflow(a(i, j), sum, &value))
                        throw std::overflow_error("Integer LU entry out of range");
                    if (i > j) {
                        __int128_t const pivot = a(j, j);
                        if (pivot == -1 && value == std::numeric_limits<__int128_t>::min())
                            throw std::overflow_error("Integer LU quotient out of range");
                        if (value % pivot != 0)
                            throw std::domain_error("LU decomposition requires fractional entries");
                        value /= pivot;
                    }
                    a(i, j) = checkedEntry<T>(value);
                } else {
                    a(i, j) = container_detail::integerDot<T>(n + 1, lower, upper);
                }
            } else {
                // A partial sum can overflow before a subsequent term
                // cancels it or a subdiagonal entry is divided by its pivot.
                long double value = a(i, j);
                if constexpr (decompose) {
                    // Preserve ordinary rounded updates until a product
                    // or partial sum needs extra exponent range.
                    constexpr T limit = ipow(T(2), std::numeric_limits<T>::max_exponent / 2 - 1);
                    constexpr T largest = std::numeric_limits<T>::max();
                    T partial = a(i, j);
                    int k = 0;
                    for (; k < n; ++k) {
                        T const lower = a(i, k), upper = a(k, j);
                        // A large factor alone need not overflow. Keep the
                        // rounded product so identical columns still cancel.
                        if ((std::abs(lower) > limit || std::abs(upper) > limit) &&
                            std::abs(static_cast<long double>(lower) * upper) > largest)
                            break;
                        T const product = lower * upper;
                        if ((std::abs(partial) > largest / 2 || std::abs(product) > largest / 2) &&
                            std::abs(static_cast<long double>(partial) - product) > largest)
                            break;
                        partial -= product;
                    }
                    if (k == n) {
                        a(i, j) = i > j ? partial / a(j, j) : partial;
                        continue;
                    }
                    value = partial;
                    for (; k < n; ++k)
                        value -= static_cast<long double>(a(i, k)) * a(k, j);
                    if (i > j)
                        value /= a(j, j);
                } else {
                    if (i > j)
                        value *= a(j, j);
                    for (int k = n - 1; k >= 0; --k)
                        value += static_cast<long double>(a(i, k)) * a(k, j);
                }
                a(i, j) = static_cast<T>(value);
            }
        }
    }
}

}    // namespace matrix_detail

template <typename T, int extent>
constexpr auto matrixLUDecompose(SquareMatrix<T, extent> A) {
    if constexpr (std::is_integral_v<T>) {
        matrix_detail::luByEntry<true>(A);
        return A;
    } else if constexpr (extent > 2 && matrix_detail::canWiden<T>) {
        if (matrix_detail::needsWideRange<4>(A)) {
            matrix_detail::luByEntry<true>(A);
            return A;
        }
    }
    for (int n = 0; n < extent - 1; n++) {
        T const pivot = A(n, n);
        if constexpr (std::is_arithmetic_v<T>) {
            if (pivot == 0)
                throw std::domain_error("Zero pivot in unpivoted LU decomposition");
        }
        // The quotient may be finite even when the reciprocal overflows.
        for (int k = n + 1; k < extent; k++)
            A(k, n) /= pivot;
        for (int j = n + 1; j < extent; j++) {
            for (int k = n + 1; k < extent; k++) {
                matrix_detail::luUpdate<true>(A(k, j), A(k, n), A(n, j));
            }
        }
    }
    return A;
}

template <typename T, int extent, int innerSize>
void matrixLUMultiply(SquareMatrix<T, extent> const& LU, Matrix<T, extent, innerSize>& X) {
    if constexpr (extent == innerSize) {
        if (&LU == &X) {
            auto const factors = LU;
            return matrixLUMultiply(factors, X);
        }
    }
    if constexpr (std::is_integral_v<T> || matrix_detail::canWiden<T>) {
        // U X can exceed the entry range before the lower triangle cancels
        // it. Keep just one column wide and check before narrowing.
        using Integer = std::conditional_t<std::is_signed_v<T>, __int128_t, __uint128_t>;
        using Wide = std::conditional_t<std::is_integral_v<T>, Integer, long double>;
        auto const add = [](Wide& sum, T factor, Wide value) {
            if constexpr (std::is_integral_v<T>) {
                Wide term;
                if (__builtin_mul_overflow(factor, value, &term) ||
                    __builtin_add_overflow(sum, term, &sum)) {
                    throw std::overflow_error("Integer LU product out of range");
                }
            } else {
                sum += factor * value;
            }
        };
        auto const multiply = [&] {
            for (int m = 0; m < innerSize; ++m) {
                std::array<Wide, extent> upper{};
                for (int k = 0; k < extent; ++k) {
                    for (int j = k; j < extent; ++j)
                        add(upper[k], LU(k, j), X(j, m));
                    Wide result = upper[k];
                    for (int j = 0; j < k; ++j)
                        add(result, LU(k, j), upper[j]);
                    if constexpr (std::is_integral_v<T>)
                        X(k, m) = matrix_detail::checkedEntry<T>(result);
                    else
                        X(k, m) = static_cast<T>(result);
                }
            }
        };
        if constexpr (std::is_integral_v<T>) {
            return multiply();
        } else if (matrix_detail::needsWideRange<4>(LU) ||
            matrix_detail::needsWideRange<4>(X)) {
            return multiply();
        }
    }
    for (int k = 0; k < extent; k++) {
        for (int m = 0; m < innerSize; m++) {
            X(k, m) *= LU(k, k);
        }
        for (int j = k + 1; j < extent; j++) {
            for (int m = 0; m < innerSize; m++) {
                X(k, m) += LU(k, j) * X(j, m);
            }
        }
    }
    for (int k = extent - 1; k > 0; k--) {
        for (int j = 0; j < k; j++) {
            for (int m = 0; m < innerSize; m++) {
                X(k, m) += LU(k, j) * X(j, m);
            }
        }
    }
}

template <typename T, int extent>
void matrixLURecompose(SquareMatrix<T, extent>& A) {
    if constexpr (std::is_integral_v<T>) {
        return matrix_detail::luByEntry<false>(A);
    } else if constexpr (extent > 2 && matrix_detail::canWiden<T>) {
        if (matrix_detail::needsWideRange<4>(A))
            return matrix_detail::luByEntry<false>(A);
    }
    for (int n = extent - 2; n >= 0; n--) {
        for (int j = n + 1; j < extent; j++) {
            for (int k = n + 1; k < extent; k++) {
                matrix_detail::luUpdate<false>(A(k, j), A(k, n), A(n, j));
            }
        }
        T const a = A(n, n);
        for (int k = n + 1; k < extent; k++)
            A(k, n) *= a;
    }
}

template <typename T, int extent>
struct DiagonalMatrix {
    constexpr T operator()(int c, int r) const {
        if (c == r) {
            return diagonal_[r];
        } else {
            return T(0);
        }
    }
    constexpr T& operator()(int c, int r) {
        assert(c == r);
        if (c != r) {
            throw std::runtime_error("Attempt to assign to diagnal matrix off diagonal\n");
        }
        return diagonal_[r];
    }

private:
    std::array<T, extent> diagonal_;    // Stored diagonal entries.
};

template <typename T, int extent>
constexpr T matrixDeterminant(DiagonalMatrix<T, extent> const& A) {
    if constexpr (std::is_integral_v<T>) {
        // A later zero makes even an oversized partial product irrelevant.
        for (int r = 0; r < extent; ++r)
            if (A(r, r) == 0)
                return 0;
        __int128_t det = 1;
        for (int r = 0; r < extent; ++r)
            if (__builtin_mul_overflow(det, A(r, r), &det))
                throw std::overflow_error("Integer matrix determinant out of range");
        return matrix_detail::checkedEntry<T>(det);
    } else {
        matrix_detail::ScaledDeterminant<T> det{T(1)};
        for (int r = 0; r < extent; r++) {
            det.multiply(A(r, r));
        }
        return det.value();
    }
}

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
template <typename T, int extent>
constexpr DiagonalMatrix<T, extent> matrixInverse(DiagonalMatrix<T, extent> const& A) {
    DiagonalMatrix<T, extent> inverse;
    for (int r = 0; r < extent; r++) {
        if constexpr (std::is_integral_v<T>) {
            if (A(r, r) != 1 && (!std::is_signed_v<T> || A(r, r) != -1)) {
                throw std::domain_error("No integer diagonal inverse");
            }
        }
        if constexpr (std::is_floating_point_v<T>) {
            if (A(r, r) == 0)
                throw std::domain_error("Singular diagonal matrix");
        }
        inverse(r, r) = T(1) / A(r, r);
    }
    return inverse;
}
#pragma GCC diagnostic pop

template <typename Type, int rows, int columns>
std::string toString(Matrix<Type, rows, columns> const& M) {
    auto formatEntry = [](Type const& value) {
        std::ostringstream oss;
        oss << std::scientific << std::setprecision(3) << value;
        return oss.str();
    };
    int maxLen = 0;
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < columns; ++j) {
            std::string const entry = formatEntry(M(i, j));
            maxLen = std::max(maxLen, static_cast<int>(entry.size()));
        }
    }
    std::string line((columns * (maxLen + 3) + 1), '-');
    line += "\n";
    std::string out = line;
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < columns; ++j) {
            std::string cellStr = formatEntry(M(i, j));
            // pad on the left to align
            while (static_cast<int>(cellStr.size()) < maxLen) {
                cellStr = " " + cellStr;
            }
            out += "| " + cellStr + " ";
        }
        out += "|\n" + line;
    }

    return out;
}

template <typename Type, int rows, int columns>
std::string toMathematica(Matrix<Type, rows, columns> const& M) {
    using std::to_string;
    std::string out = "A = {\n";
    for (int i = 0; i < rows; i++) {
        out += "\t{";
        for (int j = 0; j < columns; j++) {
            if constexpr (std::is_floating_point_v<Type>) {
                Type const value = M(i, j);
                if (std::isnan(value)) {
                    out += "Indeterminate";
                } else if (std::isinf(value)) {
                    out += value < 0 ? "-Infinity" : "Infinity";
                } else {
                    // Keep round-trip digits and the Wolfram Language real
                    // number syntax, including a decimal point and *^ exponent.
                    char digits[std::numeric_limits<Type>::max_digits10 + 10];
                    auto const [end, error] = std::to_chars(digits, digits + sizeof(digits),
                        value, std::chars_format::general);
                    if (error != std::errc{})
                        throw std::runtime_error("Cannot format matrix entry");
                    auto const e = std::find(digits, end, 'e');
                    out.append(digits, e);
                    if (std::find(digits, e, '.') == e)
                        out += ".0";
                    if (e != end) {
                        out += "*^";
                        auto exponent = e + 1;
                        if (*exponent == '-')
                            out += '-';
                        if (*exponent == '-' || *exponent == '+')
                            ++exponent;
                        while (exponent + 1 < end && *exponent == '0')
                            ++exponent;
                        out.append(exponent, end);
                    }
                }
            } else {
                out += to_string(M(i, j));
            }
            if (j + 1 < columns) {
                out += ",";
            }
        }
        out += "}";
        if (i + 1 < rows) {
            out += ",";
        }
        out += "\n";
    }
    out += "}";
    return out;
}

namespace matrix_detail {

// Promote scalar products, but keep owning storage for vector-valued
// entries. For example, multiplying a valarray can yield a lazy expression.
template <typename T>
inline constexpr bool isValarray = false;

template <typename T>
inline constexpr bool isValarray<std::valarray<T>> = true;

template <typename T, typename U>
using ProductValue = std::conditional_t<isValarray<U>, U,
    std::conditional_t<isValarray<T>, T,
        std::remove_cvref_t<decltype(std::declval<T const&>() * std::declval<U const&>())>>>;

template <int rows, int columns, typename Result, typename U, size_t count>
constexpr auto productStorage(std::array<U, count> const&) {
    static_assert(count == columns, "Matrix and vector dimensions must agree");
    return std::array<Result, rows>{};
}

template <int rows, int columns, typename Result, typename U, typename Allocator>
constexpr auto productStorage(std::vector<U, Allocator> const& input) {
    if (input.size() != columns) {
        throw std::invalid_argument("Matrix and vector dimensions must agree");
    }
    using OutputAllocator = typename std::allocator_traits<Allocator>::template rebind_alloc<Result>;
    return std::vector<Result, OutputAllocator>(rows, OutputAllocator(input.get_allocator()));
}

template <int rows, int columns, typename Result, typename U>
auto productStorage(std::valarray<U> const& input) {
    if (input.size() != columns) {
        throw std::invalid_argument("Matrix and vector dimensions must agree");
    }
    return std::valarray<Result>(rows);
}

template <int rows, int columns, typename Result, typename Container>
constexpr auto productStorage(Container const& input) {
    if (input.size() != columns) {
        throw std::invalid_argument("Matrix and vector dimensions must agree");
    }
    Container output;
    if constexpr (requires { output.resize(rows); }) {
        output.resize(rows);
    } else if (output.size() != rows) {
        throw std::invalid_argument("Incorrect result vector size");
    }
    return output;
}

}    // namespace matrix_detail

template <typename T, int extent, int innerSize, typename Container>
    requires requires(Container const& b) {
        b.size();
        b[0];
    }
inline constexpr auto operator*(Matrix<T, extent, innerSize> const& A, Container const& B) {
    using Result = matrix_detail::ProductValue<T, std::remove_cvref_t<decltype(B[0])>>;
    auto C = matrix_detail::productStorage<extent, innerSize, Result>(B);
    if constexpr (innerSize == 0)
        return C;
    for (int n = 0; n < extent; n++) {
        if constexpr (std::is_integral_v<T> &&
            std::is_integral_v<std::remove_cvref_t<decltype(B[0])>>) {
            C[n] = container_detail::integerDot<Result>(innerSize,
                [&](int m) { return A(n, m); }, [&](int m) { return B[m]; });
        } else {
            C[n] = A(n, 0) * B[0];
            for (int m = 1; m < innerSize; m++) {
                C[n] += A(n, m) * B[m];
            }
        }
    }
    return C;
}

template <typename T, int extent, typename Container>
    requires requires(Container const& b) {
        b.size();
        b[0];
    }
inline constexpr auto operator*(DiagonalMatrix<T, extent> const& A, Container const& B) {
    using Result = matrix_detail::ProductValue<T, std::remove_cvref_t<decltype(B[0])>>;
    auto C = matrix_detail::productStorage<extent, extent, Result>(B);
    for (int row = 0; row < extent; row++) {
        C[row] = container_detail::entryProduct<Result>(A(row, row), B[row]);
    }
    return C;
}
