// Fixed-size matrix arithmetic, factorizations and linear solves.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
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
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include "container_arithmetic.hpp"

template <typename Type, int rows, int columns>
struct Matrix;

template <typename Type, int matrixSize>
using SquareMatrix = Matrix<Type, matrixSize, matrixSize>;

template <typename Type, int matrixSize>
struct DiagonalMatrix;

template <typename T>
struct IsMatrix {
    static constexpr bool value = false;
};

template <typename T, int rows, int columns>
struct IsMatrix<Matrix<T, rows, columns>> {
    static constexpr bool value = true;
};

template <typename T, int extent>
struct IsMatrix<SquareMatrix<T, extent>> {
    static constexpr bool value = true;
};

template <typename T, int extent>
struct IsMatrix<DiagonalMatrix<T, extent>> {
    static constexpr bool value = true;
};

template <typename T>
struct IsSquareMatrix {
    static constexpr bool value = false;
};

template <typename T, int extent>
struct IsSquareMatrix<SquareMatrix<T, extent>> {
    static constexpr bool value = true;
};

template <typename Type, int rows, int columns>
struct Matrix {
    static constexpr size_t size() {
        return columns * rows;
    }
    static constexpr size_t rowCount() {
        return rows;
    }
    static constexpr size_t columnCount() {
        return columns;
    }

    constexpr Matrix() = default;

    constexpr Matrix(std::array<std::array<Type, columns>, rows> const& initList)
      : values_{} {
        for (int n = 0; n < rows; n++) {
            for (int m = 0; m < columns; m++) {
                (*this)(n, m) = initList[n][m];
            }
        }
    }

    constexpr Matrix(std::initializer_list<Type> initList)
      : values_{} {
        if (initList.size() > size()) {
            throw std::invalid_argument("Too many matrix entries");
        }
        std::copy(initList.begin(), initList.end(), begin());
    }

    constexpr Matrix(std::initializer_list<std::initializer_list<Type>> init)
      : values_{} {
        if (init.size() > rows) {
            throw std::invalid_argument("Too many matrix rows");
        }
        auto out = begin();
        for (auto const& row : init) {
            if (row.size() > columns) {
                throw std::invalid_argument("Too many matrix columns");
            }
            std::copy(row.begin(), row.end(), out);
            out += columns;
        }
    }

    constexpr Matrix(Type const& init)
      : values_{} {
        for (size_t i = 0; i < size(); i++) {
            values_[i] = init;
        }
    }

    constexpr Matrix(Matrix const& other)
      : values_(other.values_) {}
    constexpr Matrix(Matrix&& other)
      : values_(std::move(other.values_)) {}

    constexpr Matrix& operator=(Matrix const& other) {
        values_ = other.values_;
        return *this;
    }
    constexpr Matrix& operator=(Matrix&& other) {
        values_ = std::move(other.values_);
        return *this;
    }

    constexpr Type& operator()(int n, int m) {
        return values_[n * columns + m];
    }
    constexpr Type const& operator()(int n, int m) const {
        return values_[n * columns + m];
    }

    constexpr Matrix& operator+=(Matrix const& A) {
        *this = *this + A;
        return *this;
    }
    constexpr Matrix& operator-=(Matrix const& A) {
        *this = *this - A;
        return *this;
    }
    constexpr Matrix& operator*=(Type const& a) {
        *this = *this * a;
        return *this;
    }
    constexpr Matrix& operator/=(Type const& a) {
        *this = *this / a;
        return *this;
    }

    constexpr Matrix operator*(Type const& a) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = a * values_[k];
        }
        return B;
    }

    constexpr Matrix operator/(Type const& a) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = values_[k] / a;
        }
        return B;
    }

    constexpr Matrix operator+() const {
        return *this;
    }
    constexpr Matrix operator-() const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = -values_[k];
        }
        return B;
    }

    constexpr Matrix operator+(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = values_[k] + A.values_[k];
        }
        return B;
    }

    constexpr Matrix operator-(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = values_[k] - A.values_[k];
        }
        return B;
    }

    constexpr bool operator==(Matrix const& A) const {
        return values_ == A.values_;
    }
    constexpr bool operator!=(Matrix const& A) const {
        return !(*this == A);
    }

    static constexpr Matrix identity()
        requires(rows == columns)
    {
        Matrix I;
        for (int n = 0; n < rows; n++) {
            for (int m = 0; m < columns; m++) {
                I(n, m) = Type(n == m);
            }
        }
        return I;
    }

    static constexpr Matrix zero() {
        Matrix Z;
        std::fill(Z.begin(), Z.end(), Type(0));
        return Z;
    }

    friend Matrix operator*(Type const& a, Matrix const& B) {
        return B * a;
    }

    constexpr auto begin() {
        return values_.begin();
    }
    constexpr auto end() {
        return values_.end();
    }
    constexpr auto begin() const {
        return values_.begin();
    }
    constexpr auto end() const {
        return values_.end();
    }

private:
    std::array<Type, size()> values_;    // Matrix entries in row-major order.
};

template <typename Type, int rows>
struct Matrix<Type, rows, 1> {
    static constexpr size_t size() {
        return rows;
    }
    static constexpr size_t rowCount() {
        return rows;
    }
    static constexpr size_t columnCount() {
        return 1;
    }

    constexpr Matrix()
      : values_{} {}
    constexpr Matrix(Type const& init)
      : values_{} {
        std::fill(begin(), end(), init);
    }
    constexpr Matrix(std::initializer_list<Type> initList)
      : values_{} {
        if (initList.size() > size()) {
            throw std::invalid_argument("Too many matrix entries");
        }
        std::copy(initList.begin(), initList.end(), begin());
    }
    constexpr Matrix(Matrix const& other)
      : values_(other.values_) {}
    constexpr Matrix(Matrix&& other)
      : values_(std::move(other.values_)) {}

    constexpr Matrix& operator=(Matrix const& other) {
        values_ = other.values_;
        return *this;
    }
    constexpr Matrix& operator=(Matrix&& other) {
        values_ = std::move(other.values_);
        return *this;
    }

    constexpr Type& operator()(int n, int m) {
        assert(m == 0);
        return (*this)(n);
    }
    constexpr Type const& operator()(int n, int m) const {
        assert(m == 0);
        return (*this)(n);
    }

    constexpr Type& operator()(int n) {
        return values_[n];
    }
    constexpr Type const& operator()(int n) const {
        return values_[n];
    }

    constexpr Matrix& operator+=(Matrix const& A) {
        return *this = *this + A;
    }
    constexpr Matrix& operator-=(Matrix const& A) {
        return *this = *this - A;
    }
    constexpr Matrix& operator*=(Type const& a) {
        return *this = *this * a;
    }
    constexpr Matrix& operator/=(Type const& a) {
        return *this = *this / a;
    }

    constexpr Matrix operator*(Type const& a) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = a * values_[k];
        }
        return B;
    }
    constexpr Matrix operator/(Type const& a) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = values_[k] / a;
        }
        return B;
    }

    constexpr Matrix operator+() const {
        return *this;
    }
    constexpr Matrix operator-() const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = -values_[k];
        }
        return B;
    }
    constexpr Matrix operator+(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = values_[k] + A.values_[k];
        }
        return B;
    }
    constexpr Matrix operator-(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = values_[k] - A.values_[k];
        }
        return B;
    }

    constexpr bool operator==(Matrix const& A) const {
        return values_ == A.values_;
    }
    constexpr bool operator!=(Matrix const& A) const {
        return !(*this == A);
    }

    static constexpr Matrix zero() {
        Matrix Z;
        std::fill(Z.begin(), Z.end(), Type(0));
        return Z;
    }

    friend constexpr Matrix operator*(Type const& a, Matrix const& B) {
        return B * a;
    }

    constexpr auto begin() {
        return values_.begin();
    }
    constexpr auto end() {
        return values_.end();
    }
    constexpr auto begin() const {
        return values_.begin();
    }
    constexpr auto end() const {
        return values_.end();
    }

    constexpr auto* data() {
        return values_.data();
    }
    constexpr auto const* data() const {
        return values_.data();
    }

private:
    std::array<Type, size()> values_;    // The single column of this matrix.
};

template <typename Type>
struct Matrix<Type, 1, 1> {
    static constexpr size_t rowCount() {
        return 1;
    }
    static constexpr size_t columnCount() {
        return 1;
    }

    constexpr Matrix() = default;
    constexpr Matrix(std::initializer_list<Type> const& init)
      : value_{} {
        if (init.size() > 1) {
            throw std::invalid_argument("Too many matrix entries");
        }
        if (init.size() == 1) {
            value_ = *init.begin();
        }
    }
    constexpr Matrix(Type const& v)
      : value_(v) {}
    constexpr Matrix(Matrix const& o)
      : value_(o.value_) {}
    constexpr Matrix(Matrix&& o)
      : value_(std::move(o.value_)) {}

    constexpr Matrix& operator=(Matrix const& o) {
        value_ = o.value_;
        return *this;
    }
    constexpr Matrix& operator=(Matrix&& o) {
        value_ = std::move(o.value_);
        return *this;
    }

    static constexpr size_t size() {
        return 1;
    }

    constexpr Type& operator()(int, int) {
        return value_;
    }
    constexpr Type const& operator()(int, int) const {
        return value_;
    }

    constexpr Type& operator()(int) {
        return value_;
    }
    constexpr Type const& operator()(int) const {
        return value_;
    }

    constexpr operator Type() const {
        return value_;
    }
    constexpr operator Type&() {
        return value_;
    }

    constexpr Matrix& operator+=(Matrix const& A) {
        return *this = *this + A;
    }
    constexpr Matrix& operator-=(Matrix const& A) {
        return *this = *this - A;
    }
    constexpr Matrix& operator*=(Type const& a) {
        return *this = *this * a;
    }
    constexpr Matrix& operator/=(Type const& a) {
        return *this = *this / a;
    }

    constexpr Matrix operator*(Type const& a) const {
        Matrix B;
        B.value_ = a * value_;
        return B;
    }
    constexpr Matrix operator/(Type const& a) const {
        return Matrix(value_ / a);
    }

    constexpr Matrix operator+() const {
        return *this;
    }
    constexpr Matrix operator-() const {
        return Matrix(-value_);
    }

    constexpr Matrix operator+(Matrix const& A) const {
        return Matrix(value_ + A.value_);
    }
    constexpr Matrix operator-(Matrix const& A) const {
        return Matrix(value_ - A.value_);
    }

    constexpr bool operator==(Matrix const& A) const {
        return value_ == A.value_;
    }
    constexpr bool operator!=(Matrix const& A) const {
        return !(*this == A);
    }

    friend constexpr Matrix operator*(Type const& a, Matrix const& B) {
        return B * a;
    }

    static constexpr Matrix identity() {
        return Matrix(Type(1));
    }
    static constexpr Matrix zero() {
        return Matrix(Type(0));
    }

private:
    Type value_;    // The only entry of the scalar matrix.
};

template <typename T, int R, int C, typename S>
    requires container_detail::MixedIntegerScale<T, S>
constexpr auto operator*(Matrix<T, R, C> const& a, S scale) {
    Matrix<decltype(T{} * scale), R, C> result;
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            result(i, j) = a(i, j) * scale;
        }
    }
    return result;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedIntegerScale<T, S>
constexpr auto operator*(S scale, Matrix<T, R, C> const& a) {
    return a * scale;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedIntegerScale<T, S>
constexpr auto operator/(Matrix<T, R, C> const& a, S scale) {
    Matrix<decltype(T{} / scale), R, C> result;
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            result(i, j) = a(i, j) / scale;
        }
    }
    return result;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedIntegerScale<T, S>
constexpr auto& operator*=(Matrix<T, R, C>& a, S scale) {
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            a(i, j) *= scale;
        }
    }
    return a;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedIntegerScale<T, S>
constexpr auto& operator/=(Matrix<T, R, C>& a, S scale) {
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            a(i, j) /= scale;
        }
    }
    return a;
}

template <typename T, int extent, int innerSize, int resultWidth>
Matrix<T, extent, resultWidth> operator*(
    Matrix<T, extent, innerSize> const& A, Matrix<T, innerSize, resultWidth> const& B) {
    if constexpr (innerSize == 0)
        return Matrix<T, extent, resultWidth>::zero();
    Matrix<T, extent, resultWidth> C;
    for (int n = 0; n < extent; n++) {
        for (int l = 0; l < resultWidth; l++) {
            C(n, l) = A(n, 0) * B(0, l);
            for (int m = 1; m < innerSize; m++) {
                C(n, l) += A(n, m) * B(m, l);
            }
        }
    }
    return C;
}

template <typename Type, int matrixSize>
SquareMatrix<Type, matrixSize>& operator*=(
    SquareMatrix<Type, matrixSize>& A, SquareMatrix<Type, matrixSize> const& C) {
    return A = A * C;
}

template <typename Type, int rows, int columns>
auto matrixRow(Matrix<Type, rows, columns> const& A, int r) {
    Matrix<Type, 1, columns> row;
    for (int c = 0; c < columns; c++) {
        row(0, c) = A(r, c);
    }
    return row;
}

template <typename Type, int rows, int columns>
Matrix<Type, rows, 1> matrixColumn(Matrix<Type, rows, columns> const& A, int c) {
    Matrix<Type, rows, 1> col;
    for (int r = 0; r < rows; r++) {
        col(r, 0) = A(r, c);
    }
    return col;
}

namespace matrix_detail {

template <typename T>
constexpr T checkedEntry(auto value) {
    if (value < std::numeric_limits<T>::lowest() || value > std::numeric_limits<T>::max()) {
        throw std::overflow_error("Integer matrix entry out of range");
    }
    return static_cast<T>(value);
}

// Widen before multiplying. The product can be out of range even when
// the complete update fits in the original matrix entry.
template <bool subtract, typename T>
constexpr void luUpdate(T& entry, T const& lower, T const& upper) {
    if constexpr (std::is_integral_v<T>) {
        using Wide = std::conditional_t<std::is_signed_v<T>, __int128_t, __uint128_t>;
        Wide const product = Wide(lower) * upper;
        entry = checkedEntry<T>(subtract ? entry - product : entry + product);
    } else if constexpr (subtract) {
        entry -= lower * upper;
    } else {
        entry += lower * upper;
    }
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

// Inverse-only callers do not need the pivot product. It can overflow or
// underflow even on a scaled orthogonal matrix with a finite inverse.
template <bool determinant, typename T, int extent>
constexpr T pivotedInverse(SquareMatrix<T, extent>& A) {
    constexpr T kZero(0), kOne(1);
    T det = kOne;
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
                det = -det;
            }
        }
        // Divide directly so equal columns give an exact unit multiplier.
        // Only the trailing columns of A are read in subsequent iterations.
        for (int j = i + 1; j < extent; ++j)
            A(i, j) /= pivot;
        for (int j = 0; j < extent; ++j)
            D(i, j) /= pivot;
        if constexpr (determinant) {
            det *= pivot;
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
    return det;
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
                    C(p * innerSize + m, q * extent + n) = A(p, q) * B(m, n);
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

template <typename T, int extent>
constexpr auto matrixLUDecompose(SquareMatrix<T, extent> A) {
    for (int n = 0; n < extent - 1; n++) {
        T const pivot = A(n, n);
        if constexpr (std::is_arithmetic_v<T>) {
            if (pivot == 0) {
                throw std::domain_error("Zero pivot in unpivoted LU decomposition");
            }
        }
        for (int k = n + 1; k < extent; k++) {
            if constexpr (std::is_integral_v<T>) {
                // Widen first so the lowest signed value divided by -1 is checked.
                __int128_t const value = A(k, n);
                if (value % pivot != 0) {
                    throw std::domain_error("LU decomposition requires fractional entries");
                }
                A(k, n) = matrix_detail::checkedEntry<T>(value / pivot);
            } else {
                // The quotient may be finite even when the reciprocal overflows.
                A(k, n) /= pivot;
            }
        }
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
    if constexpr (std::is_integral_v<T>) {
        // U X can exceed the entry range before the lower triangle cancels
        // it. Keep just one column wide and check before narrowing.
        using Wide = std::conditional_t<std::is_signed_v<T>, __int128_t, __uint128_t>;
        auto const add = [](Wide& sum, T factor, Wide value) {
            Wide term;
            if (__builtin_mul_overflow(factor, value, &term) ||
                __builtin_add_overflow(sum, term, &sum)) {
                throw std::overflow_error("Integer LU product out of range");
            }
        };
        for (int m = 0; m < innerSize; ++m) {
            std::array<Wide, extent> upper{};
            for (int k = 0; k < extent; ++k) {
                for (int j = k; j < extent; ++j) {
                    add(upper[k], LU(k, j), X(j, m));
                }
                Wide result = upper[k];
                for (int j = 0; j < k; ++j) {
                    add(result, LU(k, j), upper[j]);
                }
                X(k, m) = matrix_detail::checkedEntry<T>(result);
            }
        }
        return;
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
    for (int n = extent - 2; n >= 0; n--) {
        for (int j = n + 1; j < extent; j++) {
            for (int k = n + 1; k < extent; k++) {
                matrix_detail::luUpdate<false>(A(k, j), A(k, n), A(n, j));
            }
        }
        T a = A(n, n);
        for (int k = n + 1; k < extent; k++) {
            if constexpr (std::is_integral_v<T>) {
                T product = 0;
                matrix_detail::luUpdate<false>(product, A(k, n), a);
                A(k, n) = product;
            } else {
                A(k, n) *= a;
            }
        }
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
        T det = T(1);
        for (int r = 0; r < extent; r++) {
            det *= A(r, r);
        }
        return det;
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
    std::string out = "A =: {\n";
    for (int i = 0; i < rows; i++) {
        out += "\t{";
        for (int j = 0; j < columns; j++) {
            out += to_string(M(i, j));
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
        C[n] = A(n, 0) * B[0];
        for (int m = 1; m < innerSize; m++) {
            C[n] += A(n, m) * B[m];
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
        int const& col = row;
        C[row] = A(row, col) * B[col];
    }
    return C;
}
