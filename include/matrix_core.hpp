// Fixed-size dense matrix storage, arithmetic and row and column access.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "container_arithmetic.hpp"

namespace matrix_detail {

template <bool subtract, typename T>
constexpr T entrySum(T const& a, T const& b) {
    if constexpr (std::is_integral_v<T> && !std::is_same_v<T, bool>) {
        T value;
        if (subtract ? __builtin_sub_overflow(a, b, &value) : __builtin_add_overflow(a, b, &value))
            throw std::overflow_error("Integer matrix sum out of range");
        return value;
    } else if constexpr (subtract) {
        return a - b;
    } else {
        return a + b;
    }
}

template <typename T>
constexpr T entryNegation(T const& x) {
    if constexpr (std::is_integral_v<T>)
        return entrySum<true>(T(0), x);
    else
        return -x;
}

template <typename Result, typename T, typename S>
constexpr Result entryQuotient(T const& x, S const& divisor) {
    if constexpr (std::is_integral_v<T> && std::is_integral_v<S>) {
        if (divisor == 0)
            throw std::domain_error("Integer matrix division by zero");
        if constexpr (std::is_signed_v<T> != std::is_signed_v<S>) {
            // Usual arithmetic conversions can turn a negative operand unsigned.
            using Wide = std::conditional_t<(sizeof(T) < 8 && sizeof(S) < 8), long long, __int128_t>;
            return container_detail::checkedEntry<Result>(Wide(x) / Wide(divisor));
        } else if constexpr (std::is_signed_v<T> &&
                             std::numeric_limits<Result>::digits == std::numeric_limits<T>::digits) {
            if (divisor == -1 && x == std::numeric_limits<T>::min())
                throw std::overflow_error("Integer matrix quotient out of range");
        }
    }
    return x / divisor;
}

}    // namespace matrix_detail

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
            B.values_[k] = container_detail::entryProduct<Type>(a, values_[k]);
        }
        return B;
    }

    constexpr Matrix operator/(Type const& a) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entryQuotient<Type>(values_[k], a);
        }
        return B;
    }

    constexpr Matrix operator+() const {
        return *this;
    }
    constexpr Matrix operator-() const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entryNegation(values_[k]);
        }
        return B;
    }

    constexpr Matrix operator+(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entrySum<false>(values_[k], A.values_[k]);
        }
        return B;
    }

    constexpr Matrix operator-(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entrySum<true>(values_[k], A.values_[k]);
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
            B.values_[k] = container_detail::entryProduct<Type>(a, values_[k]);
        }
        return B;
    }
    constexpr Matrix operator/(Type const& a) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entryQuotient<Type>(values_[k], a);
        }
        return B;
    }

    constexpr Matrix operator+() const {
        return *this;
    }
    constexpr Matrix operator-() const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entryNegation(values_[k]);
        }
        return B;
    }
    constexpr Matrix operator+(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entrySum<false>(values_[k], A.values_[k]);
        }
        return B;
    }
    constexpr Matrix operator-(Matrix const& A) const {
        Matrix B;
        for (size_t k = 0; k < size(); k++) {
            B.values_[k] = matrix_detail::entrySum<true>(values_[k], A.values_[k]);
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
        B.value_ = container_detail::entryProduct<Type>(a, value_);
        return B;
    }
    constexpr Matrix operator/(Type const& a) const {
        return Matrix(matrix_detail::entryQuotient<Type>(value_, a));
    }

    constexpr Matrix operator+() const {
        return *this;
    }
    constexpr Matrix operator-() const {
        return Matrix(matrix_detail::entryNegation(value_));
    }

    constexpr Matrix operator+(Matrix const& A) const {
        return Matrix(matrix_detail::entrySum<false>(value_, A.value_));
    }
    constexpr Matrix operator-(Matrix const& A) const {
        return Matrix(matrix_detail::entrySum<true>(value_, A.value_));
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
    requires container_detail::MixedScale<T, S>
constexpr auto operator*(Matrix<T, R, C> const& a, S scale) {
    Matrix<decltype(T{} * scale), R, C> result;
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            result(i, j) = container_detail::entryProduct<decltype(T{} * scale)>(a(i, j), scale);
        }
    }
    return result;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto operator*(S scale, Matrix<T, R, C> const& a) {
    return a * scale;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto operator/(Matrix<T, R, C> const& a, S scale) {
    Matrix<decltype(T{} / scale), R, C> result;
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            result(i, j) = matrix_detail::entryQuotient<decltype(T{} / scale)>(a(i, j), scale);
        }
    }
    return result;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto& operator*=(Matrix<T, R, C>& a, S scale) {
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            a(i, j) = container_detail::entryProduct<T>(a(i, j), scale);
        }
    }
    return a;
}

template <typename T, int R, int C, typename S>
    requires container_detail::MixedScale<T, S>
constexpr auto& operator/=(Matrix<T, R, C>& a, S scale) {
    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            if constexpr (std::is_integral_v<T> && std::is_integral_v<S>)
                a(i, j) = matrix_detail::entryQuotient<T>(a(i, j), scale);
            else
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
            if constexpr (std::is_integral_v<T>) {
                C(n, l) = container_detail::integerDot<T>(innerSize,
                    [&](int m) { return A(n, m); }, [&](int m) { return B(m, l); });
            } else {
                C(n, l) = A(n, 0) * B(0, l);
                for (int m = 1; m < innerSize; m++) {
                    C(n, l) += A(n, m) * B(m, l);
                }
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
