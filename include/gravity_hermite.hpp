#pragma once

#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>

#include "rational.hpp"

namespace gravity {

// Each corner supplies the physical derivatives of orders 0..N on each
// axis, including mixed derivatives. The interpolant has degree 2N+1 per axis.
template <int N>
struct Hermite {
    static_assert(1 <= N && N <= 3);
    static constexpr int components = (N + 1) * (N + 1) * (N + 1);
    static constexpr int width = 2 * N + 2;
    using Row = std::array<double, width>;

    static constexpr int index(int a, int b, int c) {
        return (a * (N + 1) + b) * (N + 1) + c;
    }

private:
    static constexpr int side = N + 1;

    static constexpr int factorial(int n) {
        int value = 1;
        for (int i = 2; i <= n; ++i)
            value *= i;
        return value;
    }

    static constexpr int choose(int n, int k) {
        return factorial(n) / (factorial(k) * factorial(n - k));
    }

    // Row q holds qth derivatives of the unit-interval basis at zero.
    // The left basis for derivative r is t^r/r! times (1-t)^(N+1)
    // times the Taylor series of (1-t)^(-N-1) through degree N-r.
    static constexpr auto basis = [] {
        std::array<std::array<Rational, width>, width> b{};
        for (int r = 0; r <= N; ++r) {
            for (int j = 0; j <= N - r; ++j) {
                for (int k = 0; k <= side; ++k) {
                    int const q = r + j + k;
                    Rational const term(
                        choose(N + j, j) * choose(side, k) * factorial(q), factorial(r));
                    b[q][r] += k % 2 ? -term : term;
                }
            }
            // Reflect as (-1)^r H_r(1-t). All orders below side vanish at zero.
            for (int q = side; q < width; ++q)
                for (int k = q; k < width; ++k)
                    b[q][side + r] += ((q + r) % 2 ? -1 : 1) * b[k][r] / factorial(k - q);
        }
        // Only the derivatives at the origin are integers. Verify exact
        // representability at compile time, then evaluate in double below.
        std::array<std::array<std::int32_t, width>, width> exact{};
        for (int q = 0; q < width; ++q)
            for (int r = 0; r < width; ++r) {
                exact[q][r] = static_cast<std::int32_t>(b[q][r].numerator());
                if (b[q][r].denominator() != 1 || exact[q][r] != b[q][r].numerator())
                    throw "Nonintegral Hermite basis";
            }
        return exact;
    }();

    static double sample(auto const &read, int i, int j, int k) {
        return read(i / side, j / side, k / side, index(i % side, j % side, k % side));
    }

    template <typename T>
    static constexpr Row scaledWeights(T t, double h, int derivative, bool flip) {
        // Evaluate from the nearer endpoint to avoid cancellation at t ~ 1.
        std::array<T, width> row;
        for (int i = 0; i < width; ++i)
            row[i] = basis.back()[i];
        for (int q = width - 1; q > derivative; --q) {
            T const factor = t / (q - derivative);
            for (int i = 0; i < width; ++i)
                row[i] = basis[q - 1][i] + factor * row[i];
        }
        // Keep h^-d in range until the column's h^r factor is applied.
        Row result;
        long double scale = 1;
        if (derivative > 0) {
            long double const inverse = 1.L / h;
            for (int q = 0; q < derivative; ++q)
                scale *= inverse;
        }
        for (int r = 0; r <= N; ++r) {
            long double const signScale = flip && (r + derivative) % 2 ? -scale : scale;
            T const left = row[r], right = row[side + r];
            result[r] = signScale * (flip ? right : left);
            result[side + r] = signScale * (flip ? left : right);
            if (r < N)
                scale *= h;
        }
        return result;
    }

public:
    // Columns are [left value, left first derivative, ..., right value, ...].
    // The physical scale of column r for derivative d is h^(r-d).
    static constexpr Row weights(double fraction, double h, int derivative) {
        assert(0 <= fraction && fraction <= 1 && h > 0);
        assert(0 <= derivative && derivative < width);
        bool const flip = fraction > 0.5;
        double const t = flip ? 1 - fraction : fraction;
        if (t == 0 && derivative <= N) {
            Row unit{};
            unit[(flip ? side : 0) + derivative] = 1;
            return unit;
        }
        // The far basis vanishes as t^(N+1), at most t^4. A subnormal
        // intermediate can lose a finite weight before multiplication by h^r.
        if (t < 0x1p-250)
            return scaledWeights(static_cast<long double>(t), h, derivative, flip);
        return scaledWeights(t, h, derivative, flip);
    }

    static double evaluate(std::array<double, 3> const &fraction, double h,
        std::array<int, 3> const &derivative, auto const &read) {
        Row const x = weights(fraction[0], h, derivative[0]);
        Row const y = weights(fraction[1], h, derivative[1]);
        Row const z = weights(fraction[2], h, derivative[2]);
        double value = 0;
        for (int i = 0; i < width; ++i) {
            double plane = 0;
            for (int j = 0; j < width; ++j) {
                double line = 0;
                for (int k = 0; k < width; ++k)
                    line = std::fma(z[k], sample(read, i, j, k), line);
                plane = std::fma(y[j], line, plane);
            }
            value = std::fma(x[i], plane, value);
        }
        return value;
    }

    // Output (a * width + b) * width + c holds d_x^a d_y^b d_z^c.
    // Apply z, y, x successively. Reuse the output for both intermediate
    // tensors, saving just one source line before overwriting it.
    static auto jet(std::array<double, 3> const &fraction, double h, auto const &read) {
        constexpr int volume = width * width * width;
        std::array<double, volume> result;
        for (int axis = 2, stride = 1; axis >= 0; --axis, stride *= width) {
            std::array<Row, width> matrix;
            for (int d = 0; d < width; ++d)
                matrix[d] = weights(fraction[axis], h, d);
            for (int base = 0; base < volume; base += width * stride) {
                for (int offset = 0; offset < stride; ++offset) {
                    int const start = base + offset;
                    Row line;
                    for (int k = 0; k < width; ++k)
                        line[k] = axis == 2 ?
                            sample(read, base / (width * width), base / width % width, k) :
                            result[start + k * stride];
                    for (int d = 0; d < width; ++d) {
                        double sum = 0;
                        for (int k = 0; k < width; ++k)
                            sum = std::fma(matrix[d][k], line[k], sum);
                        result[start + d * stride] = sum;
                    }
                }
            }
        }
        return result;
    }
};

}    // namespace gravity
