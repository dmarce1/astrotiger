#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

#include "dg/dg_layout.hpp"

namespace dg_detail {

template <size_t R, size_t C = R>
using Matrix = std::array<std::array<long double, C>, R>;

template <size_t R, size_t K, size_t C>
constexpr Matrix<R, C> multiply(Matrix<R, K> const& a, Matrix<K, C> const& b) {
    Matrix<R, C> result{};
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            for (size_t k = 0; k < K; ++k) {
                result[i][j] += a[i][k] * b[k][j];
            }
        }
    }
    return result;
}

template <size_t N>
constexpr Matrix<N> inverse(Matrix<N> a) {
    Matrix<N> result{};
    for (size_t i = 0; i < N; ++i) {
        result[i][i] = 1;
    }
    for (size_t k = 0; k < N; ++k) {
        size_t pivot = k;
        for (size_t i = k + 1; i < N; ++i) {
            if (std::abs(a[i][k]) > std::abs(a[pivot][k])) {
                pivot = i;
            }
        }
        if (pivot != k) {
            std::swap(a[k], a[pivot]);
            std::swap(result[k], result[pivot]);
        }
        long double const scale = a[k][k];
        for (size_t j = 0; j < N; ++j) {
            a[k][j] /= scale;
            result[k][j] /= scale;
        }
        for (size_t i = 0; i < N; ++i) {
            if (i != k) {
                long double const factor = a[i][k];
                for (size_t j = 0; j < N; ++j) {
                    a[i][j] -= factor * a[k][j];
                    result[i][j] -= factor * result[k][j];
                }
            }
        }
    }
    return result;
}

// P'_k = k P_{k-1} + x P'_{k-1} also holds at both endpoints.
constexpr auto legendrePair(int const power, long double const x) {
    long double previous = 0, value = 1, slope = 0;
    for (int k = 1; k <= power; ++k) {
        slope = k * value + x * slope;
        long double const next = ((2 * k - 1) * x * value - (k - 1) * previous) / k;
        previous = value;
        value = next;
    }
    return std::pair{value, slope};
}

constexpr long double legendre(int const power, long double const x) {
    return legendrePair(power, x).first;
}

constexpr long double legendreDerivative(int const power, long double const x) {
    return legendrePair(power, x).second;
}

template <int N, Quadrature rule>
struct Rule {
    static_assert(N >= 1);
    static constexpr auto nodes = [] {
        std::array<long double, N> x{};
        if constexpr (N > 1) {
            // Both P_N and P'_{N-1} have one zero between successive zeros of P_{N-1}.
            auto const& previous = Rule<N - 1, Quadrature::gaussLegendre>::nodes;
            constexpr bool lobatto = rule == Quadrature::gaussLobatto;
            if constexpr (lobatto) {
                x.front() = -1;
                x.back() = 1;
            }
            auto const polynomial = [](long double const t) {
                return lobatto ? legendreDerivative(N - 1, t) : legendre(N, t);
            };
            // Mirror the negative roots and leave an odd rule's center exactly zero.
            for (int i = int(lobatto); i < N / 2; ++i) {
                long double lo = i == 0 ? -1 : previous[i - 1];
                long double hi = previous[i];
                bool const negative = polynomial(lo) < 0;
                while (true) {
                    long double const mid = (lo + hi) / 2;
                    long double const value = polynomial(mid);
                    if (mid == lo || mid == hi || value == 0) {
                        x[i] = mid;
                        x[N - 1 - i] = -mid;
                        break;
                    }
                    if ((value < 0) == negative) {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
            }
        }
        return x;
    }();

    static constexpr auto weights = [] {
        std::array<long double, N> w{};
        for (int i = 0; i < N; ++i) {
            long double const x = nodes[i];
            if constexpr (rule == Quadrature::gaussLobatto && N > 1) {
                w[i] = 2 / (N * (N - 1) * sqr(legendre(N - 1, x)));
            } else {
                w[i] = 2 / ((1 - x * x) * sqr(legendreDerivative(N, x)));
            }
        }
        return w;
    }();
};

template <int N, int M, Quadrature rule>
struct QuadratureMatrices {
    static_assert(M >= N && N >= 1);
    using Points = Rule<M, rule>;
    static constexpr auto synthesis = [] {
        Matrix<M, N> result{};
        for (int i = 0; i < M; ++i) {
            for (int k = 0; k < N; ++k) {
                result[i][k] = legendre(k, Points::nodes[i]);
            }
        }
        return result;
    }();

    static constexpr auto analysis = [] {
        Matrix<N, M> result{};
        for (int k = 0; k < N; ++k) {
            // The square Lobatto interpolation inverse uses the discrete norm
            // 2/k for its highest mode (Teukolsky, arXiv:1412.2276, Eq. 12).
            bool const top = rule == Quadrature::gaussLobatto && k > 0 && k == M - 1;
            long double const inverseMass = top ? k * 0.5L : k + 0.5L;
            for (int i = 0; i < M; ++i) {
                result[k][i] = inverseMass * Points::weights[i] * synthesis[i][k];
            }
        }
        return result;
    }();

    static constexpr auto derivative = [] {
        Matrix<N - 1, M> result{};
        for (int k = 1; k < N; ++k) {
            for (int i = 0; i < M; ++i) {
                if (rule == Quadrature::gaussLobatto && k == M - 1 && i > 0 && i < M - 1) {
                    continue;
                }
                result[k - 1][i] =
                    (k + 0.5L) * Points::weights[i] * legendreDerivative(k, Points::nodes[i]);
            }
        }
        return result;
    }();
};

template <int N>
struct BasisMatrices {
    static_assert(N >= 1);
private:
    // The table entries and even individual binomials can exceed int.
    // Multiply before dividing so small integral coefficients stay exact.
    static constexpr long double choose(int n, int k) {
        long double value = 1;
        k = std::min(k, n - k);
        for (int i = 1; i <= k; ++i)
            value = value * (n - i + 1) / i;
        return value;
    }

public:
    // Elevate each Legendre polynomial's Bernstein controls to degree N-1.
    static constexpr auto bernstein = [] {
        constexpr int n = N - 1;
        Matrix<N> result{};
        for (int i = 0; i <= n; ++i) {
            for (int k = 0; k <= n; ++k) {
                long double sum = 0;
                for (int j = std::max(0, i + k - n); j <= std::min(i, k); ++j) {
                    sum += nonepow(k - j) * sqr(choose(k, j)) * choose(n - k, i - j);
                }
                result[i][k] = sum / choose(n, i);
            }
        }
        return result;
    }();

    // Column k holds P_k(2t-1) in ascending powers of t.
    static constexpr auto taylor = [] {
        Matrix<N> result{};
        for (int k = 0; k < N; ++k) {
            for (int i = 0; i <= k; ++i) {
                result[i][k] = nonepow(k - i) * choose(k, i) * choose(k + i, i);
            }
        }
        return result;
    }();

    // Markert et al., Eqs. (25)-(28), in Legendre coordinates on [-1,1].
    // Integrate between adjacent faces using (2k+1) P_k = P'_{k+1} - P'_{k-1}.
    static constexpr auto subcell = [] {
        Matrix<N> result{};
        for (int i = 0; i < N; ++i) {
            result[i][0] = 1;
        }
        for (int k = 1; k < N; ++k) {
            long double left = 0;
            for (int i = 0; i < N; ++i) {
                long double const x = static_cast<long double>(2 * (i + 1) - N) / N;
                long double const right = legendre(k + 1, x) - legendre(k - 1, x);
                result[i][k] = (right - left) * N / (2 * (2 * k + 1));
                left = right;
            }
        }
        return result;
    }();
};

}    // namespace dg_detail
