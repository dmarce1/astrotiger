// Compatible vector potential and curl on dyadic Cartesian cells.
#pragma once

#include <array>

#include "dg/dg_sweep.hpp"

namespace amr {

// A_ij has degree N on i and j, with shared endpoint traces and interior
// Legendre coefficients 0..N-2. In 3D its other axis uses DG degree N-1.
// The curl therefore lies in the Raviart-Thomas space of order N-1.
template <int D, int N>
struct PotentialBasis {
    static_assert((D == 2 || D == 3) && N >= 1 && N <= 4);
    static constexpr int K = D * (D - 1) / 2;
    static constexpr int Q = N + 1;
    static constexpr int depth = D == 3 ? N : 1;
    static constexpr int block = Q * Q * depth;
    using Potential = std::array<double, K * block>;
    using Magnetic = std::array<std::array<double, ipow(Q, D)>, D>;

    // Pair order is 01, 02, 12. The remaining axis varies fastest.
    static constexpr int index(int i, int j, int a, int b, int k = 0) {
        return (i + j - 1) * block + (a * Q + b) * depth + k;
    }

private:
    static constexpr int stride(int d) {
        return ipow(Q, D - 1 - d);
    }

    // Recover the two highest coefficients from the even and odd sums
    // at the endpoints. All lower Legendre coefficients are stored directly.
    static constexpr auto modal = [] {
        dg_detail::Matrix<Q> r{};
        for (int k = 0; k < N - 1; ++k) {
            r[k][k + 1] = 1;
        }
        for (int k : {N - 1, N}) {
            r[k][0] = k % 2 ? -0.5L : 0.5L;
            r[k][N] = 0.5L;
            for (int m = k - 2; m >= 0; m -= 2) {
                r[k][m + 1] = -1;
            }
        }
        return r;
    }();

    // C[l][k] is the coefficient of P_l(x) in P_k((x +/- 1)/2).
    template <bool upper>
    static constexpr auto childModes = [] {
        using Gauss = dg_detail::QuadratureMatrices<Q, Q, Quadrature::gaussLegendre>;
        dg_detail::Matrix<Q> c{};
        for (int k = 0; k < Q; ++k) {
            for (int l = 0; l <= k; ++l) {
                for (int q = 0; q < Q; ++q) {
                    auto const x = (Gauss::Points::nodes[q] + (upper ? 1 : -1)) / 2;
                    c[l][k] += Gauss::analysis[l][q] * dg_detail::legendre(k, x);
                }
            }
        }
        return c;
    }();

    template <bool toParent, bool continuous, bool upper>
    static constexpr auto transferMatrix = [] {
        constexpr int shift = int(continuous);
        constexpr int count = N - shift;
        dg_detail::Matrix<N + shift> t{};
        auto const &c = childModes<upper>;
        if constexpr (toParent) {
            // The mass adjoint includes the half-cell Jacobian. Only the
            // child touching an exterior endpoint contributes that trace.
            for (int k = 0; k < count; ++k) {
                for (int l = 0; l <= k; ++l) {
                    t[k + shift][l + shift] = c[l][k] * (2 * k + 1) / (2 * (2 * l + 1));
                }
            }
            if constexpr (continuous) {
                t[upper * N][upper * N] = 1;
            }
        } else if constexpr (continuous) {
            // Copy the inherited endpoint and evaluate the midpoint with
            // the same expression on both children.
            t[upper * N][upper * N] = 1;
            auto const modes = dg_detail::multiply(c, modal);
            for (int k = 0; k < N - 1; ++k) {
                t[k + 1] = modes[k];
            }
            for (int k = 0; k < Q; k += 2) {
                for (int l = 0; l < Q; ++l) {
                    t[(!upper) * N][l] += dg_detail::legendre(k, 0) * modal[k][l];
                }
            }
        } else {
            for (int l = 0; l < N; ++l) {
                for (int k = l; k < N; ++k) {
                    t[l][k] = c[l][k];
                }
            }
        }
        return t;
    }();

    template <bool toParent>
    static Potential transfer(Potential result, int child) {
        for (int i = 0; i < D; ++i) {
            for (int j = i + 1; j < D; ++j) {
                auto *x = result.data() + index(i, j, 0, 0);
                auto const apply = [&]<bool continuous>(int d, int lines, int step) {
                    if (child & (1 << d)) {
                        dg_detail::sweep<transferMatrix<toParent, continuous, true>>(
                            lines, step, x, x);
                    } else {
                        dg_detail::sweep<transferMatrix<toParent, continuous, false>>(
                            lines, step, x, x);
                    }
                };
                apply.template operator()<true>(i, 1, Q * depth);
                apply.template operator()<true>(j, Q, depth);
                if constexpr (D == 3) {
                    apply.template operator()<false>(3 - i - j, Q * Q, 1);
                }
            }
        }
        return result;
    }

    // Project along each axis as samples arrive, without a tensor of
    // quadrature values. Each call of the initial condition supplies all
    // components. Endpoint samples contribute only to endpoint DOFs.
    template <int axis>
    static auto integrate(
        auto const &func, std::array<double, D> const &center, double h, std::array<double, D> &x) {
        if constexpr (axis == D) {
            return func(x);
        } else {
            using Gauss = dg_detail::QuadratureMatrices<N, 10, Quadrature::gaussLegendre>;
            constexpr int line = stride(axis);
            std::array<double, K * Q * line> result{};
            auto const sample = [&](double point) {
                x[axis] = center[axis] + 0.5 * h * point;
                return integrate<axis + 1>(func, center, h, x);
            };
            for (int side : {0, N}) {
                auto const value = sample(side == 0 ? -1 : 1);
                for (int p = 0; p < K; ++p) {
                    if (D == 3 && p + axis == 2) {
                        continue;
                    }
                    for (int l = 0; l < line; ++l) {
                        result[(p * Q + side) * line + l] = value[p * line + l];
                    }
                }
            }
            for (int q = 0; q < int(Gauss::Points::nodes.size()); ++q) {
                auto const value = sample(double(Gauss::Points::nodes[q]));
                for (int p = 0; p < K; ++p) {
                    // In 3D component p is discontinuous along axis 2-p.
                    int const shift = int(D == 2 || p + axis != 2);
                    for (int m = shift; m < N; ++m) {
                        double const weight = double(Gauss::analysis[m - shift][q]);
                        for (int l = 0; l < line; ++l) {
                            result[(p * Q + m) * line + l] += weight * value[p * line + l];
                        }
                    }
                }
            }
            return result;
        }
    }

public:
    static Potential prolong(Potential const &p, int child) {
        return transfer<false>(p, child);
    }
    static Potential restrictChild(Potential const &p, int child) {
        return transfer<true>(p, child);
    }

    static Potential project(auto const &func, std::array<double, D> const &center, double h) {
        std::array<double, D> x;
        auto const values = integrate<0>(func, center, h, x);
        if constexpr (D == 2) {
            return values;
        } else {
            Potential result;
            for (int i = 0; i < D; ++i) {
                for (int j = i + 1; j < D; ++j) {
                    int const base = (i + j - 1) * ipow(Q, D);
                    for (int a = 0; a < Q; ++a) {
                        for (int b = 0; b < Q; ++b) {
                            int const start = base + a * stride(i) + b * stride(j);
                            for (int k = 0; k < N; ++k) {
                                result[index(i, j, a, b, k)] =
                                    values[start + k * stride(3 - i - j)];
                            }
                        }
                    }
                }
            }
            return result;
        }
    }

    // P'_k = sum_{l=k-1,k-3,...} (2l+1) P_l. Use the same coefficients
    // in both derivatives so the two mixed derivatives cancel in div B.
    static Magnetic curl(Potential const &p, std::array<double, D> const &background, double h) {
        Magnetic field{};
        double const scale = 2 / h;
        for (int i = 0; i < D; ++i) {
            field[i][0] += background[i];
            for (int j = i + 1; j < D; ++j) {
                std::array<double, block> modes;
                auto const *input = p.data() + index(i, j, 0, 0);
                dg_detail::sweep<modal>(1, Q * depth, input, modes.data());
                dg_detail::sweep<modal>(Q, depth, modes.data(), modes.data());
                int const si = stride(i), sj = stride(j), sk = D == 3 ? stride(3 - i - j) : 0;
                for (int a = 0; a < Q; ++a) {
                    for (int b = 0; b < Q; ++b) {
                        for (int k = 0; k < depth; ++k) {
                            int const m = a * si + b * sj + k * sk;
                            double const value = scale * modes[(a * Q + b) * depth + k];
                            for (int l = b - 1; l >= 0; l -= 2) {
                                field[i][m + (l - b) * sj] += (2 * l + 1) * value;
                            }
                            for (int l = a - 1; l >= 0; l -= 2) {
                                field[j][m + (l - a) * si] -= (2 * l + 1) * value;
                            }
                        }
                    }
                }
            }
        }
        return field;
    }
};

}    // namespace amr
