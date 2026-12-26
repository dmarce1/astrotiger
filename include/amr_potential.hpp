// Compatible vector potential and curl on dyadic Cartesian cells.
#pragma once

#include <array>
#include <cmath>

#include "dg/dg_sweep.hpp"
#include "dg/dg_tables.hpp"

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

    // Each local edge belongs to two faces. Return the axes on which
    // it meets the high face (the cell is the left state of the solve).
    static constexpr unsigned upperFaces(int slot) {
        int const pair = slot / block;
        int const i = pair == 2 ? 1 : 0;
        int const j = pair == 0 ? 1 : 2;
        int const node = (slot % block) / depth;
        return ((node / Q == N) << i) | ((node % Q == N) << j);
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

    // The first N-1 rows of modal are copies. Read the two endpoint
    // combinations before shifting those coefficients in place.
    template <int blocks, int step>
    static void recoverModes(double const *input, double *output) {
        auto const &weights = dg_detail::coefficients<double, modal>;
        for (int b = 0; b < blocks; ++b)
            for (int j = 0; j < step; ++j) {
                int const offset = b * step * Q + j;
                auto const *x = input + offset;
                auto *y = output + offset;
                double const lo = dg_detail::dot(weights[N - 1], x, step);
                double const hi = dg_detail::dot(weights[N], x, step);
                for (int k = 0; k < N - 1; ++k)
                    y[k * step] = x[(k + 1) * step];
                y[(N - 1) * step] = lo;
                y[N * step] = hi;
            }
    }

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

    // A child touching the parent's exterior face inherits the normal
    // endpoint exactly. Only its two tangential directions need a sweep.
    static auto prolongTrace(Potential const &p, int normal, int tangent, int child) {
        int const side = N * ((child >> normal) & 1);
        std::array<double, Q * depth> trace;
        for (int m = 0; m < Q; ++m) {
            int const start = normal < tangent ? index(normal, tangent, side, m) :
                                                 index(tangent, normal, m, side);
            for (int k = 0; k < depth; ++k)
                trace[m * depth + k] = p[start + k];
        }
        auto *x = trace.data();
        if (child & (1 << tangent))
            dg_detail::sweep<transferMatrix<false, true, true>>(1, depth, x, x);
        else
            dg_detail::sweep<transferMatrix<false, true, false>>(1, depth, x, x);
        if constexpr (D == 3) {
            if (child & (1 << (3 - normal - tangent)))
                dg_detail::sweep<transferMatrix<false, false, true>>(Q, 1, x, x);
            else
                dg_detail::sweep<transferMatrix<false, false, false>>(Q, 1, x, x);
        }
        return trace;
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

    // The 3D P2 fluid has no moments for some interior curls in RT2.
    // Remove their L2 projection without changing the normal traces or
    // any total-degree <= 2 coefficient. The input b is the curl before
    // this correction. No additional curl or per-cell storage is needed.
    static void minimizeInteriorEnergy(Potential &p, Magnetic const &b, double h)
        requires(D == 3 && N == 3)
    {
        // Let a=(a0,a1,a2), g_i=2*a_i+1. For a_i>0 define
        // V_i = e_i (P_{a_i-1}-P_{a_i+1})/g_i times P_{a_j}P_{a_k}.
        // Each pair V_j-V_i is a divergence-free bubble. It is the curl
        // of the interior potential DOF (a_i,a_j,a_k) scaled by h/(2*g_i*g_j).
        // Distinct triples are orthogonal. Only |a|>=4 gives exclusively
        // unresolved modes, so enumerate by the complementary P2 powers.
        for (auto const &power : dg_detail::gradedPowers<3, 3>) {
            std::array<int, 3> const a{2 - power[0], 2 - power[1], 2 - power[2]};
            int const base = (a[0] * Q + a[1]) * Q + a[2];
            std::array<double, 3> w{}, moment{};
            double sum = 0;
            for (int i = 0; i < 3; ++i) {
                if (!a[i])
                    continue;
                // Up to a common factor, w_i = 1/||V_i||^2 and
                // moment_i = <B,V_i>/||V_i||^2.
                int const g = 2 * a[i] + 1;
                w[i] = 0.5 * (g * g - 4);
                moment[i] = 0.5 * ((g + 2) * b[i][base - stride(i)] -
                                      (g - 2) * b[i][base + stride(i)]);
                sum += w[i];
            }
            // Equalize <B,V_i> over active axes. The sum of the changes
            // in V_i coefficients is zero, so no face data are required.
            for (int i = 0; i < 2; ++i)
                for (int j = i + 1; j < 3; ++j)
                    if (a[i] && a[j]) {
                        double const change = (moment[i] * w[j] - moment[j] * w[i]) / sum;
                        p[index(i, j, a[i], a[j], a[3 - i - j])] +=
                            0.5 * h * change / ((2 * a[i] + 1) * (2 * a[j] + 1));
                    }
        }
    }

    // P'_k = sum_{l=k-1,k-3,...} (2l+1) P_l. Use the same coefficients
    // in both derivatives so the two mixed derivatives cancel in div B.
    static Magnetic curl(Potential const &p, std::array<double, D> const &background, double h) {
        Magnetic field{};
        double const scale = 2 / h;
        // Resolve the strides of the two continuous axes at compile time.
        // Keep the accumulation order, including the background term.
        auto const pair = [&]<int i, int j>() {
            std::array<double, block> modes;
            auto const *input = p.data() + index(i, j, 0, 0);
            recoverModes<1, Q * depth>(input, modes.data());
            recoverModes<Q, depth>(modes.data(), modes.data());
            constexpr int si = stride(i), sj = stride(j), sk = D == 3 ? stride(3 - i - j) : 0;
#pragma GCC unroll 5
            for (int a = 0; a < Q; ++a) {
#pragma GCC unroll 5
                for (int b = 0; b < Q; ++b) {
#pragma GCC unroll 4
                    for (int k = 0; k < depth; ++k) {
                        int const m = a * si + b * sj + k * sk;
                        double const value = scale * modes[(a * Q + b) * depth + k];
                        for (int l = b - 1; l >= 0; l -= 2) {
                            auto &v = field[i][m + (l - b) * sj];
                            v = std::fma(2 * l + 1, value, v);
                        }
                        for (int l = a - 1; l >= 0; l -= 2) {
                            auto &v = field[j][m + (l - a) * si];
                            v = std::fma(-(2 * l + 1), value, v);
                        }
                    }
                }
            }
        };
        field[0][0] = background[0];
        pair.template operator()<0, 1>();
        if constexpr (D == 3)
            pair.template operator()<0, 2>();
        field[1][0] += background[1];
        if constexpr (D == 3) {
            pair.template operator()<1, 2>();
            field[2][0] += background[2];
        }
        return field;
    }
};

}    // namespace amr
