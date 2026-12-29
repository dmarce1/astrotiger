// Raviart-Thomas DG constrained transport on a Cartesian block.
// See Chandrashekar & Kumar (2020), sections 3-5.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "dg/dg_matrices.hpp"
#include "dg/dg_tables.hpp"

namespace mhd {

// Axis d of B_d has degree N, specified by two endpoint traces and the
// Legendre coefficients 0..N-2. Other axes have ordinary DG degree N-1.
// Only the low trace is stored. The high trace belongs to the next cell.
// Each antisymmetric induction flux F_i(B_j) is continuous in BOTH i and j.
template <typename T, int D, int W, int N, Degree degree, int stages>
class ConstrainedTransport {
    static constexpr int Q = N + 1, M = ipow(N, D), cells = ipow(W, D);
    static_assert(D >= 1 && D <= 3);
    static constexpr int pairs = D * (D - 1) / 2;
    using Storage = std::vector<T>;
    Storage b_, saved_;
    // Store time-integrated electric moments instead of a full second set
    // of magnetic RK increments. In 2D there is only one per mode.
    std::array<Storage, stages> emf_;
    int stage_ = 0;

    static constexpr int stride(int d, int n = N) {
        return ipow(n, D - 1 - d);
    }
    static constexpr int next(int c, int d, int sign = 1) {
        int const s = stride(d, W);
        int const x = c / s % W;
        return c + (x + sign < 0 ? W - 1 : x + sign >= W ? 1 - W : sign) * s;
    }
    static constexpr size_t index(int d, int c, int m) {
        return size_t(d * M + m) * cells + c;
    }
    static constexpr int pairIndex(int i, int j) {
        // 01, 02, 12
        return i + j - 1;
    }
    static constexpr int expand(int m, int n) {
        int q = 0;
        for (int d = 0; d < D; ++d)
            q = q * n + m / stride(d) % N;
        return q;
    }
    static constexpr int tensorMode(int m) {
        if constexpr (degree == Degree::total) {
            int t = 0;
            for (int p : dg_detail::gradedPowers<D, N>[m])
                t = N * t + p;
            return t;
        }
        return m;
    }

    // Legendre coefficient of h*d/dx_d, from integration by parts.
    // The same 1D map differentiates the induction flux and measures div B.
    static T derivative(Storage const &v, int f, int c, int d, int m) {
        int const s = stride(d), l = m / s % N;
        size_t const base = index(f, 0, m - l * s);
        T change = v[base + next(c, d)] + (l % 2 ? v[base + c] : -v[base + c]);
        for (int k = l; k > 0; k -= 2)
            change -= 2 * v[base + c + size_t(k) * s * cells];
        return (2 * l + 1) * change;
    }

    // Restrict the RT polynomial to the fluid basis for means, output
    // and limiting. Both highest normal coefficients follow by parity.
    static T coefficient(int d, int c, int m, auto get) {
        int const s = stride(d), l = m / s % N;
        if (l < N - 1)
            return get(c, m + s);
        int const base = m - l * s;
        T const lo = get(c, base);
        T a = T(0.5) * (get(next(c, d), base) + (l % 2 ? -lo : lo));
        for (int k = l - 2; k >= 0; k -= 2)
            a -= get(c, base + (k + 1) * s);
        return a;
    }

    using Lobatto = dg_detail::Rule<Q, Quadrature::gaussLobatto>;
    static constexpr auto basis = [] {
        std::array<std::array<T, Q>, Q> a{};
        for (int q = 0; q < Q; ++q)
            for (int k = 0; k < Q; ++k)
                a[q][k] = T(dg_detail::legendre(k, Lobatto::nodes[q]));
        return a;
    }();
    static constexpr auto normal = [] {
        auto a = basis;
        for (int q = 0; q < Q; ++q) {
            // Subtract the highest same-parity mode from each interior
            // basis function. The result vanishes at both endpoints.
            a[q][0] = (N % 2 ? -1 : 1) * (basis[q][N] - basis[q][N - 1]) * T(0.5);
            a[q][N] = (basis[q][N] + basis[q][N - 1]) * T(0.5);
            for (int k = 0; k < N - 1; ++k)
                a[q][k + 1] = basis[q][k] - basis[q][N - (N - k) % 2];
        }
        return a;
    }();
    template <int L>
    static constexpr auto moments() {
        using Rule = dg_detail::Rule<L, Quadrature::gaussLobatto>;
        std::array<std::array<T, L>, N> a{};
        for (int k = 0; k < N; ++k)
            for (int q = 0; q < L; ++q)
                a[k][q] = T((k + 0.5L) * Rule::weights[q] * dg_detail::legendre(k, Rule::nodes[q]));
        return a;
    }

    // In-place tensor contraction along one axis, with padded strides.
    template <int L, typename V, size_t size>
    static void sweep(std::array<V, size> &x, int s, auto const &matrix, int rows, int cols) {
        for (int start = 0; start < int(size); start += s * L) {
            for (int j = start; j < start + s; ++j) {
                std::array<V, L> line;
                for (int k = 0; k < cols; ++k)
                    line[k] = x[j + k * s];
                for (int l = 0; l < rows; ++l) {
                    V a = matrix[l][0] * line[0];
                    for (int k = 1; k < cols; ++k)
                        a += matrix[l][k] * line[k];
                    x[j + l * s] = a;
                }
            }
        }
    }

    // Input data are sampled at Lobatto points. Keep the two endpoint
    // values on continuous axes, and integrate all interior test functions.
    template <int L>
    static void analyze(auto &x, int s, bool continuous) {
        static constexpr auto dg = moments<L>();
        static constexpr auto rt = [] {
            std::array<std::array<T, L>, Q> a{};
            a[0][0] = a[N][L - 1] = 1;
            for (int k = 1; k < N; ++k)
                a[k] = dg[k - 1];
            return a;
        }();
        if (continuous)
            sweep<L>(x, s, rt, Q, L);
        else
            sweep<L>(x, s, dg, N, L);
    }

    template <typename V>
    static void lanes(int first, auto const &visit) {
        if constexpr (std::experimental::is_simd_v<V>) {
            for (size_t l = 0; l < V::size(); ++l)
                visit(first + int(l), [l](V const &v) { return T(v[l]); });
        } else {
            visit(first, [](T v) { return v; });
        }
    }

public:
    explicit ConstrainedTransport(bool enabled) {
        if (enabled) {
            b_.resize(size_t(D) * M * cells);
            saved_.resize(b_.size());
            for (auto &e : emf_)
                e.resize(size_t(pairs) * M * cells);
        }
    }
    explicit operator bool() const {
        return !b_.empty();
    }
    std::span<T const> data() const {
        return b_;
    }
    std::span<T> scratch() {
        return saved_;
    }
    void save() {
        saved_ = b_;
    }
    void restore() {
        b_ = saved_;
    }

    static T maxDivergence(Storage const &field, T h) {
        T result = 0;
        for (int c = 0; c < cells; ++c)
            for (int m = 0; m < M; ++m) {
                T a = 0;
                for (int d = 0; d < D; ++d)
                    a += derivative(field, d, c, d, m);
                result = std::max(result, std::abs(a));
            }
        return result / h;
    }
    T maxDivergence(T h) const {
        return maxDivergence(b_, h);
    }
    static void validate(Storage const &field) {
        T scale = 0;
        for (T v : field) {
            if (!std::isfinite(v))
                throw std::invalid_argument("Nonfinite CT magnetic field");
            scale = std::max(scale, std::abs(v));
        }
        if (maxDivergence(field, 1) > 2048 * N * N * std::numeric_limits<T>::epsilon() * scale)
            throw std::invalid_argument(
                "CT requires divergence-free magnetic data with matching normal traces");
    }
    void loadCheckpoint(auto &state, auto check) {
        if (saved_.empty()) {
            check();
            return;
        }
        validate(saved_);
        for (auto const &mode : state.getPsi())
            for (T value : mode)
                if (value != 0)
                    throw std::runtime_error("Nonzero psi in CT checkpoint");
        b_.swap(saved_);
        try {
            project<true>(state);
            check();
        } catch (...) {
            b_.swap(saved_);
            throw;
        }
    }

    void initialize(T h, auto const &center, auto const &initial, auto &state) {
        for (auto const &mode : state.getPsi())
            for (T v : mode)
                if (v != 0)
                    throw std::invalid_argument("CT requires zero psi");
        if constexpr (D == 1) {
            // A 1D solenoidal field has a single constant normal component.
            T const bn = state.getMagnetic(0)[0][0];
            for (int c = 0; c < cells; ++c)
                for (int m = 0; m < N; ++m) {
                    if (std::abs(state.getMagnetic(0)[m][c] - (m ? 0 : bn)) >
                        64 * std::numeric_limits<T>::epsilon() * std::abs(bn))
                        throw std::invalid_argument("1D CT requires constant Bx");
                    b_[index(0, c, m)] = m <= 1 ? bn : 0;
                }
        } else {
            // Overintegrate the commuting RT projection. Only one sample
            // of each shared normal trace is retained.
            // Index zero denotes the lower face. All integrations use
            // interior Gauss points so a grid-aligned tangential jump
            // cannot leak through an endpoint into either adjacent cell.
            constexpr int L = std::max(N + 2, 11);
            using Rule = dg_detail::Rule<L - 1, Quadrature::gaussLegendre>;
            static constexpr auto dg = [] {
                std::array<std::array<T, L>, N> a{};
                for (int k = 0; k < N; ++k)
                    for (int q = 1; q < L; ++q)
                        a[k][q] = T((k + 0.5L) * Rule::weights[q - 1] *
                            dg_detail::legendre(k, Rule::nodes[q - 1]));
                return a;
            }();
            static constexpr auto rt = [] {
                std::array<std::array<T, L>, N> a{};
                a[0][0] = 1;
                for (int k = 1; k < N; ++k)
                    a[k] = dg[k - 1];
                return a;
            }();
            for (int c = 0; c < cells; ++c) {
                std::array<T, D> position;
                for (int d = 0; d < D; ++d)
                    position[d] = center(d, c / stride(d, W) % W);
                std::array<std::array<T, ipow(L, D)>, D> values;
                for (int q = 0; q < ipow(L, D); ++q) {
                    std::array<T, D> x;
                    for (int d = 0; d < D; ++d) {
                        int const l = q / stride(d, L) % L;
                        x[d] =
                            position[d] + T(0.5) * h * (l == 0 ? T(-1) : T(Rule::nodes[l - 1]));
                    }
                    auto const u = initial(x);
                    for (int d = 0; d < D; ++d)
                        values[d][q] = u.getMagnetic(d);
                }
                for (int d = 0; d < D; ++d) {
                    for (int a = 0; a < D; ++a)
                        sweep<L>(values[d], stride(a, L), d == a ? rt : dg, N, L);
                    for (int m = 0; m < M; ++m)
                        b_[index(d, c, m)] = values[d][expand(m, L)];
                }
            }
        }
        validate(b_);
        project(state);
    }

    template <bool verify = false>
    void project(auto &state) const {
        for (int d = 0; d < D; ++d)
            for (int m = 0; m < kModeSize<D, N, degree>; ++m) {
                int const t = tensorMode(m);
                for (int c = 0; c < cells; ++c) {
                    T const value =
                        coefficient(d, c, t, [&](int i, int k) { return b_[index(d, i, k)]; });
                    auto &mode = state[5 + d][m][c];
                    if constexpr (verify) {
                        // Both representations are saved at the same precision.
                        // Never replace the field at fixed total energy on restart.
                        if (mode != value)
                            throw std::runtime_error("Inconsistent CT checkpoint magnetic modes");
                    } else {
                        mode = value;
                    }
                }
            }
    }

    // Interpolate the full field, including all modes absent from the
    // fluid basis. Both sides of a face start from the exact same data.
    template <typename V>
    void nodes(int first, auto &u) const {
        for (int d = 0; d < D; ++d) {
            auto &a = u[5 + d];
            a.fill(V(0));
            lanes<V>(first, [&](int c, auto) {
                auto set = [&](int q, T value) {
                    if constexpr (std::experimental::is_simd_v<V>)
                        a[q][c - first] = value;
                    else
                        a[q] = value;
                };
                for (int m = 0; m < M; ++m) {
                    int const q = expand(m, Q);
                    set(q, b_[index(d, c, m)]);
                    if (m / stride(d) % N == 0)
                        set(q + N * stride(d, Q), b_[index(d, next(c, d), m)]);
                }
            });
            sweep<Q>(a, stride(d, Q), normal, Q, Q);
            for (int j = 0; j < D; ++j)
                if (j != d)
                    sweep<Q>(a, stride(j, Q), basis, Q, N);
        }
    }

    void start(int stage) {
        stage_ = stage;
    }
    void clear() {
        std::ranges::fill(emf_[stage_], T(0));
    }

    // Assemble the single edge electric field using the flux correction
    // of Gardiner & Stone (2005), eq. (40), evaluated at the DG edge:
    // half the four incident face fluxes minus 1/4 the four physical fluxes.
    // In a planar problem this reduces to the selected 1D Riemann flux.
    template <typename V, size_t size>
    void volume(int first, int i, int j, std::array<V, size> x) {
        for (int d = 0; d < D; ++d)
            analyze<Q>(x, stride(d, Q), d == i || d == j);
        int const pair = pairIndex(i, j);
        for (int m = 0; m < M; ++m) {
            bool const edge = m / stride(i) % N == 0;
            if (edge != (m / stride(j) % N == 0))
                continue;    // single endpoint is a face flux
            int const q = expand(m, Q);
            lanes<V>(first, [&](int c, auto value) {
                auto &e = emf_[stage_];
                if (!edge) {
                    e[index(pair, c, m)] = value(x[q]);
                    return;
                }
                for (int a = 0; a <= 1; ++a)
                    for (int b = 0; b <= 1; ++b) {
                        int const u = a ? next(c, i) : c;
                        int const v = b ? next(u, j) : u;
                        e[index(pair, v, m)] -=
                            T(0.25) * value(x[q + N * (a * stride(i, Q) + b * stride(j, Q))]);
                    }
            });
        }
    }

    template <typename V, size_t size>
    void face(int left, int i, int j, std::array<V, size> x) {
        int const pair = pairIndex(i, j);
        T const sign = i < j ? 1 : -1;
        int const s = stride(i, Q), sj = stride(j, Q) / (j < i ? Q : 1);
        for (int d = 0; d < D; ++d)
            if (d != i)
                analyze<Q>(x, stride(d, Q) / (d < i ? Q : 1), d == j);
        for (int m = 0; m < M; ++m) {
            if (m / stride(i) % N != 0)
                continue;
            int const expanded = expand(m, Q);
            int const q = expanded / s / Q * s + expanded % s;
            lanes<V>(left, [&](int l, auto value) {
                int const c = next(l, i);
                auto &e = emf_[stage_];
                if (m / stride(j) % N == 0) {
                    e[index(pair, c, m)] += T(0.5) * sign * value(x[q]);
                    e[index(pair, next(c, j), m)] += T(0.5) * sign * value(x[q + N * sj]);
                } else {
                    e[index(pair, c, m)] = sign * value(x[q]);
                }
            });
        }
    }

    // Keep the public DG residual consistent with the RT update even
    // for the highest normal mode, which depends on both face traces.
    void finish(T scale, auto &stage, bool accumulate) {
        auto &e = emf_[stage_];
        for (auto &v : e)
            v *= scale;
        for (int d = 0; d < D; ++d) {
            auto const curl = [&](int c, int m) {
                T v = 0;
                for (int j = 0; j < D; ++j)
                    if (d != j)
                        v += (d < j ? 1 : -1) * derivative(e, pairIndex(d, j), c, j, m);
                return v;
            };
            for (int m = 0; m < kModeSize<D, N, degree>; ++m) {
                int const t = tensorMode(m);
                auto &row = stage[5 + d][m];
                for (int c = 0; c < cells; ++c) {
                    T const change = coefficient(d, c, t, curl);
                    row[c] = accumulate ? row[c] + change : change;
                }
            }
        }
    }

    void combine(int count, auto weight, auto &state) {
        restore();
        // Faraday: dB_i/dt = d_j F_i(B_j), dB_j/dt = -d_i F_i(B_j).
        // Tensor derivatives commute, so each pair contributes zero to
        // every coefficient of div B, including at periodic seams.
        for (int k = 0; k < count; ++k) {
            T const w = weight(k);
            if (w == 0)
                continue;
            for (int i = 0; i < D; ++i)
                for (int j = i + 1; j < D; ++j) {
                    int const f = pairIndex(i, j);
                    for (int m = 0; m < M; ++m)
                        for (int c = 0; c < cells; ++c) {
                            b_[index(i, c, m)] += w * derivative(emf_[k], f, c, j, m);
                            b_[index(j, c, m)] -= w * derivative(emf_[k], f, c, i, m);
                        }
                }
        }
        project(state);
    }

    // Limit a shared normal trace only in its tangential directions. The
    // face mean is invariant. Reconstruct the interior from linear faces
    // plus (P2-1) in the normal direction to cancel the linear divergence
    // without changing either trace. Periodic slope differences telescope.
    void limit(auto &state) {
        if constexpr (D > 1 && N > 1) {
            for (int d = 0; d < D; ++d)
                for (int c = 0; c < cells; ++c) {
                    T const mid = b_[index(d, c, 0)];
                    std::array<T, D> slopes{};
                    for (int j = 0; j < D; ++j)
                        if (j != d) {
                            T const a = mid - b_[index(d, next(c, j, -1), 0)];
                            T const b = b_[index(d, next(c, j), 0)] - mid;
                            T const v = b_[index(d, c, stride(j))];
                            if ((a > 0) == (b > 0) && (a > 0) == (v > 0))
                                slopes[j] = std::copysign(
                                    std::min({std::abs(v), std::abs(a) / 2, std::abs(b) / 2}), v);
                        }
                    for (int m = 1; m < M; ++m)
                        b_[index(d, c, m)] = 0;
                    for (int j = 0; j < D; ++j)
                        if (j != d)
                            b_[index(d, c, stride(j))] = slopes[j];
                }
            for (int d = 0; d < D; ++d)
                for (int c = 0; c < cells; ++c) {
                    int const r = next(c, d), s = stride(d);
                    T correction = 0;
                    for (int j = 0; j < D; ++j)
                        if (j != d) {
                            correction += (b_[index(j, next(c, j), s)] - b_[index(j, c, s)]) / 6;
                        }
                    for (int j = 0; j < D; ++j) {
                        int const t = j == d ? 0 : stride(j);
                        T const lo = b_[index(d, c, t)], hi = b_[index(d, r, t)];
                        b_[index(d, c, s + t)] = (hi + lo) / 2 + (j == d ? correction : 0);
                        if constexpr (N > 2)
                            b_[index(d, c, 2 * s + t)] = (hi - lo) / 2;
                    }
                    if constexpr (N > 3)
                        b_[index(d, c, 3 * s)] = -correction;
                }
            project(state);
        }
    }
};
}    // namespace mhd
