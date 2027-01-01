// Tensor-product transfers for dyadic Lobatto elements and face mortars.
#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "amr_exchange.hpp"
#include "dg/dg_nodal.hpp"

namespace amr::relativistic {

inline void markBoundary(std::vector<unsigned char> &flags, std::size_t size, std::size_t index) {
    if (flags.empty()) flags.resize(size);
    flags[index] = 1;
}

// Keep the pending face decision for one predictor. Refined cells inherit
// their parent flag. A restriction covers a whole family in one even block.
template <int D>
void transferBoundaryFlag(std::vector<unsigned char> &to, Region<D> const &box, PointD<D> const &i,
    int delta, std::vector<unsigned char> const &from, Region<D> const &donor) {
    if (from.empty()) return;
    if (delta < 0) {
        if (from[donor.flatten(parent(i))]) markBoundary(to, box.volume(), box.flatten(i));
    } else {
        for (int c = 0; c < (1 << D); ++c) {
            if (from[donor.flatten(childPoint(i, c))]) {
                markBoundary(to, box.volume(), box.flatten(i));
                break;
            }
        }
    }
}

template <int N>
struct Transfer {
    static_assert(N >= 2 && N <= 4);
    using Space = DgNodal<double, 1, N, Quadrature::gaussLobatto>;
    using Basis = dg_detail::QuadratureMatrices<N, N, Quadrature::gaussLobatto>;
    using Matrix = dg_detail::Matrix<N>;

    static constexpr auto interpolation = [] {
        std::array<Matrix, 2> result{};
        for (int side = 0; side < 2; ++side) {
            Matrix basis{};
            for (int i = 0; i < N; ++i)
                for (int k = 0; k < N; ++k)
                    basis[i][k] = dg_detail::legendre(k, (Space::nodes[i] - 1) * 0.5L + side);
            result[side] = dg_detail::multiply(basis, Basis::analysis);
        }
        return result;
    }();

    // Exact L2 on both volumes and faces. A diagonal Lobatto face
    // projection damps the highest tangential mode even for a continuous
    // polynomial. The exact map preserves its integral and reproduces
    // the polynomial after summing the child contributions.
    static constexpr auto restriction = [] {
        Matrix mass{};
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                for (int k = 0; k < N; ++k)
                    mass[i][j] += Basis::analysis[k][i] * Basis::analysis[k][j] / (k + 0.5L);
        std::array<Matrix, 2> result{};
        for (int side = 0; side < 2; ++side) {
            Matrix t{};
            for (int i = 0; i < N; ++i)
                for (int j = 0; j < N; ++j) t[i][j] = 0.5L * interpolation[side][j][i];
            result[side] = dg_detail::multiply(dg_detail::inverse(mass), dg_detail::multiply(t, mass));
        }
        return result;
    }();

    // In-place line sweeps, with the last node coordinate varying fastest.
    // childIndex() uses the *first* coordinate as its least significant bit.
    template <int D, bool restrict, class Element>
    static void transform(Element &u, int child) {
        constexpr auto &matrix = restrict ? restriction : interpolation;
        using State = typename Element::value_type;
        for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
            auto const &m = matrix[(child >> d) & 1];
            for (int start = 0; start < int(u.size()); start += N * stride) {
                for (int line = start; line < start + stride; ++line) {
                    std::array<State, N> out{};
                    for (int i = 0; i < N; ++i) {
                        for (int j = 0; j < N; ++j) {
                            double const factor = double(m[i][j]);
                            if (factor == 0) continue;
                            auto const &v = u[line + j * stride];
                            for (std::size_t f = 0; f < State::size(); ++f)
                                out[i][f] += factor * v[f];
                        }
                    }
                    for (int i = 0; i < N; ++i) u[line + i * stride] = out[i];
                }
            }
        }
    }

    template <int D, class Element>
    static void restrictChildren(Element &out, auto const &child) {
        using State = typename Element::value_type;
        out = {};
        for (int c = 0; c < (1 << D); ++c) {
            auto v = child(c);
            transform<D, true>(v, c);
            for (std::size_t n = 0; n < v.size(); ++n)
                for (std::size_t f = 0; f < State::size(); ++f) out[n][f] += v[n][f];
        }
    }

    // A fluid failure need not erase the metric gradients. Reconstruct from
    // donors because the first prepare may have projected only a prefix.
    template <int D, class Element>
    static bool restrictGeometry(Element &out, auto const &child,
        typename Element::value_type const &mean, auto const &prepare) {
        restrictChildren<D>(out, child);
        for (auto &u : out) u.fluid = mean.fluid;
        try {
            return prepare(out);
        } catch (std::domain_error const &) {
            // The retry can reach a previously untested node. Keep the
            // validated whole-state mean if that node fails projection.
            return false;
        }
    }

    // Build the whole family before applying any atmosphere updates.
    // A failed preparation can leave a partially projected child, so a
    // second attempt must start from the original parent polynomial.
    template <int D, class Element>
    static void prolong(Element const &parent, auto const &child, auto const &prepare,
        auto const &average, bool separate) {
        using State = typename Element::value_type;
        auto fill = [&](State const *mean) {
            for (int j = 0; j < (1 << D); ++j) {
                auto &v = child(j);
                v = parent;
                transform<D, false>(v, j);
                if (mean)
                    for (auto &u : v) u.fluid = mean->fluid;
                if (!prepare(v)) return false;
            }
            return true;
        };
        if (fill(nullptr)) return;
        auto const mean = average(parent);
        if (separate) {
            try {
                if (fill(&mean)) return;
            } catch (std::domain_error const &) {
                // A later child metric or trial atmosphere can also fail.
            }
        }
        for (int j = 0; j < (1 << D); ++j) child(j).fill(mean);
    }

    template <int D>
    static constexpr auto mortar = [] {
        constexpr int points = kSquareSize<D - 1, N>;
        struct Row {
            std::array<double, points> interpolate, lift;
        };
        std::array<std::array<Row, points>, 1 << (D - 1)> result{};
        for (int half = 0; half < int(result.size()); ++half) {
            for (int i = 0; i < points; ++i) {
                for (int j = 0; j < points; ++j) {
                    double p = 1, r = 1;
                    for (int d = D - 2, a = i, b = j; d >= 0; --d, a /= N, b /= N) {
                        int const side = (half >> d) & 1;
                        p *= double(interpolation[side][a % N][b % N]);
                        r *= double(restriction[side][b % N][a % N]);
                    }
                    result[half][i].interpolate[j] = p;
                    result[half][i].lift[j] = r;
                }
            }
        }
        return result;
    }();
};

} // namespace amr::relativistic
