// Frequency-integrated gray Mn law, Monreal & Frank (2008), eqs. 14–15.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <numeric>
#include <stdexcept>
#include <type_traits>

#include "gray_closure.hpp"
#include "gray_simd.hpp"
#include "m4_closure.hpp"

namespace radiation::gray {

// Symmetric tensor storage by total degree, then by the number of
// non-x indices and finally by the number of z indices.
constexpr int index(int d, int y, int z) {
    return d * (d + 1) * (d + 2) / 6 + (y + z) * (y + z + 1) / 2 + z;
}

struct Power {
    int degree, y, z;
};

// A unit direction has z² = 1 - x² - y². Each block of degree d thus
// has 2d+1 independent monomials, ordered with at most one z.
inline constexpr auto basis = [] {
    std::array<Power, 25> result{};
    int i = 0;
    for (int d = 0; d <= 4; ++d) {
        for (int k = 0; k <= d; ++k) {
            result[i++] = {d, k, 0};
            if (k)
                result[i++] = {d, k - 1, 1};
        }
    }
    return result;
}();

template <int rank, typename Grid, bool polarX = false, class Real = double>
struct Entropy {
    static_assert(rank == 3 || rank == 4);
    static constexpr int fields = (rank + 1) * (rank + 1);
    static constexpr int degree = 2 * rank;
    using State = std::array<Real, fields>;
    using Matrix = std::array<State, fields>;
    using Angles = std::conditional_t<std::is_same_v<Real, double>,
        angular::Pack<2 * Grid::nodes.size()>,
        std::experimental::simd<Real, std::experimental::simd_abi::scalar>>;
    using Closing = std::array<Real, 2 * rank + 3>;

    // H_ij = sum 4 w m_i m_j / (alpha.m)^5. Accumulate only the top
    // even and odd ranks (49 sums for M3, 81 for M4), then trace down.
    struct GramSums {
        static constexpr int first = index(degree - 1, 0, 0);
        std::array<Angles, index(degree + 1, 0, 0) - first> weights{};

        void add(Angles x, Angles y, Angles z, gray::angular::Pair<Angles> const& p) {
            auto const powers = [](Angles a) {
                Angles const b = a * a, c = a * b;
                if constexpr (rank == 3) {
                    return std::array<Angles, 7>{1, a, b, c, b * b, b * c, c * c};
                } else {
                    Angles const d = b * b;
                    return std::array<Angles, 9>{1, a, b, c, d, b * c, c * c, c * d, d * d};
                }
            };
            auto const X = powers(x), Y = powers(y), Z = powers(z);
            for (int k = 0; k <= degree; ++k) {
                Angles const even = p.hEven * X[degree - k];
                Angles const odd = k < degree ? p.hOdd * X[degree - 1 - k] : Angles(0);
                for (int j = 0; j <= k; ++j) {
                    Angles const yz = Y[k - j] * Z[j];
                    weights[index(degree, k - j, j) - first] += even * yz;
                    if (k < degree) {
                        weights[index(degree - 1, k - j, j) - first] += odd * yz;
                    }
                }
            }
        }
    };

    struct Gram {
        std::array<Real, index(degree + 1, 0, 0)> weights{};

        void assemble(Matrix& h) {
            for (int d = degree - 2; d >= 0; --d) {
                for (int y = 0; y <= d; ++y) {
                    for (int z = 0; z <= d - y; ++z) {
                        weights[index(d, y, z)] = weights[index(d + 2, y, z)] +
                            weights[index(d + 2, y + 2, z)] + weights[index(d + 2, y, z + 2)];
                    }
                }
            }
            for (int i = 0; i < fields; ++i) {
                auto const a = basis[i];
                for (int j = 0; j <= i; ++j) {
                    auto const b = basis[j];
                    h[i][j] = weights[index(a.degree + b.degree, a.y + b.y, a.z + b.z)];
                }
            }
        }
    };

    // At alpha.m = 1 the spherical average of x^i y^j z^k is
    // (i-1)!! (j-1)!! (k-1)!! / (i+j+k+1)!! for even powers.
    static void initialGram(Matrix& h) {
        constexpr auto oddProduct = [](int n) {
            int product = 1;
            for (; n > 1; n -= 2)
                product *= n;
            return product;
        };
        Gram gram;
        for (int y = 0; y <= degree; y += 2) {
            for (int z = 0; z <= degree - y; z += 2) {
                gram.weights[index(degree, y, z)] = 4.0 * oddProduct(degree - y - z - 1) *
                    oddProduct(y - 1) * oddProduct(z - 1) / oddProduct(degree + 1);
            }
        }
        gram.assemble(h);
    }

    struct Integral {
        State residual;
        Matrix h;
        Closing closing{};
        Real objective;

        // Integrate each antipodal pair once. Even and odd multipliers
        // give the two denominators a+b and a-b of the photon law.
        bool evaluate(State const& alpha, State const& target) {
            GramSums sums;
            std::array<Angles, fields> moments{};
            std::array<Angles, 2 * rank + 3> last{};
            if (!gray::angular::sphere<Grid, Angles, polarX>(
                    alpha, [&](auto const& m, auto const& p) {
                        sums.add(m[1], m[2], m[3], p);
                        for (int k = 0; k < fields; ++k) {
                            moments[k] += m[k] * (basis[k].degree % 2 ? p.odd : p.even);
                        }
                        // Multiply the independent top block by x, plus
                        // y times its final two entries for the terms with no x.
                        Angles const w = rank == 3 ? p.even : p.odd;
                        Angles const x = w * m[1], y = w * m[2];
                        for (int k = 0; k <= 2 * rank; ++k) {
                            last[k] += x * m[rank * rank + k];
                        }
                        last[2 * rank + 1] += y * m[fields - 2];
                        last[2 * rank + 2] += y * m[fields - 1];
                    })) {
                return false;
            }
            for (std::size_t i = 0; i < closing.size(); ++i) {
                closing[i] = std::experimental::reduce(last[i]);
            }
            Gram gram;
            for (std::size_t i = 0; i < sums.weights.size(); ++i) {
                gram.weights[GramSums::first + i] = std::experimental::reduce(sums.weights[i]);
            }
            // Hessian and negative gradient of alpha.U + sum w/(3 z^3).
            gram.assemble(h);
            objective = 0;
            for (int i = 0; i < fields; ++i) {
                residual[i] = std::experimental::reduce(moments[i]);
                objective += alpha[i] * (target[i] + residual[i] / 3);
                residual[i] -= target[i];
            }
            return true;
        }
    };

    static Closing invert(State const& target) {
        State alpha{1};
        Integral fit;
        fit.objective = 4.0 / 3;
        if constexpr (rank == 3) {
            fit.closing[0] = fit.closing[7] = 1.0 / 5;
            fit.closing[3] = 1.0 / 15;
        }
        Real odd = 0;
        for (int i = 0; i < fields; ++i) {
            fit.residual[i] = -target[i];
            if (basis[i].degree % 2) {
                odd = std::max(odd, std::abs(target[i]));
            }
        }
        fit.residual[0] += 1;
        fit.residual[4] += 1.0 / 3;
        fit.residual[7] += 1.0 / 3;
        if constexpr (rank == 4) {
            fit.residual[16] += 1.0 / 5;
            fit.residual[19] += 1.0 / 15;
            fit.residual[23] += 1.0 / 5;
        }
        constexpr int maxIterations = std::is_same_v<Real, double> ? 80 : 160;
        for (int iteration = 0; iteration < maxIterations; ++iteration) {
            bool done = true;
            for (int i = 0; i < fields; ++i) {
                done &= std::abs(fit.residual[i]) <= 3e-13 * (basis[i].degree % 2 ? odd : 1.0);
            }
            if (done) {
                return fit.closing;
            }
            if (iteration == 0) {
                initialGram(fit.h);
            }
            State step = fit.residual;
            if (!gray::solve(fit.h, step)) {
                break;
            }
            Real const descent =
                std::inner_product(step.begin(), step.end(), fit.residual.begin(), Real(0));
            Real scale = std::abs(fit.objective);
            for (int i = 0; i < fields; ++i) {
                scale += std::abs(alpha[i] * target[i]);
            }
            Real const bound = fit.objective + kRoundoff * scale;
            // A positive multiplier has positive pairing with any nonzero
            // realizable state. A nonpositive dual certifies failure.
            Real fraction = 1;
            while (true) {
                State trial;
                for (int i = 0; i < fields; ++i) {
                    trial[i] = std::fma(fraction, step[i], alpha[i]);
                }
                if (fit.evaluate(trial, target) &&
                    fit.objective <= bound - 1e-4 * fraction * descent) {
                    if (!(fit.objective > 0)) {
                        throw std::domain_error("Gray moments outside the discrete cone");
                    }
                    alpha = trial;
                    break;
                }
                fraction *= 0.5;
                if (fraction < 1e-10) {
                    throw std::domain_error("Gray entropy line search failed");
                }
            }
        }
        throw std::domain_error("Unresolved gray moment state on the angular grid");
    }
};

template <typename Grid>
void checkAngularGrid(auto const& target, bool polarX) {
    constexpr auto count = Grid::nodes.size();
    double const zz = 1 - target[4] - target[7];
    double const axial = polarX ? target[4] : zz;
    double const mean = polarX ? target[1] : target[3];
    double const p = polarX ? target[7] : target[4];
    double const q = polarX ? zz : target[7];
    double const shear = polarX ? target[8] : target[5];
    // A positive fit needs <(z - lo)(z - hi)> > 0 for adjacent
    // latitudes. The tightest chord brackets the mean direction.
    auto const& nodes = Grid::nodes;
    auto const hi = std::upper_bound(nodes.begin(), nodes.end(), mean);
    if (hi == nodes.begin() || hi == nodes.end() ||
        !(axial > (*hi + hi[-1]) * mean - *hi * hi[-1] && axial < sqr(nodes.back()))) {
        throw UnresolvedAngularPressure("Unresolved gray pressure on the polar grid");
    }
    // Each azimuth contributes (cos 2phi, sin 2phi) to
    // (Pxx - Pyy, 2Pxy)/(Pxx + Pyy). A positive fit must lie inside
    // their regular n-gon. Only test its edges outside the incircle.
    double const x = std::abs(p - q), y = 2 * std::abs(shear);
    auto const& ring = gray::angular::ring<count>;
    double const bound = (1 - 2 * sqr(ring[0][1])) * (p + q);
    if (sqr(x) + sqr(y) >= sqr(bound)) {
        // Reflection symmetry reduces the edge normals to one quadrant.
        double projection = x;
        for (std::size_t j = 1; j <= count / 4 && projection < bound; ++j) {
            // The adjacent half-step angles sum to the normal angle 2 pi j / n.
            auto const [a, b] = ring[j - 1];
            auto const [c, d] = ring[j];
            projection = x * (a * c - b * d) + y * (a * d + b * c);
        }
        if (projection >= bound) {
            throw UnresolvedAngularPressure("Unresolved gray pressure on the azimuthal grid");
        }
    }
}

// A rank-one covariance C = a a^T confines n to a chord f + a t,
// <t> = 0, <t^2> = 1. The sphere gives t^2 = 1 - 2 (f.a)/(a.a) t.
// Therefore n_i n_j = P_ij + B_ij t, fixing both Q and R uniquely.
template <class State, class Closing>
bool beams(State const& u, Closing& result, double roundoff) {
    auto const* f = u.data() + 1;
    double const p[3][3] = {{u[4], u[5], u[6]}, {u[5], u[7], u[8]}, {u[6], u[8], 1 - u[4] - u[7]}};
    double c[3][3];
    int pivot = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            c[i][j] = p[i][j] - f[i] * f[j];
        }
        if (c[i][i] < -roundoff) {
            throw std::domain_error("Negative gray angular variance");
        }
        if (c[i][i] > c[pivot][pivot]) {
            pivot = i;
        }
    }
    double const d = c[pivot][pivot];
    double const inv = d > roundoff ? 1 / std::sqrt(d) : 0;
    double const a[3] = {inv * c[pivot][0], inv * c[pivot][1], inv * c[pivot][2]};
    int const j = (pivot + 1) % 3, k = (pivot + 2) % 3;
    if (inv == 0 && std::max(std::abs(c[pivot][j]), std::abs(c[pivot][k])) > roundoff) {
        throw std::domain_error("Invalid gray beam covariance");
    }
    double const jj = c[j][j] - a[j] * a[j], kk = c[k][k] - a[k] * a[k];
    double const jk = c[j][k] - a[j] * a[k];
    if (jj < -roundoff || kk < -roundoff || jk * jk > (jj + roundoff) * (kk + roundoff)) {
        throw std::domain_error("Invalid gray angular covariance");
    }
    if (std::max({jj, kk, std::abs(jk)}) > roundoff) {
        return false;
    }

    double const skew = inv == 0 ?
        0 :
        2 * std::inner_product(a, a + 3, f, 0.0) / std::inner_product(a, a + 3, a, 0.0);
    double b[3][3];
    auto const q = thirdMoment(u);
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            b[i][j] = f[i] * a[j] + f[j] * a[i] - skew * a[i] * a[j];
            for (int k = j; k < 3; ++k) {
                if (std::abs(q(i, j, k) - p[i][j] * f[k] - b[i][j] * a[k]) > 8 * roundoff) {
                    throw std::domain_error("Inconsistent gray beam moments");
                }
            }
        }
    }
    int index = 0;
    FourthMoment r;
    if constexpr (std::is_same_v<State, M4>)
        r = fourthMoment(u);
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            for (int k = j; k < 3; ++k) {
                for (int l = k; l < 3; ++l) {
                    double const value = p[i][j] * p[k][l] + b[i][j] * b[k][l];
                    if constexpr (std::is_same_v<State, M4>) {
                        if (std::abs(r(i, j, k, l) - value) > 16 * roundoff)
                            throw std::domain_error("Inconsistent M4 beam moments");
                        // n_i n_j n_k = Q_ijk + (P_ij a_k + B_ij (f_k - skew a_k)) t.
                        double const slope = p[i][j] * a[k] + b[i][j] * (f[k] - skew * a[k]);
                        for (int m = l; m < 3; ++m)
                            result.s[index++] = q(i, j, k) * p[l][m] + slope * b[l][m];
                    } else {
                        result.r[index++] = value;
                    }
                }
            }
        }
    }
    return true;
}

}    // namespace radiation::gray
