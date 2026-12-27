// Finite-relative-momentum tree projection for e+ e- <-> Ps + gamma.
// Conventions, normalization and matching are given in docs/positronium.md.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>

#include "klein_nishina.hpp"

namespace radiation::angular::pairs::ps::projection {

// Strip one common phase from y polarization and from the y spin state.
// Then all Dirac matrices are real. The metric in this basis is (+,-,+,-).
using Block = std::array<double, 4>;
inline constexpr std::array<Block, 4> spin{{{1, 0, 0, 1}, {0, 1, 1, 0},
    {0, 1, -1, 0}, {1, 0, 0, -1}}};

struct Matrix {
    double x[4][4]{};
    Matrix& add(Matrix const& b, double scale) {
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                x[i][j] += scale * b.x[i][j];
            }
        }
        return *this;
    }
    Matrix operator*(Matrix const& b) const {
        Matrix result;
        for (int i = 0; i < 4; ++i) {
            for (int k = 0; k < 4; ++k) {
                for (int j = 0; j < 4; ++j) {
                    result.x[i][j] += x[i][k] * b.x[k][j];
                }
            }
        }
        return result;
    }
};

inline Matrix gamma(int d) {
    Matrix g;
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            g.x[i][j + (d ? 2 : 0)] = spin[d][2*i + j];
            g.x[i + 2][j + (d ? 0 : 2)] = -spin[d][2*i + j];
        }
    }
    return g;
}

// Return T(a) + H(b), including the relative sign of annihilation
// and exchange in the radiative Bhabha amplitude.
inline Matrix contract(Matrix const& a, Matrix const& b) {
    Matrix sum;
    for (int d = 0; d < 4; ++d) {
        auto const& s = spin[d];
        double const metric = d % 2 ? -1. : 1.;
        double trace = 0.;
        int const flip = (d ? 2 : 0) + (d == 1 || d == 2);
        for (int i = 0; i < 4; ++i) {
            double const gi = (i < 2 ? 1. : -1.) * s[2*(i%2) + ((i^flip)%2)];
            trace += gi * a.x[i^flip][i];
            for (int j = 0; j < 4; ++j) {
                double const gj = (j < 2 ? 1. : -1.) * s[2*(j%2) + ((j^flip)%2)];
                sum.x[i][j^flip] += metric * gi * gj * b.x[i^flip][j];
            }
        }
        sum.add(gamma(d), metric * trace);
    }
    return sum;
}

// At the subthreshold bound-state pole p = z n, z² = t < 0. Carry
// F(z) = constant + z*odd + z²*remainder without truncating either
// denominator. This divided difference avoids a 1/|t| cancellation
// in the traceless D projection and also admits t = 0 as a check.
struct Pole {
    double constant, odd, remainder;
    double even(double t) const {
        return std::fma(t, remainder, constant);
    }
    static Pole inverse(double a, double b, double t) {
        double const odd = -b / (a*a - t*b*b);
        return {1/a, odd, -b*odd/a};
    }
    Pole times(Pole b, double t) const {
        return {constant * b.constant, odd * b.even(t) + even(t) * b.odd,
            remainder * b.even(t) + constant * b.remainder + odd * b.odd};
    }
    Pole momentum(double n, double t) const {
        return {0., n * even(t), n * odd};
    }
};

// Integrate propagators times the ten monomials in the exact spin
// projector once for all spin states and both photon polarizations.
struct Tensor {
    double one{}, first[3]{}, second[6]{};

    void accumulate(std::array<double, 3> const& n, double weight, double a, double b, double c) {
        one += weight * a;
        int k = 0;
        for (int i = 0; i < 3; ++i) {
            first[i] += weight * b * n[i];
            for (int j = i; j < 3; ++j) {
                second[k++] += weight * c * n[i] * n[j];
            }
        }
    }

    Matrix projector(Block const& s, double e) const {
        // sigma_y = -i spin[2]. Odd y parity is purely imaginary,
        // so factor out -i in that whole orbital before squaring.
        Matrix p;
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                p.x[i + 2][j] = .5 * (e + 1) * one * s[2*i + j];
                int k = 0;
                for (int a = 0; a < 3; ++a) {
                    int const ia = i ^ (a != 2), ja = j ^ (a != 2);
                    double const left = spin[a+1][2*i + ia], right = spin[a+1][2*ja + j];
                    p.x[i][j] -= .5 * first[a] * left * s[2*ia + j];
                    p.x[i+2][j+2] -= .5 * first[a] * right * s[2*i + ja];
                    for (int b = a; b < 3; ++b) {
                        int const ib = i ^ (b != 2), jb = j ^ (b != 2);
                        double value = left * s[2*ia + jb] * spin[b+1][2*jb + j];
                        if (b != a) {
                            value += spin[b+1][2*i + ib] * s[2*ib + ja] * right;
                        }
                        p.x[i][j+2] += second[k++] * value * (a == 1 && b == 1 ? -1 : 1);
                    }
                }
                p.x[i][j+2] *= .5 / (e + 1);
            }
        }
        return p;
    }
};

using Orbital = std::array<Tensor, 15>;
using Densities = std::array<std::array<double, 2>, 3>;

struct Reaction {
    double q, mu, e, t, r2, beta, a, b, h, omega, w1, w2, z1, z2;

    Reaction(double momentum, double cosine, double kappa2)
      : q(momentum), mu(cosine), e(std::sqrt(1 - kappa2)), t(-kappa2), r2(1 + q*q)
      , beta(q / std::sqrt(r2)), a(1 - beta*mu), b(1 + beta*mu)
      , h(q * std::sqrt((1 - mu) * (1 + mu))), omega((q*q - t) / e)
      , w1(.5 * omega * b), w2(.5 * omega * a)
      , z1(w1 + e*beta*mu), z2(w2 - e*beta*mu) {}

    void sample(std::array<Orbital, 9>& result, int modes, std::array<double, 3> const& n,
        double weight) const {
        auto const [x, y, z] = n;
        auto const d1 = Pole::inverse(2 * (t + e*w1), -2 * (h*x + z1*z), t);
        auto const d2 = Pole::inverse(2 * (t + e*w2), 2 * (-h*x + z2*z), t);
        auto const minus = Pole::inverse(2*e, -2*z, t);
        auto const plus = Pole::inverse(2*e, 2*z, t);
        Pole const annihilation{.25 / r2, 0., 0.};
        std::array<Pole, 15> terms{{{.25 / (e*e), 0., 0.}, d1, d2,
            minus.times(annihilation, t), minus.times(d2, t),
            plus.times(annihilation, t), plus.times(d1, t)}};
        for (int i = 3; i < 7; ++i) {
            terms[i + 4] = terms[i].momentum(2*x / omega, t);
            terms[i + 8] = terms[i].momentum(2*y / omega, t);
        }
        std::array const harmonic{1., 3*x, 3*y, 3*z, 15*x*x - 5, 15*x*y,
            15*x*z, 15*y*y - 5, 15*y*z};
        for (int i = 0; i < modes; ++i) {
            for (int j = 0; j < 15; ++j) {
                auto const f = terms[j];
                double const even = f.even(t);
                auto& sum = result[i][j];
                double const w = weight * harmonic[i];
                if (i == 0) {
                    sum.accumulate(n, w, even, t*f.odd, t*even);
                } else if (i < 4) {
                    sum.accumulate(n, w, f.odd, even, t*f.odd);
                } else {
                    sum.accumulate(n, w, f.remainder, f.odd, even);
                }
            }
        }
    }

    double square(Matrix const& m) const {
        // Sum |vbar(p2) M u(p1)|² over the four incident Pauli spin
        // combinations rather than subtracting nearly equal Dirac traces.
        double const l = 1 + e + w2, r = 1 + e + w1;
        double total = 0.;
        for (int i = 0; i < 2; ++i) {
            double row[4];
            for (int j = 0; j < 4; ++j) {
                row[j] = (i == 0 ? z2 : -z2) * m.x[i][j] - h * m.x[1-i][j] -
                    l * m.x[i+2][j];
            }
            for (int j = 0; j < 2; ++j) {
                double const element = r * row[j] + (j == 0 ? z1 : -z1) * row[j+2] + h * row[3-j];
                total += element * element;
            }
        }
        return total / (l * r);
    }

    // Antipodal parity is already handled by Pole. Reflect y explicitly
    // after quadrature, since neither incident momentum has a y component.
    template <int order = 8>
    Densities project(int lmax = 2) const {
        static_assert(order % 2 == 0);
        int const modes = (lmax + 1) * (lmax + 1);
        std::array<Orbital, 9> result{};
        using Rule = dg_detail::Rule<order, Quadrature::gaussLegendre>;
        for (int j = order/2; j < order; ++j) {
            double const z = Rule::nodes[j], radial = std::sqrt(1 - z*z);
            for (int i = 0; i < order; ++i) {
                double const phi = std::numbers::pi * (i + .5) / order;
                sample(result, modes, {radial * std::cos(phi), radial * std::sin(phi), z},
                    Rule::weights[j] / order);
            }
        }
        for (int i = 0; i < modes; ++i) {
            bool const odd = i == 2 || i == 5 || i == 8;
            for (int j = 0; j < 15; ++j) {
                auto& m = result[i][j];
                if (odd != (j >= 11)) {
                    m.one = m.first[0] = m.first[2] = 0;
                    m.second[0] = m.second[2] = m.second[3] = m.second[5] = 0;
                } else {
                    m.first[1] = m.second[1] = m.second[4] = 0;
                }
            }
        }
        Densities sum{};
        for (int pol = 0; pol < 2; ++pol) {
            Matrix const k = gamma(0).add(gamma(3), -1.) * Matrix{}.add(gamma(1 + pol), -1.);
            Matrix r = k;
            if (pol == 0) {
                for (int j = 0; j < 4; ++j) {
                    r.x[j][j] += 2*h / omega;
                }
            }
            for (int s = 0; s < 4; ++s) {
                Matrix zz;
                for (int i = 0; i < modes; ++i) {
                    auto const p = [&](int j) { return result[i][j].projector(spin[s], e); };
                    // A y photon contributes a second factor -i when
                    // combined with an orbital odd in y.
                    double const phase = pol && (i == 2 || i == 5 || i == 8) ? -1. : 1.;
                    auto const current = [&](int j) {
                        Matrix value = j < 5 ? p(j) * k : k * p(j);
                        return Matrix(value.add(p(j + 4 + 4*pol), phase));
                    };
                    Matrix m;
                    Matrix const base = p(0);
                    m.add(contract(base, p(2)) * r, .5 / (e*a));
                    m.add(r * contract(base, p(1)), .5 / (e*b));
                    m.add(contract(current(3), current(4)), -1.);
                    m.add(contract(current(5), current(6)), -1.);
                    if (i == 4 || i == 7) {
                        zz.add(m, -1.);
                    }
                    int const l = i == 0 ? 0 : i < 4 ? 1 : 2;
                    sum[l][s != 0] += (i == 5 || i == 6 || i == 8 ? 2 : 1) * square(m);
                }
                if (lmax == 2) {
                    sum[2][s != 0] += square(zz);
                }
            }
        }
        double const x = beta * beta, factor = x*x*x / 8;
        for (int s = 0; s < 2; ++s) {
            sum[0][s] *= factor;
            sum[1][s] *= factor * x;
            sum[2][s] *= factor * (3*x*x);
        }
        return sum;
    }
};

}    // namespace radiation::angular::pairs::ps::projection
