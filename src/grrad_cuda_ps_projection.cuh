// Finite-relative-momentum tree projection for e+ e- <-> Ps + gamma.
// Conventions, normalization and matching are given in docs/positronium.md.
#pragma once

#include <cmath>

#include "grrad_cuda_kinetics.hpp"
#include "grrad_cuda_ps.hpp"
#include "grrad_cuda_ps_density.cuh"

namespace grrad::gpu::collisions::ps::projection {

// Strip one common phase from y polarization and from the y spin state.
// Then all Dirac matrices are real. The metric in this basis is (+,-,+,-).
using Block = double[4];
static __device__ __constant__ Block const spin[4] = {
    {1, 0, 0, 1}, {0, 1, 1, 0}, {0, 1, -1, 0}, {1, 0, 0, -1}};

struct Matrix {
    double x[4][4]{};
    __device__ Matrix &add(Matrix const &b, double scale) {
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                x[i][j] += scale * b.x[i][j];
            }
        }
        return *this;
    }
    __device__ Matrix operator*(Matrix const &b) const {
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

__device__ inline Matrix gammaMatrix(int d) {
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
__device__ inline Matrix contract(Matrix const &a, Matrix const &b) {
    Matrix sum;
    for (int d = 0; d < 4; ++d) {
        auto const &s = spin[d];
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
        sum.add(gammaMatrix(d), metric * trace);
    }
    return sum;
}

// At the subthreshold bound-state pole p = z n, z² = t < 0. Carry
// F(z) = constant + z*odd + z²*remainder without truncating either
// denominator. This divided difference avoids a 1/|t| cancellation
// in the traceless D projection and also admits t = 0 as a check.
struct Pole {
    double constant, odd, remainder;
    __device__ double even(double t) const {
        return fma(t, remainder, constant);
    }
    __device__ static Pole inverse(double a, double b, double t) {
        double const odd = -b / (a*a - t*b*b);
        return {1/a, odd, -b*odd/a};
    }
    __device__ Pole times(Pole b, double t) const {
        return {constant * b.constant, odd * b.even(t) + even(t) * b.odd,
            remainder * b.even(t) + constant * b.remainder + odd * b.odd};
    }
    __device__ Pole momentum(double n, double t) const {
        return {0., n * even(t), n * odd};
    }
};

// Integrate propagators times the ten monomials in the exact spin
// projector once for all spin states and both photon polarizations.
struct Tensor {
    double one{}, first[3]{}, second[6]{};

    __device__ void accumulate(double const *n, double weight, double a, double b, double c) {
        one += weight * a;
        int k = 0;
        for (int i = 0; i < 3; ++i) {
            first[i] += weight * b * n[i];
            for (int j = i; j < 3; ++j) {
                second[k++] += weight * c * n[i] * n[j];
            }
        }
    }

    __device__ Matrix projector(Block const &s, double e) const {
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

struct Reaction {
    double q, mu, e, t, r2, beta, a, b, h, omega, w1, w2, z1, z2;

    __device__ Reaction(double momentum, double cosine, double kappa2)
      : q(momentum), mu(cosine), e(sqrt(1 - kappa2)), t(-kappa2), r2(1 + q*q)
      , beta(q / sqrt(r2)), a(1 - beta*mu), b(1 + beta*mu)
      , h(q * sqrt((1 - mu) * (1 + mu))), omega((q*q - t) / e)
      , w1(.5 * omega * b), w2(.5 * omega * a)
      , z1(w1 + e*beta*mu), z2(w2 - e*beta*mu) {}

    __device__ void sample(Tensor *result, int mode, double const *n) const {
        double const x = n[0], y = n[1], z = n[2];
        auto const d1 = Pole::inverse(2 * (t + e*w1), -2 * (h*x + z1*z), t);
        auto const d2 = Pole::inverse(2 * (t + e*w2), 2 * (-h*x + z2*z), t);
        auto const minus = Pole::inverse(2*e, -2*z, t);
        auto const plus = Pole::inverse(2*e, 2*z, t);
        Pole const annihilation{.25 / r2, 0., 0.};
        Pole terms[15]{{.25 / (e*e), 0., 0.}, d1, d2,
            minus.times(annihilation, t), minus.times(d2, t),
            plus.times(annihilation, t), plus.times(d1, t)};
        for (int i = 3; i < 7; ++i) {
            terms[i + 4] = terms[i].momentum(2*x / omega, t);
            terms[i + 8] = terms[i].momentum(2*y / omega, t);
        }
        double const harmonic[]{1., 3*x, 3*y, 3*z, 15*x*x - 5, 15*x*y,
            15*x*z, 15*y*y - 5, 15*y*z};
        double const weight = n[3] * harmonic[mode];
        for (int j = 0; j < 15; ++j) {
            auto const f = terms[j];
            double const even = f.even(t);
            if (mode == 0) {
                result[j].accumulate(n, weight, even, t*f.odd, t*even);
            } else if (mode < 4) {
                result[j].accumulate(n, weight, f.odd, even, t*f.odd);
            } else {
                result[j].accumulate(n, weight, f.remainder, f.odd, even);
            }
        }
    }

    __device__ double square(Matrix const &m) const {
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

    // Form only the requested orbital. One tensor at a time suffices,
    // retaining just xx + yy to complete the traceless D contribution.
    __device__ void project(PsData const &data, int l, double *sum) const {
        Matrix zz[2][4];
        for (int i = l*l; i < (l+1)*(l+1); ++i) {
            Tensor result[15]{};
            for (int j = 0; j < 32; ++j) {
                sample(result, i, data.directions[j]);
            }
            bool const odd = i == 2 || i == 5 || i == 8;
            for (int j = 0; j < 15; ++j) {
                auto &m = result[j];
                if (odd != (j >= 11)) {
                    m.one = m.first[0] = m.first[2] = 0;
                    m.second[0] = m.second[2] = m.second[3] = m.second[5] = 0;
                } else {
                    m.first[1] = m.second[1] = m.second[4] = 0;
                }
            }
            for (int pol = 0; pol < 2; ++pol) {
                Matrix const k = gammaMatrix(0).add(gammaMatrix(3), -1.) * Matrix{}.add(gammaMatrix(1 + pol), -1.);
                Matrix r = k;
                if (pol == 0) {
                    for (int j = 0; j < 4; ++j) {
                        r.x[j][j] += 2*h / omega;
                    }
                }
                for (int s = 0; s < 4; ++s) {
                    auto const p = [&](int j) { return result[j].projector(spin[s], e); };
                    // A y photon contributes a second factor -i when
                    // combined with an orbital odd in y.
                    double const phase = pol && odd ? -1. : 1.;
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
                        zz[pol][s].add(m, -1.);
                    }
                    sum[s != 0] += (i == 5 || i == 6 || i == 8 ? 2 : 1) * square(m);
                    if (i == 8) {
                        sum[s != 0] += square(zz[pol][s]);
                    }
                }
            }
        }
        double const x = beta * beta, factor = x*x*x / 8;
        double const scale = l == 0 ? factor : l == 1 ? factor*x : factor*(3*x*x);
        sum[0] *= scale;
        sum[1] *= scale;
    }
};

// One block per logarithmic momentum and level, one lane per angle.
// Share the finite-mass correction between capture and dissociation.
__global__ void build(Table const *table, PsData *data) {
    int const level = blockIdx.y, point = blockIdx.x, node = threadIdx.x;
    auto const &bound = data->levels[level];
    int const l = bound.l;
    double const q = exp2(double(point) / 6) / 32;
    double const k2 = bound.k * bound.k, root = sqrt(1 + q*q);
    double const phase = (1 + k2 / (q*q)) * (2 / data->mass[2 * level]);
    double const u = .5 * (1 + table->gauss12[node].x);
    double const mu = fmin(1., tanh(asinh(q)*u) * root/q);
    double const t = (1-mu)*(1+mu);
    Reaction const reaction(q, mu, k2);
    double sum[2]{};
    reaction.project(*data, l, sum);
    double const jac = reaction.a * reaction.b;
    __shared__ double old[2][12], value[2][12];
    for (int s = 0; s < 2; ++s) {
        old[s][node] = l == 0 ? jac * AngularDensity(q, root, s)(t) :
            OrbitalDensity(q, root, s, l)(t);
        value[s][node] = jac * sum[s] * phase;
        data->projection[2 * level + s][point].angular[node] = value[s][node] / old[s][node];
    }
    __syncthreads();
    if (node < 2) {
        double leading = 0, projected = 0;
        for (int j = 0; j < 12; ++j) {
            double const w = .5 * table->gauss12[j].w;
            leading += w * old[node][j];
            projected += w * value[node][j];
        }
        data->projection[2 * level + node][point].total = projected / leading;
    }
}

} // namespace grrad::gpu::collisions::ps::projection
