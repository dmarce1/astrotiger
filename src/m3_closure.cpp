// Frequency-integrated gray Mn law, Monreal & Frank (2008), eqs. 14–15.
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>

#include "gray_closure.hpp"
#include "m3_closure.hpp"

namespace radiation {

ThirdMoment thirdMoment(M3 const& u) {
    return {{u[9], u[10], u[11], u[12], u[13], u[1] - u[9] - u[12], u[14], u[15],
        u[2] - u[10] - u[14], u[3] - u[11] - u[15]}};
}

namespace {

    using Matrix = std::array<M3, 16>;
    using gray::kRoundoff;

    // Symmetric tensors through degree 6. A monomial of degree d is
    // x^(d-y-z) y^y z^z. Each rank uses lexicographic tensor order.
    constexpr int index(int d, int y, int z) {
        return d * (d + 1) * (d + 2) / 6 + (y + z) * (y + z + 1) / 2 + z;
    }

    struct Power {
        int degree, y, z;
    };
    constexpr Power basis[16] = {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {1, 0, 1}, {2, 0, 0}, {2, 1, 0},
        {2, 0, 1}, {2, 2, 0}, {2, 1, 1}, {3, 0, 0}, {3, 1, 0}, {3, 0, 1}, {3, 2, 0}, {3, 1, 1},
        {3, 3, 0}, {3, 2, 1}};

    // H_ij = sum 4 w m_i m_j / (alpha.m)^5. Only the 28 sextic and
    // 21 quintic sums are independent. Obtain lower ranks by tracing.
    struct Gram {
        std::array<double, index(7, 0, 0)> weights{};

        void add(double x, double y, double z, gray::Pair const& p) {
            auto const powers = [](double a) {
                double const b = a * a, c = a * b;
                return std::array<double, 7>{1, a, b, c, b * b, b * c, c * c};
            };
            auto const X = powers(x), Y = powers(y), Z = powers(z);
            for (int k = 0; k <= 6; ++k) {
                double const even = p.hEven * X[6 - k];
                double const odd = k < 6 ? p.hOdd * X[5 - k] : 0;
                for (int j = 0; j <= k; ++j) {
                    double const yz = Y[k - j] * Z[j];
                    weights[index(6, k - j, j)] += even * yz;
                    if (k < 6) {
                        weights[index(5, k - j, j)] += odd * yz;
                    }
                }
            }
        }

        void assemble(Matrix& h) {
            for (int d = 4; d >= 0; --d) {
                for (int y = 0; y <= d; ++y) {
                    for (int z = 0; z <= d - y; ++z) {
                        weights[index(d, y, z)] = weights[index(d + 2, y, z)] +
                            weights[index(d + 2, y + 2, z)] + weights[index(d + 2, y, z + 2)];
                    }
                }
            }
            for (int i = 0; i < 16; ++i) {
                auto const a = basis[i];
                for (int j = 0; j <= i; ++j) {
                    auto const b = basis[j];
                    h[i][j] = weights[index(a.degree + b.degree, a.y + b.y, a.z + b.z)];
                }
            }
        }
    };

    // Exact initial Gram at alpha.m = 1, using the spherical averages
    // <x^6> = 1/7, <x^4 y^2> = 1/35, <x^2 y^2 z^2> = 1/105.
    void initialGram(Matrix& h) {
        Gram gram;
        for (int y = 0; y <= 6; y += 2) {
            for (int z = 0; z <= 6 - y; z += 2) {
                int const degree = std::max({6 - y - z, y, z});
                gram.weights[index(6, y, z)] = 4.0 / (degree == 6 ? 7 : degree == 4 ? 35 : 105);
            }
        }
        gram.assemble(h);
    }

    struct Integral {
        M3 residual;
        Matrix h;
        FourthMoment fourth;
        double objective;

        // Integrate each antipodal pair once. Even and odd multipliers
        // give the two denominators a+b and a-b of the photon law.
        bool evaluate(M3 const& alpha, M3 const& target) {
            Gram gram;
            residual = {};
            auto& r = fourth.r;
            r = {};
            for (int i = gray::n / 2; i < gray::n; ++i) {
                double const z = gray::Rule::nodes[i];
                double const radius = std::sqrt(1 - z * z);
                double const weight = gray::Rule::weights[i] / (4 * gray::n);
                for (auto const& [cosine, sine] : gray::ring) {
                    double const x = radius * cosine, y = radius * sine;
                    double const xx = x * x, xy = x * y, xz = x * z, yy = y * y, yz = y * z;
                    M3 const m{1, x, y, z, xx, xy, xz, yy, yz, xx * x, xx * y, xx * z, yy * x,
                        xy * z, yy * y, yy * z};
                    double const a = std::inner_product(
                        m.begin() + 4, m.begin() + 9, alpha.begin() + 4, alpha[0]);
                    double const b = std::inner_product(m.begin() + 9, m.end(), alpha.begin() + 9,
                        x * alpha[1] + y * alpha[2] + z * alpha[3]);
                    if (!(a > std::abs(b))) {
                        return false;
                    }
                    auto const p = gray::massPair(a, b, weight);
                    gram.add(x, y, z, p);
                    for (int k = 0; k < 16; ++k) {
                        residual[k] += m[k] * (basis[k].degree % 2 ? p.odd : p.even);
                    }
                    // The nine independent fourth moments have at most one z.
                    double const u = p.even * xx, v = p.even * yy;
                    r[0] += u * xx;
                    r[1] += u * xy;
                    r[2] += u * xz;
                    r[3] += u * yy;
                    r[4] += u * yz;
                    r[6] += v * xy;
                    r[7] += v * xz;
                    r[10] += v * yy;
                    r[11] += v * yz;
                }
            }
            // Hessian and negative gradient of alpha.U + sum w/(3 z^3).
            gram.assemble(h);
            objective = 0;
            for (int i = 0; i < 16; ++i) {
                objective += alpha[i] * (target[i] + residual[i] / 3);
                residual[i] -= target[i];
            }
            return true;
        }
    };

    FourthMoment invert(M3 const& target) {
        M3 alpha{1};
        Integral fit;
        fit.objective = 4.0 / 3;
        fit.fourth.r[0] = fit.fourth.r[10] = 1.0 / 5;
        fit.fourth.r[3] = 1.0 / 15;
        double odd = 0;
        for (int i = 0; i < 16; ++i) {
            fit.residual[i] = -target[i];
            if (basis[i].degree % 2) {
                odd = std::max(odd, std::abs(target[i]));
            }
        }
        fit.residual[0] += 1;
        fit.residual[4] += 1.0 / 3;
        fit.residual[7] += 1.0 / 3;
        for (int iteration = 0; iteration < 80; ++iteration) {
            bool done = true;
            for (int i = 0; i < 16; ++i) {
                done &= std::abs(fit.residual[i]) <= 3e-13 * (basis[i].degree % 2 ? odd : 1.0);
            }
            if (done) {
                return fit.fourth;
            }
            if (iteration == 0) {
                initialGram(fit.h);
            }
            M3 step = fit.residual;
            if (!gray::solve(fit.h, step)) {
                break;
            }
            double const descent =
                std::inner_product(step.begin(), step.end(), fit.residual.begin(), 0.0);
            double scale = std::abs(fit.objective);
            for (int i = 0; i < 16; ++i) {
                scale += std::abs(alpha[i] * target[i]);
            }
            double const bound = fit.objective + kRoundoff * scale;
            // A positive multiplier has positive pairing with any nonzero
            // realizable state. A nonpositive dual certifies failure.
            double fraction = 1;
            while (true) {
                M3 trial;
                for (int i = 0; i < 16; ++i) {
                    trial[i] = alpha[i] + fraction * step[i];
                }
                if (fit.evaluate(trial, target) &&
                    fit.objective <= bound - 1e-4 * fraction * descent) {
                    if (!(fit.objective > 0)) {
                        throw std::domain_error("M3 moments outside the discrete cone");
                    }
                    alpha = trial;
                    break;
                }
                fraction *= 0.5;
                if (fraction < 1e-10) {
                    throw std::domain_error("M3 entropy line search failed");
                }
            }
        }
        throw std::domain_error("Unresolved gray M3 state on the angular grid");
    }

    // A rank-one covariance C = a a^T confines n to a chord f + a t,
    // <t> = 0, <t^2> = 1. The sphere gives t^2 = 1 - 2 (f.a)/(a.a) t.
    // Therefore n_i n_j = P_ij + B_ij t, fixing both Q and R uniquely.
    bool beams(M3 const& u, FourthMoment& result, double roundoff) {
        auto const* f = u.data() + 1;
        double const p[3][3] = {
            {u[4], u[5], u[6]}, {u[5], u[7], u[8]}, {u[6], u[8], 1 - u[4] - u[7]}};
        double c[3][3];
        int pivot = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                c[i][j] = p[i][j] - f[i] * f[j];
            }
            if (c[i][i] < -roundoff) {
                throw std::domain_error("Negative M3 angular variance");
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
            throw std::domain_error("Invalid M3 beam covariance");
        }
        double const jj = c[j][j] - a[j] * a[j], kk = c[k][k] - a[k] * a[k];
        double const jk = c[j][k] - a[j] * a[k];
        if (jj < -roundoff || kk < -roundoff || jk * jk > (jj + roundoff) * (kk + roundoff)) {
            throw std::domain_error("Invalid M3 angular covariance");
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
                        throw std::domain_error("Inconsistent M3 beam moments");
                    }
                }
            }
        }
        int index = 0;
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                for (int k = j; k < 3; ++k) {
                    for (int l = k; l < 3; ++l) {
                        result.r[index++] = p[i][j] * p[k][l] + b[i][j] * b[k][l];
                    }
                }
            }
        }
        return true;
    }

}    // namespace

FourthMoment gray::fitM3(M3 const& u, bool interior, double roundoff) {
    if (u == M3{}) {
        return {};
    }
    double const energy = u[0];
    if (!(energy > 0 && std::isfinite(energy))) {
        throw std::domain_error("Invalid M3 energy");
    }
    M3 target{1};
    for (int i = 1; i < 16; ++i) {
        if (!(std::abs(u[i]) - energy <= roundoff * energy)) {
            throw std::domain_error("Invalid M3 moment");
        }
        target[i] = u[i] / energy;
    }
    FourthMoment result;
    if (beams(target, result, roundoff)) {
        if (interior) {
            throw std::domain_error("M3 beam outside the angular grid interior");
        }
    } else {
        double const zz = 1 - target[4] - target[7];
        // A positive fit needs <(z - lo)(z - hi)> > 0 for adjacent
        // latitudes. The tightest chord brackets the mean direction.
        auto const& nodes = gray::Rule::nodes;
        auto const hi = std::upper_bound(nodes.begin(), nodes.end(), target[3]);
        if (hi == nodes.begin() || hi == nodes.end() ||
            !(zz > (*hi + hi[-1]) * target[3] - *hi * hi[-1] && zz < sqr(nodes.back()))) {
            throw UnresolvedAngularPressure("Unresolved M3 pressure on the polar grid");
        }
        // Each azimuth contributes (cos 2phi, sin 2phi) to
        // (Pxx - Pyy, 2Pxy)/(Pxx + Pyy). A positive fit must lie inside
        // their regular n-gon. Only test its edges outside the incircle.
        double const x = std::abs(target[4] - target[7]), y = 2 * std::abs(target[5]);
        double const bound = (1 - 2 * sqr(gray::ring[0][1])) * (target[4] + target[7]);
        if (sqr(x) + sqr(y) >= sqr(bound)) {
            // Reflection symmetry reduces the edge normals to one quadrant.
            double projection = x;
            for (int j = 1; j <= gray::n / 4 && projection < bound; ++j) {
                // The adjacent half-step angles sum to the normal angle 2 pi j / n.
                auto const [a, b] = gray::ring[j - 1];
                auto const [c, d] = gray::ring[j];
                projection = x * (a * c - b * d) + y * (a * d + b * c);
            }
            if (projection >= bound) {
                throw UnresolvedAngularPressure("Unresolved M3 pressure on the azimuthal grid");
            }
        }
        result = invert(target);
    }
    auto& r = result.r;
    for (double& value : r) {
        value *= energy;
    }
    // Complete the symmetric tensor with the six identities R_ijkk = P_ij.
    r[5] = u[4] - r[0] - r[3];
    r[8] = u[5] - r[1] - r[6];
    r[9] = u[6] - r[2] - r[7];
    r[12] = u[7] - r[3] - r[10];
    r[13] = u[8] - r[4] - r[11];
    r[14] = u[0] - u[4] - u[7] - r[5] - r[12];
    return result;
}

FourthMoment closeM3(M3 const& u, double roundoff) {
    return gray::fitM3(u, false, roundoff);
}
}    // namespace radiation
