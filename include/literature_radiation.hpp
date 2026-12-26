// References and initial states for angular and moving-material tests.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>

#include "dg/dg_matrices.hpp"

namespace problems::radtest {

using Angular = std::array<double, 5>;

// Murchikova et al. (2017), eqs. 29-30. Integrate the five axial
// moments of a sphere of unit radius and unit source function. Split
// at the apparent limb, using a quadratic map to resolve grazing rays.
inline Angular sphere(double radius, double opacity) {
    using Rule = dg_detail::Rule<16, Quadrature::gaussLegendre>;
    Angular result{};
    if (radius == 1 && opacity >= 1) {
        // At the material face only mu > 0 contributes. Integrate
        // mu^j exp(-2 kappa mu) by parts to resolve even the opaque limit.
        double const edge = std::exp(-2 * opacity);
        double attenuated = (1 - edge) / (2 * opacity);
        for (int j = 0; j < 5; ++j) {
            result[j] = .5 * (1. / (j + 1) - attenuated);
            attenuated = ((j + 1) * attenuated - edge) / (2 * opacity);
        }
        return result;
    }
    double const rr = radius * radius;
    bool const outside = radius >= 1;
    double const limb = outside ? std::sqrt(1 - 1 / rr) : 0;
    for (int sign = outside ? 1 : -1; sign <= 1; sign += 2) {
        for (int i = 0; i < 16; ++i) {
            double const t = .5 * (1 + double(Rule::nodes[i]));
            double const mu = sign * (limb + (1 - limb) * t * t);
            double const z = radius * mu;
            double const b = std::sqrt(std::max(0., 1 - rr + z * z));
            double const length = outside ? 2 * b : (sign > 0 ? z + b : (1 - rr) / (b - z));
            double w =
                -.5 * double(Rule::weights[i]) * (1 - limb) * t * std::expm1(-opacity * length);
            for (auto& value : result) {
                value += w;
                w *= mu;
            }
        }
    }
    return result;
}

inline Angular shell(double a, double b, double opacity) {
    using Rule = dg_detail::Rule<8, Quadrature::gaussLegendre>;
    Angular result{};
    for (int i = 0; i < 8; ++i) {
        double const r = a + .5 * (b - a) * (1 + double(Rule::nodes[i]));
        auto const moment = sphere(r, opacity);
        double const w = 1.5 * double(Rule::weights[i]) * r * r / (a * a + a * b + b * b);
        for (int k = 0; k < 5; ++k) {
            result[k] += w * moment[k];
        }
    }
    return result;
}

// Radiation pressure tube, Wibking & Krumholz (2022), eqs. 59-60.
// Integrating once gives constant total pressure and (dE/dx)/rho.
struct Tube {
    static constexpr double t0 = 2.75e7;
    double const a, gasConstant;
    double const total = gasConstant * t0 + a * std::pow(t0, 4) / 3;
    double const gradient = -.005 * gasConstant * t0 / (gasConstant + 4 * a * std::pow(t0, 3) / 3);
    double const slope = 4 * a * std::pow(t0, 3) * gradient;

    double density(double e) const {
        return (total - e / 3) / (gasConstant * std::sqrt(std::sqrt(e / a)));
    }
    double advance(double e, double dx) const {
        auto const rhs = [&](double value) { return slope * density(value); };
        int const steps = std::max(1, int(std::ceil(std::abs(dx) / .25)));
        double const h = dx / steps;
        for (int i = 0; i < steps; ++i) {
            double const k1 = rhs(e);
            double const k2 = rhs(e + .5 * h * k1);
            double const k3 = rhs(e + .5 * h * k2);
            double const k4 = rhs(e + h * k3);
            e += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6;
        }
        return e;
    }
};

// Linearize the same absorption and momentum exchange used in the
// evolution, in c = 1 units. Perturbations are proportional to exp(ik(x-zt))
// with unit fractional density, velocity z, gas pressure p and moments u.
// At isotropy the entropy closure discards the next Legendre coefficient.
struct Wave {
    using C = std::complex<double>;
    static constexpr double pressure = .01;
    static constexpr double gamma = 5. / 3;
    static constexpr double k = 2 * std::numbers::pi;
    static constexpr double amplitude = 1e-6;
    double const extinction, energy, ratio;
    C z = std::sqrt(gamma * pressure);
    C p{};
    std::array<C, 4> u{};

    // Eliminate the gas energy and angular equations. The remaining
    // scalar residual is the gas momentum equation.
    C residual(int order, C speed, double e) {
        C const ik(0., k);
        int const n = order + 2;
        std::array<std::array<C, 6>, 5> m{};
        double const b = 4 * e * extinction;
        m[0][0] = (gamma - 1) * b / pressure - ik * speed;
        m[0][1] = -(gamma - 1) * extinction;
        m[0][n] = (gamma - 1) * b - ik * gamma * pressure * speed;
        for (int j = 0; j <= order; ++j) {
            auto& row = m[j + 1];
            row[j + 1] = extinction - ik * ratio * speed;
            if (j < order) {
                row[j + 2] = ik;
            } else if (order == 1) {
                row[1] += ik / 3.;
            } else if (order == 2) {
                row[2] += .6 * ik;
            } else {
                row[3] += (6. / 7) * ik;
                row[1] -= (3. / 35) * ik;
            }
            if (j % 2 == 0) {
                row[0] = -b / ((j + 1) * pressure);
                row[n] = -b / (j + 1);
            } else {
                row[n] = speed * (b / (j + 2));
            }
        }
        for (int j = 0; j < n; ++j) {
            int pivot = j;
            for (int i = j + 1; i < n; ++i) {
                if (std::abs(m[i][j]) > std::abs(m[pivot][j])) {
                    pivot = i;
                }
            }
            std::swap(m[pivot], m[j]);
            if (!(std::abs(m[j][j]) > 1e-16)) {
                throw std::runtime_error("Singular radiation wave system");
            }
            for (int col = j + 1; col <= n; ++col) {
                m[j][col] /= m[j][j];
            }
            for (int i = 0; i < n; ++i) {
                if (i != j) {
                    for (int col = j + 1; col <= n; ++col) {
                        m[i][col] -= m[i][j] * m[j][col];
                    }
                }
            }
        }
        p = m[0][n];
        for (int j = 0; j <= order; ++j) {
            u[j] = m[j + 1][n];
        }
        return ik * (p - speed * speed) + b / 3 * speed - extinction * u[1];
    }

    void solve(int order) {
        // Follow the right-going acoustic branch from zero radiation.
        for (int j = 1; j <= 32; ++j) {
            double const e = energy * j / 32;
            for (int i = 0; i < 30; ++i) {
                C const f = residual(order, z, e);
                if (std::abs(f) < 1e-14) {
                    break;
                }
                C const derivative = (residual(order, z + 1e-6, e) - f) * 1e6;
                if (!(std::abs(derivative) > 1e-14)) {
                    throw std::runtime_error("Degenerate radiation wave root");
                }
                z -= f / derivative;
            }
            if (!(std::abs(residual(order, z, e)) < 1e-11 && z.real() > 0 && z.imag() <= 0)) {
                throw std::runtime_error("Radiation wave dispersion solve failed");
            }
        }
    }
};

}    // namespace problems::radtest
