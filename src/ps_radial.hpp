// Regular equal-mass vector Coulomb eigenfunctions and continuum overlaps.
// See docs/positronium.md for the current, normalization and Laplace transform.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <stdexcept>

#include "physical_constants.hpp"
#include "positronium_levels.hpp"

namespace radiation::angular::pairs::ps::radial {

inline constexpr double pi = std::numbers::pi;

// Divided difference of the energy-dependent vector potential, with
// the diagonal limit used in the bound-state normalization.
inline double current(double w, double m) {
    return 4 * alpha * (1 + 2 / (w * m)) / (w + m);
}

struct Bound {
    int l, nodes;
    double lambda, k, mass, norm, residue;
    std::array<double, 3> laguerre{};

    explicit Bound(Level level)
      : l(multiplicity(level) / 2), nodes(principal(level) - l - 1),
        lambda(l + shift(l)), k(spectrum(level).kappa), mass(2 - spectrum(level).defect) {
        double const n = spectrum(level).effectiveN;
        double const c = 2 * lambda + 2;
        double const g = std::tgamma(nodes + c) / std::tgamma(nodes + 1.);
        norm = std::sqrt(k / (n * g));
        residue = 1 / std::sqrt(1 + current(mass, mass) * k / n);
        laguerre[0] = g / std::tgamma(c);
        for (int i = 1; i <= nodes; ++i) {
            laguerre[i] = -laguerre[i-1] * (nodes-i+1) / (i * (c+i-1));
        }
    }

    // Reduced radial function u=rR, including the pole residue.
    double operator()(double radius) const {
        double const x = 2 * k * radius;
        double const p = std::fma(x, std::fma(x, laguerre[2], laguerre[1]), laguerre[0]);
        return residue * norm * std::pow(x, lambda + 1) * std::exp(-.5*x) * p;
    }
};

inline Bound const& bound(Level level) {
    static std::array const levels{Bound(Level::ground), Bound(Level::twoS), Bound(Level::twoP),
        Bound(Level::threeS), Bound(Level::threeP), Bound(Level::threeD)};
    return levels[static_cast<std::size_t>(level)];
}

// Bound-bound radial E1 integral with the same spectral current as in
// ionization. Integrate the product of the two finite polynomials exactly.
inline double transition(Bound const& a, Bound const& b) {
    double const width = a.k + b.k;
    double const x = 2*a.k/width, y = 2*b.k/width;
    double const c = a.lambda + b.lambda + 3;
    double const tau = width * current(a.mass, b.mass);
    double result = 0, power = std::tgamma(c);
    for (int i = 0; i <= a.nodes; ++i) {
        double p = power;
        for (int j = 0; j <= b.nodes; ++j) {
            result = std::fma(a.laguerre[i]*b.laguerre[j], p*(c+i+j+tau), result);
            p *= y*(c+i+j);
        }
        power *= x*(c+i);
    }
    return a.norm*b.norm*a.residue*b.residue * std::pow(x, a.lambda+1) *
        std::pow(y, b.lambda+1) * result / (width*width);
}

inline double decay(Level from, Level to) {
    auto const& a = bound(from);
    auto const& b = bound(to);
    double const gap = spectrum(to).defect - spectrum(from).defect;
    double const photon = gap * (1 - gap / (2*a.mass));
    double const radial = transition(a, b);
    // m_e c^2 / hbar in inverse seconds, SI definitions and CODATA 2022.
    constexpr double frequency = PhysicalConstants::electronComptonFrequency<double>();
    return (4*alpha/3) * frequency * photon*photon*photon * radial*radial *
        std::max(a.l, b.l) / (2*a.l+1);
}

inline double cascade(Level from, Level to) {
    static auto const rates = [] {
        std::array<std::array<double, 3>, 6> result{};
        auto const link = [&](Level upper, Level lower) {
            result[static_cast<int>(upper)][static_cast<int>(lower)] = decay(upper, lower);
        };
        link(Level::twoP, Level::ground);
        link(Level::threeS, Level::twoP);
        link(Level::threeP, Level::ground);
        link(Level::threeP, Level::twoS);
        link(Level::threeD, Level::twoP);
        return result;
    }();
    return rates.at(static_cast<int>(from)).at(static_cast<int>(to));
}

// Coulomb F_nu(-a/q, q r) / sqrt(q) for the allowed continuum wave j.
// Factor r^(nu+1) out of the amplitude. Drop the same phase from every
// j before forming the interference term. Shift Stirling's argument to
// Re(z)>=10 without evaluating exp(pi*a/q) or Gamma(z) separately.
struct Continuum {
    double nu, amplitude, phase;

    Continuum(int j, double q, double a) : nu(j + shift(j)) {
        using Complex = std::complex<double>;
        constexpr int steps = 10;
        double const x = nu + 1 + steps;
        Complex const z(q*x, -a);
        Complex const h = q / z, h2 = h*h;
        Complex tail(0.);
        for (double b : {-3617./122400, 1./156, -691./360360, 1./1188,
                 -1./1680, 1./1260, -1./360, 1./12}) {
            tail = b + h2 * tail;
        }
        tail *= h;
        double const y = q*x / a;
        double const angle = std::atan(y);
        double const scaled = y > 0 ? x * (angle / y) : x;
        double logNorm = .5 * ((x-.5) * std::log(std::norm(z)) + std::log(2*pi))
            + (scaled - x) + tail.real();
        phase = (x-.5) * (angle - pi/2) + tail.imag() - .5 * pi * shift(j);
        if (y > 0) {
            phase -= .5 * x * (std::log1p(y*y) / y);
        }
        for (int i = 1; i <= steps; ++i) {
            Complex const p(q*(nu+i), -a);
            logNorm -= .5 * std::log(std::norm(p));
            phase -= std::arg(p);
        }
        amplitude = std::exp(logNorm + nu * std::numbers::ln2 - std::lgamma(2*nu+2));
    }
};

// Coefficients of x cot x. Scaling by theta^(2j) gives a series with
// ratio <=1/4 for every real physical momentum, including the threshold.
inline constexpr auto cotangent = [] {
    std::array<double, 32> f{1.};
    for (int j = 1; j < int(f.size()); ++j) {
        double sum = j == 1 ? 1. : 0.;
        for (int i = 1; i < j; ++i) {
            sum += f[i] * f[j-i];
        }
        f[j] = -sum / (2*j+1);
    }
    return f;
}();

// Y_s = exp(-is theta) 2F1(nu+1+i a/q, s; c; 1-exp(-2i theta)).
// Expand exp(2Bt) Y_s(theta*t) about t=0 at s=c+d. This seed is
// exactly 1 for d=0. The second value follows from -d/dk of the
// Laplace transform. The recurrence is regular also at q=0.
inline std::array<double, 2> seed(double c, double d, double theta, double cosine, double aOverRho) {
    double const t2 = theta * theta, s = c+d;
    double const sinc = theta > 0 ? std::sin(theta) / theta : 1.;
    double const twiceB = 2 * aOverRho / sinc;
    std::array<double, cotangent.size()> f{};
    double power = 1;
    for (std::size_t i = 1; i < f.size(); ++i) {
        power *= t2;
        f[i] = cotangent[i] * power;
    }
    std::array<double, 2*cotangent.size()> u{1.};
    double value = 1, slope = 0;
    int small = 0;
    for (int n = 1; n < int(u.size()); ++n) {
        double p = twiceB * (n - 1 - d) * u[n-1];
        if (n > 1) {
            p -= d * s * t2 * u[n-2];
        }
        for (int j = 1; 2*j < n; ++j) {
            int const m = n - 2*j;
            p -= f[j] * (c*m*u[m] + twiceB*d*u[m-1]);
        }
        u[n] = p / (n * (n+c-1));
        slope += n * u[n];
        value += u[n];
        small = std::abs(n*u[n]) < 1.e-19 ? small+1 : 0;
        if (small == 4) {
            break;
        }
    }
    double const decay = std::exp(-twiceB);
    return {decay * value, decay * std::fma(sinc/s, slope - twiceB * value, cosine * value)};
}

struct Integral {
    double length, unit, phase;
};

// Integrate u_b(r) times (r or 1) times F_nu / sqrt(q) in closed
// Laplace moments. Folding Gamma(s) into Y_s avoids repeated Gamma calls.
inline Integral integrate(Bound const& b, int j, double q, double root) {
    double const a = alpha * (root - .5 / root);
    Continuum const wave(j, q, a);
    double const rho = std::sqrt(b.k*b.k + q*q);
    double const cosine = b.k/rho, z = a/rho;
    double const c = 2*wave.nu + 2, d = shift(b.l) - shift(j);
    double const s = c+d;
    auto [prev, now] = seed(c, d, std::atan2(q, b.k), cosine, z);
    now *= s;
    int const offset = b.l - j + 1;
    double unit = 0, length = 0, power = 1;
    int const last = offset + b.nodes;
    for (int i = 0; i <= last; ++i) {
        if (i >= offset) {
            double const coeff = power * b.laguerre[i-offset];
            unit = std::fma(coeff, prev, unit);
            length = std::fma(coeff, now, length);
            if (i == last)
                break;
            power *= 2*cosine;
        }
        double const t = s+i+1;
        double const next = std::fma((2*t-c)*cosine - 2*z, now, -(t-1)*(d+i+1)*prev);
        prev = now;
        now = next;
    }
    double const scale = b.norm * std::pow(2*b.k, b.lambda+1) * wave.amplitude *
        std::tgamma(s) / std::pow(rho, s+offset);
    return {scale*length/rho, scale*unit, wave.phase};
}

struct Dipole {
    double rate, beta;
};

// Fold the energy-dependent current into the radial length operator.
// Cooper-Zare interference needs signed radial integrals, not magnitudes.
inline Dipole dipole(Level level, double q, double root) {
    auto const& b = bound(level);
    double const tau = current(2*root, b.mass);
    auto const matrix = [&](Integral wave) {
        return b.residue * std::fma(tau, wave.unit, wave.length);
    };
    int const l = b.l;
    auto const up = integrate(b, l+1, q, root);
    double const plus = matrix(up);
    double sum = (l+1)*plus*plus, beta = 2;
    if (l > 0) {
        auto const down = integrate(b, l-1, q, root);
        double const minus = matrix(down);
        double const interference = std::cos(up.phase - down.phase);
        double const numerator = (l+2)*sum + l*minus*((l-1)*minus - 6*(l+1)*plus*interference);
        sum += l*minus*minus;
        beta = std::clamp(numerator / ((2*l+1)*sum), -1., 2.);
    }
    double const photon = (q*q + b.k*b.k)/root;
    double const rate = (2/alpha)*photon*photon*photon*sum;
    if (
#ifndef NDEBUG
        !std::isfinite(rate) || !std::isfinite(beta) ||
#endif
        !(rate > 0)) {
        throw std::domain_error("Invalid relativistic dipole integral");
    }
    return {rate, beta};
}

}    // namespace radiation::angular::pairs::ps::radial
