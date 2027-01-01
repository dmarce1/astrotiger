// Device Coulomb continuum, with the normalization and signed radial
// integrals in ps_radial.hpp and docs/positronium.md (Crater et al. §3.3).
#pragma once

#include <cmath>

#include "physical_constants.hpp"
#include "grrad_cuda_ps.hpp"

namespace grrad::gpu::collisions::ps {

constexpr double alpha = PhysicalConstants::fineStructure<double>();
constexpr double pi = PhysicalConstants::pi<double>();

namespace radial {

// Coulomb F_nu(-a/q, q r) / sqrt(q) for the allowed continuum wave j.
// Factor r^(nu+1) out of the amplitude. Drop the same phase from every
// j before forming the interference term. Shift Stirling's argument to
// Re(z)>=10 without evaluating exp(pi*a/q) or Gamma(z) separately.
struct Continuum {
    double nu, amplitude, phase;

    __device__ Continuum(PsData const &data, int j, double q, double a) : nu(j + data.shifts[j]) {
        constexpr int steps = 10;
        double const x = nu + 1 + steps, z = q*x;
        double const norm = z*z + a*a;
        // h = q / (q*x - i*a). The imaginary part of the denominator
        // stays away from zero, including exactly at the edge.
        double const hr = q*z/norm, hi = q*a/norm;
        double const h2r = hr*hr - hi*hi, h2i = hr*hi + hi*hr;
        double tr = 0, ti = 0;
        constexpr double coefficients[]{-3617./122400, 1./156, -691./360360, 1./1188,
            -1./1680, 1./1260, -1./360, 1./12};
        for (double b : coefficients) {
            double const next = b + (h2r*tr - h2i*ti);
            ti = h2r*ti + h2i*tr;
            tr = next;
        }
        double const real = tr*hr - ti*hi, imaginary = ti*hr + tr*hi;
        double const y = q*x / a;
        double const angle = atan(y);
        double const scaled = y > 0 ? x * (angle / y) : x;
        double logNorm = .5 * ((x-.5) * log(norm) + log(2*pi))
            + (scaled - x) + real;
        phase = (x-.5) * (angle - pi/2) + imaginary - .5 * pi * data.shifts[j];
        if (y > 0) {
            phase -= .5 * x * (log1p(y*y) / y);
        }
        for (int i = 1; i <= steps; ++i) {
            double const u = q*(nu+i);
            logNorm -= .5 * log(u*u + a*a);
            phase -= atan2(-a, u);
        }
        amplitude = exp(logNorm + nu * 0.69314718055994530942 - data.logGamma[j]);
    }
};

struct Seed {
    double prev, now;
};

// Y_s = exp(-is theta) 2F1(nu+1+i a/q, s; c; 1-exp(-2i theta)).
// Expand exp(2Bt) Y_s(theta*t) about t=0 at s=c+d. This seed is
// exactly 1 for d=0. The second value follows from -d/dk of the
// Laplace transform. The recurrence is regular also at q=0.
__device__ inline Seed seed(PsData const &data, double c, double d, double theta, double cosine,
    double aOverRho) {
    double const t2 = theta * theta, s = c+d;
    double const sinc = theta > 0 ? sin(theta) / theta : 1.;
    double const twiceB = 2 * aOverRho / sinc;
    double f[32];
    double power = 1;
    for (int i = 1; i < 32; ++i) {
        power *= t2;
        f[i] = data.cotangent[i] * power;
    }
    double u[64];
    u[0] = 1.;
    double value = 1, slope = 0;
    int small = 0;
    for (int n = 1; n < 64; ++n) {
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
        small = fabs(n*u[n]) < 1.e-19 ? small+1 : 0;
        if (small == 4) {
            break;
        }
    }
    double const decay = exp(-twiceB);
    return {decay * value, decay * fma(sinc/s, slope - twiceB * value, cosine * value)};
}

struct Integral {
    double length, unit, phase;
};

// Integrate u_b(r) times (r or 1) times F_nu / sqrt(q) in closed
// Laplace moments. Folding Gamma(s) into Y_s avoids repeated Gamma calls.
__device__ __noinline__ Integral integrate(PsData const &data, PsData::Level const &b, int j,
    double q, double root) {
    double const a = alpha * (root - .5 / root);
    Continuum const wave(data, j, q, a);
    double const rho = sqrt(b.k*b.k + q*q);
    double const cosine = b.k/rho, z = a/rho;
    double const c = 2*wave.nu + 2, d = data.shifts[b.l] - data.shifts[j];
    double const s = c+d;
    auto [prev, now] = seed(data, c, d, atan2(q, b.k), cosine, z);
    now *= s;
    int const offset = b.l - j + 1;
    double unit = 0, length = 0, power = 1;
    int const last = offset + b.nodes;
    for (int i = 0; i <= last; ++i) {
        if (i >= offset) {
            double const coeff = power * b.laguerre[i-offset];
            unit = fma(coeff, prev, unit);
            length = fma(coeff, now, length);
            if (i == last)
                break;
            power *= 2*cosine;
        }
        double const t = s+i+1;
        double const next = fma((2*t-c)*cosine - 2*z, now, -(t-1)*(d+i+1)*prev);
        prev = now;
        now = next;
    }
    double const scale = b.radialNorm * wave.amplitude * b.gamma[j] / pow(rho, s+offset);
    return {scale*length/rho, scale*unit, wave.phase};
}

struct Dipole {
    double rate, beta;
};

// Fold the energy-dependent current into the radial length operator.
// Cooper-Zare interference needs signed radial integrals, not magnitudes.
__device__ inline Dipole dipole(PsData const &data, PsData::Level const &b, double q, double root) {
    double const w = 2*root, mass = 2 - b.defect;
    double const tau = 4 * alpha * (1 + 2 / (w * mass)) / (w + mass);
    auto const matrix = [&](Integral wave) {
        return b.residue * fma(tau, wave.unit, wave.length);
    };
    int const l = b.l;
    auto const up = integrate(data, b, l+1, q, root);
    double const plus = matrix(up);
    double sum = (l+1)*plus*plus, beta = 2;
    if (l > 0) {
        auto const down = integrate(data, b, l-1, q, root);
        double const minus = matrix(down);
        double const interference = cos(up.phase - down.phase);
        double const numerator = (l+2)*sum + l*minus*((l-1)*minus - 6*(l+1)*plus*interference);
        sum += l*minus*minus;
        beta = fmin(2., fmax(-1., numerator / ((2*l+1)*sum)));
    }
    double const photon = (q*q + b.k*b.k)/root;
    double const rate = (2/alpha)*photon*photon*photon*sum;
    return {rate, beta};
}

} // namespace radial
} // namespace grrad::gpu::collisions::ps
