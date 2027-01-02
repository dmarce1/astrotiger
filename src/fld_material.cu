// Stationary, isotropic specialization of MultigroupExchange<1>::lowSpeed.
// One thread owns a cell, including its common temperature and all bands.
#include <cfloat>
#include <cmath>
#include <cstddef>

#include <cuda_runtime.h>

#include "physical_constants.hpp"
#include "cuda_common.hpp"
#include "fld_material.hpp"
#include "planck.hpp"

namespace fld::gpu {
namespace {

using radiation::PlanckBand;

// Match the fixed-edge Planck integrals in planck.cpp. Direct quadrature
// avoids cancellation in narrow groups (Lewis & McClarren, arXiv:2503.08892,
// section 5.3). The C++17 device code uses the shifted nodes and unscaled
// weights of the same eight-point Gauss-Legendre rule.
constexpr double pi = PhysicalConstants::pi<double>();
constexpr double normalization = 15 / ((pi * pi) * (pi * pi));
constexpr double maxWidth = 1.25;

__device__ PlanckBand narrow(double lower, double width) {
    constexpr double nodes[] = {
        .019855071751231884158, .10166676129318663020, .23723379504183550709, .40828267875217509753,
        .59171732124782490247, .76276620495816449291, .89833323870681336980, .98014492824876811584};
    constexpr double weights[] = {
        .10122853629037625915, .22238103445337447054, .31370664587788728734, .36268378337836198297,
        .36268378337836198297, .31370664587788728734, .22238103445337447054, .10122853629037625915};
    bool const wien = lower > 40;
    double const scale = wien ? exp(-.5 * lower) : 1;
    double energy = 0, slope = 0;
#pragma unroll
    for (int i = 0; i < 8; ++i) {
        double const dx = width * nodes[i];
        double const x = lower + dx;
        double const r = wien ? x * exp(-dx) : x / expm1(x);
        double const density = weights[i] * x * x * r;
        energy += density;
        slope = fma(density, wien ? x : x + r, slope);
    }
    double const weight = (.5 * normalization * width) * scale;
    return {energy * weight * scale, slope * weight * scale};
}

__device__ PlanckBand tail(double x) {
    if (x >= 800) return {};
    if (x < maxWidth) {
        auto const low = x < 1.e-110 ? PlanckBand{} : narrow(0, x);
        return {1 - low.fraction, 4 - low.derivative};
    }
    double const q = exp(-.5 * x);
    double const z = q * q, x2 = x * x, x3 = x * x2;
    double sum = 0;
    for (int n = 1 + static_cast<int>(37 / x); n > 0; --n) {
        double const y = 1. / n;
        double const term = fma(y, fma(6 * y, x + y, 3 * x2), x3);
        sum = fma(z, sum, y * term);
    }
    double const weight = normalization * q;
    return {weight * sum * q, weight * (4 * sum + x2 * x2 / (1 - z)) * q};
}

struct Sweep {
    double edge = 0;
    PlanckBand cached{1, 4};

    __device__ PlanckBand integrate(double lower, double upper, double edgeWidth, double temperature) {
        if (edgeWidth == 0 || upper < 1.e-110 || lower >= 800) return {};
        if (upper - lower <= maxWidth) return narrow(lower, edgeWidth / temperature);
        auto const lo = lower == edge ? cached : tail(lower);
        edge = upper;
        cached = tail(upper);
        return {lo.fraction - cached.fraction, lo.derivative - cached.derivative};
    }
};

// With zero gas velocity and isotropic radiation the elastic scattering
// terms cancel. The backward Euler equations reduce to
// E'_g = (E_g + k_g B_g(T')) / (1 + k_g), k_g = c_hat dt chi_abs,g.
// In the CPU normalization H + sum E_g is conserved. Eliminate each E'_g
// to obtain a monotone scalar equation for the common gas heat H'.
__device__ bool exchange(double *cell, MaterialBand const *bands, std::size_t groups,
    MaterialUnits units, double lightTravel, bool moving) {
    double const initial = cell[groups] / units.gasUnit;
    if (
#ifndef NDEBUG
        !isfinite(initial) ||
#endif
        !(initial > 0)) return false;
    double total = initial;
    for (std::size_t g = 0; g < groups; ++g) {
        double const old = cell[g] / units.radUnit;
        double const k = lightTravel * bands[g].absorption;
#ifndef NDEBUG
        if (!(k >= 0 && isfinite(k))) return false;
#endif
        if (!(old >= 0 && isfinite(old))) return false;
        total += old - old / (1 + k);
    }
    if (!(total > 0 && isfinite(total))) return false;

    double lo = 0, hi = total, heat = fmin(initial, total);
    double const scale = units.aR / units.radUnit;
    for (int it = 0; it < 96; ++it) {
        double const t = units.tempFactor * heat;
        if (
#ifndef NDEBUG
            !isfinite(t) ||
#endif
            !(t > 0)) return false;
        double const blackbody = scale * t * t * t * t;
        if (!isfinite(blackbody)) return false;
        double residual = heat - total, slope = 1;
        // A cold gas can be smaller than a single ulp of a band. Retain
        // the CPU equilibrium safeguard only while every change is tiny.
        bool within = fabs(initial - heat) <= 1.e-10 * heat;
        double tinyChange = 0;
        Sweep sweep;
        double lower = 0;
        for (std::size_t g = 0; g < groups; ++g) {
            auto const band = bands[g];
            double const upper = band.upper / t;
            if (!(upper >= lower)) return false;
            if (band.absorption > 0) {
                double const width = band.upper - (g ? bands[g - 1].upper : 0.);
                auto const integral = sweep.integrate(lower, upper, width, t);
                double const k = lightTravel * band.absorption;
                double const weight = k / (1 + k);
                double const emission = weight * (blackbody * integral.fraction);
                residual += emission;
                slope += weight * blackbody * integral.derivative / heat;
                if (within) {
                    double const old = cell[g] / units.radUnit;
                    double const delta = (old / (1 + k) + emission) - old;
                    within = fabs(delta) <= 8 * DBL_EPSILON * old;
                    tinyChange += delta;
                }
            }
            lower = upper;
        }
        if (!(slope > 0 && isfinite(slope) && isfinite(residual))) return false;
        double const step = residual / slope;
        if (fabs(step) <= 4.e-15 * heat) {
            if (within && fabs(initial - tinyChange - heat) > 1.e-10 * heat) return true;
            // Revisit the final spectrum once to avoid any per-cell array
            // of band weights, derivatives or candidates in device memory.
            Sweep finalBands;
            lower = 0;
            double change = 0;
            for (std::size_t g = 0; g < groups; ++g) {
                auto const band = bands[g];
                double const upper = band.upper / t;
                if (band.absorption > 0) {
                    double const width = band.upper - (g ? bands[g - 1].upper : 0.);
                    double const fraction = finalBands.integrate(lower, upper, width, t).fraction;
                    double const k = lightTravel * band.absorption;
                    double const old = cell[g] / units.radUnit;
                    double const next = old / (1 + k) + k / (1 + k) * (blackbody * fraction);
                    if (
#ifndef NDEBUG
                        !isfinite(next) ||
#endif
                        !(next >= 0)) return false;
                    change += next - old;
                    if (next != old) {
                        cell[g] = next * units.radUnit;
                        if (!isfinite(cell[g])) return false;
                    }
                }
                lower = upper;
            }
            // Update the material with exactly the radiation change. Check
            // even the small difference against the independently solved heat.
            if (!(fabs(initial - change - heat) <= 1.e-10 * heat)) return false;
            // Moving gas uses the converged heat, including when almost
            // the entire initial reservoir was transferred to radiation.
            cell[groups] = moving ? heat : cell[groups] - units.gasUnit * change;
            return cell[groups] > 0 && isfinite(cell[groups]);
        }
        if (residual > 0) hi = heat;
        else lo = heat;
        double const trial = heat - step;
        heat = lo < trial && trial < hi ? trial : lo + .5 * (hi - lo);
    }
    return false;
}

__global__ void exchangeCells(double *values, std::size_t cells, MaterialBand const *bands,
    std::size_t groups, MaterialUnits units, double lightTravel, int *status,
    double const *specificVolume) {
    std::size_t const i = std::size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= cells) return;
    if (specificVolume) units.tempFactor *= specificVolume[i];
    if (!exchange(values + i * (groups + 1), bands, groups, units, lightTravel, specificVolume != nullptr))
        atomicOr(status, 1);
}

}    // namespace

void couple(double *values, std::size_t cells, MaterialBand const *bands, std::size_t groups,
    MaterialUnits units, double lightTravel, int *status, cudaStream_t stream,
    double const *specificVolume) {
    if (!cells) return;
    constexpr unsigned threads = 128;
    auto const blocks = static_cast<unsigned>(1 + (cells - 1) / threads);
    exchangeCells<<<blocks, threads, 0, stream>>>(
        values, cells, bands, groups, units, lightTravel, status, specificVolume);
    astro_cuda::check(cudaGetLastError(), "FLD material exchange launch");
}

}    // namespace fld::gpu
