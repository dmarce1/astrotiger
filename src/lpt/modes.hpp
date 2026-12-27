/*
 CosmicTiger - A cosmological N-Body code
 Copyright (C) 2026 Dominic C. Marcello

 Distributed under the Boost Software License, Version 1.0.
 See LICENSE_1_0.txt or https://www.boost.org/LICENSE_1_0.txt.
 */
#pragma once

#include <cmath>
#include <complex>
#include <cstdint>
#include <numbers>

namespace dark_matter::lpt {

// A counter-based stream gives each full Fourier mode independent draws. Only
// the kz=0 conjugate pair shares a key. Nyquist modes are discarded so arbitrary
// lattice shifts and odd derivatives remain Hermitian on the real FFT grid.
inline std::uint64_t mixModeBits(std::uint64_t value) {
    value += UINT64_C(0x9e3779b97f4a7c15);
    value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
    return value ^ (value >> 31);
}

/// Identify the self-conjugate Nyquist index of an even-sized Fourier axis.
inline bool isNyquist(std::int64_t index, std::int64_t size) {
    return size % 2 == 0 && index == size / 2;
}

/// Generate a deterministic complex Gaussian mode with Hermitian symmetry; suppress the
/// zero and Nyquist modes.
inline std::complex<double> gaussianMode(std::int64_t x, std::int64_t y, std::int64_t z, std::int64_t size,
    std::uint64_t seed) {
    if ((x == 0 && y == 0 && z == 0) || isNyquist(x, size) || isNyquist(y, size) ||
        isNyquist(z, size)) {
        return {};
    }
    bool conjugate = false;
    if (z == 0) {
        std::int64_t const partnerX = (size - x) % size;
        std::int64_t const partnerY = (size - y) % size;
        if (partnerX < x || (partnerX == x && partnerY < y)) {
            x = partnerX;
            y = partnerY;
            conjugate = true;
        }
    }
    std::uint64_t const key =
        (std::uint64_t(x) * std::uint64_t(size) + std::uint64_t(y)) * std::uint64_t(size) + std::uint64_t(z);
    auto const uniform = [](std::uint64_t bits) { return (double(bits >> 12) + 0.5) * 0x1p-52; };
    // Keep the exact CosmicTiger default stream. Hash other seeds first so
    // neighboring seeds do not replay a shifted copy of the same modes.
    std::uint64_t const stream = seed == 42 ? 42 : mixModeBits(seed);
    double const radius = std::sqrt(-std::log(uniform(mixModeBits(2 * key + stream))));
    double const phase = 2.0 * std::numbers::pi * uniform(mixModeBits(2 * key + stream + 1));
    std::complex<double> const result(radius * std::cos(phase), radius * std::sin(phase));
    return conjugate ? std::conj(result) : result;
}

}    // namespace dark_matter::lpt
