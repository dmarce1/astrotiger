// Includes single-mode and linear-power checks adapted from CosmicTiger.
// Copyright (C) 2026 Dominic C. Marcello. Distributed under BSL-1.0.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "lattice.hpp"
#include "lpt.hpp"
#include "modes.hpp"
#include "spectrum.hpp"

namespace {
    using namespace dark_matter;
    using namespace dark_matter::lpt;
    constexpr double pi = std::numbers::pi;

    TEST(Lpt, SignedMatterAndContinuity) {
        EXPECT_NEAR(matterTransfer(2., -1., 0.2), 1.4, 1.e-15);
        EXPECT_DOUBLE_EQ(matterDerivative(-4., 0., 3., 0.2), 2.);
        EXPECT_NEAR(matterDerivative(-4., 0.5, 3., 0.2), 1.7, 1.e-15);
        // Cubics in ln k, including opposite signs and both boundary stencils.
        Spectrum const profile{0., 1., {{-8., 2.}, {-1., 1.}, {0., 0.}, {1., -1.}, {8., -2.}}};
        for (double x : {0., 0.5, 1.8, 3.5, 4.}) {
            auto const sample = profile(std::exp(x));
            EXPECT_NEAR(sample.density, std::pow(x - 2., 3), 1.e-14);
            EXPECT_NEAR(sample.derivative, 2. - x, 1.e-14);
        }
        EXPECT_THROW(profile(0.5), std::out_of_range);
    }

    TEST(Lpt, TopHatAcrossSeriesBoundary) {
        // The first omitted term at the switch is below 6e-22.
        for (double x : {std::nextafter(0.05, 0.), 0.05, std::nextafter(0.05, 1.)}) {
            double const s = x * x;
            double const reference = 1. - s / 10. + s * s / 280. - s * s * s / 15120. +
                s * s * s * s / 1330560.;
            EXPECT_NEAR(topHatWindow(x), reference, 3.e-13);
            EXPECT_EQ(topHatWindow(-x), topHatWindow(x));
        }
    }

    TEST(Lpt, TopHatVariance) {
        EXPECT_EQ(topHatWindow(0.), 1.);
        EXPECT_NEAR(topHatWindow(1.e-7), 1. - 1.e-15, 1.e-15);
        // P = k^-2 has an analytic variance of 3/(10 pi R).
        double const radius = 8. / 0.7;
        double const variance = sigmaSquared(std::log(1.e-8), std::log(1000.), radius,
            [](double logK) { return std::exp(-2. * logK); });
        EXPECT_NEAR(variance * (10. * pi * radius / 3.), 1., 2.e-6);
    }

    TEST(Lpt, HermitianGaussianStream) {
        for (int n : {15, 16}) {
            EXPECT_EQ(gaussianMode(0, 0, 0, n, 42), Complex{});
            for (int i = 0; i < n; ++i) {
                auto const value = gaussianMode(i, 3, 0, n, 42);
                EXPECT_EQ(value, std::conj(gaussianMode((n - i) % n, n - 3, 0, n, 42)));
                if (n == 16) {
                    EXPECT_EQ(gaussianMode(8, i, 2, n, 42), Complex{});
                    EXPECT_EQ(gaussianMode(i, 8, 2, n, 42), Complex{});
                    EXPECT_EQ(gaussianMode(i, 2, 8, n, 42), Complex{});
                }
            }
            auto const mode = gaussianMode(3, 1, 3, n, 42);
            EXPECT_EQ(mode, gaussianMode(3, 1, 3, n, 42));
            EXPECT_NE(mode, gaussianMode(3, 1, 3, n, 43));
            EXPECT_NE(mode, gaussianMode(3, 1, 2, n, 44));
        }
        EXPECT_NE(gaussianMode(7, 7, 7, 15, 42), Complex{});
    }

    TEST(Lpt, SameSeedMatchesSharedWavevectors) {
        auto const check = [](int coarse, int fine, int seed) {
            int const limit = (coarse - 1) / 2;
            for (int x = -limit; x <= limit; ++x) {
                for (int y = -limit; y <= limit; ++y) {
                    for (int z = 0; z <= limit; ++z) {
                        auto const draw = [=](int n) {
                            return gaussianMode((x + n) % n, (y + n) % n, z, n, seed);
                        };
                        ASSERT_EQ(draw(coarse), draw(fine)) << "k = (" << x << ", " << y << ", " << z << ")";
                    }
                }
            }
        };
        check(64, 128, 42);
        check(15, 22, 43);
        // Only the zero plane stores both members of a conjugate pair.
        EXPECT_NE(gaussianMode(63, 0, 1, 64, 42), gaussianMode(1, 0, 1, 64, 42));
        EXPECT_NE(gaussianMode(0, 32, 1, 128, 42), Complex{});
    }

    TEST(Lpt, ZeroSigmaMassAndRowOrder) {
        cosmology::LptParameters params;
        params.sigma8 = 0.;
        params.background.nEff = 0.;
        double const a = 0.02;
        auto const scale = params.background.expansion(a);
        cosmology::BoltzmannBackground const history(params.background);
        EXPECT_DOUBLE_EQ(scale.omegaRadiation, history.omegaPhoton());
        EXPECT_EQ(history.omegaNeutrino(), 0.);
        EXPECT_NEAR(scale.state(1.).adot, scale.hubbleConstant, 1.e-18);
        double const expected = scale.omegaMatter * 3. * std::pow(scale.hubbleConstant, 2) *
            (10. * 10. * 10.) / (8. * pi * 2.);
        for (bool packed : {false, true}) {
            params.closePack = packed;
            int const phases = packed ? 2 : 1;
            auto const particles = generate2Lpt(params, a, 10., phases * 125, 2.);
            auto const block = generate2LptBlock(params, a, 10., phases * 125, 2.);
            ASSERT_EQ(block.size(), particles.size());
            EXPECT_EQ(block.bytes(), sizeof(double) * (1 + 6 * particles.size()));
            ASSERT_EQ(particles.size(), std::size_t(phases * 125));
            for (int i = 0; i < int(particles.size()); ++i) {
                auto const& p = particles[i];
                auto const packedRow = block[i];
                EXPECT_EQ(std::memcmp(&p, &packedRow, sizeof(Particle)), 0);
                int const cell = i / phases;
                double const s = packed ? 0.5 + i % phases : 0.;
                EXPECT_EQ(p.position, (Vector{2. * (cell / 25) + s, 2. * (cell / 5 % 5) + s,
                    2. * (cell % 5) + s}));
                EXPECT_EQ(p.momentum, Vector{});
                EXPECT_NEAR(p.mass * particles.size(), expected, 1.e-14 * expected);
            }
        }
    }

    TEST(Lpt, InvalidInput) {
        cosmology::LptParameters params;
        auto const generate = [&](std::size_t count) { return generate2Lpt(params, 0.02, 100., count, 1.); };
        EXPECT_THROW(generate(8), std::invalid_argument);
        EXPECT_THROW(generate(63), std::invalid_argument);
        params.closePack = true;
        EXPECT_THROW(generate(55), std::invalid_argument);
        params.sigma8 = -1.;
        EXPECT_THROW(generate(128), std::invalid_argument);
        params.sigma8 = std::numeric_limits<double>::infinity();
        EXPECT_THROW(generate(128), std::invalid_argument);
        params.sigma8 = 0.;
        params.background.omegaC = -0.3;
        EXPECT_THROW(generate(128), std::invalid_argument);
    }

    template <class Rows>
    void checkNestedLattice() {
        Grid const grid{3, 0, 3, nullptr};
        auto const zero = [](std::span<Complex> modes, bool) {
            std::fill(modes.begin(), modes.end(), Complex{});
        };
        int calls = 0;
        auto const outer = lattice<Rows>(grid, 3., false, 1., 1., 2.,
            [&](std::span<Complex> modes, bool derivative) {
                // Planning another transform of the same row type must not
                // attempt to reacquire a lock held by the outer lattice.
                auto const inner = lattice<Rows>(grid, 3., false, 1., 1., 2., zero);
                ASSERT_EQ(inner.size(), 27u);
                EXPECT_EQ(inner[26].position, (Vector{2., 2., 2.}));
                EXPECT_EQ(inner[26].momentum, Vector{});
                zero(modes, derivative);
                ++calls;
            });
        EXPECT_EQ(calls, 2);
        ASSERT_EQ(outer.size(), 27u);
        EXPECT_EQ(outer[26].position, (Vector{2., 2., 2.}));
        EXPECT_EQ(outer[26].momentum, Vector{});
    }

    TEST(Lpt, LocalFillCanBuildAnotherLattice) {
        checkNestedLattice<std::vector<Particle>>();
        checkNestedLattice<ParticleBlock>();
    }

    TEST(Lpt, SingleObliqueWaveHasZeroQuadraticDisplacement) {
        // A rank-one Hessian exercises xy, xz and yz cancellation in real space.
        constexpr int n = 9;
        constexpr double amplitude = 0.3;
        constexpr double length = 2. * pi;
        auto const particles = lattice(n, length, false, 1., 0.5, 2.,
            [](std::span<Complex> modes, bool derivative) {
                std::fill(modes.begin(), modes.end(), Complex{});
                modes[(n + n - 2) * (n / 2 + 1) + 3] = 0.5 * amplitude * (derivative ? 0.75 : 1.);
            });
        Vector const wave{1., -2., 3.};
        for (int i = 0; i < n * n * n; ++i) {
            int const x = i / (n * n), y = i / n % n, z = i % n;
            double const angle = length * (x - 2 * y + 3 * z) / n;
            Vector const q{length * x / n, length * y / n, length * z / n};
            for (int d = 0; d < 3; ++d) {
                double const psi = -amplitude * wave[d] * std::sin(angle) / 14.;
                EXPECT_NEAR(std::remainder(particles[i].position[d] - q[d] - psi, length), 0., 1.e-14);
                EXPECT_NEAR(particles[i].momentum[d], 0.5 * 0.75 * psi, 1.e-15);
            }
        }
    }

    TEST(Lpt, TwoWavesGiveMixedDisplacementAndCanonicalMomentum) {
        constexpr double length = 17.;
        constexpr double k = 2. * pi / length, l = 2. * k;
        constexpr double a = 0.27, b = -0.32, fx = 0.61, fy = 0.93;
        constexpr double a2H = 0.031, f2 = 1.87;
        for (int n : {11, 12}) {
            for (bool packed : {false, true}) {
                auto const fill = [=](std::span<Complex> modes, bool derivative) {
                    std::fill(modes.begin(), modes.end(), Complex{});
                    int const stride = n / 2 + 1;
                    for (int x : {1, n - 1})
                        modes[x * n * stride] = 0.5 * a * (derivative ? fx : 1.);
                    for (int y : {2, n - 2})
                        modes[y * stride] = 0.5 * b * (derivative ? fy : 1.);
                };
                auto const particles = lattice(n, length, packed, 1., a2H, f2, fill);
                auto const block = lattice<ParticleBlock>({n, 0, n, nullptr},
                    length, packed, 1., a2H, f2, fill);
                ASSERT_EQ(block.size(), particles.size());
                int const phases = packed ? 2 : 1;
                for (int i = 0; i < int(particles.size()); ++i) {
                    auto const row = block[i];
                    ASSERT_EQ(std::memcmp(&particles[i], &row, sizeof(Particle)), 0);
                    int const cell = i / phases;
                    double const s = packed ? 0.25 + 0.5 * (i % 2) : 0.;
                    Vector const q{(cell / (n * n) + s) * length / n,
                        (cell / n % n + s) * length / n, (cell % n + s) * length / n};
                    double const x = k * q[0], y = l * q[1];
                    Vector const psi1{-a * std::sin(x) / k, -b * std::sin(y) / l, 0.};
                    double const c = -3. / 7. * a * b / (k * k + l * l);
                    Vector const psi2{c * k * std::sin(x) * std::cos(y), c * l * std::cos(x) * std::sin(y), 0.};
                    for (int d = 0; d < 3; ++d) {
                        auto const& p = particles[i];
                        double const dx = std::remainder(p.position[d] - q[d], length);
                        double const dp = a2H * ((d == 0 ? fx : fy) * psi1[d] + f2 * psi2[d]);
                        ASSERT_NEAR(dx, psi1[d] + psi2[d], 2.e-14);
                        ASSERT_NEAR(p.momentum[d], dp, 1.e-15);
                    }
                }
            }
        }
    }
}    // namespace
