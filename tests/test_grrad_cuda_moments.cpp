#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_cuda_moments.hpp"
#include "grrad_parallel.hpp"

namespace {
using namespace grrad;

fo_ccz4::State geometry(int i) {
    if (!i)
        return fo_ccz4::minkowski();
    fo_ccz4::AdmData data;
    data.spatial = {1.31, -.14, .27, 1.23, .19, .93};
    data.lapse = .67 + .07 * i;
    data.dLapse = {.21, -.11 * i, .18};
    data.shift = {-.08, .1, -.06};
    data.extrinsic = {.043, .052, -.08, .015, -.03, -.023};
    for (int j = 0; j < 3; ++j) {
        data.dShift[j] = {.01 * i, -.021 * j, .038};
        for (int k = 0; k < 6; ++k)
            data.dSpatial[j][k] = .017 * (i + j - k);
    }
    return fo_ccz4::fromAdm(data);
}

void compare(double measured, double expected) {
    EXPECT_NEAR(measured, expected, 5.e-12 * (1 + std::abs(expected)));
}

void compare(double const* measured, std::span<double const> expected) {
    for (std::size_t k = 0; k < expected.size(); ++k) {
        SCOPED_TRACE(k);
        compare(measured[k], expected[k]);
    }
}

void compareOperator(int degree, bool pn, std::size_t bands, bool broadcast = false) {
    SCOPED_TRACE(pn ? "P_N" : "M_N");
    SCOPED_TRACE(degree);
    // 242 ordinates exercise the last partial CUDA angular tile.
    Transport transport(degree, pn, 11);
    std::array const metrics{geometry(0), geometry(1), geometry(2), geometry(3)};
    std::array<Material, 4> const gas{Material{{.58, -.35, .16}, .2, .7, .51},
        Material{{-.33, .14, .39}, 0, .61, 0}, Material{{.61, .31, -.54}, .76, 0, .92}, Material{}};
    auto const g = broadcast ? std::span(metrics).subspan(1, 1) : std::span(metrics).subspan(0);
    auto const material = std::span(gas).first(broadcast ? 1 : gas.size());
    auto const nf = transport.fields(), cells = metrics.size(), total = nf * cells * bands;
    bool const spectral = bands > 1;
    std::vector<double> input(total), rhs(total), flux(broadcast ? 0 : 3 * total);
    std::vector<double> positive(spectral ? total : 0), negative(positive.size());
    std::vector<State> recoil(cells);
    std::vector<Moments> stress(cells);
    std::vector<double> directed(nf);
    for (std::size_t c = 0; c < cells; ++c) {
        Frame const frame(g[broadcast ? 0 : c]);
        for (std::size_t b = 0; b < bands; ++b) {
            auto u = std::span(input).subspan((c * bands + b) * nf, nf);
            double const energy = .57 + .09 * c + .07 * b;
            if (b == 2)
                continue;    // vacuum, including emission into a vacant band
            transport.beam(frame, energy, {.36, .48, -.8}, directed);
            transport.isotropic(frame, energy, u);
            double const fraction = b == 1 ? 1. : pn || degree < 2 ? .64 : .025;
            for (std::size_t k = 0; k < nf; ++k)
                u[k] = (1 - fraction) * u[k] + fraction * directed[k];
        }
    }
    gpu::evaluate(
        transport, bands, g, input, rhs, flux, material, recoil, stress, positive, negative);
    std::vector<double> expected(nf), expectedFlux(3 * nf), blue(spectral ? nf : 0),
        red(blue.size());
    for (std::size_t c = 0; c < cells; ++c) {
        SCOPED_TRACE(c);
        Frame const frame(g[broadcast ? 0 : c]);
        Moments sum{};
        State gain{};
        for (std::size_t b = 0; b < bands; ++b) {
            SCOPED_TRACE(b);
            auto const base = (c * bands + b) * nf;
            State reaction{};
            auto const m = transport.evaluate(frame, std::span(input).subspan(base, nf), expected,
                expectedFlux, material[broadcast ? 0 : c], &reaction, blue, red);
            compare(rhs.data() + base, expected);
            if (!broadcast)
                compare(flux.data() + 3 * base, expectedFlux);
            if (spectral) {
                compare(positive.data() + base, blue);
                compare(negative.data() + base, red);
            }
            for (int i = 0; i < 4; ++i)
                gain[i] += reaction[i];
            sum.energy += m.energy;
            for (int i = 0; i < 3; ++i) {
                sum.flux[i] += m.flux[i];
                for (int j = 0; j < 3; ++j)
                    sum.pressure[i][j] += m.pressure[i][j];
            }
        }
        compare(recoil[c].data(), gain);
        compare(stress[c].energy, sum.energy);
        compare(stress[c].flux.data(), sum.flux);
        for (int i = 0; i < 3; ++i)
            compare(stress[c].pressure[i].data(), sum.pressure[i]);
    }
}

TEST(GrRadCudaMoments, GrayFluxStressAndReaction) {
    if (!grrad::gpu::available())
        GTEST_SKIP();
    for (int degree = 0; degree <= 4; ++degree)
        compareOperator(degree, false, 1);
    for (int degree = 0; degree <= 8; ++degree)
        compareOperator(degree, true, 1);
}

TEST(GrRadCudaMoments, SpectralDriftBeamsAndVacuum) {
    if (!grrad::gpu::available())
        GTEST_SKIP();
    for (int degree = 0; degree <= 4; ++degree)
        compareOperator(degree, false, 3);
    for (int degree = 0; degree <= 8; ++degree)
        compareOperator(degree, true, 3);
}

TEST(GrRadCudaMoments, BroadcastAndOptionalOutputs) {
    if (!grrad::gpu::available())
        GTEST_SKIP();
    compareOperator(0, false, 3, true);
    compareOperator(4, false, 3, true);
    compareOperator(8, true, 3, true);
    Transport const t(1, false);
    std::array<fo_ccz4::State, 1> const g{geometry(0)};
    State const u{1, .25, -.1, .13};
    State rate{1, 1, 1, 1};
    gpu::evaluate(t, 1, g, u, rate, {});
    EXPECT_EQ(rate, State{});
}

TEST(GrRadCudaMoments, InvalidInputsFailBeforeLaunch) {
    Transport const t(1, false);
    std::array<fo_ccz4::State, 1> const g{geometry(0)};
    State u{1, .2, -.1, .3}, rate{}, drift{};
    EXPECT_THROW(gpu::evaluate(t, 0, g, u, rate, {}), std::invalid_argument);
    EXPECT_THROW(gpu::evaluate(t, 1, g, u, u, {}), std::invalid_argument);
    EXPECT_THROW(gpu::evaluate(t, 1, g, u, rate, {}, {}, {}, {}, drift), std::invalid_argument);
    u[1] = 1.05;
    EXPECT_THROW(gpu::evaluate(t, 1, g, u, rate, {}), std::domain_error);
    u[1] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(gpu::evaluate(t, 1, g, u, rate, {}), std::domain_error);
}

// Integrate a prescribed, strictly positive photon dual with mixed Cartesian
// powers. In addition to comparing to the serial Newton solve, check the GPU
// projections against the original distribution before truncation.
TEST(GrRadCudaMoments, EntropyRecoversAnisotropicPhotonDual) {
    if (!grrad::gpu::available())
        GTEST_SKIP();
    std::array<fo_ccz4::State, 1> const g{geometry(2)};
    Frame const frame(g.front());
    for (int degree = 2; degree <= 4; ++degree) {
        SCOPED_TRACE(degree);
        for (int latitude : {9, 16}) {
            SCOPED_TRACE(latitude);
            Transport t(degree, false, latitude);
            Angles const grid(degree, false, latitude);
            auto const nf = t.fields();
            std::vector<double> moments(nf), basis(nf), state(nf);
            std::vector<double> initialFlux(3 * nf), initialBlue(nf), initialRed(nf);
            for (std::size_t q = 0; q < grid.size(); ++q) {
                auto const n = grid.direction(q);
                auto const [x, y, z] = n;
                double a =
                    1 - .49 * x + .18 * y - .23 * z + .19 * x * y - .14 * y * z + .08 * y * y;
                if (degree >= 3)
                    a += .12 * x * x * z - .1 * x * y * y;
                if (degree == 4)
                    a += .21 * x * x * y * y + .18 * y * y * y * z;
                ASSERT_GT(a, 0.);
                auto const ray = frame.ray(n);
                grid.basis(n, basis);
                double const mass = grid.weight(q) / ((a * a) * (a * a));
                auto& shift = ray.drift > 0 ? initialBlue : initialRed;
                for (std::size_t k = 0; k < nf; ++k) {
                    moments[k] += mass * basis[k];
                    shift[k] += mass * ray.drift * basis[k];
                    if (k >= 4) {
                        for (int d = 0; d < 3; ++d)
                            initialFlux[d * nf + k] +=
                                frame.volume * mass * basis[k] * ray.velocity[d];
                    }
                }
            }
            ASSERT_GT(std::hypot(moments[1], moments[2], moments[3]), .4 * moments[0]);
            t.pack(frame, moments, state);
            std::vector<double> rhs(nf), flux(3 * nf), blue(nf), red(nf);
            std::vector<double> cpu(nf), cpuFlux(3 * nf), cpuBlue(nf), cpuRed(nf);
            t.evaluate(frame, state, cpu, cpuFlux, {}, nullptr, cpuBlue, cpuRed);
            gpu::evaluate(t, 1, g, state, rhs, flux, {}, {}, {}, blue, red);
            compare(rhs.data(), cpu);
            compare(flux.data(), cpuFlux);
            compare(blue.data(), cpuBlue);
            compare(red.data(), cpuRed);
            for (std::size_t k = 0; k < nf; ++k) {
                EXPECT_NEAR(blue[k], initialBlue[k], 2e-11 * moments[0]);
                EXPECT_NEAR(red[k], initialRed[k], 2e-11 * moments[0]);
                if (k >= 4) {
                    for (int d = 0; d < 3; ++d)
                        EXPECT_NEAR(flux[d * nf + k], initialFlux[d * nf + k], 2e-11 * moments[0]);
                }
            }
        }
    }
}

TEST(GrRadCudaMoments, EntropyBeamVacuumAndIsotropicBands) {
    if (!grrad::gpu::available())
        GTEST_SKIP();
    std::array<fo_ccz4::State, 1> const g{geometry(3)};
    Frame const frame(g.front());
    for (int degree = 2; degree <= 4; ++degree) {
        SCOPED_TRACE(degree);
        Transport t(degree, false);
        auto const nf = t.fields();
        std::vector<double> u(3 * nf), rhs(3 * nf), flux(9 * nf), blue(3 * nf), red(3 * nf);
        t.beam(frame, 2.5, {2. / 7, -3. / 7, 6. / 7}, std::span(u).first(nf));
        t.isotropic(frame, .75, std::span(u).subspan(2 * nf, nf));
        gpu::evaluate(t, 3, g, u, rhs, flux, {}, {}, {}, blue, red);
        for (std::size_t band = 0; band < 3; ++band) {
            std::vector<double> serial(nf), serialFlux(3 * nf), serialBlue(nf), serialRed(nf);
            t.evaluate(frame, std::span(u).subspan(band * nf, nf), serial, serialFlux, {}, nullptr,
                serialBlue, serialRed);
            compare(rhs.data() + band * nf, serial);
            compare(flux.data() + 3 * band * nf, serialFlux);
            compare(blue.data() + band * nf, serialBlue);
            compare(red.data() + band * nf, serialRed);
        }
    }
}

TEST(GrRadCudaMoments, EntropyRejectsUnresolvedAndInvalidMoments) {
    if (!grrad::gpu::available())
        GTEST_SKIP();
    std::array<fo_ccz4::State, 1> const g{geometry(0)};
    Frame const frame(g.front());
    for (int degree = 2; degree <= 4; ++degree) {
        SCOPED_TRACE(degree);
        Transport t(degree, false, 8);
        std::vector<double> u(t.fields()), rhs(t.fields());
        auto const reject = [&](char const* message) {
            EXPECT_THROW(t.evaluate(frame, u, rhs, {}), std::domain_error);
            try {
                gpu::evaluate(t, 1, g, u, rhs, {});
                ADD_FAILURE() << "Expected CUDA entropy rejection";
            } catch (std::domain_error const& error) {
                EXPECT_STREQ(error.what(), message);
            }
        };
        // An equatorial ring is realizable on the continuous sphere, but
        // an even Gauss rule has no z=0 ordinate. This exercises the
        // nonlinear failure path rather than a component bound.
        u[0] = 1;
        u[4] = u[7] = .5;
        if (degree == 4) {
            u[16] = u[23] = .375;
            u[19] = .125;
        }
        reject("CUDA GR gray entropy inversion failed on this angular grid");
        t.beam(frame, 1., {1, 0, 0}, u);
        u.back() = .01;
        reject("Inconsistent CUDA GR beam moments");
        u[0] = 0;
        reject("Invalid CUDA GR gray radiation moments");
        t.isotropic(frame, 1., u);
        u.back() = std::numeric_limits<double>::quiet_NaN();
        reject("Invalid CUDA GR gray radiation moments");
    }
}
}    // namespace
