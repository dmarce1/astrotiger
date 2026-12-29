#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "../src/cuda_radiation_exchange.hpp"
#include "constants.hpp"
#include "radiation.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;
using astro_cuda::SlabCell;
using astro_cuda::SlabExchange;
using astro_cuda::SlabWorkspace;

using Cells = std::vector<SlabCell>;

SlabExchange material(double ratio = 1., double dt = .001) {
    auto const c = getCodeConstants();
    constexpr double gamma = 5. / 3;
    double const mu = std::sqrt(std::sqrt(1.e-4 / c.aR)) * c.kB /
        ((gamma - 1) * c.amu * .01);
    return {c.c, c.amu, c.kB, c.aR, mu, gamma, ratio, dt, {10, 40, 30}};
}

Cells input(std::size_t n) {
    Cells cells(n);
    for (std::size_t i = 0; i < n; ++i) {
        double const energy = 1.e-4 * (1 + .25 * std::cos(.121 * i));
        double const mx = (i % 2 ? -1. : 1.) * (.01 + .0001 * (i % 17));
        cells[i] = {{energy, .8 * energy * std::sin(.29 * i)}, .01 + .5 * mx * mx, mx};
    }
    return cells;
}

SlabCell reference(SlabCell const &x, SlabExchange const &p) {
    std::array<double, 4> light{x.u[1], 0., 0., x.u[0]};
    std::array<double, 4> gas{x.mx, 0., 0., x.gas};
    solveImplicitRadiation(light, gas, 1., p.mu, p.opacity, p.gamma, p.dt, nullptr, p.ratio);
    EXPECT_EQ(light[1], 0.);
    EXPECT_EQ(light[2], 0.);
    EXPECT_EQ(gas[1], 0.);
    EXPECT_EQ(gas[2], 0.);
    return {{light[3], light[0]}, gas[3], gas[0]};
}

void compare(SlabWorkspace &work, Cells cells, SlabExchange const &p) {
    static_assert(sizeof(SlabCell) == 4 * sizeof(double));
    auto const initial = cells;
    auto const a = astro_cuda::transfers();
    ASSERT_TRUE(work.exchange(cells, p));
    auto const b = astro_cuda::transfers();
    EXPECT_EQ(b.uploads - a.uploads, 1u);
    EXPECT_EQ(b.downloads - a.downloads, 1u);
    EXPECT_EQ(b.bytesToDevice - a.bytesToDevice, 32u * cells.size());
    EXPECT_EQ(b.bytesToHost - a.bytesToHost, 32u * cells.size());
    constexpr long double eps = 8 * std::numeric_limits<double>::epsilon();
    long double dE = 0, dP = 0, scaleE = 0, scaleP = 0;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        SCOPED_TRACE(i);
        auto const &x = initial[i];
        auto const &y = cells[i];
        auto const cpu = reference(x, p);
        ASSERT_EQ(std::memcmp(&cpu, &y, sizeof(y)), 0);
        ASSERT_GT(y.u[0], 0.);
        EXPECT_LE(std::abs(y.u[1]), y.u[0]);
        EXPECT_GT(y.gas, .5 * y.mx * y.mx);
        long double const r = p.ratio;
        long double const de = (static_cast<long double>(y.gas) - x.gas) +
            r * (static_cast<long double>(y.u[0]) - x.u[0]);
        long double const dp = (static_cast<long double>(y.mx) - x.mx) +
            r * (static_cast<long double>(y.u[1]) - x.u[1]) / p.c;
        long double const e = x.gas + y.gas + r * (x.u[0] + y.u[0]);
        long double const m = std::abs(x.mx) + std::abs(y.mx) +
            r * (std::abs(x.u[1]) + std::abs(y.u[1])) / p.c;
        EXPECT_LE(std::abs(de), eps * e);
        EXPECT_LE(std::abs(dp), eps * m);
        double const dx = i % 3 ? .5 : 1.;
        dE += dx * de;
        dP += dx * dp;
        scaleE += dx * e;
        scaleP += dx * m;
    }
    EXPECT_LE(std::abs(dE), eps * scaleE);
    EXPECT_LE(std::abs(dP), eps * scaleP);
}

TEST(CudaRadiationExchange, OffAndBelowThresholdLeaveInputAlone) {
    SlabWorkspace work;
    auto cells = input(33);
    auto const original = cells;
    auto const a = astro_cuda::transfers();
    for (auto mode : {Mode::cpu, Mode::automatic}) {
        ScopedMode const guard(mode);
        EXPECT_FALSE(work.exchange(cells, material()));
        EXPECT_EQ(std::memcmp(cells.data(), original.data(), cells.size() * sizeof(SlabCell)), 0);
    }
    Cells empty;
    ScopedMode const force(Mode::gpu);
    EXPECT_FALSE(work.exchange(empty, material()));
    auto const b = astro_cuda::transfers();
    EXPECT_EQ(b.uploads, a.uploads);
    EXPECT_EQ(b.downloads, a.downloads);
}

TEST(CudaRadiationExchange, MissingDeviceDistinguishesForcedAndAuto) {
    if (astro_cuda::available()) GTEST_SKIP();
    SlabWorkspace work;
    auto cells = input(4097);
    auto const original = cells;
    auto const a = astro_cuda::transfers();
    {
        ScopedMode const automatic(Mode::automatic);
        EXPECT_FALSE(work.exchange(cells, material()));
    }
    {
        ScopedMode const force(Mode::gpu);
        EXPECT_THROW(work.exchange(cells, material()), std::runtime_error);
    }
    EXPECT_EQ(astro_cuda::transfers().uploads, a.uploads);
    EXPECT_EQ(astro_cuda::transfers().downloads, a.downloads);
    EXPECT_EQ(std::memcmp(cells.data(), original.data(), cells.size() * sizeof(SlabCell)), 0);
}

TEST(CudaRadiationExchange, MatchesScalarIncludingTailAndReducedSpeed) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const force(Mode::gpu);
    SlabWorkspace work;
    for (auto n : {1, 31, 32, 33, 127, 128, 129, 4097, 17}) {
        SCOPED_TRACE(n);
        ASSERT_NO_FATAL_FAILURE(compare(work, input(n), material()));
        ASSERT_NO_FATAL_FAILURE(compare(work, input(n), material(7., .01)));
    }
    for (auto dt : {1.e-15, 1.e-6, .25, 10.}) {
        SCOPED_TRACE(dt);
        ASSERT_NO_FATAL_FAILURE(compare(work, input(41), material(3., dt)));
    }
    auto cells = input(2);
    cells[0].u[1] = std::nextafter(cells[0].u[0], 0.);
    cells[1].u[1] = -std::nextafter(cells[1].u[0], 0.);
    ASSERT_NO_FATAL_FAILURE(compare(work, cells, material()));
}

TEST(CudaRadiationExchange, RejectedTailIsTransactionalAndReusable) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const force(Mode::gpu);
    SlabWorkspace work;
    auto const p = material(4.);
    auto const reject = [&](SlabCell tail, bool invalid) {
        auto cells = input(129);
        cells.back() = tail;
        auto const original = cells;
        auto const a = astro_cuda::transfers();
        ASSERT_FALSE(work.exchange(cells, p));
        auto const b = astro_cuda::transfers();
        EXPECT_EQ(b.downloads - a.downloads, 1u);
        ASSERT_EQ(std::memcmp(cells.data(), original.data(), cells.size() * sizeof(SlabCell)), 0);
        if (invalid) {
            EXPECT_THROW(reference(cells.back(), p), std::runtime_error);
        } else {
            for (auto &cell : cells) cell = reference(cell, p);
            EXPECT_GT(cells.back().gas, 0.);
            EXPECT_GT(cells.back().u[0], 0.);
        }
    };
    reject({{1.e-4, 0.}, .01, 0.}, false);
    reject({{1.e-4, 0.}, 1.e-30, 0.}, false);
    reject({{1.e-4, 2.e-4}, .01, .01}, true);
    reject({{1.e-4, 0.}, 0., .01}, true);
    reject({{std::numeric_limits<double>::quiet_NaN(), 0.}, .01, .01}, true);
    ASSERT_NO_FATAL_FAILURE(compare(work, input(129), p));
}

TEST(CudaRadiationExchange, UnsupportedParametersNeverUpload) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const force(Mode::gpu);
    SlabWorkspace work;
    auto cells = input(129);
    auto const original = cells;
    auto const a = astro_cuda::transfers();
    auto p = material();
    p.opacity.marshak = true;
    EXPECT_FALSE(work.exchange(cells, p));
    p = material(.5);
    EXPECT_FALSE(work.exchange(cells, p));
    p = material(1., 0.);
    EXPECT_FALSE(work.exchange(cells, p));
    p = material();
    p.opacity.scattering = p.opacity.chi + 1;
    EXPECT_FALSE(work.exchange(cells, p));
    EXPECT_EQ(astro_cuda::transfers().uploads, a.uploads);
    EXPECT_EQ(std::memcmp(original.data(), cells.data(), cells.size() * sizeof(SlabCell)), 0);
}

}    // namespace
