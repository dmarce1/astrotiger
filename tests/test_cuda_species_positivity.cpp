#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>

#include "cuda_backend.hpp"
#include "species_donor_cases.hpp"
#include "species_positivity.hpp"

namespace {

namespace gpu = astro_cuda::species_device;
using species::Block;
using species::Phase;
using species::Transfer;

void compare(auto const& host, auto const& device) {
    ASSERT_EQ(host.size(), device.size());
    for (std::size_t i = 0; i < host.size(); ++i)
        ASSERT_NEAR(host[i], device[i], 3.e-13) << "coefficient " << i;
}

TEST(CudaSpeciesPositivity, SubnormalFaceBudgets) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::gpu);
    donor_cases::check([](auto const &blocks, auto const &edges) {
        gpu::advect(2, blocks, edges);
    });
}

TEST(CudaSpeciesPositivity, RoundoffInAbsentComponentDoesNotFlattenNeighbors) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::gpu);
    std::array<std::valarray<double>, 2> gas{std::valarray<double>{1.}, std::valarray<double>{0.}};
    for (double slope : {1.e-26, 1.e-28}) {
        species::Field host;
        host.resize(3, 1, 2);
        host.density = {.4, .6, 1.e-27};
        host.higher = {.2, -.2, slope};
        auto device = host;
        host.limit<1, 2, Degree::total>(3, gas);
        gpu::limit<1, 2, Degree::total>(device, 3, gas);
        for (auto const* field : {&host, &device}) {
            EXPECT_EQ(field->density[2], 1.e-27);
            EXPECT_EQ(field->higher[0], .2);
            EXPECT_EQ(field->higher[1], -.2);
            EXPECT_EQ(field->higher[2], slope > 1.e-27 ? 0. : slope);
        }
    }
}

TEST(CudaSpeciesPositivity, ModalContractionAndIntermediateMeans) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::gpu);
    constexpr int modes = kModeSize<3, 3>, count = 3;
    constexpr std::size_t n = 131;
    std::array<std::valarray<double>, modes> gas;
    for (auto& plane : gas)
        plane.resize(n);
    gas[0] = 1.;
    gas[1] = .0625;
    species::Field anchor;
    anchor.resize(count, n, modes);
    for (std::size_t i = 0; i < n; ++i) {
        anchor.density[i] = .25;
        anchor.density[n + i] = .25;
        anchor.density[2 * n + i] = .5;
    }
    auto host = anchor;
    for (std::size_t i = 0; i < n; ++i) {
        host.higher[i] = .5;
        host.higher[(modes - 1) * n + i] = -.5;
    }
    auto device = host;
    auto const before = astro_cuda::transfers();
    host.limit<3, 3, Degree::total>(count, gas);
    EXPECT_FALSE((gpu::limit<3, 3, Degree::total>(device, count, gas)));
    EXPECT_GT(astro_cuda::transfers().downloads, before.downloads);
    compare(host.higher, device.higher);
    EXPECT_LT(std::abs(device.higher[0]), .5);
    host.density.back() = device.density.back() = -.25;
    host.limit<3, 3, Degree::total>(count, gas, &anchor);
    EXPECT_TRUE((gpu::limit<3, 3, Degree::total>(device, count, gas, &anchor)));
    compare(host.density, device.density);
    compare(host.higher, device.higher);
    EXPECT_GE(device.density.back(), 0.);
}

Block mixture(int count, std::size_t n) {
    Block b;
    b.resize(count, n, 2);
    b.begin(1);
    b.start(2, 1, 2);
    for (std::size_t i = 0; i < n; ++i) {
        b.density[(i % count) * n + i] = .75;
        b.density[((i + 1) % count) * n + i] = .25;
    }
    b.trial.density = b.density;
    return b;
}

TEST(CudaSpeciesPositivity, MultipleDonorSweepsAndSharedFaceFactor) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::gpu);
    constexpr int count = 37;
    constexpr std::size_t n = 5;
    auto initial = mixture(count, n);
    initial.trial.density[0] = -.25;
    for (std::size_t i = 0; i < n; ++i) {
        // One synchronized interval carries more than one cell's mass.
        initial.flux(0)[i] = 1.25;
        initial.transfer(0, i)[i] = 1.75;
        initial.transfer(0, i)[count - 1] = -.5;
    }
    auto const run = [&](bool device) {
        auto b = initial;
        std::array<double, n> gas;
        gas.fill(1.);
        auto const blocks = [&](auto const& visit) { visit(b, gas); };
        auto const faces = [&](auto const& visit) {
            for (std::size_t i = 0; i < n; ++i)
                visit(b, i, b.flux(0)[i], b, (i + 1) % n, b.flux(0)[i], b.transfer(0, i));
        };
        int steps = 0, budgets = 0;
        auto const coordinate = [&](Phase phase, double value) {
            steps += phase == Phase::donor;
            budgets += phase == Phase::budget;
            return value;
        };
        if (device)
            gpu::advect(count, blocks, faces, true, coordinate);
        else
            species::advect(count, blocks, faces, true, coordinate);
        EXPECT_GT(steps, 1);
        EXPECT_EQ(budgets, 1);
        EXPECT_DOUBLE_EQ(b.flux(0)[0], 1.25);
        return b.density;
    };
    auto const host = run(false);
    auto const device = run(true);
    compare(host, device);
    for (int s = 0; s < count; ++s) {
        double change = 0.;
        for (std::size_t i = 0; i < n; ++i) {
            auto const k = s * n + i;
            EXPECT_GE(device[k], 0.);
            change += device[k] - initial.density[k];
        }
        EXPECT_NEAR(change, 0., 1.e-13);
    }
}

TEST(CudaSpeciesPositivity, RemoteDonorAndBudgetOnMortar) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::gpu);
    auto const run = [](bool device) {
        auto b = mixture(2, 1);
        b.limited = true;
        auto ghost = mixture(2, 3);
        ghost.remote = true;
        std::array<double, 1> gas{1.125};
        std::array<double, 2> t{1., -.5};
        auto const blocks = [&](auto const& visit) { visit(b, gas); };
        auto const faces = [&](auto const& visit) {
            visit(ghost, 2, .5, b, 0, .125, Transfer{t.data(), 1, 1., .25});
        };
        auto const coordinate = [&](Phase phase, double value,
                                    std::function<void(double)> const& prepare = {}) {
            if (phase == Phase::donor) {
                if (prepare) {
                    prepare(value);
                    EXPECT_DOUBLE_EQ(b.increments[0].density[0], .75);
                    EXPECT_DOUBLE_EQ(b.increments[0].density[1], .25);
                }
                ghost.density[2] = .5;
                ghost.density[5] = .5;
            } else if (phase == Phase::budget) {
                ghost.increments[0].density[2] = .25;
                ghost.increments[0].density[5] = 1.;
            }
            return value;
        };
        if (device)
            gpu::advect(2, blocks, faces, false, coordinate);
        else
            species::advect(2, blocks, faces, false, coordinate);
        return b.density;
    };
    auto const device = run(true);
    compare(run(false), device);
    EXPECT_DOUBLE_EQ(device[0], .8125 + .25 * .25 * .75);
}

TEST(CudaSpeciesPositivity, RejectBeforeCommitAndRetry) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::gpu);
    auto b = mixture(2, 1);
    auto const initial = b.density;
    b.trial.density = {.5, .5};
    auto const faces = [](auto const&) {};
    std::array<double, 1> gas{2.};
    auto const blocks = [&](auto const& visit) { visit(b, gas); };
    EXPECT_THROW(gpu::advect(2, blocks, faces), std::runtime_error);
    EXPECT_EQ(b.density, initial);
    gas[0] = 1.;
    auto const reject = [&] {
        EXPECT_DOUBLE_EQ(b.trial.density.front(), .5);
        throw std::domain_error("inadmissible endpoint");
    };
    EXPECT_THROW(gpu::advect(2, blocks, faces, false, species::Local{}, reject), std::domain_error);
    EXPECT_EQ(b.density, initial);
    EXPECT_TRUE(b.started);
    double status = 0.;
    auto const coordinate = [&](Phase phase, double value) {
        if (phase == Phase::balance)
            status = value;
        return value;
    };
    EXPECT_THROW(gpu::advect(2, blocks, faces, false, coordinate, nullptr, reject),
        std::domain_error);
    EXPECT_EQ(status, 2.);
    EXPECT_EQ(b.density, initial);
    EXPECT_TRUE(b.started);
    gpu::advect(2, blocks, faces);
    EXPECT_DOUBLE_EQ(b.density.front(), .5);
    EXPECT_FALSE(b.started);
}

TEST(CudaSpeciesPositivity, IdleOwnerJoinsAllPhases) {
    auto const empty = [](auto const&) {};
    std::vector<Phase> phases;
    auto const coordinate = [&](Phase phase, double value) {
        phases.push_back(phase);
        return phase == Phase::trouble ? 1. : value;
    };
    gpu::advect(3, empty, empty, false, coordinate);
    EXPECT_EQ(phases, (std::vector{Phase::trouble, Phase::donor, Phase::budget, Phase::balance}));
}

}    // namespace
