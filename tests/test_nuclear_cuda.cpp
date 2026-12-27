#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>
#include <helmholtz/eos.hpp>

#include "cuda_backend.hpp"
#include "nuclear.hpp"
#include "nuclear_gpu.hpp"

namespace {

using namespace nuclear;
using astro_cuda::Mode;
using astro_cuda::ScopedMode;

void compare(double rho, double t, double dt, char const* composition) {
    SCOPED_TRACE(composition);
    auto const initial = fuel(chemistry::Composition::parse(composition));
    auto cpu = initial, device = initial;
    Network const network;
    auto const reference = [&] {
        ScopedMode mode(Mode::cpu);
        return network.burn(rho, t, dt, cpu);
    }();
    auto const before = gpu::completed();
    ScopedMode mode(Mode::gpu);
    auto const actual = network.burn(rho, t, dt, device);
    EXPECT_EQ(gpu::completed(), before + 1);
    EXPECT_NEAR(actual.temperature, reference.temperature, 2.e-8 * reference.temperature);
    EXPECT_NEAR(actual.specificHeatRelease, reference.specificHeatRelease,
        std::max(1.e4, 2.e-6 * std::abs(reference.specificHeatRelease)));
    EXPECT_NEAR(actual.electronFraction, reference.electronFraction, 1.e-10);
    EXPECT_GE(std::ranges::min(device), 0.);
    EXPECT_NEAR(std::accumulate(device.begin(), device.end(), 0.), 1., 1.e-12);
    for (std::size_t s = 0; s < count; ++s)
        EXPECT_NEAR(device[s], cpu[s], 2.e-12 + 2.e-6 * std::abs(cpu[s] - initial[s])) << s;
}

TEST(NuclearCuda, ThermalAndNetworkSpecificRates) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    compare(1.e7, 1.e9, 1.e-8, "{{0.98,He-4},{0.02,C-12}}");
    // A few percent self-heating also exercises net90's internal 1% substeps.
    compare(1.e7, 1.e9, 2.e-6, "{{0.98,He-4},{0.02,C-12}}");
    compare(1.e7, 1.6e9, 1.e-8, "{{0.5,C-12},{0.5,O-16}}");
    if (name == "cno_he_burn_34am")
        compare(1.e4, 1.e8, 1., "O-15");
    if (name == "he-burn-19am")
        compare(1.e5, 3.e8, 1.e-7, "{{0.01,H-1},{0.99,C-12}}");
    if (name == "ase-iron")
        compare(2.e9, 1.e9, 1.e-5, "Ni-56");
    if (name == "net90") {
        compare(1.e9, 1.e9, 1.e-8, "H-1");
        compare(2.e7, 1.e10, 1.e-6, "{{0.9,neutron},{0.1,H-1}}");
    }

    auto x = fuel(chemistry::Composition::parse("He-4"));
    auto const initial = x;
    ScopedMode mode(Mode::gpu);
    auto const before = gpu::completed();
    EXPECT_THROW((void) Network{}.burn(1.e7, 1.e11, 1.e-8, x), std::out_of_range);
    EXPECT_EQ(x, initial);
    EXPECT_EQ(gpu::completed(), before);
}

TEST(NuclearCuda, HeterogeneousConservedBatchAndRejection) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    // net90 fills a tile and reuses lanes of its bounded Newton workspace.
    // The other providers exercise a partially filled last block.
    constexpr std::size_t states = 97;
    constexpr std::size_t n = name == "net90" ? gpu::batchSize : states;
    constexpr double seconds = 1.e-8;
    constexpr gpu::Units units{2.e7, 4.e16, 0.05};
    std::vector<double> values((2 + count) * n);
    std::vector<double> reference((2 + count) * states);
    auto const initial = fuel(chemistry::Composition::parse("He-4"));
    helmholtz::Eos const table;
    Network const network;
    {
        ScopedMode cpu(Mode::cpu);
        for (std::size_t i = 0; i < states; ++i) {
            double const rho = 1.e7 * (1. + 0.002 * i);
            double const t = 9.e8 + 2.e6 * i;
            auto x = initial;
            double const e = table.evaluate({t, rho, 4., 2.}).total.energy.value;
            values[i] = rho / units.density;
            values[n + i] = values[i] * (e / units.velocitySquared);
            for (std::size_t s = 0; s < count; ++s) {
                values[(2 + s) * n + i] = values[i] * x[s];
                x[s] *= rho;
            }
            double thermal = rho * e, total = thermal + 1.e22;
            auto const result = network.burnConserved(rho, seconds, x, thermal, total);
            reference[i] = result.temperature;
            reference[states + i] = values[i] * (result.specificHeatRelease / units.velocitySquared);
            for (std::size_t s = 0; s < count; ++s)
                reference[(2 + s) * states + i] = x[s] / units.density;
        }
    }
    for (std::size_t f = 0; f < 2 + count; ++f)
        for (std::size_t i = states; i < n; ++i)
            values[f * n + i] = values[f * n + i % states];
    ScopedMode device(Mode::gpu);
    auto failed = values;
    auto limit = units;
    limit.maxHeatFraction = 1.e-12;
    auto const before = gpu::completed();
    EXPECT_THROW(gpu::solve(failed, n, seconds, gpu::Input::conserved, limit), gpu::Rejected);
    EXPECT_EQ(gpu::completed(), before);
    auto const traffic = astro_cuda::transfers();
    gpu::solve(values, n, seconds, gpu::Input::conserved, units);
    EXPECT_EQ(gpu::completed(), before + n);
    auto const after = astro_cuda::transfers();
    EXPECT_EQ(after.uploads - traffic.uploads, 1u);
    EXPECT_EQ(after.downloads - traffic.downloads, 1u);
    EXPECT_EQ(after.bytesToDevice - traffic.bytesToDevice, values.size() * sizeof(double));
    EXPECT_EQ(after.bytesToHost - traffic.bytesToHost, values.size() * sizeof(double));
    for (std::size_t i = 0; i < n; ++i) {
        auto const k = i % states;
        EXPECT_NEAR(values[i], reference[k], 2.e-8 * reference[k]);
        double const heat = reference[states + k];
        EXPECT_NEAR(values[n + i], heat, 2.e-6 * std::abs(heat));
        double sum = 0;
        for (std::size_t s = 0; s < count; ++s) {
            auto const j = (2 + s) * n + i;
            EXPECT_NEAR(values[j], reference[(2 + s) * states + k], 2.e-11);
            EXPECT_GE(values[j], 0.);
            sum += values[j];
        }
        EXPECT_NEAR(sum, 0.5 * (1. + 0.002 * k), 1.e-12);
    }
}

}    // namespace
