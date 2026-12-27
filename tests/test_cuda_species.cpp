#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "abel_dg.hpp"
#include "ader.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;

// Periodic density and composition waves with different phases. All axes
// carry mass, with opposite flux directions on neighboring axes.
double phase(std::span<double const> x) {
    double turns = x[0];
    for (size_t d = 1; d < x.size(); ++d) {
        turns += d % 2 ? -x[d] : x[d];
    }
    return 2 * std::numbers::pi * turns;
}

template <int D>
auto gas(std::array<double, D> const& x) {
    EulerStateHLLC<double, D> state;
    double const rho = 1. + .08 * std::sin(phase(x));
    state.setDensity(rho);
    double energy = 1.5;
    for (int d = 0; d < D; ++d) {
        double const v = d % 2 ? -.15 : .25;
        state.setMomentum(d, rho * v);
        energy += .5 * rho * v * v;
    }
    state.setEnergy(energy);
    state.setTau(state.entropyTracer(1.5));
    return state;
}

void mixture(std::span<double const> x, std::span<double> fractions) {
    double const angle = phase(x);
    for (size_t s = 0; s < fractions.size(); ++s) {
        double const offset = 2 * std::numbers::pi * s / fractions.size();
        fractions[s] = (1. + .35 * std::cos(angle + offset)) / fractions.size();
    }
}

void compare(auto const& host, auto const& device) {
    ASSERT_EQ(host.size(), device.size());
    for (size_t i = 0; i < host.size(); ++i) {
        ASSERT_NEAR(host[i], device[i], 3.e-12) << "coefficient " << i;
    }
}

void checkResult(auto const& host, auto const& device, std::span<double const> initial, int count) {
    auto const& density = device.state().getDensity();
    size_t const cells = density[0].size();
    size_t const higher = density.size() - 1;
    auto const means = device.species();
    auto const modes = device.speciesModes();
    ASSERT_EQ(means.size(), count * cells);
    ASSERT_EQ(modes.size(), count * higher * cells);
    compare(host.species(), means);
    compare(host.speciesModes(), modes);
    for (size_t f = 0; f < host.state().size(); ++f) {
        for (size_t m = 0; m < density.size(); ++m) {
            compare(host.state()[f][m], device.state()[f][m]);
        }
    }
    for (int s = 0; s < count; ++s) {
        double massChange = 0., peakChange = 0.;
        for (size_t i = 0; i < cells; ++i) {
            size_t const j = s * cells + i;
            ASSERT_GE(means[j], 0.);
            double const change = means[j] - initial[j];
            massChange += change;
            peakChange = std::max(peakChange, std::abs(change));
        }
        EXPECT_NEAR(massChange / cells, 0., 3.e-14) << "species " << s;
        EXPECT_GT(peakChange, 1.e-8) << "stationary species " << s;
    }
    for (size_t m = 0; m < density.size(); ++m) {
        for (size_t i = 0; i < cells; ++i) {
            double sum = 0.;
            for (int s = 0; s < count; ++s) {
                sum += m ? modes[(s * higher + m - 1) * cells + i] : means[s * cells + i];
            }
            ASSERT_NEAR(sum, density[m][i], 3.e-13) << "mode " << m << ", cell " << i;
        }
    }
}

template <int D, int P, typename Integrator, bool sharp = false>
void checkStep(int count) {
    SCOPED_TRACE(::testing::Message() << "D=" << D << " P=" << P << " species=" << count);
    // Odd extents exercise incomplete CUDA blocks and host SIMD tails.
    constexpr int width = sharp ? 6 : D == 3 && P == 3 ? 7 : 5;
    using Grid = HyperSubgrid<double, D, width, P, Integrator, EulerStateHLLC, Degree::total>;
    ScopedMode const cpu(Mode::cpu);
    Grid host;
    if constexpr (sharp) {
        // Exact pure-species stripes in a uniform translating gas. The
        // incoming material has zero reference abundance in the next cell.
        host.initialize([](auto const&) { return gas<D>({}); });
        host.initializeSpecies(count);
    } else {
        host.initialize(gas<D>);
        host.initializeSpecies(count, mixture);
    }
    std::vector<double> const initial(host.species().begin(), host.species().end());
    auto device = host;
    constexpr double dt = 1. / 1024;
    auto const start = astro_cuda::transfers();
    auto const batches = astro_cuda::hydro::completedBatches();
    ASSERT_EQ(host.template advanceHydro<sharp>(0., dt), dt);
    auto const before = astro_cuda::transfers();
    EXPECT_EQ(before.uploads, start.uploads);
    EXPECT_EQ(before.downloads, start.downloads);
    EXPECT_EQ(astro_cuda::hydro::completedBatches(), batches);
    {
        ScopedMode const gpu(Mode::gpu);
        ASSERT_EQ(device.template advanceHydro<sharp>(0., dt), dt);
    }
    auto const after = astro_cuda::transfers();
    EXPECT_GT(after.uploads, before.uploads);
    EXPECT_GT(after.downloads, before.downloads);
    EXPECT_GE(after.bytesToHost - before.bytesToHost, initial.size() * sizeof(double));
    // A species-only offload also moves data. Require a gas predictor or
    // all three gas derivatives for each supported uniform batch.
    if constexpr (D >= 2 && P == 3) {
        constexpr size_t steps = std::is_same_v<Integrator, Ader> ? 1 : Integrator::stageCount();
        EXPECT_EQ(astro_cuda::hydro::completedBatches() - batches, steps);
    }
    checkResult(host, device, initial, count);
}

template <int D, int P>
void checkIntegrators() {
    int const count = D == 1 && P == 3 ? 37 : 3;
    {
        SCOPED_TRACE("RK");
        checkStep<D, P, typename RungeKutta<double, P>::type>(count);
    }
    SCOPED_TRACE("ADER");
    checkStep<D, P, Ader>(count);
}

TEST(CudaSpecies, PeriodicLine) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkIntegrators<1, 1>();
    checkIntegrators<1, 2>();
    checkIntegrators<1, 3>();
}

TEST(CudaSpecies, PeriodicPlane) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkIntegrators<2, 1>();
    checkIntegrators<2, 2>();
    checkIntegrators<2, 3>();
}

TEST(CudaSpecies, PeriodicCube) {
    if (!astro_cuda::available()) GTEST_SKIP();
    checkIntegrators<3, 1>();
    checkIntegrators<3, 2>();
    checkIntegrators<3, 3>();
}

// A uniform gas isolates the two reaction half steps on both RK paths.
// A successful CUDA batch must still run the second half after advection.
template <bool limited>
void checkSourceHalves() {
    using Gas = EulerStateHLLC<double, 2>;
    using Grid = HyperSubgrid<double, 2, 4, 3, Rk3Stage3<double>, EulerStateHLLC>;
    constexpr double rho = .5, thermal = .75, dt = 1. / 8192;
    Grid grid;
    grid.initialize([=](auto const&) {
        return Gas{{.25, 0., rho, thermal + .0625, Gas::entropyTracer(thermal)}};
    });
    auto const& a = getOptions().abel;
    grid.initializeSpecies(8, [&](auto const&, auto x) {
        std::ranges::copy(a.initial, x.begin());
    });
    auto expected = a.initial;
    for (auto& value : expected) value *= rho;
    double const first = abel::reactNode(rho, thermal, dt / 2, Gas::kGamma, expected);
    double const heat = first + abel::reactNode(rho, thermal + first, dt / 2, Gas::kGamma, expected);
    auto const before = astro_cuda::hydro::completedBatches();
    ASSERT_EQ(grid.template advanceHydro<limited>(0., dt), dt);
    EXPECT_EQ(astro_cuda::hydro::completedBatches(), before + 3);
    ASSERT_GT(heat, first);
    EXPECT_NEAR(grid.lastSourceHeat() / 16, heat, 1.e-11);
    for (int i = 0; i < 16; ++i)
        for (std::size_t s = 0; s < expected.size(); ++s)
            EXPECT_NEAR(grid.species()[16 * s + i], expected[s], 1.e-11);
}

TEST(CudaSpecies, ReactionHalvesSurroundGasAndSpecies) {
    if (!astro_cuda::available()) GTEST_SKIP();
    ScopedMode const gpu(Mode::gpu);
    struct Restore {
        Options saved = std::move(globalOptions);
        ~Restore() { globalOptions = std::move(saved); }
    } restore;
    globalOptions = {};
    auto& hydro = globalOptions.hydro;
    hydro.densityUnit = 1.e-24;
    hydro.velocityUnit = 1.e6;
    hydro.composition = chemistry::Composition::parse("H,H+,H-,H2,H2+,He,He+,He++");
    hydro.species = 8;
    auto& a = globalOptions.abel;
    a.hydro = true;
    a.modern = false;  // The eight-species composition uses the original network.
    a.network.emplace(hydro.composition);
    a.timeUnit = 1.e11;
    a.maxEnergyFraction = .1;
    a.tolerance = 1.e-4;
    a.initial = {.625, .125, 0., 0., 0., .25, 0., 0.};
    std::array const bins{abel::PhotonBin{20., 1.e8}};
    a.field = abel::environment(bins, 0., 3.);
    checkSourceHalves<false>();
    checkSourceHalves<true>();
}

TEST(CudaSpecies, LimitedPureStripes) {
    if (!astro_cuda::available()) GTEST_SKIP();
    // The reference RK limiter requests periodic neighbors through HPX.
    char name[] = "cuda_species";
    char mask[] = "--hpx:use-process-mask";
    char* argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=2097152"};
    auto const run = [](int, char**) {
        checkStep<2, 3, Rk3Stage3<double>, true>(3);
        checkStep<2, 3, Ader, true>(3);
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

}    // namespace
