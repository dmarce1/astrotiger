#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "ader.hpp"
#include "cuda_backend.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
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

template <int D, int P, typename Integrator>
void checkStep(int count) {
    SCOPED_TRACE(::testing::Message() << "D=" << D << " P=" << P << " species=" << count);
    // Odd extents exercise incomplete CUDA blocks and host SIMD tails.
    // Seven cubed cells force two tiles for the quadratic space-time predictor.
    constexpr int width = D == 3 && P == 3 ? 7 : 5;
    using Grid = HyperSubgrid<double, D, width, P, Integrator, EulerStateHLLC, Degree::total>;
    ScopedMode const cpu(Mode::cpu);
    Grid host;
    host.initialize(gas<D>);
    host.initializeSpecies(count, mixture);
    std::vector<double> const initial(host.species().begin(), host.species().end());
    auto device = host;
    constexpr double dt = 1. / 1024;
    auto const start = astro_cuda::transfers();
    ASSERT_EQ(host.template advanceHydro<false>(0., dt), dt);
    auto const before = astro_cuda::transfers();
    EXPECT_EQ(before.uploads, start.uploads);
    EXPECT_EQ(before.downloads, start.downloads);
    {
        ScopedMode const gpu(Mode::gpu);
        ASSERT_EQ(device.template advanceHydro<false>(0., dt), dt);
    }
    // Check both paths. A face-only offload would also produce transfers.
    // Each periodic cell has one outgoing face per axis. ADER also returns
    // the space-time predictor, while first order has no volume terms.
    constexpr bool aderStep = std::is_same_v<Integrator, Ader>;
    constexpr int steps = aderStep ? 1 : Integrator::stageCount();
    constexpr int faces = D * kModeSize<D - 1, P>;
    constexpr int volume = P == 1 ? 0 : kModeSize<D, P> + (aderStep ? kModeSize<D + 1, P> : 0);
    auto const after = astro_cuda::transfers();
    EXPECT_GT(after.uploads, before.uploads);
    EXPECT_EQ(after.bytesToHost - before.bytesToHost,
        initial.size() * sizeof(double) * steps * (faces + volume));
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

}    // namespace
