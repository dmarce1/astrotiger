#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <numbers>
#include <string>
#include <type_traits>

#include <gtest/gtest.h>

#include "ader.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "cuda_radiation.hpp"
#include "cuda_weno.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "options.hpp"
#include "radiation_state.hpp"
#include "runge_kutta.hpp"
#include "srhd_state.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;
using RK = Rk3Stage3<double>;

struct CudaWenoUniform : testing::Test {
    std::string const saved = globalOptions.hydro.reconstruction;
    void SetUp() override {
        if (!astro_cuda::available())
            GTEST_SKIP();
        globalOptions.hydro.reconstruction = "weno";
    }
    void TearDown() override {
        globalOptions.hydro.reconstruction = saved;
    }
};

// The conserved rows are the D momenta, density and total energy (E-D
// for SRHD). Euler's auxiliary entropy tracer is synchronized separately.
template <int D>
auto integrals(auto const& fields) {
    std::array<long double, D + 2> result{};
    for (int f = 0; f < D + 2; ++f) {
        for (double const x : fields[f][0])
            result[f] += x;
        result[f] /= fields[f][0].size();
    }
    return result;
}

template <int D, class Gas>
void checkEndpoint(auto const& reference, auto const& device, auto const& initial) {
    auto const final = integrals<D>(device);
    for (int f = 0; f < D + 2; ++f)
        EXPECT_NEAR(initial[f], final[f], 3.e-13) << "field " << f;
    constexpr int modes = kModeSize<D, 3>;
    double worst = 0.;
    for (std::size_t i = 0; i < device[0][0].size(); ++i) {
        Gas mean;
        std::array<Gas, kSquareSize<D, 3>> controls;
        for (int f = 0; f < Gas::fieldCount(); ++f) {
            std::array<double, modes> coefficients;
            for (int m = 0; m < modes; ++m) {
                double const a = reference[f][m][i], b = device[f][m][i];
                ASSERT_TRUE(std::isfinite(a) && std::isfinite(b)) << i << " " << f << " " << m;
                worst = std::max(worst, std::abs(a - b) / std::max(1., std::abs(a)));
                coefficients[m] = b;
            }
            mean[f] = coefficients[0];
            auto const row = dgLegendre2Bernstein<double, D, 3>(coefficients);
            for (std::size_t j = 0; j < controls.size(); ++j)
                controls[j][f] = row[j];
        }
        ASSERT_TRUE(mean.sanityCheck()) << "mean in cell " << i;
        ASSERT_GT(mean.getPressure(), 0.) << "mean in cell " << i;
        for (auto const& u : controls) {
            ASSERT_TRUE(u.sanityCheck()) << "control in cell " << i;
            ASSERT_GT(u.getPressure(), 0.) << "control in cell " << i;
        }
    }
    EXPECT_LT(worst, 3.e-12);
}

TEST_F(CudaWenoUniform, M1TransportUsesMeanDerivative) {
    ScopedMode const host(Mode::cpu);
    HyperSubgrid<double, 2, 7, 3, ImexTransport<3>, RadiationState> grid;
    grid.initialize([](auto const &x) {
        return RadiationState<double, 2>({.12, -.1, 1. + .1 * std::sin(6. * x[1] + x[0])});
    });
    double const dt = .2 * grid.beginStep();
    for (double depth : {0., 1.e4}) {
        auto const stage = [&](Mode mode) {
            ScopedMode const run(mode);
            grid.prepareStage(0);
            return grid.stageDerivative(dt, 0, depth);
        };
        auto const expected = stage(Mode::cpu);
        auto const steps = astro_cuda::radiationSteps();
        auto const blocks = astro_cuda::weno::completedBlocks();
        auto const actual = stage(Mode::gpu);
        EXPECT_EQ(astro_cuda::radiationSteps(), steps + 1);
        EXPECT_EQ(astro_cuda::weno::completedBlocks(), blocks + 1);
        for (int f = 0; f < 3; ++f) {
            for (std::size_t i = 0; i < actual[f][0].size(); ++i) {
                EXPECT_NEAR(actual[f][0][i], expected[f][0][i], 2.e-13);
                for (int m = 1; m < kModeSize<2, 3>; ++m)
                    EXPECT_EQ(actual[f][m][i], 0.);
            }
        }
    }
}

struct Counts {
    std::size_t blocks = astro_cuda::weno::completedBlocks();
    std::size_t batches = astro_cuda::hydro::completedBatches();

    void checkHost() const {
        EXPECT_EQ(astro_cuda::weno::completedBlocks(), blocks);
        EXPECT_EQ(astro_cuda::hydro::completedBatches(), batches);
    }
    void checkDevice() const {
        EXPECT_GT(astro_cuda::weno::completedBlocks(), blocks);
        EXPECT_GT(astro_cuda::hydro::completedBatches(), batches);
    }
};

template <int D, class Method, template <typename, int> class Model = EulerStateHLLC>
void compareUniform() {
    using Gas = Model<double, D>;
    static_assert(astro_cuda::hydro::uniformSupported<D, Gas>);
    // Odd widths exercise incomplete SIMD rows and CUDA block tails.
    constexpr int width = D == 2 ? 9 : 5;
    using Grid = HyperSubgrid<double, D, width, 3, Method, Model>;
    ScopedMode const host(Mode::cpu);
    Grid cpu;
    cpu.initialize([](std::array<double, D> const& x) {
        constexpr double k = 2 * std::numbers::pi;
        double phase = x[0] + x[1];
        if constexpr (D == 3)
            phase -= x[2];
        double const rho = 1. + .15 * std::sin(k * phase);
        double const p = 1. + .07 * std::cos(k * (x[0] - x[1]));
        std::array<double, D> v{.21 + .04 * std::cos(k * x[1]), -.13 + .02 * std::sin(k * x[0])};
        if constexpr (D == 3)
            v[2] = .17 + .03 * std::sin(k * (x[1] + x[2]));
        if constexpr (requires { Gas::kSRHD; }) {
            return Gas::fromPrimitive(rho, v, p);
        } else {
            Gas gas;
            gas.setDensity(rho);
            double const thermal = p * Gas::kInverseGammaMinusOne;
            double energy = thermal;
            for (int d = 0; d < D; ++d) {
                gas.setMomentum(d, rho * v[d]);
                energy += .5 * rho * v[d] * v[d];
            }
            gas.setEnergy(energy);
            gas.setTau(Gas::entropyTracer(thermal));
            return gas;
        }
    });
    auto gpu = cpu;
    auto const initial = integrals<D>(cpu.state());
    double const first = cpu.state()[D][0][0];
    constexpr double dt = .001;
    // Exercise individual stage calls first, retaining their writable
    // endpoint to model a host-side source before the next full step.
    auto const step = [&](Grid& grid, Mode mode) -> auto& {
        ScopedMode const dispatch(mode);
        grid.beginStep();
        if constexpr (std::is_same_v<Method, Ader>) {
            return grid.aderStep(dt);
        } else {
            for (int stage = 0; stage < Method::stageCount(); ++stage)
                grid.subStep(dt, stage);
            return grid.endStep();
        }
    };
    Counts const cold;
    auto& expected = step(cpu, Mode::cpu);
    cold.checkHost();
    auto& actual = step(gpu, Mode::gpu);
    cold.checkDevice();
    checkEndpoint<D, Gas>(expected, actual, initial);
    EXPECT_GT(std::abs(actual[D][0][0] - first), 1.e-9);

    // Opposite mean changes at periodic corners leave the integral and
    // entropy untouched. An old resident mirror must still be invalidated.
    for (auto* fields : {&expected, &actual}) {
        auto& density = (*fields)[D][0];
        density[0] += .025;
        density[density.size() - 1] -= .025;
    }
    Counts const warm;
    double const next = cpu.advanceHydro(dt, 1.75 * dt);
    warm.checkHost();
    ASSERT_GT(next, 0.);
    {
        ScopedMode const device(Mode::gpu);
        ASSERT_EQ(gpu.advanceHydro(dt, 1.75 * dt), next);
    }
    warm.checkDevice();
    checkEndpoint<D, Gas>(cpu.state(), gpu.state(), initial);
}

TEST_F(CudaWenoUniform, Euler2dRk) {
    compareUniform<2, RK>();
}

TEST_F(CudaWenoUniform, Euler3dRk) {
    compareUniform<3, RK>();
}

TEST_F(CudaWenoUniform, Euler2dAder) {
    compareUniform<2, Ader>();
}

TEST_F(CudaWenoUniform, Euler3dAder) {
    compareUniform<3, Ader>();
}

TEST_F(CudaWenoUniform, Srhd2dRkHll) {
    compareUniform<2, RK, SRHDStateHLL>();
}

TEST_F(CudaWenoUniform, Srhd2dRkHllc) {
    compareUniform<2, RK, SRHDStateHLLC>();
}

}    // namespace
