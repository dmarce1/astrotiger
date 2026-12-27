#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "cuda_backend.hpp"
#include "cuda_radiation.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "radiation_state.hpp"
#include "scattering.hpp"
#include "simd.hpp"

namespace {

using astro_cuda::Mode;
using astro_cuda::ScopedMode;
using M1 = RadiationState<double, 3>;
using radiation::M2;
using radiation::M3;

template <class State>
constexpr int rank = std::is_same_v<State, M1> ? 1 : std::is_same_v<State, M2> ? 2 : 3;

template <class State>
void hostStep(std::vector<State> &u, int n, double dt, double chi) {
    ScopedMode const cpu(Mode::cpu);
    std::size_t const width = n;
    std::array const shape{width, width, width};
    std::vector<State> next(u.size());
    if constexpr (rank<State> == 1) {
        next = u;
        for (int d = 0, stride = 1; d < 3; ++d, stride *= n) {
            for (int i = 0; i < n * n * n; ++i) {
                int const j = i / stride % n == n - 1 ? i - (n - 1) * stride : i + stride;
                auto const flux = solveRiemannProblem(u[i], u[j], d, chi);
                for (int f = 0; f < 4; ++f) {
                    next[i][f] -= dt * flux[f];
                    next[j][f] += dt * flux[f];
                }
            }
        }
        for (auto &cell : next) {
            for (int d = 0; d < 3; ++d) {
                cell[d] /= 1 + chi * dt;
            }
        }
    } else if constexpr (rank<State> == 2) {
        radiation::transportM2(u, next, shape, 1, dt, chi, 1);
    } else {
        radiation::transportM3(u, next, shape, 1, dt, chi, 1);
    }
    u.swap(next);
}

// Compare an in-place, halo-padded device octant against a full periodic
// reference cube. A direct call with ASSERT_TRUE rules out a hidden fallback.
template <class State>
void compareOctant(int n) {
    int const h = (n + 1) / 2, pitch = h + 2;
    std::vector<State> full(n * n * n), octant(pitch * pitch * pitch);
    auto const cell = [pitch](int x, int y, int z) {
        return x + 1 + pitch * (y + 1 + pitch * (z + 1));
    };
    for (int k = 0; k < n; ++k) {
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i) {
                int const x = std::abs(2 * i + 1 - n);
                int const y = std::abs(2 * j + 1 - n);
                int const z = std::abs(2 * k + 1 - n);
                double const e = 1 + 0.001 * (x + 2 * y + 3 * z);
                auto &u = full[i + n * (j + n * k)];
                if constexpr (rank<State> == 1) {
                    u = M1({0, 0, 0, e});
                } else {
                    u = {e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
                }
                octant[cell(x / 2, y / 2, z / 2)] = u;
            }
        }
    }
    constexpr double dt = 0.21, chi = 4.5;
    constexpr int steps = 3;
    for (int step = 0; step < steps; ++step) {
        hostStep(full, n, dt, chi);
    }
    std::vector<State> packed(h * h * h);
    for (int k = 0; k < h; ++k)
        for (int j = 0; j < h; ++j)
            for (int i = 0; i < h; ++i)
                packed[i + h * (j + h * k)] = octant[cell(i, j, k)];
    auto *first = octant[cell(0, 0, 0)].data();
    auto const before = astro_cuda::transfers();
    ASSERT_TRUE(astro_cuda::radiationTransport(rank<State>, {{h, h, h}, n % 2}, first, first,
        steps, dt, 1 / (1 + chi * dt), chi, astro_cuda::angularRule(rank<State>)));
    auto const after = astro_cuda::transfers();
    EXPECT_EQ(after.downloads - before.downloads, rank<State> == 1 ? 1u : 2u);
    EXPECT_EQ(after.bytesToHost - before.bytesToHost, h * h * h * sizeof(State) +
        (rank<State> == 1 ? 0 : sizeof(int)));
    astro_cuda::RadiationGrid const grid{{h, h, h}, n % 2, true};
    auto const rule = astro_cuda::angularRule(rank<State>);
    if constexpr (rank<State> > 1) {
        auto input = packed;
        astro_cuda::GrayWorkspace workspace;
        for (int step = 0; step < steps; ++step)
            ASSERT_TRUE(workspace.step(rank<State>, grid, input.data(), input.data(),
                dt, 1 / (1 + chi * dt), rule));
        for (int k = 0; k < h; ++k)
            for (int j = 0; j < h; ++j)
                for (int i = 0; i < h; ++i)
                    EXPECT_EQ(input[i + h * (j + h * k)], octant[cell(i, j, k)]);
    }
    ASSERT_TRUE(astro_cuda::radiationTransport(rank<State>, grid, packed.data(), packed.data(),
        steps, dt, 1 / (1 + chi * dt), chi, rule));
    for (int k = n / 2; k < n; ++k) {
        for (int j = n / 2; j < n; ++j) {
            for (int i = n / 2; i < n; ++i) {
                auto const &expected = full[i + n * (j + n * k)];
                auto const &result = octant[cell(i - n / 2, j - n / 2, k - n / 2)];
                auto const &compact = packed[i - n / 2 + h * (j - n / 2 + h * (k - n / 2))];
                for (std::size_t f = 0; f < expected.size(); ++f) {
                    EXPECT_EQ(compact[f], result[f]);
                    EXPECT_NEAR(result[f], expected[f], 2e-13) << i << ',' << j << ',' << k << ',' << f;
                }
            }
        }
    }
}

TEST(CudaRadiation, ResidentOddAndEvenOctantsAgreeWithFullPeriodicCubes) {
    if (!astro_cuda::available()) {
        GTEST_SKIP() << "CUDA device unavailable";
    }
    for (int n : {2, 3, 4, 9}) {
        SCOPED_TRACE(n);
        compareOctant<M1>(n);
        compareOctant<M2>(n);
        compareOctant<M3>(n);
    }
}

template <int D>
void compareDg() {
    ScopedMode const initializeOnHost(Mode::cpu);
    constexpr int width = 5;
    using Grid = HyperSubgrid<double, D, width, 3, ImexTransport<3>, RadiationState>;
    Grid grid;
    grid.initialize([](auto const &x) {
        std::array<double, D + 1> u{};
        u[D] = 1;
        for (int d = 0; d < D; ++d) {
            u[d] = .09 * std::sin(4 * x[d] + d);
            u[D] += .03 * std::cos(5 * x[d] + 2 * d);
        }
        return RadiationState<double, D>(u);
    });
    double const dt = .7 * grid.beginStep();
    for (double depth : {0., 1.e4}) {
        auto const derivative = [&](Mode mode) {
            ScopedMode const select(mode);
            grid.prepareStage(0);
            return grid.stageDerivative(dt, 0, depth);
        };
        auto const completed = astro_cuda::radiationSteps();
        auto const expected = derivative(Mode::cpu);
        auto const before = astro_cuda::transfers();
        auto const actual = derivative(Mode::gpu);
        auto const after = astro_cuda::transfers();
        bool const cold = depth == 0;
        EXPECT_EQ(after.uploads - before.uploads, 1u + cold);
        EXPECT_EQ(after.bytesToDevice - before.bytesToDevice,
            actual[0][0].size() * sizeof(astro_cuda::RadiationModes<D>) +
                cold * sizeof(astro_cuda::hydro::Basis<D>));
        ASSERT_EQ(astro_cuda::radiationSteps(), completed + 1);
        double worst = 0;
        for (int f = 0; f <= D; ++f) {
            for (int m = 0; m < astro_cuda::RadiationModes<D>::modes; ++m) {
                for (std::size_t i = 0; i < actual[f][m].size(); ++i) {
                    double const diff = std::abs(actual[f][m][i] - expected[f][m][i]);
                    ASSERT_TRUE(std::isfinite(diff));
                    worst = std::max(worst, diff);
                }
            }
        }
        EXPECT_LT(worst, 2.e-13) << D << "D, depth " << depth;
    }
    ScopedMode const device(Mode::gpu);
    ASSERT_TRUE(grid.tryCudaScattering(.001, .2, 0, 2));
    auto const before = astro_cuda::transfers();
    grid.enforceRealizability();
    EXPECT_EQ(astro_cuda::transfers().uploads - before.uploads, 2u);
    grid.enforceRealizability();
    EXPECT_EQ(astro_cuda::transfers().uploads - before.uploads, 3u);
}

TEST(CudaRadiation, M1ModalDerivativeThinAndThick) {
    if (!astro_cuda::available()) {
        GTEST_SKIP() << "CUDA device unavailable";
    }
    compareDg<2>();
    compareDg<3>();
}

template <int D>
void splitScratch() {
    using Cell = astro_cuda::RadiationModes<D>;
    using Cache = astro_cuda::M1Cache<D>;
    auto basis = astro_cuda::hydro::basis<D>();
    Cache cache;
    std::unique_ptr<double[]> scales;
    for (int width : {3, 5, 3}) {
        int const count = width * width * (D == 3 ? width : 1);
        std::vector<Cell> input(count), actual(count), expected(count);
        for (int i = 0; i < count; ++i)
            input[i].value[D][0] = 1. + .01 * i;
        auto const run = [&](Cache &owner, bool cold) {
            auto const before = astro_cuda::transfers();
            ASSERT_TRUE(owner.run(basis, input.data(), actual.data(), scales, width, count, .01, 0));
            EXPECT_EQ(astro_cuda::transfers().uploads - before.uploads, 1u + cold);
            EXPECT_FALSE(scales);
            ASSERT_TRUE(astro_cuda::radiationDerivative(basis, input.data(), expected.data(),
                scales, width, count, .01, 0));
            EXPECT_EQ(std::memcmp(expected.data(), actual.data(), count * sizeof(Cell)), 0);
        };
        run(cache, true);
        input[0].value[0][0] = .08;
        run(cache, false);
        auto copy = cache;
        run(copy, true);
        auto moved = std::move(copy);
        run(moved, false);
        run(copy, true);
        copy = cache;
        run(copy, true);
        run(cache, false);

        // Mutate a used coefficient without changing the address.
        auto const original = actual;
        basis.derivative[0][0][0] += 1.;
        run(cache, true);
        EXPECT_NE(std::memcmp(original.data(), actual.data(), count * sizeof(Cell)), 0);
        basis = astro_cuda::hydro::basis<D>();
        run(cache, true);
        EXPECT_EQ(std::memcmp(original.data(), actual.data(), count * sizeof(Cell)), 0);

        auto const completed = astro_cuda::radiationSteps();
        EXPECT_FALSE(cache.run(basis, input.data(), actual.data(), scales, width, count - 1, .01, 0));
        EXPECT_EQ(std::memcmp(original.data(), actual.data(), count * sizeof(Cell)), 0);
        input[0].value[D][0] = -1;
        EXPECT_FALSE(cache.run(basis, input.data(), actual.data(), scales, width, count, .01, 0));
        EXPECT_EQ(astro_cuda::radiationSteps(), completed);
        EXPECT_EQ(std::memcmp(original.data(), actual.data(), count * sizeof(Cell)), 0);
        input[0].value[D][0] = 1.;
        run(cache, true);
        EXPECT_TRUE(cache.run(basis, input.data(), nullptr, scales, width, count, 0., 0.));
        run(cache, false);
    }
}

TEST(CudaRadiation, SplitM1ScratchOwnershipBasisAndRetry) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    splitScratch<2>();
    splitScratch<3>();
}

void compareModes(auto const &actual, auto const &expected, double tolerance) {
    double worst = 0;
    for (std::size_t f = 0; f < actual.size(); ++f) {
        for (std::size_t m = 0; m < actual[f].size(); ++m) {
            for (std::size_t i = 0; i < actual[f][m].size(); ++i) {
                double const diff = std::abs(actual[f][m][i] - expected[f][m][i]);
                ASSERT_TRUE(std::isfinite(diff));
                worst = std::max(worst, diff);
            }
        }
    }
    EXPECT_LE(worst, tolerance);
}

TEST(CudaRadiation, ReorderedFaceNodesPreserve3DTransport) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    ScopedMode const select(Mode::gpu);
    auto const &basis = astro_cuda::hydro::basis<3>();
    auto reversed = basis;
    // Reverse the face quadrature and its projection weights together.
    // This also exchanges endpoints supplied by different warps.
    for (auto &axis : reversed.endpoint)
        for (auto &side : axis)
            std::reverse(side, side + basis.faceNodes);
    for (auto &row : reversed.project)
        std::reverse(row, row + basis.faceNodes);

    constexpr int width = 3, count = width * width * width;
    using Grid = std::array<std::array<std::array<double, count>, astro_cuda::RadiationModes<3>::modes>, 4>;
    Grid state{}, expected{}, actual{};
    for (int i = 0; i < count; ++i) {
        state[3][0][i] = 1 + .01 * i;
        for (int d = 0; d < 3; ++d) {
            state[d][0][i] = .02 * (d + 1);
            state[d][d + 1][i] = .001 * (i + d);
        }
    }
    auto copy = state;
    ASSERT_TRUE(astro_cuda::uniformM1(basis, state, expected, width, count, .02, 8.));
    ASSERT_TRUE(astro_cuda::uniformM1(reversed, copy, actual, width, count, .02, 8.));
    compareModes(actual, expected, 2.e-13);
    ASSERT_TRUE(astro_cuda::uniformScattering(basis, state, width, count, 1., .01, 8., 8., 2, .005));
    ASSERT_TRUE(astro_cuda::uniformScattering(reversed, copy, width, count, 1., .01, 8., 8., 2, .005));
    compareModes(copy, state, 2.e-12);
}

template <int D>
void compareScattering() {
    constexpr int width = 5, steps = 3;
    constexpr int count = D == 2 ? width * width : width * width * width;
    constexpr double dt = .03 / width, last = .625 * dt;
    using Grid = HyperSubgrid<double, D, width, 3, ImexTransport<3>, RadiationState>;
    Grid cpu, gpu;
    problems::Scattering<3, D> solver;
    for (double depth : {0., 1.5, 1.e4}) {
        SCOPED_TRACE(depth);
        auto const initialize = [depth](auto const &x) {
            std::array<double, D + 1> u{};
            u[D] = 1;
            for (int d = 0; d < D; ++d) {
                u[d] = .02 * std::sin(4 * x[d] + d) / (1 + depth);
                u[D] += .01 * std::cos(5 * x[d] + 2 * d);
            }
            return RadiationState<double, D>(u);
        };
        cpu.initialize(initialize);
        gpu.initialize(initialize);
        double const chi = depth * width;
        {
            ScopedMode const select(Mode::cpu);
            for (int k = 0; k < steps; ++k) {
                solver.advance(cpu, k + 1 == steps ? last : dt, chi, depth, 1.);
            }
        }
        auto const checkTransfers = [](auto before) {
            auto const after = astro_cuda::transfers();
            constexpr auto bytes = count * sizeof(astro_cuda::RadiationModes<D>);
            EXPECT_EQ(after.uploads - before.uploads, 2u);
            EXPECT_EQ(after.downloads - before.downloads, 2u);
            EXPECT_EQ(after.bytesToDevice - before.bytesToDevice,
                bytes + sizeof(astro_cuda::hydro::Basis<D>));
            EXPECT_EQ(after.bytesToHost - before.bytesToHost, bytes + sizeof(int));
        };
        auto const completed = astro_cuda::radiationSteps();
        ScopedMode const select(Mode::gpu);
        auto before = astro_cuda::transfers();
        ASSERT_TRUE(gpu.tryCudaScattering(dt, chi, depth, steps, last));
        EXPECT_EQ(astro_cuda::radiationSteps(), completed + 4 * steps);
        checkTransfers(before);
        compareModes(gpu.state(), cpu.state(), 2.e-12);

        // The ordinary driver should also use one upload of the current
        // modes, even though its four stages still run separately.
        {
            ScopedMode const host(Mode::cpu);
            solver.advance(cpu, 2 * dt, chi, depth, 2.);
        }
        before = astro_cuda::transfers();
        solver.advance(gpu, 2 * dt, chi, depth, 2.);
        EXPECT_EQ(astro_cuda::radiationSteps(), completed + 4 * (steps + 1));
        checkTransfers(before);
        compareModes(gpu.state(), cpu.state(), 2.e-12);
    }
}

TEST(CudaRadiation, ResidentScatteringAcrossStagesAndSteps) {
    if (!astro_cuda::available()) {
        GTEST_SKIP() << "CUDA device unavailable";
    }
    compareScattering<2>();
    compareScattering<3>();
}

template <int D>
void limitedStage() {
    using Grid = HyperSubgrid<double, D, 5, 3, ImexTransport<3>, RadiationState>;
    auto const initial = [](auto const &) {
        std::array<double, D + 1> u{};
        u[D] = 1;
        return RadiationState<double, D>(u);
    };
    Grid saved;
    saved.initialize(initial);
    saved.beginStep();
    auto &u = saved.prepareStage(0);
    // Lobatto nodes are admissible, but a central Bernstein control
    // violates the joint flux bound. The mixed mode checks axis order.
    u[0][D + 1][0] = u[1][D + 1][0] = .4;
    u[D][D + 1][0] = .05;
    u[0][D + 2][0] = .013;
    u[0][D + 1][7] = -.31;
    u[1][D + 1][7] = .47;
    constexpr double dt = .001;
    auto cpu = saved, gpu = saved;
    {
        ScopedMode const host(Mode::cpu);
        cpu.enforceRealizability();
    }
    ScopedMode const device(Mode::gpu);
    auto const copies = astro_cuda::transfers();
    gpu.enforceRealizability();
    EXPECT_EQ(astro_cuda::transfers().downloads - copies.downloads, 2u);
    EXPECT_LT(cpu.state()[0][D + 1][0], .4);
    compareModes(gpu.state(), cpu.state(), 5.e-14);

    // The host may have cached a stage source before requesting the
    // derivative. It must receive exactly the same nonconstant-mode scale.
    auto derivative = [&](Grid &grid, Mode mode, std::vector<double> &scales) {
        ScopedMode const select(mode);
        grid = saved;
        return grid.stageDerivativeWithScaling(dt, 0,
            [&](std::size_t i, auto const &theta) {
                cell_simd::store(scales.data() + i, theta);
            });
    };
    std::vector<double> a(u[0][0].size(), 1.), b = a;
    auto const before = astro_cuda::radiationSteps();
    auto const expected = derivative(cpu, Mode::cpu, a);
    auto const actual = derivative(gpu, Mode::gpu, b);
    EXPECT_EQ(astro_cuda::radiationSteps(), before + 1);
    EXPECT_LT(a[0], 1.);
    EXPECT_LT(a[7], 1.);
    for (std::size_t i = 0; i < a.size(); ++i)
        EXPECT_NEAR(a[i], b[i], 5.e-14) << i;
    compareModes(actual, expected, 1.e-12);
    compareModes(gpu.state(), cpu.state(), 5.e-14);

    for (double chi : {0., 8.}) {
        cpu = gpu = saved;
        problems::Scattering<3, D> solver;
        {
            ScopedMode const host(Mode::cpu);
            for (int k = 0; k < 2; ++k)
                solver.advance(cpu, dt, chi, chi / 5, 1.);
        }
        auto const start = astro_cuda::transfers();
        ASSERT_TRUE(gpu.tryCudaScattering(dt, chi, chi / 5, 2));
        auto const finish = astro_cuda::transfers();
        EXPECT_EQ(finish.uploads - start.uploads, 2u);
        EXPECT_EQ(finish.downloads - start.downloads, 2u);
        compareModes(gpu.state(), cpu.state(), 2.e-12);
    }
}

TEST(CudaRadiation, BernsteinConeLimiterScalesStateAndSourceOnDevice) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    limitedStage<2>();
    limitedStage<3>();
}

template <int D>
void scatteringRetries() {
    using Grid = HyperSubgrid<double, D, 5, 3, ImexTransport<3>, RadiationState>;
    Grid grid;
    ScopedMode const select(Mode::gpu);
    auto const completed = astro_cuda::radiationSteps();
    grid.initialize([](auto const &) {
        std::array<double, D + 1> state{};
        state[D] = 1;
        return RadiationState<double, D>(state);
    });
    double const limit = grid.beginStep();
    auto const start = grid.state();
    EXPECT_FALSE(grid.tryCudaScattering(2 * limit, 0, 0));
    compareModes(grid.state(), start, 0);
    auto &u = grid.prepareStage(0);
    u[D][0][0] = -1;
    auto const invalid = u;
    EXPECT_FALSE(grid.tryCudaScattering(.001, 0, 0, 2));
    EXPECT_EQ(astro_cuda::radiationSteps(), completed);
    compareModes(grid.state(), invalid, 0);
    grid.prepareStage(0)[D][0][0] = 1;
    EXPECT_TRUE(grid.tryCudaScattering(.001, 0, 0, 2));
    EXPECT_EQ(astro_cuda::radiationSteps(), completed + 8);
}

TEST(CudaRadiation, ResidentScatteringPreservesInvalidMeanAndCflRetries) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    scatteringRetries<2>();
    scatteringRetries<3>();
}

template <class State>
void checkGrayScattering() {
    constexpr std::array<std::size_t, 3> shape{1, 4, 1};
    // A beam would trigger host fallback. This positive distribution
    // has a small enough Pxx to resolve a one-ulp isotropic contribution.
    State const cell{3., 0., 0., 0., .125, 0., 0., 1.4375};
    std::vector<State> input(4, cell), host(4), device(4);
    astro_cuda::GrayWorkspace workspace;
    auto const step = [&](Mode mode, double depth, auto& output, astro_cuda::GrayWorkspace *work) {
        ScopedMode const select(mode);
        if constexpr (rank<State> == 2) {
            radiation::transportM2(input, output, shape, 1., .25, 4 * depth, 1., work);
        } else {
            radiation::transportM3(input, output, shape, 1., .25, 4 * depth, 1., work);
        }
    };
    for (double const depth : {0., 0x1p-55, .4, 1.e200}) {
        SCOPED_TRACE(depth);
        auto const before = astro_cuda::radiationSteps();
        step(Mode::cpu, depth, host, nullptr);
        ASSERT_EQ(astro_cuda::radiationSteps(), before);
        for (bool const reuse : {false, true}) {
            step(Mode::gpu, depth, device, reuse ? &workspace : nullptr);
            ASSERT_EQ(astro_cuda::radiationSteps(), before + (reuse ? 2 : 1));
            for (std::size_t i = 0; i < device.size(); ++i) {
                EXPECT_DOUBLE_EQ(device[i][0], 3.);
                EXPECT_DOUBLE_EQ(device[i][4], (.125 + depth) / (1 + depth));
                if (depth == 0x1p-55) {
                    EXPECT_GT(host[i][4], cell[4]);
                    EXPECT_GT(device[i][4], cell[4]);
                }
                for (std::size_t f = 0; f < cell.size(); ++f) {
                    EXPECT_NEAR(device[i][f], host[i][f], 2.e-13);
                }
            }
        }
    }
}

TEST(CudaRadiation, GrayScatteringPreservesThinPressureOnDevice) {
    if (!astro_cuda::available()) {
        GTEST_SKIP();
    }
    checkGrayScattering<M2>();
    checkGrayScattering<M3>();
}

template <class State>
void comparePeriodic() {
    constexpr std::array<std::size_t, 3> shape{5, 1, 3};
    std::vector<State> input(15), expected(15), actual(15);
    for (std::size_t i = 0; i < input.size(); ++i) {
        double const e = 1 + .02 * i;
        auto &u = input[i];
        u = {e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
        for (std::size_t f = 1; f < u.size(); ++f) {
            u[f] += 0.0002 * std::sin(i + 1.2 * f);
        }
    }
    // Smooth non-isotropic intensity 1 + 0.75*x + 0.5*P2(x), next to vacuum.
    input[0] = {};
    input[1] = {1, .25, 0, 0, .4, 0, 0, .3, 0};
    if constexpr (rank<State> == 3) {
        input[1][9] = .15;
        input[1][12] = .05;
    }
    auto const run = [&](Mode mode, auto &output) {
        ScopedMode const select(mode);
        if constexpr (rank<State> == 2) {
            radiation::transportM2(input, output, shape, 1, .8, 2., 4.);
        } else {
            radiation::transportM3(input, output, shape, 1, .8, 2., 4.);
        }
    };
    auto const completed = astro_cuda::radiationSteps();
    run(Mode::cpu, expected);
    ASSERT_EQ(astro_cuda::radiationSteps(), completed);
    run(Mode::gpu, actual);
    ASSERT_EQ(astro_cuda::radiationSteps(), completed + 1);
    for (std::size_t i = 0; i < input.size(); ++i) {
        for (std::size_t f = 0; f < input[i].size(); ++f) {
            EXPECT_NEAR(actual[i][f], expected[i][f], 2e-13) << i << ',' << f;
        }
    }
    // A beam must go to the analytic CPU branch, leaving the destination
    // unchanged until the whole step succeeds.
    input[2] = {1, 1, 0, 0, 1};
    if constexpr (rank<State> == 3) {
        input[2][9] = 1;
    }
    auto const before = actual;
    EXPECT_FALSE(astro_cuda::radiationTransport(rank<State>, {{5, 1, 3}}, input.data(),
        actual.data(), 1, .2, 1 / 1.4, 0, astro_cuda::angularRule(rank<State>)));
    EXPECT_EQ(actual, before);
    run(Mode::cpu, expected);
    run(Mode::gpu, actual);
    EXPECT_EQ(actual, expected);
    EXPECT_EQ(astro_cuda::radiationSteps(), completed + 1);

    input[2] = input[1];
    input[2].back() = std::numeric_limits<double>::infinity();
    EXPECT_THROW(run(Mode::gpu, actual), std::domain_error);
    EXPECT_EQ(astro_cuda::radiationSteps(), completed + 1);
}

TEST(CudaRadiation, AnisotropicPeriodicTransportAndBoundaryFallback) {
    if (!astro_cuda::available()) {
        GTEST_SKIP() << "CUDA device unavailable";
    }
    comparePeriodic<M2>();
    comparePeriodic<M3>();
}

template <class State>
void checkWorkspace(astro_cuda::GrayWorkspace &workspace, bool cold) {
    constexpr int order = rank<State>;
    auto rule = astro_cuda::angularRule(order);
    std::size_t const length = 3 * (rule.n / 2) + 4 * rule.n;
    std::vector<double> table(rule.data, rule.data + length);
    rule.data = table.data();
    std::vector<State> input(24), actual(24), expected(24);
    for (std::size_t i = 0; i < input.size(); ++i) {
        double const e = 1. + .01 * i;
        input[i] = {e, .001, 0, 0, e / 3, 0, 0, e / 3, 0};
    }
    auto const run = [&](auto &owner, int x, int y, bool first) {
        astro_cuda::RadiationGrid const grid{{x, y, 1}};
        auto const before = astro_cuda::transfers();
        ASSERT_TRUE(owner.step(order, grid, input.data(), actual.data(), .15, .9, rule));
        auto const after = astro_cuda::transfers();
        EXPECT_EQ(after.uploads - before.uploads, first ? 3u : 1u);
        EXPECT_EQ(after.bytesToDevice - before.bytesToDevice,
            x * y * sizeof(State) + first * (length * sizeof(double) + sizeof(int)));
        EXPECT_EQ(after.downloads - before.downloads, 2u);
        ASSERT_TRUE(astro_cuda::radiationTransport(order, grid, input.data(), expected.data(),
            1, .15, .9, 0, rule));
        EXPECT_EQ(std::memcmp(actual.data(), expected.data(), x * y * sizeof(State)), 0);
    };
    run(workspace, 4, 6, cold);
    input[3][1] = -.002;
    run(workspace, 6, 4, false);
    auto moved = std::move(workspace);
    run(moved, 4, 6, false);
    run(workspace, 4, 6, true);
    workspace = std::move(moved);
    table[0] = std::nextafter(table[0], 1.);
    run(workspace, 4, 6, true);
    run(workspace, 4, 6, false);
    table[0] = astro_cuda::angularRule(order).data[0];
    run(workspace, 4, 6, true);
    run(workspace, 3, 4, true);
    run(workspace, 4, 6, true);

    auto const previous = actual;
    auto const completed = astro_cuda::radiationSteps();
    EXPECT_FALSE(workspace.step(order, {{4, 6, 1}, 0}, input.data(), actual.data(), .15, .9, rule));
    EXPECT_FALSE(workspace.step(order, {{4, 6, 1}, 1, true}, input.data(), actual.data(), .15, .9, rule));
    EXPECT_FALSE(workspace.step(order, {{4, 6, 1}, 2}, input.data(), actual.data(), .15, .9, rule));
    EXPECT_FALSE(workspace.step(order, {{4, 0, 1}}, input.data(), actual.data(), .15, .9, rule));
    EXPECT_FALSE(workspace.step(4, {{4, 6, 1}}, input.data(), actual.data(), .15, .9, rule));
    auto const smooth = input[0];
    input[0] = {1, 1, 0, 0, 1};
    if constexpr (order == 3)
        input[0][9] = 1;
    EXPECT_FALSE(workspace.step(order, {{4, 6, 1}}, input.data(), actual.data(), .15, .9, rule));
    EXPECT_EQ(actual, previous);
    EXPECT_EQ(astro_cuda::radiationSteps(), completed);
    input[0] = smooth;
    run(workspace, 4, 6, true);
}

TEST(CudaRadiation, GrayWorkspaceOwnershipShapeRuleAndRetry) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    static_assert(!std::is_copy_constructible_v<astro_cuda::GrayWorkspace>);
    astro_cuda::GrayWorkspace workspace;
    checkWorkspace<M2>(workspace, true);
    checkWorkspace<M3>(workspace, true);
    checkWorkspace<M2>(workspace, true);
    checkWorkspace<M2>(workspace, false);
}

}    // namespace
