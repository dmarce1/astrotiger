#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "cuda_backend.hpp"
#include "cuda_radiation.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "radiation_state.hpp"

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
    auto *first = octant[cell(0, 0, 0)].data();
    ASSERT_TRUE(astro_cuda::radiationTransport(rank<State>, {{h, h, h}, n % 2}, first, first,
        steps, dt, 1 / (1 + chi * dt), chi, astro_cuda::angularRule(rank<State>)));
    for (int k = n / 2; k < n; ++k) {
        for (int j = n / 2; j < n; ++j) {
            for (int i = n / 2; i < n; ++i) {
                auto const &expected = full[i + n * (j + n * k)];
                auto const &result = octant[cell(i - n / 2, j - n / 2, k - n / 2)];
                for (std::size_t f = 0; f < expected.size(); ++f) {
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
    for (int n : {3, 4}) {
        SCOPED_TRACE(n);
        compareOctant<M1>(n);
        compareOctant<M2>(n);
        compareOctant<M3>(n);
    }
}

template <int D>
void compareDg() {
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
        auto const actual = derivative(Mode::gpu);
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
}

TEST(CudaRadiation, M1ModalDerivativeThinAndThick) {
    if (!astro_cuda::available()) {
        GTEST_SKIP() << "CUDA device unavailable";
    }
    compareDg<2>();
    compareDg<3>();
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

}    // namespace
