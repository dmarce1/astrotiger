#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "../src/cuda_mhd_basis.hpp"
#include "amr_mhd.hpp"
#include "cuda_backend.hpp"
#include "mhd_problems.hpp"

namespace {
template <int D, int N>
void compare(MhdCleaning cleaning, RiemannSolver solver, bool refine, int width = 4) {
    struct Restore {
        MhdCleaning saved = globalOptions.hydro.mhdCleaning;
        RiemannSolver flux = globalOptions.hydro.mhdSolver;
        ~Restore() {
            globalOptions.hydro.mhdCleaning = saved;
            globalOptions.hydro.mhdSolver = flux;
        }
    } restore;
    globalOptions.hydro.mhdCleaning = cleaning;
    globalOptions.hydro.mhdSolver = solver;
    auto run = [&](astro_cuda::Mode mode) {
        astro_cuda::ScopedMode const scope(mode);
        amr::MHD<D, N> grid(width, 1);
        grid.initialize([](auto const &x) {
            if constexpr (D == 2)
                return mhd::alfvenWave(x);
            else
                return mhd::alfvenWave3D(x);
        }, [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);
        if (refine) {
            amr::Region<D> const corner(2);
            typename amr::MHD<D, N>::Layout layout;
            for (auto const &box : amr::subtract(amr::Region<D>(width), corner))
                layout.push_back({0, box});
            layout.push_back({1, amr::refine(corner)});
            grid.regrid(layout);
        }
        auto const before = grid.totals();
        auto const dt = grid.advance(0, 1, refine ? amr::TimeStepping::subcycle :
                                                   amr::TimeStepping::synchronized);
        auto const after = grid.totals();
        for (std::size_t f = 0; f < after.size(); ++f)
            EXPECT_NEAR(before[f], after[f], 2.e-12);
        if (cleaning == MhdCleaning::ct) {
            EXPECT_LT(grid.maxMagneticDivergence(), 2.e-12);
            EXPECT_LT(grid.maxNormalJump(), 2.e-12);
        }
        return std::pair(dt, std::move(grid));
    };
    auto const [dt, reference] = run(astro_cuda::Mode::cpu);
    auto const [step, actual] = run(astro_cuda::Mode::gpu);
    ASSERT_GT(dt, 0.);
    ASSERT_NEAR(dt, step, 1.e-14);
    ASSERT_EQ(reference.size(), actual.size());
    double largest = 0;
    for (std::size_t p = 0; p < reference.size(); ++p) {
        if (cleaning == MhdCleaning::ct) {
            // The projected magnetic modes omit the highest curl modes.
            // Compare every evolved potential DOF, including edge traces.
            auto const &x = reference.potential(p);
            auto const &y = actual.potential(p);
            ASSERT_EQ(x.size(), y.size());
            for (std::size_t c = 0; c < x.size(); ++c)
                for (std::size_t k = 0; k < x[c].size(); ++k) {
                    ASSERT_TRUE(std::isfinite(y[c][k]));
                    largest = std::max(largest, std::abs(x[c][k] - y[c][k]));
                }
        }
        for (int f = 0; f < 9; ++f)
            for (std::size_t m = 0; m < reference.state(p)[f].size(); ++m) {
                auto const &x = reference.state(p)[f][m];
                auto const &y = actual.state(p)[f][m];
                for (std::size_t c = 0; c < x.size(); ++c) {
                    ASSERT_TRUE(std::isfinite(y[c]));
                    largest = std::max(largest, std::abs(x[c] - y[c]));
                }
            }
    }
    EXPECT_LT(largest, 2.e-11);
}

TEST(CudaMhd, DirectBatchAcceptsPhysicalStatesAndMatchesFaceSolver) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    using namespace astro_cuda::mhd;
    using Gas = MHDState<double, 2>;
    auto const basis = makeBasis<2, 2>([](std::array<double, 9> modes, int) {
        using Mat = dg_detail::QuadratureMatrices<3, 3, Quadrature::gaussLobatto>;
        dg_detail::sweep<Mat::synthesis>(1, 3, modes.data(), modes.data());
        dg_detail::sweep<Mat::synthesis>(3, 1, modes.data(), modes.data());
        return modes;
    });
    auto device = Device<2, 2>::create(basis, 2);
    auto const check = [&](Gas const &left, Gas const &right, int axis, double ch) {
        Input<2, 2> input[2]{};
        Result<2, 2> output[2];
        for (auto &cell : input) {
            cell.inverseH = 1;
            cell.neighbor[0] = cell.neighbor[1] = -1;
        }
        input[0].neighbor[axis] = 1;
        for (int f = 0; f < 9; ++f) {
            input[0].modal[f][0] = left[f];
            input[1].modal[f][0] = right[f];
        }
        Parameters p{Gas::adiabaticIndex(), ch, Gas::kDamping, {left[5], left[6], 0}, ch == 0, true};
        double bounds[2];
        // Direct calls cannot silently recover by repeating the batch on the CPU.
        ASSERT_TRUE(device->apply(input, 2, p, nullptr, bounds));
        for (int d = 0; d < 2; ++d) {
            auto const l = left.eigenvalues(d), r = right.eigenvalues(d);
            double const expected = std::max({-l.lower(), l.upper(), -r.lower(), r.upper()});
            EXPECT_NEAR(bounds[d], expected, 1.e-13 * expected);
        }
        for (auto solver : {RiemannSolver::hlld, RiemannSolver::hll}) {
            p.hlld = solver == RiemannSolver::hlld;
            ASSERT_TRUE(device->apply(input, 2, p, output, nullptr));
            auto const expected = solveRiemannProblem(left, right, axis, ch, solver);
            for (int f = 0; f < 9; ++f)
                for (double value : output[0].flux[axis][f])
                    EXPECT_NEAR(value, expected[f], 1.e-13 * std::max(1., std::abs(expected[f])));
        }
        input[1].modal[4][0] = 0;
        EXPECT_FALSE(device->apply(input, 2, p, nullptr, bounds));
    };
    // Coincident fast and rotational waves at a stationary CT contact.
    check(Gas::fromPrimitive(1, {}, .6, {2, 0, 0}), Gas::fromPrimitive(4, {}, .6, {2, 0, 0}), 0, 0);
    // Strong expansion requires local HLL fallback.
    check(Gas::fromPrimitive(1, {0, -3, 0}, .6, {.25, .5, 0}),
        Gas::fromPrimitive(2, {0, 3, 0}, .6, {.25, .5, 0}), 1, 8);
    // The physical wave speed fits even though its square would overflow.
    check(Gas::fromPrimitive(0x1p-600, {}, 0x1p450, {}),
        Gas::fromPrimitive(0x1p-599, {}, 0x1p450, {}), 0, 0x1p526);
}

TEST(CudaMhd, FacesAcrossBatchBoundary) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    // This single rectangular patch crosses 4096 cells in the middle of a row.
    compare<2, 2>(MhdCleaning::glm, RiemannSolver::hlld, false, 68);
}

TEST(CudaMhd, AlfvenVolumeFluxAndDivergence) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    compare<2, 2>(MhdCleaning::ct, RiemannSolver::hll, false);
    compare<2, 3>(MhdCleaning::glm, RiemannSolver::hlld, false);
    compare<3, 3>(MhdCleaning::ct, RiemannSolver::hlld, false);
}

TEST(CudaMhd, SubcyclingAcrossMortars) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    compare<2, 3>(MhdCleaning::ct, RiemannSolver::hlld, true);
    compare<3, 3>(MhdCleaning::glm, RiemannSolver::hll, true);
}
}    // namespace
