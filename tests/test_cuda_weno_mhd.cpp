#include <algorithm>
#include <cmath>
#include <cstddef>

#include <gtest/gtest.h>

#include "amr_mhd.hpp"
#include "cuda_backend.hpp"
#include "cuda_mhd.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace {

struct CudaWenoMhd : testing::Test {
    Options::Hydro const saved = globalOptions.hydro;

    void SetUp() override {
        if (!astro_cuda::available())
            GTEST_SKIP();
        globalOptions.hydro.reconstruction = "weno";
    }

    void TearDown() override {
        globalOptions.hydro = saved;
    }
};

template <int D, int N>
void compare(int width, bool refine, amr::TimeStepping stepping) {
    SCOPED_TRACE(testing::Message() << D << "D order " << N << " width " << width);
    using Grid = amr::MHD<D, N>;
    using astro_cuda::Mode;
    using astro_cuda::mhd::wenoWork;
    bool const ader = globalOptions.hydro.integrator == "ader";
    astro_cuda::ScopedMode const cpu(Mode::cpu);
    Grid reference(width, 1);
    reference.initialize([](auto const &x) {
        if constexpr (D == 2)
            return mhd::alfvenWave(x);
        else
            return mhd::alfvenWave3D(x);
    }, [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>, N == 2);
    if (refine) {
        amr::Region<D> const corner(width / 2);
        typename Grid::Layout layout;
        for (auto const &box : amr::subtract(amr::Region<D>(width), corner))
            layout.push_back({0, box});
        layout.push_back({1, amr::refine(corner)});
        ASSERT_TRUE(reference.regrid(layout));
        ASSERT_GT(reference.coarseFineFaces(), 0u);
    }
    // Exercise GLM damping from the first stage. Poison old density
    // slopes so an accidental DG dispatch cannot silently pass.
    for (std::size_t p = 0; p < reference.size(); ++p) {
        if (!reference.useCT())
            reference.state(p)[8][0] = 0.02;
        reference.state(p)[3][1] = -10.;
    }
    auto actual = reference;
    auto const initial = reference.totals();
    auto const before = wenoWork();
    auto const resident = astro_cuda::mhd::completedSteps();
    double const dt = reference.advance(0., 1., stepping);
    EXPECT_EQ(wenoWork().rkCells, before.rkCells);
    EXPECT_EQ(wenoWork().predictorCells, before.predictorCells);
    astro_cuda::ScopedMode const gpu(Mode::gpu);
    double const step = actual.advance(0., 1., stepping);
    ASSERT_GT(step, 0.);
    ASSERT_NEAR(step, dt, 1.e-14);
    auto const updates = reference.lastCellUpdates();
    EXPECT_EQ(wenoWork().rkCells - before.rkCells, ader ? 0u : updates * N);
    EXPECT_EQ(wenoWork().predictorCells - before.predictorCells, ader ? updates : 0u);
    EXPECT_EQ(astro_cuda::mhd::completedSteps(), resident);
    auto const final = actual.totals();
    for (std::size_t f = 0; f < initial.size(); ++f)
        EXPECT_NEAR(final[f], initial[f], 3.e-12) << "field " << f;
    if (actual.useCT()) {
        EXPECT_LT(actual.maxMagneticDivergence(), 3.e-12);
        EXPECT_LT(actual.maxNormalJump(), 3.e-12);
    }

    double error = 0.;
    auto const check = [&](auto const &x, auto const &y) {
        ASSERT_EQ(x.size(), y.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            ASSERT_TRUE(std::isfinite(x[i]) && std::isfinite(y[i]));
            error = std::max(error, std::abs(x[i] - y[i]));
        }
    };
    for (std::size_t p = 0; p < actual.size(); ++p) {
        for (int f = 0; f < 9; ++f)
            for (std::size_t m = 0; m < actual.state(p)[f].size(); ++m)
                check(reference.state(p)[f][m], actual.state(p)[f][m]);
        if (actual.useCT())
            for (std::size_t c = 0; c < actual.potential(p).size(); ++c)
                check(reference.potential(p)[c], actual.potential(p)[c]);
    }
    EXPECT_LT(error, 3.e-11);
}

void exercise(bool refine, amr::TimeStepping stepping) {
    for (auto const method : {"rk", "ader"}) {
        SCOPED_TRACE(method);
        globalOptions.hydro.integrator = method;
        for (auto const cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
            SCOPED_TRACE(cleaning == MhdCleaning::ct ? "ct" : "glm");
            globalOptions.hydro.mhdCleaning = cleaning;
            globalOptions.hydro.mhdSolver = RiemannSolver::hll;
            compare<2, 2>(8, refine, stepping);
            globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
            compare<2, 3>(8, refine, stepping);
            compare<3, 3>(4, refine, stepping);
        }
    }
}

TEST_F(CudaWenoMhd, Uniform) {
    exercise(false, amr::TimeStepping::synchronized);
}

TEST_F(CudaWenoMhd, MixedLevelsSynchronized) {
    exercise(true, amr::TimeStepping::synchronized);
}

TEST_F(CudaWenoMhd, MixedLevelsSubcycled) {
    exercise(true, amr::TimeStepping::subcycle);
}

TEST_F(CudaWenoMhd, SplitPatchAtBatchBoundary) {
    globalOptions.hydro.mhdCleaning = MhdCleaning::glm;
    globalOptions.hydro.mhdSolver = RiemannSolver::hll;
    for (auto const method : {"rk", "ader"}) {
        SCOPED_TRACE(method);
        globalOptions.hydro.integrator = method;
        compare<2, 2>(68, false, amr::TimeStepping::synchronized);
    }
}

}    // namespace
