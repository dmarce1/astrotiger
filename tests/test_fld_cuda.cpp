#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "fld_amr.hpp"
#include "fld_gpu.hpp"
#include "fld_startup.hpp"
#include "options.hpp"

namespace {

constexpr int n = 8, cells = n * n * n;

TEST(FldStartup, OnlyExplicitDistributedGpuLaunches) {
    auto const requested = [](std::string_view mode, std::initializer_list<char const *> args) {
        return fld::gpu::distributedRequest(mode, static_cast<int>(args.size()), args.begin());
    };
    auto const *on = "--amr.distributed=true";
    auto const *problem = "--run.problem=fld";
    EXPECT_TRUE(requested("1", {"app", problem, on}));
    EXPECT_TRUE(requested("auto", {"app", "--run.problem", "radiation_fld",
        "--amr.distributed", "1", "--grid.cellsPerAxis=16"}));
    EXPECT_FALSE(requested("auto", {"app", on, problem, "--grid.cellsPerAxis=8"}));
    EXPECT_FALSE(requested("auto", {"app", on, problem, "--grid.cellsPerAxis=32x"}));
    EXPECT_FALSE(requested("auto", {"app", on, problem}));
    EXPECT_FALSE(requested("0", {"app", on, problem}));
    EXPECT_FALSE(requested("bad", {"app", on, problem}));
    EXPECT_FALSE(requested("1", {"app", problem}));
    EXPECT_FALSE(requested("1", {"app", "--run.problem=gravity", on}));
    EXPECT_FALSE(requested("1", {"app", "--run.configFile=fld.ini", on}));
    EXPECT_FALSE(requested("1", {"app", problem, on, "--help"}));
    EXPECT_FALSE(requested("1", {"app", problem, on, "--run.listProblems"}));
    EXPECT_FALSE(requested("1", {"app", problem, on, "--run.problem=gravity"}));
    EXPECT_FALSE(requested("1", {"app", problem, "--amr.distributed"}));
}

class FldCuda : public ::testing::Test {
    Options::Amr saved = globalOptions.amr;

protected:
    void SetUp() override {
        if (!fld::cudaAvailable())
            GTEST_SKIP() << "No accessible CUDA device";
        globalOptions.amr = {};
    }

    void TearDown() override {
        globalOptions.amr = std::move(saved);
    }
};

TEST_F(FldCuda, SpatialOpacitiesMatchCpuAndRepeatAcrossBands) {
    constexpr int groups = 4;
    std::vector<double> initial(groups * cells), chi(groups * cells);
    for (int i = 0; i < cells; ++i) {
        for (int g = 0; g < groups; ++g)
            chi[g * cells + i] = (1 + g) * (1. + .05 * ((11 * i + i / n) % 19));
        initial[i] = 1. + .03 * ((5 * i + i / n + 3 * (i / (n * n))) % 17);
        initial[cells + i] = 0.;
        initial[2 * cells + i] = 1.25;
        initial[3 * cells + i] = 2. - .04 * ((i + 7 * (i / n)) % 13);
    }
    for (auto boundary : {fld::Boundary::periodic, fld::Boundary::reflecting}) {
        SCOPED_TRACE(int(boundary));
        fld::Options options;
        options.boundary = boundary;
        fld::Solver cpu(n, n, options);
        options.cuda = true;
        fld::Solver gpu(n, n, options);
        auto expected = initial;
        auto actual = initial;
        auto repeated = initial;
        for (double travel : {.25, .5}) {
            cpu.advance(expected, chi, travel);
            auto const result = gpu.advance(actual, chi, travel);
            auto const repeat = gpu.advance(repeated, chi, travel);
            EXPECT_GT(result.cycles, 0u);
            EXPECT_LE(result.relativeResidual, options.tolerance);
            EXPECT_EQ(repeat.cycles, result.cycles);
            EXPECT_EQ(repeated, actual);
            for (int g = 0; g < groups; ++g) {
                SCOPED_TRACE(g);
                long double change = 0;
                for (int p = g * cells; p < (g + 1) * cells; ++p) {
                    ASSERT_NEAR(actual[p], expected[p], 3.e-10);
                    EXPECT_GE(actual[p], 0.);
                    if (g == 1 || g == 2)
                        EXPECT_EQ(actual[p], initial[p]);
                    change += actual[p] - initial[p];
                }
                EXPECT_NEAR(change / cells, 0., 1.e-13);
            }
        }
    }
}

TEST_F(FldCuda, ReflectingGrayRelimitsNewGradients) {
    fld::Options options;
    options.boundary = fld::Boundary::reflecting;
    fld::Solver cpu(n, n, options);
    options.cuda = true;
    fld::Solver gpu(n, n, options);
    std::vector<double> values(cells, .01);
    std::fill_n(values.begin(), n * n, 1.);
    auto reference = values;
    constexpr double travel = .1;
    std::array const chi{.1};
    cpu.advance(reference, chi, travel);
    auto const result = gpu.advance(values, chi, travel);
    EXPECT_LE(result.relativeResidual, options.tolerance);
    std::array<double, n> plane{};
    for (int i = 0; i < n; ++i) {
        auto const start = values.begin() + i * n * n;
        plane[i] = std::accumulate(start, start + n * n, 0.) / (n * n);
    }
    // At a reflecting wall the sum of energy changes to the left of a
    // plane gives the actual implicit flux, including any re-limited faces.
    double transfer = 0;
    for (int i = 0; i + 1 < n; ++i) {
        transfer += (i == 0 ? 1. : .01) - plane[i];
        EXPECT_LE(std::abs(transfer), .5 * travel * (plane[i] + plane[i + 1]) + 1.e-10);
    }
    EXPECT_GT(plane[2], .01);
    for (int p = 0; p < cells; ++p)
        ASSERT_NEAR(values[p], reference[p], 2.e-10);
}

TEST_F(FldCuda, CoarseFineFluxConservesEachBandAndLeavesGasUntouched) {
    constexpr int width = 4, fields = 3;
    std::array const chi{.1, 80.};
    for (int r : {2, 3}) {
        SCOPED_TRACE(r);
        globalOptions.amr.ratio = r;
        fld::Layout const layout{
            {0, amr::Region<3>({0, 0, 0}, {2, 4, 4})},
            {1, amr::Region<3>({2 * r, 0, 0}, {4 * r, 4 * r, 4 * r})}};
        // Only the internal and periodic coarse/fine interfaces have
        // nonzero gradients in the initial state.
        std::size_t const coarse = layout.front().box.volume();
        std::size_t const count = coarse + layout.back().box.volume();
        std::vector<double> initial;
        initial.reserve(fields * count);
        for (std::size_t p = 0; p < count; ++p) {
            double const e = p < coarse ? 1. : 1.5;
            initial.insert(initial.end(), {e, e, 2. + .01 * p});
        }
        fld::Options options;
        fld::Composite cpu(layout, width, width, false, options);
        options.cuda = true;
        fld::Composite gpu(layout, width, width, false, options);
        auto reference = initial;
        auto values = initial;
        cpu.advance(reference, chi, .1 / r);
        auto const result = gpu.advance(values, chi, .1 / r);
        EXPECT_GT(result.cycles, 0u);
        EXPECT_LE(result.relativeResidual, options.tolerance);
        std::array<long double, 2> gain{}, loss{};
        for (std::size_t p = 0; p < count; ++p) {
            for (std::size_t g = 0; g < chi.size(); ++g) {
                auto const i = fields * p + g;
                ASSERT_NEAR(values[i], reference[i], 3.e-10);
                if (p < coarse)
                    gain[g] += values[i] - initial[i];
                else
                    loss[g] += (initial[i] - values[i]) / (r * r * r);
            }
            EXPECT_EQ(values[fields * p + 2], initial[fields * p + 2]);
        }
        EXPECT_GT(gain[0], gain[1]);
        EXPECT_GT(gain[1], 0.);
        for (int g : {0, 1})
            EXPECT_NEAR(gain[g], loss[g], 1.e-10);
    }
}

TEST_F(FldCuda, UnconvergedBandDoesNotCommitOrPoisonNextCall) {
    fld::Options options;
    options.cuda = true;
    options.tolerance = 1.e-14;
    options.maxCycles = 1;
    fld::Solver gpu(n, n, options);
    std::vector<double> values(2 * cells, 1.);
    values.back() = 2.;
    auto const before = values;
    std::array const chi{2., 1.};
    EXPECT_THROW(gpu.advance(values, chi, 5.), std::runtime_error);
    EXPECT_EQ(values, before);
    values.back() = 1.;
    EXPECT_NO_THROW(gpu.advance(values, chi, .25));
    EXPECT_EQ(values, std::vector<double>(2 * cells, 1.));
}

TEST_F(FldCuda, FailedMaterialBatchIsDiscardedUntilReload) {
    fld::Layout const layout{{0, amr::Region<3>(n)}};
    fld::Composite solver(layout, n, n, false, fld::Options{.cuda = true});
    auto &engine = fld::gpu::Access::get(solver);
    fld::gpu::MaterialBand const bands[]{{.1, 1}, {std::numeric_limits<double>::infinity(), 1}};
    std::array const chi{1., 1.};
    std::vector<double> values(3 * cells);
    for (int i = 0; i < cells; ++i) values[3 * i + 2] = 6.;
    auto const initial = values;
    // Finite normalized root. Converting the second band back to physical
    // units overflows after the first band has already been written.
    engine.load(values.data(), 2, true, nullptr, bands, {1., 1.e308, 1., 1.e308});
    EXPECT_THROW(engine.step(chi.data(), 1.), std::runtime_error);
    EXPECT_THROW(engine.store(values.data()), std::runtime_error);
    EXPECT_EQ(values, initial);
    engine.load(values.data(), 2, true, nullptr, bands, {1., 1., 1., 1.});
    engine.step(chi.data(), 1.);
    engine.store(values.data());
    for (int i = 0; i < cells; ++i) {
        auto const *v = values.data() + 3 * i;
        EXPECT_GT(v[0], 0.);
        EXPECT_GT(v[1], v[0]);
        EXPECT_GT(v[2], 0.);
        EXPECT_NEAR(v[0] + v[1] + v[2], 6., 1.e-14);
    }
}

}    // namespace
