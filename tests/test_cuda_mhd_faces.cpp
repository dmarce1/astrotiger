#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include <gtest/gtest.h>

#include "amr_mhd.hpp"
#include "cuda_backend.hpp"
#include "cuda_mhd_faces.hpp"
#include "mhd_problems.hpp"

namespace {
using astro_cuda::Mode;
using astro_cuda::ScopedMode;

struct MhdOptions {
    Options::Hydro saved = globalOptions.hydro;
    MhdOptions(MhdCleaning cleaning, RiemannSolver solver) {
        globalOptions.hydro.integrator = "rk";
        globalOptions.hydro.mhdCleaning = cleaning;
        globalOptions.hydro.mhdSolver = solver;
    }
    ~MhdOptions() {
        globalOptions.hydro = saved;
    }
};

template <int D>
auto mixedLayout() {
    amr::Region<D> const corner(2);
    // Place the refined patch first. GPU cell packing puts it last.
    std::vector<amr::PatchBox<D>> layout{{1, amr::refine(corner)}};
    for (auto const &box : amr::subtract(amr::Region<D>(4), corner))
        layout.push_back({0, box});
    return layout;
}

TEST(CudaMhdFaces, IncidenceOrderAndCoarseMortarTransfers) {
    auto const layout = mixedLayout<3>();
    amr::ExchangePlanD<3> const exchange(layout, 4, amr::validateLayout(layout, 4), false);
    std::vector<amr::Cell> packed;
    for (int l : {0, 1})
        for (int p = 0; p < int(layout.size()); ++p)
            if (layout[p].level == l)
                for (int c = 0; c < layout[p].box.volume(); ++c)
                    packed.push_back({p, c});
    auto const plan = astro_cuda::mhd::makeFacePlan<3, 3>(layout, exchange.interfaces, packed, true);
    ASSERT_GT(plan.mixed, 0);
    ASSERT_EQ(plan.faces.size(), exchange.interfaces.size());
    ASSERT_EQ(plan.links.size(), 2 * plan.faces.size());
    auto const same = [](amr::Cell a, amr::Cell b) {
        return a.patch == b.patch && a.index == b.index;
    };
    std::size_t visited = 0;
    for (auto const &row : plan.rows) {
        int next = row.first;
        for (auto const &face : exchange.interfaces) {
            bool const left = same(packed[row.cell], face.left);
            if (!left && !same(packed[row.cell], face.right))
                continue;
            ASSERT_LT(next, row.end);
            int const link = plan.links[next++];
            auto const f = plan.faces[link / 2];
            EXPECT_EQ(link & 1, int(left));
            EXPECT_EQ(link / 2 < plan.mixed, face.half >= 0);
            EXPECT_TRUE(same(packed[f.left], face.left));
            EXPECT_TRUE(same(packed[f.right], face.right));
            EXPECT_EQ(f.axis, face.axis);
            EXPECT_EQ(f.half, face.half);
            EXPECT_EQ(f.coarseLeft, layout[face.left.patch].level < layout[face.right.patch].level);
            ++visited;
        }
        EXPECT_EQ(next, row.end);
    }
    EXPECT_EQ(visited, plan.links.size());

    // Exercise the top tensor degree in the CT trace and all four
    // asymmetric child orientations, independently of the device solver.
    auto const &op = plan.operators;
    constexpr auto nodes = dg_detail::Rule<4, Quadrature::gaussLobatto>::nodes;
    auto const polynomial = [](double x, double y) { return x * x * x * (1 + y * y) - 2 * y; };
    std::array<double, 6> const parent{1., .125, .25, -.25, .0625, .5};
    std::array<double, 6> recovered{};
    for (int half = 0; half < 4; ++half) {
        for (int q = 0; q < 16; ++q) {
            double value = 0;
            for (int k = 0; k < 16; ++k)
                value += op.interpolate[half][q][k] * polynomial(nodes[k / 4], nodes[k % 4]);
            auto const x = (nodes[q / 4] + 2 * (half & 1) - 1) / 2;
            auto const y = (nodes[q % 4] + 2 * (half >> 1) - 1) / 2;
            EXPECT_NEAR(value, polynomial(x, y), 4.e-15);
        }
        auto const child = amr::prolong<2, 3>(parent, half);
        for (int m = 0; m < 6; ++m)
            for (int k = 0; k < 6; ++k)
                recovered[m] += op.restrictMode[half][m][k] * child[k];
    }
    for (int m = 0; m < 6; ++m)
        EXPECT_NEAR(recovered[m], parent[m], 1.e-15);
}

template <int D, int N>
void compareSeams(MhdCleaning cleaning, RiemannSolver solver, bool mixed) {
    SCOPED_TRACE(::testing::Message() << "D=" << D << " N=" << N << " mixed=" << mixed
                                     << " CT=" << (cleaning == MhdCleaning::ct));
    MhdOptions const options(cleaning, solver);
    amr::MHD<D, N> grid(4, 1);
    grid.initialize([](auto const &x) {
        if constexpr (D == 2)
            return mhd::alfvenWave(x);
        else
            return mhd::alfvenWave3D(x);
    }, [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);
    if (mixed) {
        ASSERT_TRUE(grid.regrid(mixedLayout<D>()));
        ASSERT_GT(grid.coarseFineFaces(), 0u);
    } else {
        auto const [a, b] = amr::Region<D>(4).split(0, 2);
        ASSERT_TRUE(grid.regrid({{0, b}, {0, a}}));
        ASSERT_EQ(grid.coarseFineFaces(), 0u);
    }
    auto reference = grid;
    auto const before = grid.totals();
    for (int step = 0; step < 2; ++step) {
        double dt;
        {
            ScopedMode const cpu(Mode::cpu);
            dt = reference.advance(0., .001);
        }
        ScopedMode const gpu(Mode::gpu);
        auto const start = astro_cuda::transfers();
        auto const completed = astro_cuda::mhd::completedSteps();
        ASSERT_NEAR(grid.advance(0., .001), dt, 1.e-14);
        auto const end = astro_cuda::transfers();
        EXPECT_EQ(astro_cuda::mhd::completedSteps(), completed + 1);
        // Only the CFL bound and the final state should leave the device.
        // A retry via the host stage loop requires additional copies.
        EXPECT_EQ(end.downloads - start.downloads, 2u);
        if (step)
            EXPECT_EQ(end.uploads - start.uploads, 1u);
        auto const after = grid.totals();
        for (int f = 0; f < 8; ++f)
            EXPECT_NEAR(after[f], before[f], 2.e-12);
        if (grid.useCT()) {
            EXPECT_LT(grid.maxMagneticDivergence(), 3.e-12);
            EXPECT_LT(grid.maxNormalJump(), 3.e-12);
        }
        double error = 0;
        auto const compare = [&](double a, double b) {
            if (!std::isfinite(a - b))
                return false;
            error = std::max(error, std::abs(a - b));
            return true;
        };
        for (std::size_t p = 0; p < grid.size(); ++p) {
            for (int f = 0; f < 9; ++f)
                for (int m = 0; m < kModeSize<D, N>; ++m) {
                    auto const &x = reference.state(p)[f][m];
                    auto const &y = grid.state(p)[f][m];
                    for (std::size_t c = 0; c < x.size(); ++c)
                        ASSERT_TRUE(compare(x[c], y[c]));
                }
            if (grid.useCT())
                for (std::size_t c = 0; c < grid.potential(p).size(); ++c)
                    for (std::size_t k = 0; k < grid.potential(p)[c].size(); ++k)
                        ASSERT_TRUE(compare(reference.potential(p)[c][k], grid.potential(p)[c][k]));
        }
        EXPECT_LT(error, 2.e-11);
    }
}

TEST(CudaMhdFaces, SynchronizedPatchAndMortarLifts) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    compareSeams<2, 2>(MhdCleaning::glm, RiemannSolver::hll, false);
    compareSeams<2, 2>(MhdCleaning::ct, RiemannSolver::hll, true);
    compareSeams<2, 3>(MhdCleaning::ct, RiemannSolver::hlld, false);
    compareSeams<2, 3>(MhdCleaning::glm, RiemannSolver::hlld, true);
    compareSeams<3, 3>(MhdCleaning::glm, RiemannSolver::hll, true);
    compareSeams<3, 3>(MhdCleaning::ct, RiemannSolver::hlld, true);
}

TEST(CudaMhdFaces, CflMaximumAtHangingNode) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    MhdOptions const options(MhdCleaning::glm, RiemannSolver::hll);
    using Grid = amr::MHD<2, 3>;
    Grid grid(4, 1);
    grid.initialize([](auto const &) { return Grid::State::fromPrimitive(1., {}, 1., {}); },
        [](auto const &) { return std::array{0.}; }, {});
    ASSERT_TRUE(grid.regrid(mixedLayout<2>()));
    // p = 1.5 - 0.3 y² has its maximum at y = 0, absent from the
    // four-point rule and present on both halves of the hanging face.
    constexpr int y2 = dg_detail::gradedIndex<2>({0, 2});
    amr::Point const position{2, 0};
    for (std::size_t p = 0; p < grid.size(); ++p) {
        auto const &patch = grid.region(p);
        if (!patch.level && patch.box.contains(position)) {
            auto const i = patch.box.flatten(position);
            auto &energy = grid.state(p)[4];
            energy[y2][i] = -.2 * energy[0][i];
            energy[0][i] *= 1.4;
        }
    }
    double const peak = std::sqrt(1.5 * Grid::State::adiabaticIndex());
    double const expected = .125 / ((10 + Grid::State::kDamping) * peak);
    auto reference = grid;
    {
        ScopedMode const cpu(Mode::cpu);
        EXPECT_NEAR(reference.advance(0., 1.), expected, 1.e-14);
    }
    ScopedMode const gpu(Mode::gpu);
    auto const completed = astro_cuda::mhd::completedSteps();
    EXPECT_NEAR(grid.advance(0., 1.), expected, 1.e-14);
    EXPECT_EQ(astro_cuda::mhd::completedSteps(), completed + 1);
}
}    // namespace
