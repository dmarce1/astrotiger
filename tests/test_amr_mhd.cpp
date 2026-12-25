#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "amr_layout.hpp"
#include "amr_mhd.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace {

struct Settings {
    MhdCleaning const cleaning = globalOptions.hydro.mhdCleaning;
    RiemannSolver const solver = globalOptions.hydro.mhdSolver;

    explicit Settings(MhdCleaning mode, RiemannSolver flux = RiemannSolver::hlld) {
        globalOptions.hydro.mhdCleaning = mode;
        globalOptions.hydro.mhdSolver = flux;
    }
    ~Settings() {
        globalOptions.hydro.mhdCleaning = cleaning;
        globalOptions.hydro.mhdSolver = solver;
    }
};

template <int D>
void initialize(amr::MHD<D, 3> &grid) {
    grid.initialize(
        [](auto const &x) {
            if constexpr (D == 2) {
                return mhd::alfvenWave(x);
            } else {
                return mhd::alfvenWave3D(x);
            }
        },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>, false);
}

// A refined corner touches a periodic seam and an interior coarse neighbor
// along every axis. Shrinking it leaves half its fine cells in place.
template <int D>
void refineCorner(amr::MHD<D, 3> &grid, bool shrink = false) {
    int const n = grid.baseWidth();
    amr::PointD<D> hi;
    hi.fill(n / 2);
    if (shrink) {
        hi[0] /= 2;
    }
    amr::Region<D> const root(n), corner({}, hi);
    auto const fine = amr::refine(corner);
    std::vector<amr::PatchBox<D>> layout;
    for (auto const &box : amr::subtract(root, corner)) {
        layout.push_back({0, box});
    }
    layout.push_back({1, fine});
    grid.regrid(layout);
    EXPECT_EQ(grid.size(), layout.size());
    EXPECT_EQ(grid.cells(), size_t(root.volume() - corner.volume() + fine.volume()));
    size_t faces = 0;
    for (int d = 0; d < D; ++d) {
        faces += 2 * fine.volume() / fine.span(d);
    }
    EXPECT_EQ(grid.coarseFineFaces(), faces);
}

void checkInvariants(auto const &grid, std::array<double, 8> const &initial) {
    auto const total = grid.totals();
    for (size_t f = 0; f < total.size(); ++f) {
        EXPECT_NEAR(total[f], initial[f], 2e-12) << "field " << f;
    }
    if (grid.useCT()) {
        EXPECT_LT(grid.maxMagneticDivergence(), 2e-12);
        EXPECT_LT(grid.maxNormalJump(), 2e-12);
    }
}

struct Errors {
    double wave = 0;
    double density = 0;
    double transverse = 0;
};

template <int D>
Errors measure(amr::MHD<D, 3> const &grid, double time) {
    Errors error;
    double volume = 0;
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &[level, box] = grid.region(p);
        auto const &fields = grid.state(p);
        double const h = std::ldexp(1.0 / grid.baseWidth(), -level);
        double const weight = D == 2 ? h * h : h * h * h;
        double const angle = std::numbers::pi * h;
        double const sinc = std::sin(angle) / angle;
        double const amplitude = 0.1 * sinc * sinc * (D == 2 ? 1 : sinc);
        forEach(box, [&](auto const &point) {
            std::array<double, D> x;
            double phase = -std::sqrt(double(D)) * time;
            for (int d = 0; d < D; ++d) {
                x[d] = h * (point[d] + 0.5);
                phase += x[d];
            }
            size_t const i = box.flatten(point);
            MHDState<double, D> mean;
            for (int f = 0; f < mean.fieldCount(); ++f) {
                mean[f] = fields[f][0][i];
            }
            EXPECT_TRUE(mean.sanityCheck());
            auto const e = mhd::alfvenCellError(mean, x, h, time);
            error.wave += weight * e.wave;
            error.density += weight * e.density;
            // The second polarization in 2D only measures mz and Bz. Check
            // the in-plane magnetic components evolved by CT independently.
            double const b = (mean.getMagnetic(1) - mean.getMagnetic(0)) / std::numbers::sqrt2;
            double const exact = amplitude * std::sin(2 * std::numbers::pi * phase);
            error.transverse += weight * std::abs(b - exact);
            volume += weight;
        });
    }
    EXPECT_DOUBLE_EQ(volume, 1);
    return error;
}

void evolve(auto &grid, double &time, double end) {
    while (time < end) {
        double const dt = grid.advance(time, end);
        ASSERT_GT(time + dt, time);
        ASSERT_LE(dt, end - time);
        time += dt;
    }
    ASSERT_DOUBLE_EQ(time, end);
}

template <int D>
void checkTransfers() {
    constexpr int n = 8;
    amr::MHD<D, 3> grid(n, 1);
    initialize(grid);
    ASSERT_TRUE(grid.useCT());
    ASSERT_EQ(grid.size(), 1u);
    auto const initial = grid.totals();
    EXPECT_NEAR(initial[3], 1, 1e-13);
    for (int d = 0; d < D; ++d) {
        EXPECT_NEAR(initial[5 + d], mhd::alfvenBackground<D>[d], 1e-13);
    }
    checkInvariants(grid, initial);
    auto const drop = [&] {
        grid.regrid({{0, amr::Region<D>(n)}});
        EXPECT_EQ(grid.coarseFineFaces(), 0u);
        checkInvariants(grid, initial);
    };
    {
        auto const original = grid.state(0);
        refineCorner(grid);
        checkInvariants(grid, initial);
        refineCorner(grid, true);
        checkInvariants(grid, initial);
        drop();
        ASSERT_EQ(grid.size(), 1u);
        auto const &restored = grid.state(0);
        for (size_t f = 0; f < original.size(); ++f) {
            for (size_t m = 0; m < original[f].size(); ++m) {
                ASSERT_EQ(restored[f][m].size(), original[f][m].size());
                double worst = 0;
                for (size_t i = 0; i < original[f][m].size(); ++i) {
                    double const change = restored[f][m][i] - original[f][m][i];
                    ASSERT_TRUE(std::isfinite(change));
                    worst = std::max(worst, std::abs(change));
                }
                EXPECT_LT(worst, 3e-12) << "field " << f << " mode " << m;
            }
        }
    }
    double time = 0;
    refineCorner(grid);
    evolve(grid, time, 0.01);
    checkInvariants(grid, initial);
    refineCorner(grid, true);
    checkInvariants(grid, initial);
    evolve(grid, time, 0.02);
    checkInvariants(grid, initial);
    drop();
    auto const e = measure(grid, time), stationary = measure(grid, 0);
    EXPECT_LT(e.wave, 0.25 * stationary.wave);
    EXPECT_LT(e.transverse, 0.25 * stationary.transverse);
    EXPECT_LT(e.density, 0.001);
    std::printf("AMR CT %dD regrid t=%.6g wave_l1=%.9g transverse_l1=%.9g rho_l1=%.9g "
                "divB_max=%.9g Bn_jump_max=%.9g\n",
        D, time, e.wave, e.transverse, e.density, grid.maxMagneticDivergence(),
        grid.maxNormalJump());
}

TEST(AmrMHD, RefinementAndPartialCoarseningAcrossPeriodicSeams2D) {
    Settings const settings(MhdCleaning::ct);
    checkTransfers<2>();
}

TEST(AmrMHD, RefinementAndPartialCoarseningAcrossPeriodicSeams3D) {
    Settings const settings(MhdCleaning::ct);
    checkTransfers<3>();
}

TEST(AmrMHD, RejectsDiscontinuousPotentialEvenWhenTheCurlIsUnchanged) {
    Settings const settings(MhdCleaning::ct);
    using Grid = amr::MHD<2, 3>;
    using Basis = amr::PotentialBasis<2, 3>;
    Grid grid(8, 1);
    initialize(grid);
    refineCorner(grid);
    Grid::Layout layout;
    std::vector<Grid::Fields> fields;
    Grid::Potentials potentials;
    for (size_t p = 0; p < grid.size(); ++p) {
        layout.push_back(grid.region(p));
        fields.push_back(grid.state(p));
        potentials.push_back(grid.potential(p));
    }
    // A constant has equal endpoints and constant moment, zero linear moment.
    for (auto &a : potentials.back())
        for (int i : {0, 1, 3})
            for (int j : {0, 1, 3})
                a[Basis::index(0, 1, i, j)] += 0.125;
    auto const before = grid.totals();
    EXPECT_THROW(grid.restore(layout, fields, true, grid.background(), std::move(potentials)),
        std::runtime_error);
    checkInvariants(grid, before);
}

TEST(AmrMHD, MovingNestedOctreeWave) {
    Settings const settings(MhdCleaning::ct);
    constexpr int n = 8;
    constexpr auto tree = amr::LayoutMode::octree;
    amr::MHD<3, 3> grid(n, 2, tree, 2);
    initialize(grid);
    auto const initial = grid.totals();
    double worstDiv = 0, worstJump = 0, time = 0;
    auto const check = [&] {
        checkInvariants(grid, initial);
        worstDiv = std::max(worstDiv, grid.maxMagneticDivergence());
        worstJump = std::max(worstJump, grid.maxNormalJump());
    };
    for (int x : {0, 4, 7}) {
        std::vector<std::vector<amr::PointD<3>>> tags(2);
        tags[0].push_back({x, 0, 0});
        tags[1].push_back({2 * x, 0, 0});
        ASSERT_TRUE(grid.regrid(amr::makeLayout<3>(n, tags, tree, 2)));
        ASSERT_GT(grid.coarseFineFaces(), 0u);
        std::array<bool, 3> present{};
        for (size_t p = 0; p < grid.size(); ++p)
            present[grid.region(p).level] = true;
        ASSERT_TRUE(present[0] && present[1] && present[2]);
        check();
        time += grid.advance(time, 1);
        check();
    }
    ASSERT_TRUE(grid.regrid(amr::makeLayout<3>(n, {}, tree, 2)));
    check();
    auto const e = measure(grid, time);
    EXPECT_LT(e.wave, 1.e-4);
    EXPECT_LT(e.transverse, 1.e-4);
    std::printf("AMR moving 3D t=%.9g wave_l1=%.9g transverse_l1=%.9g rho_l1=%.9g "
                "peak_divB=%.9g peak_Bn_jump=%.9g\n",
        time, e.wave, e.transverse, e.density, worstDiv, worstJump);
}

Errors quarterPeriod(int n) {
    amr::MHD<2, 3> grid(n, 1);
    EXPECT_EQ(grid.useCT(), getOptions().hydro.mhdCleaning == MhdCleaning::ct);
    initialize(grid);
    auto const initial = grid.totals();
    refineCorner(grid);
    checkInvariants(grid, initial);
    double time = 0;
    evolve(grid, time, 0.25 / std::numbers::sqrt2);
    checkInvariants(grid, initial);
    auto const e = measure(grid, time);
    std::printf("AMR Alfven solver=%s cleaning=%s n=%d cells=%zu coarse_fine_faces=%zu "
                "wave_l1=%.9g transverse_l1=%.9g rho_l1=%.9g divB_max=%.9g Bn_jump_max=%.9g\n",
        getOptions().hydro.mhdSolver == RiemannSolver::hlld ? "hlld" : "hll",
        grid.useCT() ? "ct" : "glm", n, size_t(grid.cells()), size_t(grid.coarseFineFaces()),
        e.wave, e.transverse, e.density, grid.maxMagneticDivergence(), grid.maxNormalJump());
    return e;
}

TEST(AmrMHD, MixedLeafAlfvenConvergence) {
    Settings const settings(MhdCleaning::ct);
    auto const coarse = quarterPeriod(8), medium = quarterPeriod(16), fine = quarterPeriod(32);
    EXPECT_GT(coarse.wave, 3 * medium.wave);
    EXPECT_GT(medium.wave, 3 * fine.wave);
    EXPECT_GT(coarse.transverse, 3 * medium.transverse);
    EXPECT_GT(medium.transverse, 3 * fine.transverse);
    EXPECT_LT(fine.wave, 2e-5);
    EXPECT_LT(fine.transverse, 4e-5);
    EXPECT_LT(fine.density, 2e-5);
}

TEST(AmrMHD, HllSupportsBothCleaningModes) {
    for (auto const mode : {MhdCleaning::ct, MhdCleaning::glm}) {
        Settings const settings(mode, RiemannSolver::hll);
        auto const e = quarterPeriod(8);
        EXPECT_LT(e.wave, 0.002);
        EXPECT_LT(e.transverse, 0.003);
        EXPECT_LT(e.density, 0.001);
    }
}

}    // namespace
