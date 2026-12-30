#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "amr_layout.hpp"
#include "amr_magnetic_launch.hpp"
#include "amr_mhd.hpp"
#include "mhd_literature.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace {

using amr::TimeStepping;

char const *stepName(TimeStepping method) {
    return method == TimeStepping::subcycle ? "subcycle" : "synchronized";
}

struct Settings {
    MhdCleaning const cleaning = globalOptions.hydro.mhdCleaning;
    RiemannSolver const solver = globalOptions.hydro.mhdSolver;
    std::string const integrator = globalOptions.hydro.integrator;
    std::string const reconstruction = globalOptions.hydro.reconstruction;
    double const gamma = globalOptions.hydro.gamma;
    int const ratio = globalOptions.amr.ratio;

    explicit Settings(MhdCleaning mode, RiemannSolver flux = RiemannSolver::hlld) {
        globalOptions.hydro.mhdCleaning = mode;
        globalOptions.hydro.mhdSolver = flux;
    }
    ~Settings() {
        globalOptions.hydro.mhdCleaning = cleaning;
        globalOptions.hydro.mhdSolver = solver;
        globalOptions.hydro.integrator = integrator;
        globalOptions.hydro.reconstruction = reconstruction;
        globalOptions.hydro.gamma = gamma;
        globalOptions.amr.ratio = ratio;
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

void evolve(auto &grid, double &time, double end, TimeStepping method,
    std::array<double, 8> const &initial) {
    while (time < end) {
        double const dt = grid.advance(time, end, method);
        ASSERT_GT(time + dt, time);
        ASSERT_LE(dt, end - time);
        EXPECT_EQ(grid.lastFineSteps(), method == TimeStepping::subcycle ? 2 : 1);
        checkInvariants(grid, initial);
        time += dt;
    }
    ASSERT_DOUBLE_EQ(time, end);
}

template <int D>
void checkTransfers(TimeStepping method = TimeStepping::synchronized) {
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
    evolve(grid, time, 0.01, method, initial);
    refineCorner(grid, true);
    checkInvariants(grid, initial);
    evolve(grid, time, 0.02, method, initial);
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

TEST(AmrMHD, RejectsInvalidBlockSizeBeforeRestart) {
    using Grid = amr::MHD<2, 3>;
    for (int const n : {0, 1, 3, 6, 16})
        EXPECT_THROW(Grid(8, 1, amr::LayoutMode::octree, n), std::invalid_argument);
}

TEST(AmrMHD, LimitsCoarseHalfFaceSamplesBeforeTheyReachTheSolver) {
    // The Gauss projection and native Lobatto samples miss the pressure
    // minimum. An upper half-face node at t = (1 + 1/sqrt(5))/2 hits it.
    for (auto const cleaning : {MhdCleaning::ct, MhdCleaning::glm}) {
        Settings settings(cleaning);
        for (auto const method : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            amr::MHD<2, 3> grid(8, 1);
            grid.initialize(
                [](auto const &x) {
                    double const t = 2 * (8 * x[1] - std::floor(8 * x[1])) - 1;
                    double const p = std::max(.001, (t - .65) * (t - .65) - .01);
                    return MHDState<double, 2>::fromPrimitive(1., {}, p, {});
                },
                [](auto const &) { return std::array<double, 1>{}; }, {});
            auto const initial = grid.totals();
            refineCorner(grid);
            EXPECT_GT(grid.advance(0., 1.e-6, method), 0.);
            checkInvariants(grid, initial);
        }
    }
}

TEST(AmrMHD, InteriorCurlProjectionPreservesResolvedFieldAndTraces) {
    using Basis = amr::PotentialBasis<3, 3>;
    Basis::Potential p{};
    for (size_t i = 0; i < p.size(); ++i)
        p[i] = std::sin(double(i + 1)) * 0.001;
    auto const original = p;
    auto const field = [&] { return Basis::curl(p, {0.3, -0.5, 0.7}, 0.125); };
    auto const before = field();
    Basis::minimizeInteriorEnergy(p, before, 0.125);
    auto const after = field();
    double oldEnergy = 0, newEnergy = 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j)
            for (int a = 0; a <= 3; ++a)
                for (int b = 0; b <= 3; ++b)
                    if (a == 0 || b == 0 || a == 3 || b == 3)
                        for (int k = 0; k < 3; ++k) {
                            int const m = Basis::index(i, j, a, b, k);
                            EXPECT_EQ(p[m], original[m]);
                        }
        for (int m = 0; m < 64; ++m) {
            int const x = m / 16, y = m / 4 % 4, z = m % 4;
            if (x + y + z <= 2)
                EXPECT_DOUBLE_EQ(before[i][m], after[i][m]);
            double const weight = 1. / ((2 * x + 1) * (2 * y + 1) * (2 * z + 1));
            oldEnergy += weight * before[i][m] * before[i][m];
            newEnergy += weight * after[i][m] * after[i][m];
        }
    }
    EXPECT_LT(newEnergy, oldEnergy);
    auto const once = p;
    Basis::minimizeInteriorEnergy(p, after, 0.125);
    for (size_t i = 0; i < p.size(); ++i)
        EXPECT_NEAR(p[i], once[i], 1.e-16);
}

TEST(AmrMHD, CoarseFineAlfvenWaveRemainsAdmissibleForOnePeriod) {
    Settings const settings(MhdCleaning::ct);
    // Both clocks used to exhaust retries near t=0.167 while the cell
    // averages were healthy. Center the refined cube to expose all faces.
    for (auto const method : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        SCOPED_TRACE(stepName(method));
        amr::MHD<3, 3> grid(4, 1, amr::LayoutMode::patch, 2);
        initialize(grid);
        auto const initial = grid.totals();
        amr::Region<3> const center({1, 1, 1}, {3, 3, 3});
        amr::MHD<3, 3>::Layout layout;
        for (auto const &slab : amr::subtract(amr::Region<3>(4), center))
            layout.push_back({0, slab});
        layout.push_back({1, amr::refine(center)});
        ASSERT_TRUE(grid.regrid(layout));
        ASSERT_EQ(grid.coarseFineFaces(), 96u);
        double time = 0;
        evolve(grid, time, 1. / std::numbers::sqrt3, method, initial);
        auto const error = measure(grid, time);
        EXPECT_LT(error.wave, 0.011);
        EXPECT_LT(error.density, 0.0025);
    }
}

TEST(AmrMHD, ColdResolvedMagneticProfileNeedsNoFluidRescaling) {
    Settings settings(MhdCleaning::ct);
    amr::MHD<2, 3> grid(8, 0);
    grid.initialize(
        [](auto const &x) {
            return MHDState<double, 2>::fromPrimitive(1., {}, 1.e-10, {0., x[0] - .5, 0.});
        },
        [](auto const &x) { return std::array{.5 * x[0] * (1 - x[0])}; }, {});
    EXPECT_LT(grid.maxMagneticDivergence(), 1.e-12);
    EXPECT_LT(grid.maxNormalJump(), 1.e-12);
    EXPECT_NEAR(grid.totals()[4], 1. / 24 + 1.e-10 / (MHDState<double, 2>::adiabaticIndex() - 1),
        1.e-14);
}

TEST(AmrMHD, RefinementAndPartialCoarseningAcrossPeriodicSeams2D) {
    Settings const settings(MhdCleaning::ct);
    checkTransfers<2>();
}

TEST(AmrMHD, RefinementAndPartialCoarseningAcrossPeriodicSeams3D) {
    Settings const settings(MhdCleaning::ct);
    checkTransfers<3>();
}

TEST(AmrMHD, SubcycledWaveAcrossPeriodicSeamsAndPartialCoarsening3D) {
    Settings const settings(MhdCleaning::ct);
    checkTransfers<3>(TimeStepping::subcycle);
}

template <int D, int N>
void checkFaceProlongation() {
    using Basis = amr::PotentialBasis<D, N>;
    typename Basis::Potential p;
    for (size_t m = 0; m < p.size(); ++m)
        p[m] = std::sin(1. + m);
    for (int child = 0; child < (1 << D); ++child) {
        auto const full = Basis::prolong(p, child);
        for (int i = 0; i < D; ++i)
            for (int j = 0; j < D; ++j) {
                if (i == j)
                    continue;
                auto const trace = Basis::prolongTrace(p, i, j, child);
                int const e = N * ((child >> i) & 1);
                for (int m = 0; m <= N; ++m)
                    for (int k = 0; k < Basis::depth; ++k) {
                        int const slot = i < j ? Basis::index(i, j, e, m, k) :
                                                 Basis::index(j, i, m, e, k);
                        EXPECT_EQ(trace[m * Basis::depth + k], full[slot]);
                    }
            }
    }
}

TEST(AmrMHD, TangentialPotentialTransferMatchesFullChild) {
    checkFaceProlongation<2, 2>();
    checkFaceProlongation<2, 3>();
    checkFaceProlongation<3, 3>();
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

TEST(AmrMHD, InvalidEndTimeLeavesStepAndFieldsUntouched) {
    Settings const settings(MhdCleaning::ct);
    amr::MHD<2, 3> grid(8, 1);
    initialize(grid);
    auto const before = grid.totals();
    EXPECT_THROW(grid.advance(0., std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
    EXPECT_EQ(grid.lastFineSteps(), 0);
    EXPECT_EQ(grid.lastCellUpdates(), 0u);
    EXPECT_EQ(grid.totals(), before);
}

TEST(AmrMHD, CheckpointAcceptsRoundoffInLargeNormalFields) {
    Settings const settings(MhdCleaning::ct);
    using Grid = amr::MHD<2, 3>;
    Grid grid(8, 1);
    initialize(grid);
    refineCorner(grid);
    // Change magnetic and velocity units by an exact power of two.
    constexpr double scale = 0x1p30;
    auto background = grid.background();
    for (auto &b : background)
        b *= scale;
    Grid::Layout layout;
    std::vector<Grid::Fields> fields;
    Grid::Potentials potentials;
    for (size_t p = 0; p < grid.size(); ++p) {
        layout.push_back(grid.region(p));
        fields.push_back(grid.state(p));
        for (int f : {0, 1, 2, 4, 5, 6, 7})
            for (auto &mode : fields.back()[f])
                mode *= f == 4 ? scale * scale : scale;
        potentials.push_back(grid.potential(p));
        for (auto &cell : potentials.back())
            for (double &a : cell)
                a *= scale;
    }
    double const jump = grid.maxNormalJump();
    grid.restore(layout, fields, true, background, std::move(potentials));
    EXPECT_DOUBLE_EQ(grid.maxNormalJump() / scale, jump);
}

TEST(AmrMHD, InconsistentBackgroundIsRejectedBeforeOverwritingMagneticModes) {
    Settings const settings(MhdCleaning::ct);
    using Grid = amr::MHD<2, 3>;
    Grid grid(8, 1);
    initialize(grid);
    refineCorner(grid);
    auto const before = grid.totals();
    Grid::Layout layout;
    std::vector<Grid::Fields> fields;
    Grid::Potentials potentials;
    for (size_t p = 0; p < grid.size(); ++p) {
        layout.push_back(grid.region(p));
        fields.push_back(grid.state(p));
        potentials.push_back(grid.potential(p));
    }
    auto background = grid.background();
    background[0] += 0.001;
    EXPECT_THROW(
        grid.restore(layout, fields, true, background, std::move(potentials)), std::runtime_error);
    checkInvariants(grid, before);
}

void checkCTSamples(auto const &samples, size_t count) {
    EXPECT_EQ(samples.count, count);
    EXPECT_LT(samples.divergence, 2e-12);
    EXPECT_LT(samples.coarseFineJump, 2e-12);
    EXPECT_LT(samples.jump, 2e-12);
}

// Compare the proposed interval with the CFL step on the identical mesh.
// A copied outer trace is not a prediction of the waiting cell interior.
template <int D>
void wenoWaveInterval(int n, int depth, int ratio, double pressure, int retries) {
    Settings const settings(MhdCleaning::ct);
    globalOptions.hydro.reconstruction = "weno";
    globalOptions.hydro.integrator = "rk";
    globalOptions.hydro.gamma = 5. / 3;
    globalOptions.amr.ratio = ratio;
    using Grid = amr::MHD<D, 3>;
    constexpr auto mode = D == 2 ? amr::LayoutMode::patch : amr::LayoutMode::octree;
    constexpr int block = D == 2 ? 4 : 2;
    Grid grid(n, depth, mode, block);
    grid.initialize(
        [&](auto const &x) {
            auto u = [&] {
                if constexpr (D == 2)
                    return mhd::alfvenWave(x);
                else
                    return mhd::alfvenWave3D(x);
            }();
            u[4] += (pressure - 0.1) / (globalOptions.hydro.gamma - 1);
            return u;
        },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);
    std::vector<std::vector<amr::PointD<D>>> tags(depth);
    for (auto &level : tags)
        level.push_back({});
    ASSERT_TRUE(grid.regrid(amr::makeLayout<D>(n, tags, mode, block)));
    ASSERT_GT(grid.coarseFineFaces(), 0u);
    auto const initial = grid.totals();
    auto control = grid;
    double const fineDt = control.advance(0., 1., TimeStepping::synchronized);
    typename Grid::CTChecks checks;
    double const dt = grid.advance(0., 1., TimeStepping::subcycle, &checks);
    int const steps = amr::refinementPower(depth);
    EXPECT_EQ(grid.lastFineSteps(), steps);
    EXPECT_DOUBLE_EQ(dt, std::ldexp(fineDt * steps, -retries));
    int const parents = (steps - 1) / (ratio - 1);
    checkCTSamples(checks.stages, steps + 2 * (parents + steps));
    checkCTSamples(checks.intermediate, (ratio - 1) * parents);
    checkCTSamples(checks.closing, parents);
    checkInvariants(grid, initial);
}

TEST(AmrMHD, WenoSubcyclingChecksOnlyCurrentDonors) {
    wenoWaveInterval<2>(32, 1, 3, 0.1, 0);
    // On the middle level, a coarse donor to level two need not be
    // a provisional fine donor to level zero.
    wenoWaveInterval<3>(8, 2, 2, 0.03, 0);
    // A genuinely inadmissible provisional donor still halves the step.
    wenoWaveInterval<3>(8, 2, 2, 0.01, 2);
}

TEST(AmrMHD, WenoLimitedSubcyclingPreservesBilinearDonorPotential) {
    namespace lit = mhd::literature;
    Settings const settings(MhdCleaning::ct);
    globalOptions.hydro.reconstruction = "weno";
    globalOptions.hydro.integrator = "rk";
    globalOptions.amr.ratio = 2;
    for (auto problem : {lit::Case::rotor, lit::Case::blast, lit::Case::alignedBlast}) {
        SCOPED_TRACE(static_cast<int>(problem));
        bool const rotor = problem == lit::Case::rotor;
        globalOptions.hydro.gamma = rotor ? 1.4 : 5. / 3;
        amr::MHD<2, 2> grid(rotor ? 32 : 64, 1);
        grid.initialize([&](auto const &x) { return lit::initial(problem, x); },
            [&](auto const &x) { return lit::potential(problem, x); }, lit::background(problem), true);
        ASSERT_TRUE(grid.adapt(0.08));
        ASSERT_GT(grid.coarseFineFaces(), 0u);
        auto const initial = grid.totals();
        for (int i = 0; i < 3; ++i) {
            auto control = grid;
            double const fineDt = control.advance(0., 1., TimeStepping::synchronized);
            amr::MHD<2, 2>::CTChecks checks;
            ASSERT_DOUBLE_EQ(grid.advance(0., 1., TimeStepping::subcycle, &checks), 2 * fineDt);
            checkCTSamples(checks.stages, 5);
            checkCTSamples(checks.intermediate, 1);
            checkCTSamples(checks.closing, 1);
            checkInvariants(grid, initial);
        }
    }
}

// The one-cell gap makes some cells both provisional fine donors and
// dense coarse donors. A mixed edge then touches two different rings.
template <int D>
void nestedSubsteps(int ratio, bool ader) {
    Settings const settings(MhdCleaning::ct);
    globalOptions.amr.ratio = ratio;
    globalOptions.hydro.integrator = ader ? "ader" : "rk";
    using Grid = amr::MHD<D, 3>;
    Grid grid(4, 2);
    initialize(grid);
    auto const totals = grid.totals();
    typename Grid::Layout layout;
    amr::Region<D> box(4);
    for (int l = 0; l < 2; ++l) {
        amr::PointD<D> lo, hi;
        lo.fill(l ? ratio + 1 : 1);
        hi.fill(lo[0] + 2);
        amr::Region<D> const inner(lo, hi);
        for (auto const &patch : amr::subtract(box, inner))
            layout.push_back({l, patch});
        box = amr::refine(inner);
    }
    layout.push_back({2, box});
    ASSERT_TRUE(grid.regrid(layout));
    ASSERT_GT(grid.coarseFineFaces(), 0u);
    typename Grid::CTChecks checks;
    double t = 0;
    for (int i = 0; i < 2; ++i) {
        double const dt = grid.advance(t, 1., TimeStepping::subcycle, &checks);
        ASSERT_GT(dt, 0.);
        t += dt;
        int const fine = ratio * ratio;
        // A joint first RK evaluation starts all descendants. The
        // other two evaluations are separate for each level step.
        checkCTSamples(checks.stages, ader ? fine : fine + 2 * (1 + ratio + fine));
        int const parents = ader ? ratio : 1 + ratio;
        checkCTSamples(checks.intermediate, (ratio - 1) * parents);
        checkCTSamples(checks.closing, parents);
        checkInvariants(grid, totals);
    }
}

TEST(AmrMHD, ConstrainedPotentialAtEveryNestedSubstep) {
    for (bool ader : {false, true}) {
        SCOPED_TRACE(ader ? "ADER" : "SSPRK");
        nestedSubsteps<3>(2, ader);
        nestedSubsteps<2>(3, ader);
    }
}

TEST(AmrMHD, IntermediateWaveChecksAreReadOnly) {
    Settings const settings(MhdCleaning::ct);
    // Ratio three keeps both advances on the host in CUDA builds.
    globalOptions.amr.ratio = 3;
    using Grid = amr::MHD<3, 3>;
    Grid grid(4, 1);
    initialize(grid);
    refineCorner(grid);
    auto control = grid;
    Grid::CTChecks checks;
    double const dt = grid.advance(0., 1., TimeStepping::subcycle, &checks);
    checkCTSamples(checks.stages, 11);
    checkCTSamples(checks.intermediate, 2);
    checkCTSamples(checks.closing, 1);
    EXPECT_DOUBLE_EQ(dt, control.advance(0., 1., TimeStepping::subcycle));
    for (size_t p = 0; p < grid.size(); ++p) {
        EXPECT_EQ(grid.potential(p), control.potential(p));
        for (size_t f = 0; f < grid.state(p).size(); ++f)
            for (size_t m = 0; m < grid.state(p)[f].size(); ++m)
                EXPECT_TRUE((grid.state(p)[f][m] == control.state(p)[f][m]).min());
    }
}

TEST(AmrMHD, ConstantElectricFieldAtSplitEdges) {
    Settings const settings(MhdCleaning::ct);
    using Grid = amr::MHD<3, 3>;
    Grid grid(4, 1);
    // All three EMFs are nonzero. Losing a coarse quadrant can leave a
    // divergence-free but spurious curl even in this constant flow.
    std::array<double, 3> const b{0.41, -0.32, 0.65};
    auto const u = Grid::State::fromPrimitive(1.1, {0.3, -0.1, -0.2}, 0.9, b);
    grid.initialize(
        [&](auto const &) { return u; }, [](auto const &) { return std::array<double, 3>{}; }, b);
    refineCorner(grid);
    auto const before = grid.totals();
    double time = 0, worst = 0;
    for (int step = 0; step < 8; ++step) {
        time += grid.advance(time, 1, TimeStepping::subcycle);
        checkInvariants(grid, before);
        for (size_t p = 0; p < grid.size(); ++p) {
            auto const &fields = grid.state(p);
            for (int f = 0; f < u.fieldCount(); ++f)
                for (size_t m = 0; m < fields[f].size(); ++m)
                    for (double v : fields[f][m])
                        worst = std::max(worst, std::abs(v - (m == 0 ? u[f] : 0.)));
        }
    }
    EXPECT_LT(worst, 2e-12);
}

TEST(AmrMHD, LimitedVortexAcrossThreeLevels) {
    Settings const settings(MhdCleaning::ct);
    constexpr auto tree = amr::LayoutMode::octree;
    amr::MHD<2, 2> grid(16, 2, tree, 2);
    grid.initialize(mhd::orszagTang, mhd::orszagTangPotential, {}, true);
    auto const before = grid.totals();
    std::vector<std::vector<amr::PointD<2>>> tags(2);
    tags[0].push_back({3, 3});
    tags[1].push_back({6, 6});
    ASSERT_TRUE(grid.regrid(amr::makeLayout<2>(16, tags, tree, 2)));
    double t = 0;
    for (int step = 0; step < 6; ++step) {
        amr::MHD<2, 2>::CTChecks checks;
        t += grid.advance(t, 1, TimeStepping::subcycle, &checks);
        ASSERT_EQ(grid.lastFineSteps(), 4);
        checkCTSamples(checks.stages, 11);
        checkCTSamples(checks.intermediate, 3);
        checkCTSamples(checks.closing, 3);
        checkInvariants(grid, before);
    }
}

TEST(AmrMHD, SingleOccupiedLevelUsesOneStep) {
    Settings const settings(MhdCleaning::ct);
    for (int level : {0, 1}) {
        amr::MHD<2, 3> sync(8, 2), local(8, 2);
        for (auto *grid : {&sync, &local}) {
            initialize(*grid);
            // Leave the base level empty in the fully refined case.
            if (level == 1) {
                ASSERT_TRUE(grid->regrid({{1, amr::Region<2>(16)}}));
            }
        }
        auto const initial = sync.totals();
        double const dt = sync.advance(0, 1);
        ASSERT_GT(dt, 0);
        EXPECT_EQ(local.advance(0, 1, TimeStepping::subcycle), dt);
        EXPECT_EQ(local.lastFineSteps(), 1);
        EXPECT_EQ(local.lastCellUpdates(), local.cells());
        checkInvariants(local, initial);
        EXPECT_EQ(sync.potential(0), local.potential(0));
        for (size_t f = 0; f < sync.state(0).size(); ++f) {
            for (size_t m = 0; m < sync.state(0)[f].size(); ++m) {
                EXPECT_TRUE((sync.state(0)[f][m] == local.state(0)[f][m]).min());
            }
        }
    }
}

void movingNestedOctreeWave(TimeStepping method) {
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
        std::array<size_t, 3> counts{};
        for (size_t p = 0; p < grid.size(); ++p)
            counts[grid.region(p).level] += grid.region(p).box.volume();
        ASSERT_TRUE(counts[0] && counts[1] && counts[2]);
        check();
        double const dt = grid.advance(time, 1, method);
        ASSERT_GT(dt, 0);
        time += dt;
        bool const local = method == TimeStepping::subcycle;
        EXPECT_EQ(grid.lastFineSteps(), local ? 4 : 1);
        EXPECT_EQ(grid.lastCellUpdates(),
            local ? counts[0] + 2 * counts[1] + 4 * counts[2] : grid.cells());
        check();
    }
    ASSERT_TRUE(grid.regrid(amr::makeLayout<3>(n, {}, tree, 2)));
    check();
    auto const e = measure(grid, time);
    EXPECT_LT(e.wave, 1.e-4);
    EXPECT_LT(e.transverse, 1.e-4);
    std::printf("AMR moving 3D t=%.9g wave_l1=%.9g transverse_l1=%.9g rho_l1=%.9g "
                "peak_divB=%.9g peak_Bn_jump=%.9g stepping=%s\n",
        time, e.wave, e.transverse, e.density, worstDiv, worstJump, stepName(method));
}

TEST(AmrMHD, MovingNestedOctreeWave) {
    movingNestedOctreeWave(TimeStepping::synchronized);
}

TEST(AmrMHD, MovingNestedOctreeWaveSubcycled) {
    movingNestedOctreeWave(TimeStepping::subcycle);
}

struct WaveRun {
    Errors error;
    int steps = 0;
    size_t updates = 0;
};

WaveRun quarterPeriod(int n, TimeStepping method) {
    amr::MHD<2, 3> grid(n, 1);
    EXPECT_EQ(grid.useCT(), getOptions().hydro.mhdCleaning == MhdCleaning::ct);
    initialize(grid);
    auto const initial = grid.totals();
    refineCorner(grid);
    checkInvariants(grid, initial);
    // The refined corner contains n^2 fine cells. Only these cells
    // should be advanced twice per synchronization interval.
    bool const local = method == TimeStepping::subcycle;
    size_t const updates = grid.cells() + (local ? size_t(n) * n : 0);
    constexpr double end = 0.25 / std::numbers::sqrt2;
    WaveRun run;
    double time = 0;
    while (time < end) {
        double const dt = grid.advance(time, end, method);
        if (!(time + dt > time && dt <= end - time)) {
            ADD_FAILURE() << "Invalid time step " << dt;
            return run;
        }
        time += dt;
        EXPECT_EQ(grid.lastFineSteps(), local ? 2 : 1);
        EXPECT_EQ(grid.lastCellUpdates(), updates);
        ++run.steps;
        run.updates += grid.lastCellUpdates();
        checkInvariants(grid, initial);
    }
    EXPECT_DOUBLE_EQ(time, end);
    run.error = measure(grid, time);
    std::printf("AMR Alfven solver=%s cleaning=%s n=%d cells=%zu coarse_fine_faces=%zu "
                "wave_l1=%.9g transverse_l1=%.9g rho_l1=%.9g divB_max=%.9g Bn_jump_max=%.9g "
                "stepping=%s steps=%d cell_updates=%zu\n",
        getOptions().hydro.mhdSolver == RiemannSolver::hlld ? "hlld" : "hll",
        grid.useCT() ? "ct" : "glm", n, size_t(grid.cells()), size_t(grid.coarseFineFaces()),
        run.error.wave, run.error.transverse, run.error.density, grid.maxMagneticDivergence(),
        grid.maxNormalJump(), stepName(method), run.steps, run.updates);
    return run;
}

void checkConvergence(Errors const &coarse, Errors const &medium, Errors const &fine) {
    EXPECT_GT(coarse.wave, 3 * medium.wave);
    EXPECT_GT(medium.wave, 3 * fine.wave);
    EXPECT_GT(coarse.transverse, 3 * medium.transverse);
    EXPECT_GT(medium.transverse, 3 * fine.transverse);
    EXPECT_LT(fine.wave, 2e-5);
    EXPECT_LT(fine.transverse, 4e-5);
    EXPECT_LT(fine.density, 2e-5);
}

TEST(AmrMHD, MixedLeafAlfvenConvergence) {
    Settings const settings(MhdCleaning::ct);
    std::array<Errors, 3> sync, local;
    for (size_t i = 0; i < sync.size(); ++i) {
        int const n = 8 << i;
        SCOPED_TRACE(n);
        auto const uniformTime = quarterPeriod(n, TimeStepping::synchronized);
        auto const subcycled = quarterPeriod(n, TimeStepping::subcycle);
        EXPECT_LT(subcycled.steps, uniformTime.steps);
        EXPECT_LT(subcycled.updates, uniformTime.updates);
        sync[i] = uniformTime.error;
        local[i] = subcycled.error;
    }
    checkConvergence(sync[0], sync[1], sync[2]);
    checkConvergence(local[0], local[1], local[2]);
}

TEST(AmrMHD, HllSupportsBothCleaningModes) {
    for (auto const mode : {MhdCleaning::ct, MhdCleaning::glm}) {
        Settings const settings(mode, RiemannSolver::hll);
        for (auto const method : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            SCOPED_TRACE(stepName(method));
            auto const e = quarterPeriod(8, method).error;
            EXPECT_LT(e.wave, 0.002);
            EXPECT_LT(e.transverse, 0.003);
            EXPECT_LT(e.density, 0.001);
        }
    }
}

template <int D>
void checkAderWave(TimeStepping method) {
    amr::MHD<D, 3> grid(8, 1);
    initialize(grid);
    auto const initial = grid.totals();
    refineCorner(grid);
    double t = 0.;
    for (int cycle = 0; cycle < 3; ++cycle) {
        double const dt = grid.advance(t, 1., method);
        ASSERT_GT(dt, 0.);
        t += dt;
        EXPECT_EQ(grid.lastFineSteps(), method == TimeStepping::subcycle ? 2 : 1);
        checkInvariants(grid, initial);
        if (cycle == 1) {
            refineCorner(grid, true);
            checkInvariants(grid, initial);
        }
    }
    auto const error = measure(grid, t);
    auto const stationary = measure(grid, 0.);
    EXPECT_LT(error.wave, 0.25 * stationary.wave);
    EXPECT_LT(error.transverse, 0.25 * stationary.transverse);
}

TEST(AmrMHD, DistributedIdlePeersDoNotSendEmptyBatches) {
    amr::distributed::MagneticTraffic traffic;
    int calls = 0;
    auto const replies = amr::distributed::magneticBatches(
        std::vector<amr::distributed::MagneticJob>(3), traffic, [&] { ++calls; });
    EXPECT_EQ(calls, 1);
    EXPECT_EQ(replies.size(), 3u);
    EXPECT_EQ(traffic.buffers, 0u);
    EXPECT_EQ(traffic.bytes, 0u);
}

TEST(AmrMHD, DistributedRejectsInvalidLevelsExtentsAndClocksBeforeUnpacking) {
    using Grid = amr::MHD<3, 3>;
    amr::distributed::MagneticJob job{3, 3, 8, 2, 4, 1, 1.e-5, 0., {}, {1, 2, 2, 2}, {}};
    for (int level : {-1, 3, std::numeric_limits<int>::max()}) {
        job.shape[0] = level;
        EXPECT_THROW(Grid::remoteTerms(job), std::invalid_argument);
    }
    job.shape[0] = 1;
    for (int extent : {-1, 0, 17}) {
        job.shape[1] = extent;
        EXPECT_THROW(Grid::remoteTerms(job), std::invalid_argument);
    }
    job.shape[1] = 2;
    for (int steps : {-1, 0, 3, 8}) {
        job.fineSteps = steps;
        EXPECT_THROW(Grid::remoteTerms(job), std::invalid_argument);
    }
    job.fineSteps = 4;
    for (int tick : {-2, 4}) {
        job.tick = tick;
        EXPECT_THROW(Grid::remoteTerms(job), std::invalid_argument);
    }
    job.tick = 1;
    job.width = 8192;
    job.shape = {2, 32768, 32768, 2};
    EXPECT_THROW(Grid::remoteTerms(job), std::overflow_error);
    job.shape.back() = 1;
    EXPECT_THROW(Grid::remoteTerms(job), std::runtime_error);
}

TEST(AmrMHD, DistributedGlmPatchResidualsUseEachLevelSpacing) {
    Settings const settings(MhdCleaning::glm, RiemannSolver::hll);
    using Grid = amr::MHD<2, 2>;
    auto const state = Grid::State::fromPrimitive(1., {}, 1., {});
    // Two independent 2x2 patches with different cell widths.
    amr::distributed::MagneticJob job{2, 2, 8, 1, 2, -1, 0., 1., {}, {0, 2, 2, 1, 2, 2}, {}};
    constexpr size_t rows = 9 * kModeSize<2, 2>;
    for (int p = 0; p < 2; ++p) {
        for (int f = 0; f < 9; ++f) {
            job.data.insert(job.data.end(), 4, state[f]);
            job.data.insert(job.data.end(), 4 * (kModeSize<2, 2> - 1), 0.);
        }
    }
    auto const result = Grid::remoteTerms(job);
    ASSERT_EQ(result.size(), 8 * rows);
    // The sole interior x-face transfers pressure between adjacent cells.
    EXPECT_LT(result[0], 0.);
    EXPECT_DOUBLE_EQ(result[0], -result[2]);
    EXPECT_DOUBLE_EQ(result[4 * rows], 2 * result[0]);
    job.data.pop_back();
    EXPECT_THROW(Grid::remoteTerms(job), std::runtime_error);
}

TEST(AmrMHD, DistributedCtContinuesWaitingResidualAndRejectsBadPredictor) {
    Settings const settings(MhdCleaning::ct, RiemannSolver::hll);
    using Grid = amr::MHD<2, 2>;
    auto const state = Grid::State::fromPrimitive(1., {}, 1., {});
    amr::distributed::MagneticJob job{2, 2, 8, 1, 2, 1, 1.e-5, 0., {}, {0, 2, 2}, {}};
    constexpr size_t modes = kModeSize<2, 2>;
    constexpr size_t field = 4 * modes;
    constexpr size_t density = 3 * field;
    size_t const terms = 6 * field + 4 * Grid::Potential{}.size();
    // Six evolved fields, frozen potential, then the earlier partial sum.
    job.data.resize(terms + 6 * field);
    for (size_t f : {0, 1, 2, 3, 4, 7}) {
        std::fill_n(job.data.begin() + (f == 7 ? 5 : f) * field, 4, state[f]);
    }
    job.data[terms + density] = 0.375;
    auto const result = Grid::remoteTerms(job);
    ASSERT_EQ(result.size(), terms);
    EXPECT_DOUBLE_EQ(result[density], 0.375);
    job.data[density] = -1.;
    EXPECT_TRUE(Grid::remoteTerms(job).empty());
}

TEST(AmrMHD, AderWaveAcrossMovingCoarseFineSeams) {
    for (auto mode : {MhdCleaning::ct, MhdCleaning::glm}) {
        Settings const settings(mode);
        globalOptions.hydro.integrator = "ader";
        for (auto method : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            SCOPED_TRACE(stepName(method));
            SCOPED_TRACE(mode == MhdCleaning::ct ? "CT" : "GLM");
            checkAderWave<2>(method);
            checkAderWave<3>(method);
        }
    }
}

TEST(AmrMHD, AderLimitedVortexAcrossThreeLevels) {
    for (auto mode : {MhdCleaning::ct, MhdCleaning::glm}) {
        Settings const settings(mode, RiemannSolver::hll);
        globalOptions.hydro.integrator = "ader";
        auto const tree = amr::LayoutMode::octree;
        amr::MHD<2, 2> grid(16, 2, tree, 2);
        grid.initialize(mhd::orszagTang, mhd::orszagTangPotential, {}, true);
        auto const initial = grid.totals();
        std::vector<std::vector<amr::PointD<2>>> tags(2);
        tags[0].push_back({3, 3});
        tags[1].push_back({6, 6});
        ASSERT_TRUE(grid.regrid(amr::makeLayout<2>(16, tags, tree, 2)));
        double time = 0;
        for (int step = 0; step < 3; ++step) {
            time += grid.advance(time, 1., TimeStepping::subcycle);
            EXPECT_EQ(grid.lastFineSteps(), 4);
            checkInvariants(grid, initial);
        }
    }
}

TEST(AmrMHD, AderIncludesCleaningSourceInPredictorAndCorrector) {
    Settings const settings(MhdCleaning::glm);
    globalOptions.hydro.integrator = "ader";
    using Grid = amr::MHD<2, 3>;
    Grid grid(8, 0);
    auto const u = Grid::State::fromPrimitive(1., {}, 1., {}, 0.25);
    grid.initialize([&](auto const &) { return u; },
        [](auto const &) { return std::array<double, 1>{}; }, {});
    double const dt = grid.advance(0., 0.005);
    double const z = dt * Grid::State::kDamping * std::sqrt(Grid::State::adiabaticIndex()) * 8;
    double const exact = u.getPsi() * (1 - z + z * z * (0.5 - z / 6));
    for (double const psi : grid.state(0).getPsi()[0]) {
        EXPECT_NEAR(psi, exact, 2e-14);
    }
}

}    // namespace
