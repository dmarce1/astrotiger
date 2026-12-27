#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <valarray>
#include <vector>

#include <gtest/gtest.h>

#include "amr_hydro.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"
#include "srhd_problems.hpp"
#include "weno.hpp"
#include "weno_amr.hpp"

namespace {

struct WenoAmr : testing::Test {
    std::string const previous = globalOptions.hydro.reconstruction;

    void SetUp() override {
        globalOptions.hydro.reconstruction = "weno";
    }

    void TearDown() override {
        globalOptions.hydro.reconstruction = previous;
    }
};

template <int D>
void checkHalfAverages() {
    std::array<double, kModeSize<D, 3>> full{}, compact{};
    for (size_t m = 0; m < full.size(); ++m)
        full[m] = (2. * m + 1.) / 8.;
    compact[0] = full[0];
    for (int m : amr::weno_detail::childModes<D>)
        compact[m] = full[m];
    for (int child = 0; child < 1 << D; ++child)
        EXPECT_EQ((amr::prolong<D, 3>(full, child)[0]), (amr::prolong<D, 3>(compact, child)[0]));
}

TEST_F(WenoAmr, DiagonalHaloCarriesMeansAndOnlyNecessaryPredictors) {
    using Use = amr::distributed::HaloUse;
    using enum amr::distributed::HydroTrace;
    auto const select = [](unsigned char corner, auto trace, int start) {
        return amr::weno_detail::packet({.corner = corner}, trace, 1, start, 10);
    };
    EXPECT_EQ(select(Use::same, state, -1).state, 1);
    EXPECT_EQ(select(Use::same, limited, -1).state, 0);
    EXPECT_EQ(select(Use::same, predictor, 0).state, 0);
    EXPECT_EQ(select(Use::finer, predictor, 0).state, 10);
    EXPECT_EQ(select(Use::finer, predictor, 2).state, 0);
    EXPECT_EQ(select(Use::coarser, endpoint, 1).state, 0);
    auto const begin = select(Use::finer, limitedStart, 0);
    EXPECT_TRUE(begin.save && begin.species && begin.speciesHistory);
    auto const middle = select(Use::finer | Use::same, rkFirst, 0);
    EXPECT_EQ(middle.state, 1);
    EXPECT_EQ(middle.history, 10);
    EXPECT_TRUE(middle.species && middle.speciesHistory);
}

TEST_F(WenoAmr, MixedHaloPacketReproducesEveryChildMean) {
    checkHalfAverages<2>();
    checkHalfAverages<3>();
}

auto contact(std::array<double, 2> const &x) {
    double const phase = 2 * std::numbers::pi * (x[0] + x[1]);
    return problems::hydroState(1 + 0.2 * std::sin(phase), 0.5, -0.125, 1.);
}

template <typename Mesh>
void checkCorners() {
    // Nonaligned corners and both periodic seams must produce exactly
    // the same signed stencil as an unsplit grid. Spoil the cached
    // coefficients twice to check restart and post-source preparation.
    constexpr int n = 8;
    typename Mesh::Layout const patches{
        {0, {{0, 0}, {3, n}}}, {0, {{3, 0}, {n, 5}}}, {0, {{3, 5}, {n, n}}}};
    Mesh single(n, 0), split(n, 0);
    split.reset(patches);
    single.initialize(contact);
    split.initialize(contact);
    auto const poison = [](size_t, auto &fields, double) {
        for (int m = 1; m < kModeSize<2, 3>; ++m)
            fields[2][m] = -2.;
    };
    for (size_t p = 0; p < split.size(); ++p)
        poison(p, split.state(p), 0.);
    typename Mesh::Kick kick;
    kick.apply = poison;
    double constexpr dt = 1.e-3;
    auto const initial = single.state(0).getDensity()[0];
    ASSERT_EQ(single.advance(0., dt), dt);
    ASSERT_EQ(split.advance(0., dt, amr::TimeStepping::synchronized, kick), dt);
    auto const &rho = single.state(0).getDensity();
    EXPECT_GT(std::abs(initial - rho[0]).max(), 1.e-5);
    for (size_t p = 0; p < split.size(); ++p) {
        auto const &box = split.region(p).box;
        forEach(box, [&](amr::Point x) {
            auto const modes = weno::reconstruct<double, 2, 3>([&](auto const &delta) {
                int const i = (x[0] + delta[0] + n) % n;
                int const j = (x[1] + delta[1] + n) % n;
                return rho[0][n * i + j];
            }, 1. / n);
            auto const i = box.flatten(x);
            for (size_t m = 0; m < modes.size(); ++m)
                EXPECT_NEAR(split.state(p).getDensity()[m][i], modes[m], 2.e-13);
        });
    }
}

TEST_F(WenoAmr, RkRectanglesIncludeDiagonalMeansAndDiscardOldModes) {
    checkCorners<amr::Hydro>();
}

TEST_F(WenoAmr, AderRectanglesIncludeDiagonalMeansAndDiscardOldModes) {
    checkCorners<amr::AderHydro>();
}

template <typename Mesh>
void checkMixed(auto const &initial) {
    constexpr int D = Mesh::dimensions;
    constexpr int n = D == 2 ? 8 : 4;
    amr::Region<D> const domain(n), corner(n / 2);
    typename Mesh::Layout layout;
    for (auto const &box : amr::subtract(domain, corner))
        layout.push_back({0, box});
    layout.push_back({1, amr::refine(corner)});
    Mesh mesh(n, 1);
    mesh.initialize(initial);
    auto const before = mesh.totals();
    mesh.regrid(layout);
    Mesh worker(n, 1, layout, std::vector<size_t>(layout.size()));
    for (size_t p = 0; p < mesh.size(); ++p) {
        worker.state(p) = mesh.state(p);
        // Exercise coarse-to-fine sampling from new polynomials.
        for (int m = 1; m < kModeSize<D, 3>; ++m)
            worker.state(p)[D][m] = -3.;
    }
    double time = 0;
    for (auto stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        double const end = time + 1.e-4;
        double const dt = mesh.advance(time, end, stepping);
        ASSERT_EQ(dt, end - time);
        ASSERT_EQ(worker.advance(time, end, stepping), dt);
        EXPECT_EQ(mesh.lastFineSteps(), stepping == amr::TimeStepping::subcycle ? 2 : 1);
        auto const after = mesh.totals();
        for (size_t f = 0; f < before.size(); ++f)
            EXPECT_NEAR(after[f], before[f], 2.e-12);
        for (size_t p = 0; p < mesh.size(); ++p) {
            for (int f = 0; f < Mesh::State::kFields; ++f) {
                auto const &a = mesh.state(p)[f][0];
                auto const &b = worker.state(p)[f][0];
                EXPECT_LT(std::abs(a - b).max(), 2.e-13);
            }
            EXPECT_GT(mesh.state(p)[D][0].min(), 0.);
        }
        time = end;
    }
    mesh.regrid({{0, domain}});
    auto const final = mesh.totals();
    for (size_t f = 0; f < before.size(); ++f)
        EXPECT_NEAR(final[f], before[f], 2.e-12);
}

template <class Mesh>
void checkMixture() {
    constexpr int n = 8;
    amr::Region<2> const box(n), corner(n / 2);
    typename Mesh::Layout layout;
    for (auto const &part : amr::subtract(box, corner))
        layout.push_back({0, part});
    layout.push_back({1, amr::refine(corner)});
    Mesh a(n, 1), b(n, 1);
    for (auto *mesh : {&a, &b}) {
        mesh->reset(layout);
        mesh->initialize(contact);
        mesh->initializeSpecies(2, [](auto x, auto f) {
            f[0] = .5 + .25 * std::cos(2 * std::numbers::pi * (x[0] - x[1]));
            f[1] = 1. - f[0];
        });
    }
    auto const mass = [&](auto &mesh) {
        double sum = 0;
        for (size_t p = 0; p < layout.size(); ++p) {
            auto const &f = mesh.speciesField(p);
            int const width = n << layout[p].level;
            for (size_t i = 0; i < f.cells; ++i)
                sum += f.density[i] / (width * width);
        }
        return sum;
    };
    double const initial = mass(a);
    double time = 0;
    for (auto scheme : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        for (size_t p = 0; p < layout.size(); ++p)
            std::ranges::fill(b.speciesField(p).higher, .25);
        double const end = time + 1.e-4;
        ASSERT_EQ(a.advance(time, end, scheme), end - time);
        ASSERT_EQ(b.advance(time, end, scheme), end - time);
        EXPECT_NEAR(mass(a), initial, 1.e-13);
        for (size_t p = 0; p < layout.size(); ++p) {
            auto const &u = a.speciesField(p);
            auto const &v = b.speciesField(p);
            EXPECT_EQ(u.density, v.density);
            EXPECT_EQ(u.higher, v.higher);
            for (size_t i = 0; i < u.cells; ++i)
                EXPECT_NEAR(u.density[i] + u.density[u.cells + i],
                    a.state(p).getDensity()[0][i], 1.e-13);
        }
        time = end;
    }
}

TEST_F(WenoAmr, RefluxedSpeciesUseCurrentMeans) {
    checkMixture<amr::Hydro>();
    checkMixture<amr::AderHydro>();
}

TEST_F(WenoAmr, RkAndAderRefluxSodAndRegrid) {
    checkMixed<amr::Hydro>(initSodShockTube<double, 2>);
    checkMixed<amr::AderHydro>(initSodShockTube<double, 2>);
}

TEST_F(WenoAmr, RkAndAderRefluxObliqueContactInThreeDimensions) {
    auto const wave = [](std::array<double, 3> const &x) {
        double const phase = 2 * std::numbers::pi * (x[0] - x[1] + x[2]);
        double const rho = 1. + 0.12 * std::sin(phase);
        amr::Hydro3D::State u;
        u.setDensity(rho);
        u.setMomentum({rho * 0.5, rho * -0.25, rho * 0.125});
        u.setEnergy(1.5 + 0.5 * rho * (0.25 + 0.0625 + 0.015625));
        u.setTau(u.entropyTracer(1.5));
        return u;
    };
    checkMixed<amr::Hydro3D>(wave);
    checkMixed<amr::AderHydro3D>(wave);
}

TEST_F(WenoAmr, RelativisticRkRetainsPositiveMeans) {
    using Mesh = amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>;
    checkMixed<Mesh>(problems::srhdSod);
}

}    // namespace
