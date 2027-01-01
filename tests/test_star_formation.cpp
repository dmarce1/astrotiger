#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <unistd.h>

#include "physical_constants.hpp"
#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "amr_star_formation.hpp"
#include "stellar_hydrogen.hpp"
#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#endif

namespace {

using Mesh = amr::Hydro3D;
using Particle = dark_matter::Particle;
using star_formation::Model;
using star_formation::Population;
constexpr double infinity = std::numeric_limits<double>::infinity();

TEST(CenOstriker, ThresholdsJeansAndCooling) {
    Model model{1., 4., 0.25, 0., 10., 11000., 1.e-7, true};
    constexpr double rho = 4., dx = 0.25;
    EXPECT_FALSE(model.eligible(3.999, dx, 100., -1.));
    EXPECT_FALSE(model.eligible(rho, dx, 100., 0.));
    EXPECT_FALSE(model.eligible(rho, dx, 100., 1.));
    EXPECT_TRUE(model.eligible(rho, dx, 100., -1.));
    using std::numbers::pi;
    double const mass = rho * dx * dx * dx;
    double const criticalT = std::pow(6 * std::sqrt(rho) * mass / pi, 2. / 3) /
        (pi * model.soundSpeedSquaredPerKelvin);
    EXPECT_TRUE(model.eligible(rho, dx, criticalT * (1 - 1.e-10), -1.));
    EXPECT_FALSE(model.eligible(rho, dx, criticalT * (1 + 1.e-10), -1.));
    model.useJeans = false;
    EXPECT_TRUE(model.eligible(rho, dx, criticalT * 2, -1.));

    double const ff = std::sqrt(3 * pi / (32 * (rho + 5.)));
    auto const hot = model.convert(rho, 5., mass, 11001., ff, ff);
    EXPECT_DOUBLE_EQ(hot.fraction, .25);
    EXPECT_EQ(hot.dynamicalTime, 10.);
    EXPECT_EQ(model.convert(rho, 5., mass, 11001., ff * 1.001, ff).fraction, 0.);
    EXPECT_EQ(model.convert(rho, 5., mass, 11000., infinity, ff).fraction, .25);
    EXPECT_EQ(model.convert(rho, 5., mass, 100., infinity, 50.).fraction, .9);
    model.minimumMass = .25 * mass;
    EXPECT_EQ(model.convert(rho, 5., mass, 100., infinity, ff).fraction, .25);
    EXPECT_EQ(model.convert(rho, 5., mass, 100., infinity, .99 * ff).fraction, 0.);
}

TEST(CenOstriker, CloudDensityKeepsFiniteCornerContributions) {
    struct SinglePatch {
        amr::PatchBox<3> patch{0, amr::Region<3>(4)};
        std::size_t size() const { return 1; }
        bool owns(std::size_t) const { return true; }
        auto const &region(std::size_t) const { return patch; }
        auto locateCell(int, amr::PointD<3> x) const { return std::pair{0u, patch.box.flatten(x)}; }
    };
    auto const check = [](double length, double mass, double corner) {
        std::array bodies{Particle{{}, {}, mass}};
        auto const rho = star_formation::detail::deposit(SinglePatch{}, 0, 4, length, bodies);
        ASSERT_EQ(rho.size(), 1u);
        ASSERT_EQ(rho[0].size(), 64u);
        EXPECT_EQ(std::count(rho[0].begin(), rho[0].end(), corner), 8);
        EXPECT_EQ(std::count(rho[0].begin(), rho[0].end(), 0.), 56);
    };
    check(1., 0x1p1020, 0x1p1023);
    check(0x1.8p359, 27 * 0x1p995, 0x1p-76);
}

TEST(CenOstriker, DefaultsUnitsAndValidation) {
    Options opts;
    auto &s = opts.starFormation;
    EXPECT_FALSE(s.enabled);
    auto const model = star_formation::makeModel(opts, 1., 3.e-7, true);
    auto const c = getCgsConstants();
    double const mpc = 1.e6 * c.pc;
    EXPECT_DOUBLE_EQ(model.densityThreshold, 3.e-5);
    EXPECT_NEAR(model.minimumMass / (1.e9 * c.msol * c.g / (mpc * c.c * c.c)), 1., 1.e-14);
    EXPECT_NEAR(model.minimumTime / (1.e6 * PhysicalConstants::julianYear<double>() * c.c / mpc), 1., 1.e-14);
    EXPECT_EQ(model.efficiency, 1.);
    EXPECT_TRUE(model.useJeans);
    EXPECT_EQ(model.temperatureThreshold, 11000.);
    s.validate();
    s.efficiency = 1.01;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.efficiency = .1;
    s.minimumMass = -1.;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.minimumMass = 0.;
    s.coolingTime = -.01;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.coolingTime = 0.;
    s.overdensityThreshold = infinity;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.overdensityThreshold = 1.;
    for (double speed : {1.e-200, 1.e200}) {
        opts.hydro.velocityUnit = speed;
        EXPECT_THROW(star_formation::makeModel(opts, 1., 1., false), std::invalid_argument);
    }
    opts.hydro.velocityUnit = 1.e5;
    opts.hydro.densityUnit = 0.;
    EXPECT_THROW(star_formation::makeModel(opts, 1., 1., false), std::invalid_argument);
}

class StarFormation : public ::testing::Test {
#ifdef OCTOII_CUDA
    astro_cuda::ScopedMode cpu_{astro_cuda::Mode::cpu};
#endif
    Options saved = globalOptions;

protected:
    Model model{1., 3., 0.5, 0., 1., 11000., 1.e-6, true};
    Population stars;
    std::vector<Particle> bodies{{{.125, .125, .125}, {}, 5. / 64}};
    std::string path = (std::filesystem::path(testing::TempDir()) /
        ("octoII_stars_" + std::to_string(getpid()) + ".h5")).string();

    void SetUp() override {
        globalOptions.starFormation.enabled = true;
        globalOptions.amr.parallel = false;
    }

    void TearDown() override {
        globalOptions = std::move(saved);
        std::filesystem::remove(path);
    }

    // Exactly one dense cell. Its convergent stencil crosses the periodic seam.
    void initialize(Mesh &mesh) {
        mesh.initialize([](auto) {
            return Mesh::State({0., 0., 0., 1., .0015, Mesh::State::entropyTracer(.0015)});
        });
        auto &u = mesh.state(0);
        u[3][0][0] = 4.;
        u[0][0][0] = .5;
        u[4][0][0] = .006 + .03125;
        u[5][0][0] = Mesh::State::entropyTracer(.006);
        for (int j : {1, 3}) {
            auto const i = mesh.region(0).box.flatten({j, 0, 0});
            u[0][0][i] = j == 1 ? -.01 : .01;
            u[4][0][i] += .00005;
        }
    }

    bool form(Mesh &mesh, double dt, auto release) {
        return star_formation::form(mesh, 1., dt, dt, model, stars, bodies,
            release, [](auto, auto) { return infinity; });
    }

    amr::GravityCheckpoint metadata() {
        return {1., 1., &bodies, gravity::Method::multigrid, nullptr, &stars};
    }
};

TEST_F(StarFormation, ConservativeModesChemistryAndParticleBirth) {
    globalOptions.hydro.composition = chemistry::Composition::parse("H,C");
    Mesh mesh(4, 0);
    initialize(mesh);
    mesh.initializeSpecies(2, [](auto, auto mixture) { mixture[0] = .75; mixture[1] = .25; });
    auto &u = mesh.state(0);
    for (int f = 0; f < 6; ++f) u[f][1][0] = (f + 1) * 1.e-5;
    auto &field = mesh.speciesField(0);
    field.higher[0] = .75 * u[3][1][0];
    field.higher[field.higher.size() / 2] = .25 * u[3][1][0];
    auto const before = u;
    auto const initial = mesh.totals();
    double const ff = std::sqrt(3 * std::numbers::pi / (32 * 9.));
    bool released = false;
    ASSERT_TRUE(form(mesh, .5 * ff, [&] { released = true; }));
    EXPECT_TRUE(released);
    ASSERT_EQ(stars.births.size(), 1u);
    EXPECT_DOUBLE_EQ(stars.births[0].metallicity, .25);
    EXPECT_EQ(stars.births[0].time, .5 * ff);
    EXPECT_EQ(stars.births[0].dynamicalTime, 1.);
    ASSERT_EQ(bodies.size(), 2u);
    auto const &body = bodies.back();
    EXPECT_EQ(body.position, (dark_matter::Vector{.125, .125, .125}));
    EXPECT_EQ(body.momentum, (dark_matter::Vector{.125, 0., 0.}));
    EXPECT_DOUBLE_EQ(body.mass, 1. / 64);
    auto const final = mesh.totals();
    EXPECT_DOUBLE_EQ(initial[3], final[3] + body.mass);
    for (int d = 0; d < 3; ++d)
        EXPECT_NEAR(initial[d], final[d] + body.mass * body.momentum[d], 1.e-16);
    for (int f = 0; f < 6; ++f) {
        double const scale = f == 5 ? std::pow(.75, 1. / Mesh::State::kGamma) : .75;
        for (int m : {0, 1}) EXPECT_DOUBLE_EQ(u[f][m][0], before[f][m][0] * scale);
    }
    EXPECT_DOUBLE_EQ(field.density[0], 2.25);
    EXPECT_DOUBLE_EQ(field.density[field.cells], .75);
    EXPECT_DOUBLE_EQ(field.higher[0], .75 * u[3][1][0]);
}

TEST_F(StarFormation, RejectsWithoutMutatingOrReleasingTheField) {
    Mesh mesh(4, 0);
    initialize(mesh);
    auto const initial = mesh.totals();
    model.minimumMass = 1.;
    EXPECT_FALSE(form(mesh, 1., [] { FAIL(); }));
    model.minimumMass = 0.;
    model.temperatureThreshold = 0.;
    EXPECT_FALSE(form(mesh, 1., [] { FAIL(); }));
    EXPECT_EQ(initial, mesh.totals());
    EXPECT_TRUE(stars.births.empty());
    EXPECT_EQ(bodies.size(), 1u);
    EXPECT_TRUE(star_formation::form(mesh, 1., .01, .01, model, stars, bodies,
        [] {}, [](auto, auto) { return 0.; }));
}

TEST_F(StarFormation, CoarseFineRestrictionAndLevelLocalCic) {
    Mesh mesh(4, 1);
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    mesh.initialize([](auto) { return Mesh::State({0., 0., 0., 1., 2., 1.}); });
    auto &fine = mesh.state(1);
    fine[3][0][0] = 9.;
    fine[0][0][0] = -8.;
    auto const avg = star_formation::detail::neighbor(mesh, 0, {2, 0, 0}, 0);
    EXPECT_DOUBLE_EQ(avg[0], -1.);
    EXPECT_DOUBLE_EQ(avg[1], 2.);
    EXPECT_DOUBLE_EQ(star_formation::detail::divergenceSign(mesh, 0, 4, {1, 0, 0}), -.5);
    bodies.push_back({{.5625, .0625, .0625}, {}, 3. / 512});
    auto const rho = star_formation::detail::deposit(mesh, 1, 8, 1., bodies);
    EXPECT_TRUE(rho[0].empty());
    EXPECT_DOUBLE_EQ(rho[1][0], 3.);
}

TEST_F(StarFormation, JointRestartAndNextKick) {
    Mesh mesh(4, 0), restored(4, 0);
    initialize(mesh);
    auto const config = metadata();
    auto incoming = config;
    Population copy;
    std::vector<Particle> other;
    incoming.particles = &other;
    incoming.stars = &copy;
    stars.referenceDensity = .125;
    amr::writeCheckpoint(mesh, path, 0, 0., config);
    amr::readCheckpoint(restored, path, 1., incoming);
    EXPECT_TRUE(copy.births.empty());
    EXPECT_EQ(copy.referenceDensity, .125);
    EXPECT_EQ(other, bodies);
    std::optional<amr::PeriodicGravity<Mesh>> field;
    field.emplace(mesh, 1., 1., bodies);
    ASSERT_TRUE(form(mesh, .01, [&] { field.reset(); }));
    field.emplace(mesh, 1., 1., bodies);
    amr::writeCheckpoint(mesh, path, 1, .01, config);
    auto const step = amr::readCheckpoint(restored, path, 1., incoming);
    EXPECT_EQ(step.cycle, 1);
    ASSERT_EQ(copy.births, stars.births);
    ASSERT_EQ(other, bodies);
    amr::PeriodicGravity next(restored, 1., 1., other);
    auto const mode = amr::TimeStepping::synchronized;
    EXPECT_EQ(field->advance(.01, .01001, mode), next.advance(.01, .01001, mode));
    EXPECT_EQ(other, bodies);
    EXPECT_EQ(mesh.totals(), restored.totals());
}

TEST_F(StarFormation, RejectsIncompatibleOrCorruptRestartsAtomically) {
    Mesh mesh(4, 0);
    initialize(mesh);
    auto const config = metadata();
    amr::GravityCheckpoint const dm{1., 1., &bodies};
    amr::writeCheckpoint(mesh, path, 0, 0., dm);
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., config), std::runtime_error);
    amr::readCheckpoint(mesh, path, 1., dm);
    ASSERT_TRUE(form(mesh, .01, [] {}));
    amr::writeCheckpoint(mesh, path, 1, .01, config);
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., dm), std::runtime_error);
    globalOptions.starFormation.efficiency = .5;
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., config), std::runtime_error);
    globalOptions.starFormation.efficiency = 1.;
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        std::array<double, 3> bad{.1, 1., .5};
        file.openDataSet("star_births").write(bad.data(), H5::PredType::NATIVE_DOUBLE);
    }
    stars.births.clear();
    bodies.resize(1);
    mesh.state(0)[3][0][0] = 42.;
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., config), std::runtime_error);
    EXPECT_TRUE(stars.births.empty());
    EXPECT_EQ(bodies.size(), 1u);
    EXPECT_EQ(mesh.state(0)[3][0][0], 42.);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        int const version = 8;
        file.openAttribute("octoII_amr_version").write(H5::PredType::NATIVE_INT, &version);
    }
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., dm), std::runtime_error);
}

TEST(CenOstriker, FeedbackClockAndReconstructedMass) {
    star_formation::Feedback source{.25, .02, 1.e-5};
    star_formation::Birth const birth{1., 2., .1};
    double const first = source.formedMass(birth, 3., 1., 2.);
    EXPECT_NEAR(first, 3. * (1 - 2 / std::exp(1.)), 1.e-15);
    double const second = source.formedMass(birth, 3. - .25 * first, 3., 1.);
    EXPECT_NEAR(first + second, 3. * (1 - 2.5 * std::exp(-1.5)), 1.e-15);
    EXPECT_NEAR(source.formedMass(birth, 2., 1., 2.e-10), 1.e-20, 1.e-30);
    // Like star_feedback2, accept a step starting at x=12 in full.
    EXPECT_GT(source.formedMass(birth, 1., 25., 2.), 0.);
    EXPECT_EQ(source.formedMass(birth, 1., 25.01, 2.), 0.);
    EXPECT_EQ(source.formedMass({0., 1., 0.}, 1., 1., 1.), 0.);
    EXPECT_DOUBLE_EQ(source.formedMass(birth, 2., 1., 200.), 2.);
}

TEST_F(StarFormation, FeedbackParametersAndUnits) {
    auto &s = globalOptions.starFormation;
    EXPECT_FALSE(s.feedback);
    s.feedback = true;
    s.validate();
    auto const c = getCgsConstants().c;
    globalOptions.hydro.velocityUnit = 1.e5;
    globalOptions.hydro.densityUnit = 1.;
    auto const physical = star_formation::makeModel(globalOptions, 1., 1., false);
    EXPECT_DOUBLE_EQ(physical.feedback.ejection, .25);
    EXPECT_DOUBLE_EQ(physical.feedback.yield, .02);
    EXPECT_NEAR(physical.feedback.heat / (1.e-5 * std::pow(c / 1.e5, 2)), 1., 1.e-14);
    EXPECT_DOUBLE_EQ(star_formation::makeModel(globalOptions, 1., 1., true).feedback.heat, 1.e-5);
    globalOptions.hydro.composition = chemistry::Composition::parse("H,{{0.5,He},{0.5,C}}");
    EXPECT_THROW(star_formation::makeModel(globalOptions, 1., 1., false), std::invalid_argument);
    globalOptions.hydro.composition = chemistry::Composition::parse("H,He");
    EXPECT_NO_THROW(star_formation::makeModel(globalOptions, 1., 1., false));
    s.metalYield = .26;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.metalYield = 0;
    s.ejectionFraction = 1;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.ejectionFraction = 0;
    s.thermalEfficiency = infinity;
    EXPECT_THROW(s.validate(), std::invalid_argument);
}

TEST_F(StarFormation, FeedbackOnlyReturnsMassMomentumHeatAndRecycledMetals) {
    // Suppress new births. A pre-existing star is sufficient to invalidate gravity.
    globalOptions.hydro.composition = chemistry::Composition::parse("H,C");
    model.efficiency = 0;
    model.feedback = {.25, .02, .5};
    star_formation::detail::configureMetals(model.feedback, globalOptions.hydro.composition);
    Mesh mesh(4, 0);
    initialize(mesh);
    mesh.initializeSpecies(2, [](auto, auto x) { x[0] = .75; x[1] = .25; });
    stars.births.push_back({1., 1., .1});
    bodies.push_back({{.125, .125, .125}, {-.25, .5, .75}, 1. / 16});
    auto const before = bodies;
    double const formed = 4 * (1 - 2 / std::exp(1.));
    double const added = .25 * formed;
    int releases = 0;
    ASSERT_TRUE(form(mesh, 1., [&] { ++releases; }));
    EXPECT_EQ(releases, 1);
    EXPECT_EQ(bodies.front(), before.front());
    EXPECT_EQ(bodies.back().momentum, before.back().momentum);
    EXPECT_NEAR(bodies.back().mass, (4 - added) / 64, 1.e-16);
    auto const &u = mesh.state(0);
    EXPECT_DOUBLE_EQ(u[3][0][0], 4 + added);
    double kinetic = 0;
    for (int d = 0; d < 3; ++d) {
        double const momentum = (d ? 0 : .5) + added * before.back().momentum[d];
        EXPECT_NEAR(u[d][0][0], momentum, 1.e-15);
        kinetic += .5 * momentum * momentum / (4 + added);
    }
    double const heat = .006 + .5 * formed;
    EXPECT_NEAR(u[4][0][0], heat + kinetic, 1.e-15);
    EXPECT_NEAR(u[5][0][0], Mesh::State::entropyTracer(heat), 1.e-15);
    auto const &field = mesh.speciesField(0);
    double const carbon = 1 + (.02 * .9 + .25 * .1) * formed;
    EXPECT_NEAR(field.density[field.cells], carbon, 1.e-15);
    EXPECT_NEAR(field.density[0], 4 + added - carbon, 1.e-15);
    auto const after = bodies;
    EXPECT_FALSE(form(mesh, 14., [&] { ++releases; }));
    EXPECT_EQ(releases, 1);
    EXPECT_EQ(bodies, after);
}

TEST_F(StarFormation, HeatWithoutMassReturn) {
    Mesh mesh(4, 0);
    initialize(mesh);
    model.efficiency = 0;
    model.feedback = {0., 0., .5};
    stars.births.push_back({1., 1., 0.});
    bodies.push_back({{.125, .125, .125}, {1., 2., 3.}, 1. / 64});
    auto const before = bodies;
    auto const fields = mesh.state(0);
    ASSERT_TRUE(form(mesh, 1., [] {}));
    EXPECT_EQ(bodies, before);
    for (int f = 0; f < 4; ++f) EXPECT_EQ(mesh.state(0)[f][0][0], fields[f][0][0]);
    double const heat = .5 * (1 - 2 / std::exp(1.));
    EXPECT_NEAR(mesh.state(0)[4][0][0], fields[4][0][0] + heat, 1.e-15);
    EXPECT_NEAR(mesh.state(0)[5][0][0], Mesh::State::entropyTracer(.006 + heat), 1.e-15);
}

TEST_F(StarFormation, FeedbackUsesContainingLeafAndSkipsTinySources) {
    Mesh mesh(4, 1);
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    mesh.initialize([](auto) { return Mesh::State({0., 0., 0., 1., 2., 1.}); });
    model.efficiency = 0;
    model.feedback = {.25, 0., 1.};
    stars.births.push_back({1., 1., 0.});
    bodies.push_back({{.51, .01, .01}, {}, 1.e-15});
    auto const tiny = bodies;
    EXPECT_FALSE(form(mesh, 1., [] { FAIL(); }));
    EXPECT_EQ(bodies, tiny);
    bodies.back().mass = 1. / 512;
    ASSERT_TRUE(form(mesh, 1., [] {}));
    EXPECT_NEAR(mesh.state(1)[3][0][0], 1 + .25 * (1 - 2 / std::exp(1.)), 1.e-15);
    EXPECT_EQ(mesh.state(0)[3][0][0], 1.);
}

TEST(CenOstriker, EnzoStencilSizesAndNarrowShiftedPatch) {
    auto const check = [](amr::Region<3> box, int radius, int step, int expected) {
        std::vector<double> cells(box.volume());
        star_formation::detail::spread(box, {6, 7, 8}, radius, step, 2.,
            [&](auto i, double share) { cells.at(i) += share; });
        EXPECT_EQ(std::count(cells.begin(), cells.end(), 2. / expected), expected);
        EXPECT_EQ(std::count(cells.begin(), cells.end(), 0.), box.volume() - expected);
    };
    amr::Region<3> const full({6, 7, 8}, {11, 12, 13});
    check(full, 1, 1, 7);
    check(full, 1, 2, 19);
    check(full, 1, 3, 27);
    check(full, 2, 2, 25);
    check({{6, 7, 8}, {8, 10, 13}}, 2, 6, 15);
    check({{6, 7, 8}, {7, 8, 9}}, 1, 1, 1);
}

struct TestUV {
    std::array<std::array<double, 4>, 64> moments{};
    bool owns(std::size_t p) const { return p == 0; }
    auto &state(std::size_t) { return moments; }
};

TEST_F(StarFormation, EnzoCornerGasAndNormalStarRadiation) {
    globalOptions.hydro.composition = chemistry::Composition::parse("H,C");
    auto &s = globalOptions.starFormation;
    s.feedback = s.radiativeFeedback = true;
    s.feedbackDistRadius = 2;
    s.feedbackDistCellStep = 1;
    globalOptions.radiation.clightRsla = 4;
    auto const source = star_formation::makeModel(globalOptions, 1., 1., true).feedback;
    ASSERT_EQ(source.radius, 1);
    ASSERT_EQ(source.lightSpeed, 1.);
    Mesh mesh(4, 0);
    mesh.initialize([](auto) { return Mesh::State({0., 0., 0., 1., 1., 1.}); });
    mesh.initializeSpecies(2, [](auto, auto x) { x[0] = .75; x[1] = .25; });
    TestUV light;
    Particle star{{.01, .01, .01}, {.5, 0., 0.}, 1. / 64};
    ASSERT_TRUE(star_formation::detail::depositFeedback(mesh, 1., 1., 1., source,
        star, {1., 1., .1}, &light));
    double const formed = 1 - 2 / std::exp(1.);
    EXPECT_DOUBLE_EQ(star.mass, (1 - .25 * formed) / 64);
    auto const &u = mesh.state(0);
    auto const &tracers = mesh.speciesField(0);
    auto const &box = mesh.region(0).box;
    for (int x = 0; x < 4; ++x) for (int y = 0; y < 4; ++y) for (int z = 0; z < 4; ++z) {
        auto const i = box.flatten({x, y, z});
        double const share = std::abs(x - 1) + std::abs(y - 1) + std::abs(z - 1) <= 1 ? formed / 7 : 0.;
        double const dp = .125 * share;
        EXPECT_DOUBLE_EQ(u[3][0][i], 1 + .25 * share);
        EXPECT_DOUBLE_EQ(u[0][0][i], dp);
        EXPECT_DOUBLE_EQ(u[4][0][i], 1 + 1.e-5 * share + .5 * dp * dp / (1 + .25 * share));
        EXPECT_DOUBLE_EQ(tracers.density[tracers.cells + i], .25 + (.02 * .9 + .25 * .1) * share);
        auto const &m = light.moments[i];
        for (int d = 0; d < 3; ++d) EXPECT_EQ(m[d], 0.);
        EXPECT_DOUBLE_EQ(4 * m[3], i == 0 ? 4 * std::numbers::pi * 3.e-6 * formed : 0.);
    }
}

TEST_F(StarFormation, PhotoheatingAndEmissionBelowGasCutoff) {
    Mesh mesh(4, 0);
    initialize(mesh);
    TestUV light;
    Particle star{{.125, .125, .125}, {}, 1.e-15};
    star_formation::Feedback source{.25, 0., 0.};
    source.uv = .5;
    EXPECT_FALSE(star_formation::detail::depositFeedback(mesh, 1., 1., 1., source,
        star, {1., 1., 0.}, &light));
    EXPECT_EQ(star.mass, 1.e-15);
    EXPECT_DOUBLE_EQ(light.moments[0][3], 32.e-15 * (1 - 2 / std::exp(1.)));
    light.moments[0] = {.5, 0., 0., 1.};
    star_formation::detail::photoheat(mesh, light, std::log(2.) / 4, 2., 1.e-100);
    EXPECT_DOUBLE_EQ(light.moments[0][0], .25);
    EXPECT_DOUBLE_EQ(light.moments[0][3], .5);
    constexpr long double photon = 21.L * PhysicalConstants::electronVolt();
    constexpr double heat = static_cast<double>(1.L - PhysicalConstants::hydrogenIonization() / photon);
    EXPECT_DOUBLE_EQ(mesh.state(0)[4][0][0], .006 + .03125 + heat);
    EXPECT_DOUBLE_EQ(mesh.state(0)[5][0][0], Mesh::State::entropyTracer(.006 + heat));
}

namespace hi = star_formation::hydrogen;

TEST(CenOstriker, PhotonAndIonBalanceFromThinToSaturated) {
    // Independent constant-opacity limits, followed by coupled residuals.
    auto const thick = hi::balance(1., 0., 0., 0., 5., 1.e12);
    EXPECT_NEAR(thick.ionized, 1., 3.e-13);
    EXPECT_NEAR(thick.absorbed, .2, 1.e-13);
    EXPECT_NEAR(thick.neutral * 1.e12, -std::log(.8), 1.e-13);
    auto const thin = hi::balance(1., 0., 0., 0., .1, 1.e-20);
    EXPECT_NEAR(thin.ionized, 1.e-21, 1.e-35);
    auto const dark = hi::balance(0., 1., 0., 2., 0., 1.);
    EXPECT_DOUBLE_EQ(dark.ionized, .5);
    EXPECT_EQ(dark.absorbed, 0.);
    for (double tau : {1.e-7, 1., 10., 1.e6}) {
        for (double photons : {.001, 1., 20.}) {
            auto const [z, x, loss] = hi::balance(.75, .25, .7, 1.5, photons, tau);
            EXPECT_DOUBLE_EQ(x + z, 1.);
            EXPECT_GE(z, 0.);
            EXPECT_GE(x, 0.);
            EXPECT_NEAR(loss, -std::expm1(-tau * z), 2.e-14);
            EXPECT_NEAR(x - .25, photons * loss + .7 * z * x - 1.5 * x * x, 2.e-13);
        }
    }
}

TEST(CenOstriker, DarkRecombinationAndCollisionalCooling) {
    EXPECT_NEAR(hi::rates(1.e4).recombination, 2.59e-13, 1.e-15);
    double const energy = 3 * hi::boltzmann * 1.e4;
    auto const dark = hi::evolve(0., 1., energy, 1., 2. / 3, 1.e13, 0., 1.e3);
    EXPECT_GT(dark.fractions.neutral, .1);
    EXPECT_EQ(dark.fractions.absorbed, 0.);
    EXPECT_GT(dark.thermal, 0.);
    EXPECT_LT(dark.thermal, energy);
    auto const hot = hi::evolve(.9, .1, 100., 1., 2. / 3, 1.e10, 0., 1.);
    EXPECT_GT(hot.fractions.ionized, .5);
    EXPECT_LT(hot.thermal, 100.);
    EXPECT_GT(hot.thermal, 0.);
}

TEST_F(StarFormation, LiveHydrogenTransfersMomentsHeatAndModes) {
    Mesh mesh(4, 0);
    mesh.initialize([](auto) { return Mesh::State({.5, 0., 0., 1., 1.125, 1.}); });
    mesh.initializeSpecies(2, [](auto, auto x) { x[0] = 1.; x[1] = 0.; });
    auto &field = mesh.speciesField(0);
    auto const modes = field.higher.size() / field.density.size();
    ASSERT_GT(modes, 0u);
    field.higher[0] = .01;
    field.higher[modes * field.cells] = 0.;
    auto const composition = chemistry::Composition::parse("H,H+");
    TestUV light;
    auto &u = light.moments[0];
    u = {.6, -.3, 0., 1.05};
    auto const before = u;
    star_formation::Feedback source;
    source.hydrogenNumber = 1.;
    source.seconds = 1. / (hi::crossSection * PhysicalConstants::speedOfLight<double>());
    source.electronVolt = 1.;
    source.lightSpeed = 10.;
    hi::advance(mesh, light, source, composition, 1., 2., 1.e-100, true);
    auto const &gas = mesh.state(0);
    double const z = field.density[0], x = field.density[field.cells];
    EXPECT_GT(x, 0.);
    EXPECT_DOUBLE_EQ(z + x, 1.);
    EXPECT_NEAR(field.higher[0], .01 * z, 1.e-15);
    EXPECT_NEAR(field.higher[modes * field.cells], .01 * x, 1.e-15);
    double const loss = -std::expm1(-.5 * z);
    double kinetic = 0.;
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(u[d], before[d] * (1 - loss), 1.e-14);
        EXPECT_NEAR(gas[d][0][0] + .2 * u[d], (d ? 0 : .5) + .2 * before[d], 1.e-14);
        kinetic += .5 * gas[d][0][0] * gas[d][0][0];
    }
    EXPECT_NEAR(u[3], before[3] * (1 - loss), 1.e-14);
    double const thermal = gas[4][0][0] - kinetic;
    double const kelvin = thermal * Mesh::State::kGammaMinusOne / ((1 + x) * hi::boltzmann);
    auto const k = hi::rates(kelvin);
    double const cooling = source.seconds * x * (z * k.neutralCooling + x * k.ionCooling);
    EXPECT_NEAR(x, .1 * loss + source.seconds * x * (k.collision * z - k.recombination * x), 1.e-13);
    EXPECT_NEAR(thermal, 1. + .1 * loss * hi::excess - cooling, 1.e-12);
    EXPECT_NEAR(gas[5][0][0], Mesh::State::entropyTracer(thermal), 1.e-14);
}

TEST_F(StarFormation, FixedOpacityPressureAndIsotropicAbsorption) {
    Mesh mesh(4, 0);
    initialize(mesh);
    TestUV light;
    light.moments[0] = {1., 0., 0., 1.};
    light.moments[1] = {0., 0., 0., 1.};
    star_formation::detail::photoheat(mesh, light, std::log(2.) / 4, 2., 1.e-100, .25);
    auto const &gas = mesh.state(0);
    EXPECT_DOUBLE_EQ(gas[0][0][0], .625);
    EXPECT_NEAR(gas[4][0][0], .006 + hi::excess / hi::photon + .625 * .625 / 8, 1.e-15);
    EXPECT_EQ(gas[0][0][1], 0.);
    EXPECT_DOUBLE_EQ(light.moments[0][0], .5);
}

TEST_F(StarFormation, LiveUnitsAndIncompatibleModes) {
    auto &s = globalOptions.starFormation;
    s.ionizationChemistry = true;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.feedback = s.radiativeFeedback = s.radiationPressure = true;
    s.uvOpacity = .1;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.uvOpacity = 0;
    s.initialIonizedFraction = 1.1;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.initialIonizedFraction = .1;
    s.validate();
    auto const cgs = getCgsConstants();
    globalOptions.hydro.velocityUnit = 1.e5;
    globalOptions.hydro.densityUnit = 1.e-24;
    auto const local = star_formation::makeModel(globalOptions, 1., 1., false).feedback;
    EXPECT_NEAR(local.hydrogenNumber, .597, .002);
    EXPECT_NEAR(local.electronVolt, 95., 1.);
    EXPECT_NEAR(local.seconds * std::sqrt(cgs.g * 1.e-24), 1., 1.e-14);
    auto const cosmic = star_formation::makeModel(globalOptions, 1., 1., true).feedback;
    EXPECT_NEAR(cosmic.seconds * cgs.c / (1.e6 * cgs.pc), 1., 1.e-14);
    EXPECT_NEAR(cosmic.lightSpeed, 1., 1.e-14);
}

TEST_F(StarFormation, ExtendedFeedbackValidationAndRestart) {
    auto &s = globalOptions.starFormation;
    s.feedbackDistRadius = 1;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.feedback = true;
    s.feedbackDistCellStep = -1;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.feedbackDistCellStep = 2;
    Mesh mesh(4, 0);
    initialize(mesh);
    amr::writeCheckpoint(mesh, path, 0, 0., metadata());
    amr::readCheckpoint(mesh, path, 1., metadata());
    s.feedbackDistCellStep = 3;
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., metadata()), std::runtime_error);
    s.feedbackDistRadius = s.feedbackDistCellStep = 0;
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., metadata()), std::runtime_error);
    s.radiativeFeedback = true;
    s.uvOpacity = -1;
    EXPECT_THROW(s.validate(), std::invalid_argument);
    s.uvOpacity = 0;
    s.stellarUV = infinity;
    EXPECT_THROW(s.validate(), std::invalid_argument);
}

TEST_F(StarFormation, FeedbackMetadataAndEmptyPopulation) {
    Mesh mesh(4, 0);
    initialize(mesh);
    auto const config = metadata();
    auto &s = globalOptions.starFormation;
    amr::writeCheckpoint(mesh, path, 0, 0., config);
    s.feedback = true;
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., config), std::runtime_error);
    amr::writeCheckpoint(mesh, path, 0, 0., config);
    amr::readCheckpoint(mesh, path, 1., config);
    EXPECT_TRUE(stars.births.empty());
    s.feedback = false;
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., config), std::runtime_error);
    s.feedback = true;
    s.metalYield = .1;
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., config), std::runtime_error);
    s.metalYield = .02;
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        file.removeAttr("star_ejection_fraction");
    }
    EXPECT_THROW(amr::readCheckpoint(mesh, path, 1., config), std::runtime_error);
}

TEST(CenOstriker, MigrationAcrossStellarBoundary) {
    namespace d = amr::distributed;
    // One ID tag encodes the last cold particle and the first stellar one.
    for (bool drift : {false, true}) {
        std::vector<d::Body> bodies{{1, {}}, {4, {}}};
        std::vector<d::ParticleStore::Record> births{{4, {4., .2, .1}}};
        std::vector<dark_matter::Vector> old(2);
        d::GravityBuffers packets(2);
        auto &row = packets[1];
        d::ParticleIds ids;
        for (std::size_t id : {2, 3, 5}) {
            d::packBody(row, {id, {{}, {}, double(id)}}, ids);
            if (drift) row.insert(row.end(), {double(id), 0., 0.});
            if (id >= 3) d::packBirth(row, {double(id), .2, .1});
        }
        ASSERT_LT(row.front(), 0.);
        d::mergeMigrants(packets, bodies, drift ? &old : nullptr, &births, 3);
        ASSERT_EQ(bodies.size(), 5u);
        ASSERT_EQ(births.size(), 3u);
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            EXPECT_EQ(bodies[i].id, i + 1);
            if (i < 2) continue;
            EXPECT_EQ(births[i - 2].id, i + 1);
            EXPECT_EQ(births[i - 2].birth.time, double(i + 1));
            if (drift && i != 3) {
                EXPECT_EQ(old[i][0], double(i + 1));
            }
        }
        row.pop_back();
        EXPECT_THROW(d::mergeMigrants(packets, bodies, drift ? &old : nullptr, &births, 3), std::runtime_error);
    }
}

}    // namespace
