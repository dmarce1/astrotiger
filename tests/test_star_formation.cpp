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

#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "amr_star_formation.hpp"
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
    EXPECT_NEAR(model.minimumTime / (3.15e13 * c.c / mpc), 1., 1.e-14);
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

}    // namespace
