#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <silo.h>
#include <unistd.h>

#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "hydro_problems.hpp"
#include "species.hpp"

namespace {

using Mesh = amr::Hydro;
using Grid = HyperSubgrid<double, 1, 8, 1, Rk1Stage1<double>, EulerStateHLLC>;

auto flow(double velocity) {
    return [=](auto const&) {
        return EulerStateHLLC<double, 1>({velocity, 1, 1.5 + .5 * velocity * velocity, 1});
    };
}

TEST(Species, RuntimeCountAndMixtureValidation) {
    Grid grid;
    grid.initialize(flow(0.25));
    EXPECT_TRUE(grid.species().empty());
    EXPECT_THROW(grid.initializeSpecies(-1), std::length_error);
    EXPECT_THROW(
        grid.initializeSpecies(2, [](auto, auto f) { f[0] = 0.2; }), std::invalid_argument);
    EXPECT_THROW(grid.initializeSpecies(2,
                     [](auto, auto f) {
                         f[0] = 1.1;
                         f[1] = -0.1;
                     }),
        std::invalid_argument);
    for (int count : {1, 3, 257, 0}) {
        grid.initializeSpecies(count);
        ASSERT_EQ(grid.species().size(), size_t(count * 8));
        grid.advanceHydro<false>(0, .01);
        for (int s = 0; s < count; ++s) {
            double mass = 0;
            for (double rho : grid.species().subspan(s * 8, 8)) {
                EXPECT_GE(rho, 0.);
                mass += rho;
            }
            EXPECT_NEAR(mass / 8, 1. / count, 1.e-15);
        }
    }
}

TEST(Species, MixtureUsesFluidOrigin) {
    Grid grid;
    grid.initialize(flow(0.), {-4});
    grid.initializeSpecies(2, [](auto x, auto fractions) { fractions[x[0] < 0 ? 0 : 1] = 1; });
    for (int i = 0; i < 8; ++i) {
        EXPECT_DOUBLE_EQ(grid.species()[i], i < 4 ? 1. : 0.);
        EXPECT_DOUBLE_EQ(grid.species()[8 + i], i < 4 ? 0. : 1.);
    }
}

TEST(Species, SignedFluxThroughPeriodicSeam) {
    for (double v : {-0.5, 0.5}) {
        Grid grid;
        grid.initialize(flow(v));
        grid.initializeSpecies(
            3, [](auto x, auto fractions) { fractions[x[0] < .125 ? 0 : 1] = 1; });
        double const dt = grid.advanceHydro<false>(0, .02);
        for (int i = 0; i < 8; ++i) {
            double const transferred = 8 * std::abs(v) * dt;
            double const expected = i == 0 ? 1 - transferred :
                i == (v > 0 ? 1 : 7)       ? transferred :
                                             0;
            EXPECT_NEAR(grid.species()[i], expected, 3.e-15);
            EXPECT_NEAR(grid.species()[8 + i], 1 - expected, 3.e-15);
            EXPECT_EQ(grid.species()[16 + i], 0.);
        }
    }
}

TEST(Species, UniformOutputAndReplay) {
    auto const base = (std::filesystem::path(testing::TempDir()) /
        ("astrotiger_species_uniform_" + std::to_string(getpid())))
                          .string();
    auto const file = base + ".chk.h5";
    auto const snapshot = base + ".1.silo";
    Grid grid;
    grid.initialize(flow(.2));
    grid.initializeSpecies(7);
    double const dt = grid.advanceHydro<false>(0, .01);
    grid.writeCheckpoint(file, 1, dt);
    grid.output(base, 1, dt);
    auto* db = DBOpen(snapshot.c_str(), DB_HDF5, DB_READ);
    ASSERT_NE(db, nullptr);
    for (int s = 0; s < 7; ++s) {
        auto const name = "rho_species_" + std::to_string(s);
        auto* v = DBGetQuadvar(db, name.c_str());
        ASSERT_NE(v, nullptr);
        ASSERT_EQ(v->nels, 8);
        auto const* values = static_cast<double const*>(v->vals[0]);
        for (int i = 0; i < 8; ++i) {
            EXPECT_EQ(values[i], grid.species()[s * 8 + i]);
        }
        DBFreeQuadvar(v);
    }
    DBClose(db);
    Grid replay;
    EXPECT_THROW(replay.readCheckpoint(file, 1.), std::runtime_error);
    EXPECT_THROW(replay.readCheckpoint(file, 1., 6), std::runtime_error);
    EXPECT_TRUE(replay.species().empty());
    replay.readCheckpoint(file, 1., 7);
    EXPECT_TRUE(std::ranges::equal(grid.species(), replay.species()));
    EXPECT_EQ(grid.advanceHydro<false>(dt, .02), replay.advanceHydro<false>(dt, .02));
    EXPECT_TRUE(std::ranges::equal(grid.species(), replay.species()));
    replay.initialize(flow(.1));
    EXPECT_TRUE(replay.species().empty());
    std::filesystem::remove(file);
    std::filesystem::remove(snapshot);
    std::filesystem::remove(base + ".visit");
}

TEST(Species, MultipleDonorTraversalsStayPositive) {
    species::Block b;
    b.resize(2, 2);
    b.density = {1, 0, 0, 1};
    b.begin(1);
    std::array const rho{1., 1.};
    species::advect(
        2, [&](auto apply) { apply(b, rho); },
        [&](auto visit) {
            visit(b, 0, 2.5, b, 1, 2.5);
            visit(b, 1, 2.5, b, 0, 2.5);
        });
    for (double q : b.density) {
        EXPECT_GT(q, 0.);
        EXPECT_LT(q, 1.);
    }
    EXPECT_NEAR(b.density[0] + b.density[1], 1., 1.e-15);
    EXPECT_NEAR(b.density[0] + b.density[2], 1., 1.e-15);
}

auto speciesMass(auto const& mesh) {
    std::vector<double> mass(mesh.speciesCount());
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& rho = mesh.state(p).getDensity()[0];
        double const h = 1. / (mesh.baseWidth() << mesh.region(p).level);
        double const volume = std::pow(h, mesh.dimensions);
        for (size_t i = 0; i < rho.size(); ++i) {
            double sum = 0;
            for (int s = 0; s < mesh.speciesCount(); ++s) {
                double const q = mesh.species(p)[s * rho.size() + i];
                EXPECT_GE(q, 0.);
                sum += q;
                mass[s] += volume * q;
            }
            EXPECT_NEAR(sum, rho[i], 3.e-14 * rho[i]);
        }
    }
    return mass;
}

auto wave(std::array<double, 2> const& x) {
    double const rho = 1. + .2 * std::sin(2 * std::numbers::pi * (x[0] + x[1]));
    return problems::hydroState(rho, -.4, .3, 1.);
}

Mesh::Layout split() {
    return {{0, {{0, 0}, {4, 8}}}, {1, {{8, 0}, {16, 16}}}};
}

template <typename Model>
void checkRemap(amr::TimeStepping stepping) {
    Model mesh(8, 1);
    mesh.initialize(wave);
    mesh.initializeSpecies(5, [](auto x, auto f) {
        f[0] = .125;
        f[1 + 2 * (x[0] < .5) + (x[1] < .5)] = .875;
    });
    auto const initial = speciesMass(mesh);
    auto const check = [&] {
        auto const current = speciesMass(mesh);
        for (int s = 0; s < 5; ++s) {
            EXPECT_NEAR(current[s], initial[s], 3.e-14);
        }
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& rho = mesh.state(p).getDensity()[0];
            for (size_t i = 0; i < rho.size(); ++i) {
                EXPECT_NEAR(mesh.species(p)[i], .125 * rho[i], 5.e-15);
            }
        }
    };
    mesh.regrid(split());
    check();
    double time = 0;
    for (int n = 0; n < 4; ++n) {
        time += mesh.advance(time, 1., stepping);
        check();
    }
    // Material from the right half crossed the face at x = 1/2 to the left.
    auto const plane = mesh.species(0).subspan(32, 64);
    EXPECT_GT(*std::max_element(plane.begin(), plane.end()), .001);
    mesh.regrid({{0, amr::Region<2>(8)}});
    check();
}

TEST(Species, PeriodicCoarseFineFluxesAndRemap) {
    for (auto stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        checkRemap<Mesh>(stepping);
        checkRemap<amr::AderHydro>(stepping);
    }
}

TEST(Species, CheckpointRestoresMixtureAndRejectsCorruptionAtomically) {
    auto const file = (std::filesystem::path(testing::TempDir()) /
        ("astrotiger_species_" + std::to_string(getpid()) + ".h5"))
                          .string();
    Mesh mesh(8, 1);
    mesh.initialize(wave);
    mesh.initializeSpecies(3);
    mesh.regrid(split());
    double const dt = mesh.advance(0., 1.);
    amr::writeCheckpoint(mesh, file, 1, dt);
    Mesh restarted(8, 1);
    EXPECT_THROW(amr::readCheckpoint(restarted, file), std::runtime_error);
    restarted.initializeSpecies(3);
    amr::readCheckpoint(restarted, file, 1.);
    for (size_t p = 0; p < mesh.size(); ++p) {
        EXPECT_TRUE(std::ranges::equal(mesh.species(p), restarted.species(p)));
    }
    {
        H5::H5File checkpoint(file, H5F_ACC_RDWR);
        auto const data = checkpoint.openDataSet("species");
        std::vector<double> values(mesh.cells() * 3);
        data.read(values.data(), H5::PredType::NATIVE_DOUBLE);
        values.back() += .5;
        data.write(values.data(), H5::PredType::NATIVE_DOUBLE);
    }
    restarted.initializeSpecies(3, [](auto, auto f) { f[1] = 1.; });
    EXPECT_THROW(amr::readCheckpoint(restarted, file), std::runtime_error);
    EXPECT_EQ(restarted.species(0)[0], 0.);
    std::filesystem::remove(file);
}

}    // namespace
