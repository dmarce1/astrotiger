#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string_view>

#include <gtest/gtest.h>

#include "literature_hydro_fv.hpp"

namespace {

using namespace problems::literature_hydro;

template <class State>
void checkUpdate(Domain const& d) {
    Grid<State> grid(d);
    ASSERT_EQ(grid.cells.size(), size_t(d.nx) * d.ny * d.nz);
    ASSERT_GT(d.nz, 1);
    auto const total = [&]() {
        State sum{};
        for (auto const& u : grid.cells) {
            sum += u;
        }
        return d.volume() * sum;
    };
    auto const start = total();
    EXPECT_GT(grid.advance(0, 1e-5, 2), 0);
    auto const end = total();
    EXPECT_NEAR(end.getDensity() - start.getDensity(), grid.balance.mass, 1e-11 * start.getDensity());
    EXPECT_NEAR(end.getEnergy() - start.getEnergy(), grid.balance.energy + grid.balance.work,
        1e-11 * start.getEnergy());
    EXPECT_EQ(grid.balance.samples, 2 * d.count());
    if (d.name == "noh") {
        EXPECT_GT(grid.balance.mass, 0);
        EXPECT_GT(grid.balance.energy, 0);
    }
    for (size_t p = 0; p < grid.cells.size(); ++p) {
        auto const& u = grid.cells[p];
        ASSERT_GT(u.getDensity(), 0);
        ASSERT_GT(u.getPressure(), 0);
        if (d.tube() || d.name == "keplerian_disk" || d.name == "double_mach") {
            auto const& first = grid.cells[p % (size_t(d.nx) * d.ny)];
            EXPECT_NEAR(u.getDensity(), first.getDensity(), 1.e-13);
            EXPECT_NEAR(u[2], 0, 1.e-13);
        }
    }
}

TEST(VolumeHydro, AllProfilesAdvanceAndBalance) {
    for (auto const name : {"noh_3d", "noh_wall_3d", "kelvin_helmholtz_3d", "rayleigh_taylor_3d", "gresho_3d",
             "isentropic_vortex_3d", "acoustic_left_3d", "acoustic_right_3d",
             "acoustic_standing_3d", "advected_square_slow_3d", "advected_square_3d",
             "leblanc_3d", "double_rarefaction_3d", "shu_osher_3d", "interacting_blasts_3d",
             "implosion_3d", "double_mach_3d", "keplerian_disk_3d"}) {
        SCOPED_TRACE(name);
        Domain const d(name, 6);
        EXPECT_EQ(d.nx, d.name == "double_mach" ? 24 : 6);
        EXPECT_EQ(d.ny, 6);
        EXPECT_EQ(d.nz, 6);
        if (d.monatomic()) {
            checkUpdate<VolumeMonatomic>(d);
        } else {
            checkUpdate<VolumeAir>(d);
        }
    }
}

TEST(VolumeHydro, ContactCrossesPeriodicZFace) {
    Domain const d("advected_square_slow_3d", 6);
    Grid<VolumeAir> grid(d);
    for (int k = 0; k < d.nz; ++k) {
        for (int j = 0; j < d.ny; ++j) {
            for (int i = 0; i < d.nx; ++i) {
                grid.cells[d.index(i, j, k)] = gas<VolumeAir>(k + 1 == d.nz ? 4 : 1, 0, 0, 1, 1);
            }
        }
    }
    double const dt = grid.advance(0, 0.005, 1);
    for (int j = 0; j < d.ny; ++j) {
        for (int i = 0; i < d.nx; ++i) {
            auto const& first = grid.cells[d.index(i, j, 0)];
            auto const& last = grid.cells[d.index(i, j, d.nz - 1)];
            EXPECT_NEAR(first.getDensity(), 1 + 3 * dt / d.dx, 1.e-14);
            EXPECT_NEAR(last.getDensity(), 4 - 3 * dt / d.dx, 1.e-14);
            EXPECT_NEAR(first[2], first.getDensity(), 1.e-14);
            EXPECT_NEAR(first.getPressure(), 1, 1.e-14);
        }
    }
}

TEST(VolumeHydro, InstabilitiesFillUnitCubeWithIndependentDepthResolution) {
    Domain const shear("kelvin_helmholtz_3d", 250, 40);
    EXPECT_EQ(shear.count(), 250u * 250 * 40);
    EXPECT_NEAR(shear.volume() * shear.count(), 1, 1.e-15);
    EXPECT_NEAR(shear.z(39), 39.5 / 40, 1.e-15);
    auto const a = volumeProfile<VolumeMonatomic>(shear, 30, 62, 0);
    auto const b = volumeProfile<VolumeMonatomic>(shear, 30, 62, 20);
    EXPECT_GT(a[1], 0);
    EXPECT_NEAR(a[1], -b[1], 1.e-15);

    Domain const rt("rayleigh_taylor_3d", 250, 40, 5);
    auto const momentum = [&](int i) { return volumeProfile<VolumeMonatomic>(rt, i, 124, 19)[1]; };
    EXPECT_GT(momentum(25), momentum(0));
    EXPECT_NEAR(momentum(25), momentum(75), 1.e-15);
    checkUpdate<VolumeMonatomic>(Domain("rayleigh_taylor_3d", 20, 4, 5));
    EXPECT_THROW(Domain("noh_3d", 8, 4), std::invalid_argument);
    EXPECT_THROW(Domain("rayleigh_taylor_3d", 8, 3), std::invalid_argument);
    EXPECT_THROW(Domain("rayleigh_taylor_3d", 8, 4, 4), std::invalid_argument);
    EXPECT_THROW(Domain("kelvin_helmholtz_3d", 8, 4, 2), std::invalid_argument);
}

TEST(VolumeHydro, IndependentZSpacingSetsCflAndContactFlux) {
    Domain const d("kelvin_helmholtz_3d", 6, 8);
    Grid<VolumeMonatomic> grid(d);
    int const plane = d.nx * d.ny;
    std::fill(grid.cells.begin(), grid.cells.end(), gas<VolumeMonatomic>(1, 0, 0, 1, 1));
    std::fill(grid.cells.end() - plane, grid.cells.end(), gas<VolumeMonatomic>(4, 0, 0, 1, 1));
    double const sound = std::sqrt(VolumeMonatomic::kGamma);
    double const dt = grid.advance(0, 1, 1);
    EXPECT_NEAR(dt, 0.4 / (2 * sound / d.dx + (1 + sound) / d.dz), 1.e-15);
    EXPECT_NEAR(grid.cells.front().getDensity(), 1 + 3 * dt / d.dz, 1.e-14);
    EXPECT_NEAR(grid.cells.back().getDensity(), 4 - 3 * dt / d.dz, 1.e-14);
}

TEST(VolumeHydro, SphericalNohAndInwardFluxOnAllFaces) {
    auto const center = sphericalNoh<VolumeMonatomic>(0.5, 0.5, 0.5, 0.6);
    EXPECT_EQ(center.getDensity(), 64);
    EXPECT_NEAR(center.getPressure(), 64. / 3, 1.e-13);
    auto const outside = sphericalNoh<VolumeMonatomic>(0.5, 0.5, 1, 0.25);
    EXPECT_EQ(outside.getDensity(), 2.25);
    EXPECT_EQ(outside[2], -2.25);
    Domain const d("noh_3d", 8);
    auto const reference = nohFace<VolumeMonatomic>(d, 0, -1, 2, 3, 0.25);
    EXPECT_GT(reference.getDensity(), 0);
    for (int axis = 0; axis < 3; ++axis) {
        for (int side : {-1, 1}) {
            auto const flux = boundaryFlux(d, center, axis, side, 2, 0.25, 3);
            EXPECT_NEAR(-side * flux.getDensity(), reference.getDensity(), 1.e-14);
            EXPECT_NEAR(-side * flux.getEnergy(), reference.getEnergy(), 1.e-14);
        }
    }
}

TEST(VolumeHydro, NohWallMatchesOneDimensionalUpdateInEveryColumn) {
    Domain const d("noh_wall_3d", 8);
    Domain const line("noh_wall", 8);
    ASSERT_TRUE(d.monatomic());
    EXPECT_FALSE(d.periodic(0));
    EXPECT_TRUE(d.periodic(1));
    EXPECT_TRUE(d.periodic(2));
    Grid<VolumeMonatomic> cube(d);
    Grid<Monatomic> tube(line);
    for (int step = 0; step < 4; ++step) {
        double const dt = cube.advance(step * 0.005, 0.005, 2);
        ASSERT_EQ(dt, tube.advance(step * 0.005, 0.005, 2));
    }
    EXPECT_NEAR(cube.balance.mass, 0.02, 1e-14);
    EXPECT_NEAR(cube.balance.energy, 0.02 * 0.5000025, 1e-14);
    for (int k = 0; k < d.nz; ++k) {
        for (int j = 0; j < d.ny; ++j) {
            for (int i = 0; i < d.nx; ++i) {
                auto const& state = cube.cells[d.index(i, j, k)];
                EXPECT_NEAR(state.getDensity(), tube.cells[i].getDensity(), 1e-13);
                EXPECT_NEAR(state.getEnergy(), tube.cells[i].getEnergy(), 1e-13);
                EXPECT_NEAR(state[0], tube.cells[i][0], 1e-13);
                EXPECT_EQ(state[1], 0);
                EXPECT_EQ(state[2], 0);
                auto const ref = volumeProfile<VolumeMonatomic>(d, i, j, k, 0.6);
                EXPECT_NEAR(ref.getDensity(), profile<Monatomic>(line, i, 0, 0.6).getDensity(), 1e-14);
            }
        }
    }
}

TEST(VolumeHydro, VerticalGravityBalancesUnperturbedContact) {
    Domain const d("rayleigh_taylor_3d", 8);
    Grid<VolumeMonatomic> grid(d);
    EXPECT_TRUE(d.periodic(0));
    EXPECT_FALSE(d.periodic(1));
    EXPECT_TRUE(d.periodic(2));
    EXPECT_GT(grid.cells[d.index(3, 3, 3)][1], grid.cells[d.index(3, 3, 0)][1]);
    for (int k = 0; k < d.nz; ++k) {
        for (int j = 0; j < d.ny; ++j) {
            double const rho = d.y(j) < 0.5 ? 1 : 2;
            double const p = 2.5 + problems::kRayleighTaylorGravity * rho * (d.y(j) - 0.5);
            for (int i = 0; i < d.nx; ++i) {
                grid.cells[d.index(i, j, k)] = gas<VolumeMonatomic>(rho, 0, 0, p);
            }
        }
    }
    grid.advance(0, 0.001, 2);
    for (auto const& s : grid.cells) {
        EXPECT_NEAR(s[1], 0, 1.e-14);
    }
    Domain const shear("kelvin_helmholtz_3d", 8);
    auto const a = volumeProfile<VolumeMonatomic>(shear, 0, 2, 0);
    auto const b = volumeProfile<VolumeMonatomic>(shear, 0, 2, 4);
    EXPECT_GT(a[1], 0);
    EXPECT_NEAR(a[1], -b[1], 1.e-15);
}

TEST(VolumeHydro, CubeAndTetrahedronFractionsOnOddGrids) {
    Domain const cube("advected_square_3d", 7);
    Domain const tetra("implosion_3d", 7);
    Grid<VolumeAir> grid(tetra);
    grid.advance(0, 1.e-4, 2);
    double mass = 0, implosion = 0;
    for (int k = 0; k < 7; ++k) {
        for (int j = 0; j < 7; ++j) {
            for (int i = 0; i < 7; ++i) {
                mass += cube.volume() * volumeProfile<VolumeAir>(cube, i, j, k, 0.013).getDensity();
                double const rho = grid.cells[tetra.index(i, j, k)].getDensity();
                implosion += tetra.volume() * rho;
                EXPECT_NEAR(rho, grid.cells[tetra.index(k, i, j)].getDensity(), 1.e-14);
            }
        }
    }
    EXPECT_NEAR(mass, 1 + 3. / 8, 1.e-13);
    EXPECT_NEAR(implosion, 0.027 * (1 - 0.875 / 48), 1.e-14);
}

TEST(VolumeHydro, TiltedVorticesAndObliqueWaves) {
    auto const g = tiltedVortex<VolumeMonatomic>(true, 0.53, 0.55, 0.5, 0);
    EXPECT_NEAR(g[0], -0.25, 1.e-14);
    EXPECT_NEAR(g[1], 0.15, 1.e-14);
    EXPECT_EQ(g[2], g[0]);
    Domain const vortex("isentropic_vortex_3d", 12);
    auto const initial = volumeProfile<VolumeAir>(vortex, 5, 5, 5);
    auto const final = volumeProfile<VolumeAir>(vortex, 5, 5, 5, 10);
    for (int f = 0; f < VolumeAir::fieldCount(); ++f) {
        EXPECT_NEAR(initial[f], final[f], 1.e-13);
    }
    Domain const wave("acoustic_right_3d", 8);
    auto const w = volumeProfile<VolumeMonatomic>(wave, 0, 0, 0);
    double const factor = std::sin(pi / 8) / (pi / 8);
    EXPECT_NEAR(w.getDensity(), 1 + 1.e-6 * std::sin(3 * pi / 8) * std::pow(factor, 3), 1.e-14);
    EXPECT_GT(w[2], 0);
    EXPECT_NEAR(w[0], w[2], 1.e-15);
    auto const shifted = volumeProfile<VolumeMonatomic>(wave, 0, 0, 1, 0.125);
    EXPECT_NEAR(shifted.getDensity(), w.getDensity(), 1.e-14);
}

}    // namespace
