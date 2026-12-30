#include <algorithm>
#include <array>
#include <cmath>
#include <string>

#include <gtest/gtest.h>

#include "literature_hydro_fv.hpp"

namespace {
using namespace problems::literature_hydro;

TEST(LiteratureHydro, PublishedGasAndPeriodicTranslations) {
    EXPECT_EQ(Monatomic::kGamma, 5.0 * (1.0 / 3));
    EXPECT_DOUBLE_EQ(Air::kGamma, 1.4);
    Domain const d("isentropic_vortex", 24);
    auto const initial = profile<Air>(d, 13, 11);
    auto const translated = profile<Air>(d, 19, 17, 2.5);
    for (int k = 0; k < Air::fieldCount(); ++k) {
        EXPECT_NEAR(initial[k], translated[k], 2e-14);
    }
    EXPECT_LT(initial.getDensity(), 1);
    for (auto name : {"advected_square", "advected_square_slow"}) {
        Domain const box(name, 17);
        double mass = 0;
        for (int j = 0; j < box.ny; ++j) {
            for (int i = 0; i < box.nx; ++i) {
                auto const s = profile<Air>(box, i, j, 0.137);
                EXPECT_NEAR(s.getPressure(), 2.5, 2e-11);
                mass += s.getDensity() * box.volume();
            }
        }
        EXPECT_NEAR(mass, 1.75, 1e-13);
    }
}

TEST(LiteratureHydro, FVShockFlagsResetAndRespectPhysicalEnds) {
    auto const downstream = gas<Air>(1, 0, 0, 1.7);
    auto const upstream = gas<Air>(1, .7, 0, 1);
    std::array const line{downstream, downstream, upstream, upstream};
    FVShocks shocks;
    for (bool periodic : {true, false}) {
        shocks.reset(line.size());
        shocks.scan(0, line.size(), 0, line.size(), 1, periodic,
            [&](std::size_t i) -> Air const & { return line[i]; });
        EXPECT_EQ(shocks.normals(0), unsigned(periodic));
        EXPECT_EQ(shocks.normals(3), unsigned(periodic));
        EXPECT_EQ(shocks.normals(1) | shocks.normals(2), 0u);
    }
}

// Repeat the uniform HLLC odd-even test on the standalone FV sweeps.
// Use the shock-tube ends in x and an even number of periodic rows in y.
TEST(LiteratureHydro, StationaryShockDampsAlternatingRows) {
    constexpr int n = 12;
    constexpr double gamma = Monatomic::kGamma;
    Domain d("leblanc", n);
    d.ny = n;
    d.dx = d.dz = 1. / n;
    for (double const mach : {7., 20.}) {
        SCOPED_TRACE(mach);
        Grid<Monatomic> mesh(d);
        auto const at = [&](int i, int j) -> Monatomic & { return mesh.cells[d.index(i, j)]; };
        double const p = 1. / (gamma * mach * mach);
        double const downstream = (gamma - 1 + 2. / (mach * mach)) / (gamma + 1);
        for (int i = 0; i < n; ++i) {
            double const v = i < n / 2 ? 1. : downstream;
            for (int j = 0; j < n; ++j) {
                double const delta = i == n / 2 ? (j % 2 ? 1.e-7 : -1.e-7) : 0.;
                at(i, j) = gas<Monatomic>(1. / v + delta, v, 0., p + (1. - v));
            }
        }
        auto const inlet = at(0, 0), outlet = at(n - 1, 0);
        double time = 0.;
        for (int step = 0; step < 1200; ++step) {
            time += mesh.advance(time, .2 / n, 1);
            for (int j = 0; j < n; ++j) {
                at(0, j) = inlet;
                at(n - 1, j) = outlet;
            }
        }
        EXPECT_NEAR(time, 20., 1.e-11);
        EXPECT_LT(at(2, 0).getDensity(), 1.1);
        EXPECT_GT(at(n - 3, 0).getDensity(), 3.);
        for (int i = 1; i < n - 1; ++i)
            for (int j = 1; j < n; ++j)
                EXPECT_NEAR(at(i, j).getDensity(), at(i, 0).getDensity(), 1.e-9);
    }
}

TEST(LiteratureHydro, RectangularFVUsesTransverseControlOnlyBesideCompression) {
    Domain const d("double_mach", 6);
    Grid<Air> mesh(d);
    int const x = d.nx / 2 - 1, y = 2;
    // A pressure ratio of 1.7 activates the transverse detector but
    // leaves the normal flux in the unmodified part of its transition.
    for (int j = 0; j < d.ny; ++j)
        for (int i = 0; i < d.nx; ++i)
            mesh.cells[d.index(i, j)] = gas<Air>(j <= y ? 1 : 2, i <= x ? .7 : 0, 0, i <= x ? 1 : 1.7);
    auto const p = d.index(x, y);
    auto const &a = mesh.cells[p];
    auto const normal = solveRiemannProblem(a, mesh.cells[p + 1], 0, false);
    auto const contact = solveRiemannProblem(a, mesh.cells[p + d.nx], 1, true);
    ASSERT_LT(contact.getDensity(), 0);
    double const dt = .001;
    double const afterX = std::fma(dt / d.dx, a[0] - normal.getDensity(), a.getDensity());
    double const expected = std::fma(dt / d.dx, -contact.getDensity(), afterX);
    ASSERT_EQ(mesh.advance(0, dt, 1), dt);
    EXPECT_NEAR(mesh.cells[p].getDensity(), expected, 2.e-15);
    EXPECT_NEAR(mesh.cells[p - 1].getDensity(), 1., 2.e-15);
}

TEST(LiteratureHydro, VolumeFVWrapsBothTheShockAndTheContact) {
    Domain const d("advected_square_3d", 6);
    Grid<VolumeAir> mesh(d);
    for (int k = 0; k < d.nz; ++k)
        for (int j = 0; j < d.ny; ++j)
            for (int i = 0; i < d.nx; ++i) {
                bool const inflow = k == d.nz - 1;
                mesh.cells[d.index(i, j, k)] =
                    gas<VolumeAir>(i < 3 ? 1 : 2, 0, 0, inflow ? 1 : 1.7, inflow ? .7 : 0);
            }
    auto const p = d.index(0, 2, 0);
    auto const &a = mesh.cells[p];
    auto const contact = solveRiemannProblem(mesh.cells[d.index(d.nx - 1, 2, 0)], a, 0, true);
    auto const normal = solveRiemannProblem(mesh.cells[d.index(0, 2, d.nz - 1)], a, 2, false);
    ASSERT_GT(contact.getDensity(), 0);
    double const dt = .001;
    double const afterX = std::fma(dt / d.dx, contact.getDensity(), a.getDensity());
    double const expected = std::fma(dt / d.dz, normal.getDensity(), afterX);
    ASSERT_EQ(mesh.advance(0, dt, 1), dt);
    EXPECT_NEAR(mesh.cells[p].getDensity(), expected, 2.e-15);
    EXPECT_NEAR(mesh.cells[d.index(0, 2, 1)].getDensity(), 1., 2.e-15);
}

TEST(LiteratureHydro, AcousticPropagationAndStandingMode) {
    for (auto mode : {"acoustic_left", "acoustic_right", "acoustic_standing"}) {
        Domain const d(mode, 48);
        Grid<Monatomic> mesh(d);
        double t = 0;
        while (t < 0.25) {
            t += mesh.advance(t, 0.25 - t, 2);
        }
        double error = 0;
        for (int i = 0; i < d.nx; ++i) {
            auto const reference = profile<Monatomic>(d, i, 0, 0.25);
            error += std::abs(mesh.cells[i].getDensity() - reference.getDensity()) / d.nx;
        }
        EXPECT_LT(error, 3e-8);
    }
}

TEST(LiteratureHydro, DomainRetainsTheSelectedBoundary) {
    std::string name = "noh_wall";
    Domain const d(name, 8);
    Grid<Monatomic> grid(d);
    name[0] = 'x';
    EXPECT_EQ(d.name, "noh_wall");
    double const dt = grid.advance(0, .001, 2);
    EXPECT_NEAR(grid.balance.mass, dt, 1.e-15);
    std::string volume = "advected_square_slow_3d";
    Domain const cube(volume, 8);
    volume[0] = 'x';
    EXPECT_EQ(cube.name, "advected_square_slow");
    EXPECT_EQ(cube.nz, 8);
}

TEST(LiteratureHydro, TubeReferencePressureAgreesAcrossDualEnergySwitches) {
    Tube<Monatomic> const tube(false);
    auto const check = [](Monatomic const& state) {
        double const thermal = state.energyResidual(1. / state.getDensity());
        EXPECT_NEAR(std::pow(state.getTau(), Monatomic::kGamma), thermal, 1.e-13 * thermal);
    };
    check(tube.cell(Domain("leblanc", 8), 2, 0.));
    // At this time the shock bisects cell [7, 8].
    check(tube.cell(Domain("leblanc", 9), 7, 4.5 / tube.shock));
}

TEST(LiteratureHydro, ExactTubeStatesAndConservativeAverages) {
    Tube<Air> const expansion(true);
    EXPECT_NEAR(expansion.pStar, 0.00189387342, 1e-11);
    EXPECT_DOUBLE_EQ(expansion.sample(0).getDensity(), std::pow(expansion.pStar / 0.4, 1 / Air::kGamma));
    Tube<Monatomic> const leblanc(false);
    EXPECT_NEAR(leblanc.uStar, 0.62183867, 1e-8);
    EXPECT_NEAR(leblanc.shock, 0.82911836, 1e-8);
    EXPECT_NEAR(leblanc.sample(2).getPressure(), 2e-10 / 3, 1e-24);
    Domain const d("leblanc", 29);
    Monatomic totals{};
    for (int i = 0; i < d.nx; ++i) {
        totals += d.dx * leblanc.cell(d, i, 6);
    }
    EXPECT_NEAR(totals.getDensity(), 3.006, 1e-12);
    EXPECT_NEAR(totals.getEnergy(), 0.3000000006, 1e-12);
}

TEST(LiteratureHydro, NohWallFinitePressureJumpAndCutCell) {
    Domain const d("noh_wall", 17);
    EXPECT_EQ(d.ny, 1);
    EXPECT_EQ(d.nz, 1);
    EXPECT_TRUE(d.monatomic());
    EXPECT_FALSE(d.periodic(0));
    auto const cold = profile<Monatomic>(d, 0, 0);
    auto const hot = profile<Monatomic>(d, 0, 0, 0.6);
    EXPECT_DOUBLE_EQ(cold.getDensity(), 1);
    EXPECT_DOUBLE_EQ(cold[0], -1);
    EXPECT_NEAR(cold.getPressure(), 1e-6, 1e-15);
    EXPECT_EQ(hot[0], 0);
    EXPECT_LT(hot.getDensity(), 4);
    EXPECT_GT(hot.getDensity(), 3.9999);
    // The cold-limit s=1/3 violates the finite-pressure energy jump.
    double const speed = nohWallSpeed();
    EXPECT_GT(speed, 1. / 3);
    auto const jump = hot.flux(0) - cold.flux(0);
    for (int f = 0; f < 4; ++f)
        EXPECT_NEAR(jump[f], speed * (hot[f] - cold[f]), 2e-14);
    auto const cut = profile<Monatomic>(d, 3, 0, 3.25 * d.dx / speed);
    for (int f = 0; f < 4; ++f)
        EXPECT_NEAR(cut[f], 0.25 * hot[f] + 0.75 * cold[f], 2e-14);
    Monatomic totals{};
    for (int i = 0; i < d.nx; ++i)
        totals += d.dx * profile<Monatomic>(d, i, 0, 0.6);
    EXPECT_NEAR(totals.getDensity(), 1.6, 2e-14);
    EXPECT_NEAR(totals.getEnergy(), 0.5000015 + 0.6 * 0.5000025, 2e-14);
}

TEST(LiteratureHydro, NohWallReflectsAndPrescribesIncomingFlux) {
    Domain const d("noh_wall", 32);
    Grid<Monatomic> grid(d);
    auto const wall = boundaryFlux(d, grid.cells.front(), 0, -1, 0, 0);
    EXPECT_GT(wall[0], 0);
    EXPECT_EQ(wall.getDensity(), 0);
    EXPECT_EQ(wall.getEnergy(), 0);
    EXPECT_EQ(wall.getTau(), 0);
    // A disturbed last cell must not change the supersonic inlet.
    auto const inlet = boundaryFlux(d, gas<Monatomic>(2, 0, 0, 2), 0, 1, 0, 0);
    EXPECT_EQ(inlet.getDensity(), -1);
    EXPECT_NEAR(inlet.getEnergy(), -0.5000025, 1e-14);
    double const dt = grid.advance(0, 0.001, 2);
    EXPECT_NEAR(grid.balance.mass, dt, 1e-15);
    EXPECT_NEAR(grid.balance.energy, dt * 0.5000025, 1e-15);
    EXPECT_GT(grid.cells.front().getDensity(), 1);
}

TEST(LiteratureHydro, CornerNohTwoWallsAndTwoTimeDependentInlets) {
    Domain const d("noh_corner", 24);
    ASSERT_TRUE(d.monatomic());
    ASSERT_EQ(d.ny, d.nx);
    ASSERT_EQ(d.nz, 1);
    auto const hot = profile<Monatomic>(d, 0, 0, 0.6);
    EXPECT_NEAR(hot.getDensity(), 16, 1e-13);
    EXPECT_NEAR(hot.getPressure(), 16.0 / 3, 1e-13);
    for (int axis : {0, 1}) {
        ASSERT_FALSE(d.periodic(axis));
        auto const in = gas<Monatomic>(2, -1, -1, 2);
        auto const wall = boundaryFlux(d, in, axis, -1, 5, 0.2);
        EXPECT_GT(wall[axis], 0);
        EXPECT_EQ(wall[1 - axis], 0);
        EXPECT_EQ(wall.getDensity(), 0);
        EXPECT_EQ(wall.getEnergy(), 0);
        EXPECT_EQ(wall.getTau(), 0);
        for (double t : {0., 0.6}) {
            double flux = 0;
            for (int line = 0; line < d.nx; ++line) {
                auto const face = boundaryFlux(d, in, axis, 1, line, t);
                EXPECT_LT(face.getDensity(), 0);
                EXPECT_GT(face[1 - axis], 0);
                flux += d.dx * face.getDensity();
            }
            EXPECT_NEAR(flux, -std::asinh(1.) - t * pi / 4, 1e-13);
        }
    }
}

TEST(LiteratureHydro, CornerNohConservesAndReflectsAcrossDiagonal) {
    Domain const d("noh_corner", 32);
    Grid<Monatomic> grid(d);
    double t = 0;
    while (t < 0.6) {
        t += grid.advance(t, 0.6 - t, 2);
    }
    double const incoming = 2 * std::asinh(1.) * t + pi * t * t / 4;
    EXPECT_NEAR(grid.balance.mass, incoming, 1e-12);
    EXPECT_NEAR(grid.balance.energy,
        0.5 * incoming + 5 * problems::kNohPressure * std::asinh(1.) * t, 1e-12);
    double mass = 0;
    for (int j = 0; j < d.ny; ++j) {
        for (int i = 0; i < d.nx; ++i) {
            auto const &s = grid.cells[d.index(i, j)];
            auto const &other = grid.cells[d.index(j, i)];
            EXPECT_NEAR(s.getDensity(), other.getDensity(), 1e-10);
            EXPECT_NEAR(s[0], other[1], 1e-10);
            EXPECT_GT(s.getPressure(), 0);
            mass += s.getDensity() * d.volume();
        }
    }
    EXPECT_NEAR(mass, 1 + incoming, 1e-12);
    EXPECT_GT(grid.cells[d.index(2, 2)].getDensity(), 10);
    EXPECT_LT(grid.cells[d.index(10, 0)].getDensity(), 5);
}

TEST(LiteratureHydro, TwoShockProblemsPreserveOrAccountForEnergy) {
    for (auto name : {"interacting_blasts", "shu_osher"}) {
        Domain const d(name, 37);
        Grid<Air> mesh(d);
        auto const energy = [&]() {
            double e = 0;
            for (auto const& s : mesh.cells) {
                e += d.dx * s.getEnergy();
            }
            return e;
        };
        double const start = energy();
        double const dt = mesh.advance(0, 0.001, 2);
        EXPECT_NEAR(energy() - start, mesh.balance.energy, 1e-12);
        if (d.name == "interacting_blasts") {
            EXPECT_NEAR(start, 275.02, 1e-12);
            EXPECT_EQ(mesh.balance.energy, 0);
        } else {
            EXPECT_NEAR(mesh.balance.mass, dt * shuInflow<Air>()[0], 1e-15);
        }
    }
}

TEST(LiteratureHydro, ReflectingDiagonalAndMovingObliqueFront) {
    Domain const d("implosion", 11);
    Grid<Air> q(d);
    q.advance(0, 0.001, 2);
    double mass = 0;
    for (int j = 0; j < d.ny; ++j) {
        for (int i = 0; i < d.nx; ++i) {
            auto const& s = q.cells[d.index(i, j)];
            EXPECT_NEAR(s.getDensity(), q.cells[d.index(j, i)].getDensity(), 1e-14);
            mass += s.getDensity() * d.volume();
        }
    }
    EXPECT_NEAR(mass, 0.09 * (1 - 0.875 / 8), 1e-14);
    Domain const m("double_mach", 12);
    EXPECT_EQ(m.nx, 48);
    auto const post = machState<Air>(true);
    EXPECT_NEAR(boundaryFlux(m, post, 1, -1, 0, 0).getDensity(), -33, 1e-13);
    EXPECT_EQ(boundaryFlux(m, post, 1, -1, 3, 0).getDensity(), 0);
    EXPECT_EQ(boundaryFlux(m, machState<Air>(false), 1, 1, 12, 0).getDensity(), 0);
    EXPECT_NEAR(boundaryFlux(m, post, 1, 1, 12, 0.1).getDensity(), -33, 1e-13);
}

TEST(LiteratureHydro, ColdOrbitAndTracerPressure) {
    auto const s = disk<Monatomic>(1, 0);
    EXPECT_DOUBLE_EQ(s.getDensity(), 1.01);
    EXPECT_NEAR(s[1] / s.getDensity(), std::pow(1.01, -0.75), 1e-14);
    EXPECT_NEAR(s.getPressure(), 1e-6, 1e-15);
    Grid<Monatomic> grid(Domain("keplerian_disk", 16));
    grid.advance(0, 0.001, 2);
    EXPECT_GT(grid.balance.tauUses, 0u);
    EXPECT_TRUE(std::isfinite(grid.balance.work));
}
}    // namespace
