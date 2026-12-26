#include <algorithm>
#include <cmath>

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
