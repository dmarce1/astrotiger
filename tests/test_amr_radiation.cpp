#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "amr_radiation.hpp"
#include "amr_radiation_launch.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "radiation_problems.hpp"

namespace {

using M1 = RadiationState<double, 3>;
using amr::LayoutMode;
using amr::TimeStepping;

TEST(AmrRadiation, SlabRegridsAndConservesWithTwoRefinements) {
    using State = problems::Moments;
    for (auto mode : {LayoutMode::patch, LayoutMode::octree}) {
        for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
            amr::Radiation<State, 1> mesh(64, 2, mode);
            mesh.initialize([](auto const& x) {
                return problems::radiationFront((x[0] + 0.5) / 64, 1.);
            });
            ASSERT_TRUE(mesh.adapt(0.08));
            ASSERT_TRUE(mesh.adapt(0.08));
            double time = 0;
            bool crossed = false;
            while (time < 0.05) {
                time += mesh.advance(0.05 - time, stepping, 0., 1., true, [](State const& cell) {
                    if (!cell.sanityCheck()) {
                        throw std::runtime_error("Invalid 1D radiation state");
                    }
                });
                crossed |= mesh.lastFineSteps() > 1;
                mesh.adapt(0.08);
            }
            EXPECT_EQ(crossed, stepping == TimeStepping::subcycle);
            ASSERT_TRUE(mesh.adapt(4.));
            double energy = 0, flux = 0, received = 0;
            for (size_t p = 0; p < mesh.size(); ++p) {
                ASSERT_EQ(mesh.region(p).level, 0);
                auto const& box = mesh.region(p).box;
                forEach(box, [&](auto const& x) {
                    auto const& u = mesh.state(p)[box.flatten(x)];
                    energy += u[1] / 64;
                    flux += u[0] / 64;
                    if (x[0] >= 48) {
                        received += u[1] / 64;
                    }
                });
            }
            EXPECT_NEAR(energy, 0.5005, 2.e-14);
            EXPECT_NEAR(flux, 0.45, 2.e-14);
            EXPECT_GT(received, 0.01);
        }
    }
}

TEST(AmrRadiation, ConservesAtMovingAndPeriodicInterfaces) {
    // Two levels coexist near the jumps. Crossing the periodic seam and
    // repeated regrids must conserve both beam energy and directed flux.
    for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        amr::Radiation<M1> mesh(16, 1, LayoutMode::octree, 2);
        mesh.initialize([](auto const& x) {
            double const e = x[0] < 8 ? 1 : 0.5;
            return M1({e, 0, 0, e});
        });
        auto const verify = [&] {
            std::array<long double, 4> total{};
            for (size_t p = 0; p < mesh.size(); ++p) {
                auto const weight = std::ldexp(1.L, -3 * (4 + mesh.region(p).level));
                for (auto const& u : mesh.state(p)) {
                    for (int f = 0; f < 4; ++f) {
                        total[f] += weight * u[f];
                    }
                }
            }
            EXPECT_NEAR(total[3], 0.75, 2e-14);
            EXPECT_NEAR(total[0], 0.75, 2e-14);
        };
        ASSERT_TRUE(mesh.adapt(0.1));
        size_t cells[2]{};
        for (size_t p = 0; p < mesh.size(); ++p) {
            cells[mesh.region(p).level] += mesh.region(p).box.volume();
        }
        ASSERT_GT(cells[0], 0u);
        ASSERT_GT(cells[1], 0u);
        int const count = stepping == TimeStepping::subcycle ? 2 : 1;
        auto const check = [](M1 const& u) {
            if (!(u[3] > 0 && std::abs(u[0] - u[3]) < 1.e-12)) {
                throw std::runtime_error("Beam alignment lost");
            }
        };
        for (int i = 0; i < 5; ++i) {
            auto const dt = mesh.advance(1., stepping, 0., 2., true, check);
            if (i == 0) {
                EXPECT_NEAR(dt, 0.1 * count, 1e-15);
                EXPECT_EQ(mesh.lastFineSteps(), count);
                EXPECT_EQ(mesh.lastCellUpdates(), cells[0] + count * cells[1]);
            }
            verify();
            mesh.adapt(0.1);
        }
        ASSERT_TRUE(mesh.adapt(4.));
        EXPECT_EQ(mesh.size(), 512u);
        verify();
    }
}

template <typename State, int n = 4>
void checkScattering() {
    constexpr double dt = 0.05, ratio = 2., chi = 1.3;
    amr::Radiation<State> mesh(n, 0, LayoutMode::octree, n / 2);
    auto const value = [](auto const& x) {
        double const e = 1 + 0.001 * (x[0] + 2 * x[1] + x[2]);
        State u{e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
        if constexpr (std::is_same_v<State, radiation::M4>) radiation::setIsotropicFourth(u);
        // Exercise a nontrivial inversion on each kind of patch boundary.
        if constexpr (n == 8) {
            if (x[0] == 0 && x[1] == 0 && x[2] == 0) u[1] = .001;
            if (x[0] == 1 && x[1] == 3 && x[2] == 2) u[2] = -.001;
            if (x[0] == 2 && x[1] == 1 && x[2] == 7) u[3] = .001;
        }
        return u;
    };
    mesh.initialize(value);
    std::vector<State> before(n * n * n), after(n * n * n);
    auto const index = [](auto const& x) { return x[0] + n * (x[1] + n * x[2]); };
    forEach(amr::Region<3>(n), [&](auto const& x) { before[index(x)] = value(x); });
    if constexpr (std::is_same_v<State, radiation::M2>) {
        radiation::transportM2(before, after, {n, n, n}, 2. / n, dt, chi, ratio);
    } else if constexpr (std::is_same_v<State, radiation::M3>) {
        radiation::transportM3(before, after, {n, n, n}, 2. / n, dt, chi, ratio);
    } else {
        radiation::transportM4(before, after, {n, n, n}, 2. / n, dt, chi, ratio);
    }
    EXPECT_EQ(mesh.advance(dt, TimeStepping::subcycle, chi, ratio, false,
                  [](auto const&) {}), dt);
    EXPECT_EQ(mesh.lastFineSteps(), 1);
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& box = mesh.region(p).box;
        forEach(box, [&](auto const& x) {
            auto const& a = mesh.state(p)[box.flatten(x)];
            auto const& b = after[index(x)];
            for (size_t f = 0; f < a.size(); ++f) {
                EXPECT_NEAR(a[f], b[f], 2.e-14);
            }
        });
    }
}

TEST(AmrRadiation, ThinScatteringPreservesTransversePressure) {
    using State = radiation::M2;
    amr::Radiation<State> mesh(4, 0, LayoutMode::octree, 2);
    mesh.initialize([](auto const&) { return State{3., 3., 0., 0., 3.}; });
    constexpr double dt = 0x1p-6, depth = 0x1p-55;
    ASSERT_EQ(mesh.advance(dt, TimeStepping::subcycle, depth / dt, 1., false,
                  [](auto const&) {}), dt);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        for (auto const& state : mesh.state(p)) {
            EXPECT_DOUBLE_EQ(state[0], 3.);
            EXPECT_DOUBLE_EQ(state[7], depth);
        }
    }
}

TEST(AmrRadiation, ScatteringMatchesUniformAllMoments) {
    checkScattering<radiation::M2>();
    checkScattering<radiation::M3>();
    checkScattering<radiation::M2, 8>();
    checkScattering<radiation::M3, 8>();
    checkScattering<radiation::M4, 8>();
}

TEST(AmrRadiation, HigherMomentSubcycleRetryAndRegrid) {
    using U = radiation::M2;
    amr::Radiation<U> mesh(12, 1, LayoutMode::octree, 4);
    mesh.initialize([](auto const& x) {
        double const e = x == amr::PointD<3>{5, 5, 5} ? 2. : 1.;
        return U{e, e, 0, 0, e};
    });
    ASSERT_TRUE(mesh.adapt(.2));
    size_t coarse = 0, fine = 0;
    for (size_t p = 0; p < mesh.size(); ++p)
        (mesh.region(p).level ? fine : coarse) += mesh.state(p).size();
    ASSERT_GT(coarse, 0u);
    ASSERT_GT(fine, 0u);
    auto reference = mesh;
    auto const step = [](auto& grid, auto const& check) {
        return grid.advance(.025, TimeStepping::subcycle, 0., 1., false, check);
    };
    // Reject after one fine tick has committed. The next attempt must see
    // the replacement states, including the previously frozen coarse layer.
    size_t left = coarse + 2 * fine;
    EXPECT_THROW(step(mesh, [&](U const&) {
        if (!--left) throw std::runtime_error("late rejection");
    }), std::runtime_error);
    ASSERT_EQ(left, 0u);
    ASSERT_EQ(mesh.lastCellUpdates(), 0u);
    for (size_t p = 0; p < mesh.size(); ++p) {
        ASSERT_EQ(mesh.state(p), reference.state(p));
        for (auto *grid : {&mesh, &reference}) {
            for (auto& u : grid->state(p)) u[1] = -u[0];
        }
    }
    auto const accept = [](U const&) {};
    ASSERT_EQ(step(mesh, accept), step(reference, accept));
    EXPECT_EQ(mesh.lastCellUpdates(), coarse + 2 * fine);
    ASSERT_TRUE(mesh.adapt(4.));
    ASSERT_TRUE(reference.adapt(4.));
    ASSERT_EQ(step(mesh, accept), step(reference, accept));
    long double total = 0;
    for (size_t p = 0; p < mesh.size(); ++p) {
        ASSERT_EQ(mesh.region(p).level, 0);
        ASSERT_EQ(mesh.state(p), reference.state(p));
        for (auto const& u : mesh.state(p)) {
            total += u[0];
            EXPECT_EQ(u[1], -u[0]);
            EXPECT_EQ(u[4], u[0]);
        }
    }
    EXPECT_NEAR(total, 1729., 2.e-12);
}

TEST(AmrRadiation, VacuumNeighborsDoNotDivideByZero) {
    amr::Radiation<radiation::M2> mesh(8, 1);
    mesh.initialize([](auto const&) { return radiation::M2{}; });
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_FALSE(mesh.adapt(.08));
    EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_DIVBYZERO), 0);
    mesh.state(0)[0] = {1., 0., 0., 0., 1. / 3, 0., 0., 1. / 3};
    EXPECT_TRUE(mesh.adapt(.08));
}

TEST(AmrRadiation, FiniteStreamingFluxNearMaximumEnergy) {
    auto const check = []<class State>() {
        amr::Radiation<State> mesh(4, 0);
        State beam{};
        beam[0] = beam[1] = beam[4] = 1.e308;
        if constexpr (std::is_same_v<State, radiation::M3>) {
            beam[9] = beam[0];
        }
        mesh.initialize([&](auto const&) { return beam; });
        std::feclearexcept(FE_ALL_EXCEPT);
        mesh.advance(.01, TimeStepping::synchronized, 0., 1., true, [](auto const&) {});
        EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
        for (auto const& u : mesh.state(0)) {
            ASSERT_DOUBLE_EQ(u[0], beam[0]);
        }
    };
    check.template operator()<radiation::M2>();
    check.template operator()<radiation::M3>();
}

TEST(AmrRadiation, RejectedCheckLeavesAllPatchesAtTheLastSynchronization) {
    for (auto method : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        using State = problems::Moments;
        amr::Radiation<State, 1> mesh(64, 1, LayoutMode::octree, 4);
        mesh.initialize([](auto const& x) {
            return problems::radiationFront((x[0] + .5) / 64, 1.);
        });
        ASSERT_TRUE(mesh.adapt(.08));
        auto reference = mesh;
        size_t total = 0, fine = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            total += mesh.state(p).size();
            if (mesh.region(p).level == 1) {
                fine += mesh.state(p).size();
            }
        }
        ASSERT_GT(fine, 0u);
        ASSERT_LT(fine, total);
        auto left = total + (method == TimeStepping::subcycle ? fine : 0);
        // Outside an HPX runtime the last call is the last patch of the last tick.
        EXPECT_THROW(mesh.advance(.005, method, 0., 1., true, [&](State&) {
            if (--left == 0) {
                throw std::runtime_error("Rejected radiation cell");
            }
        }), std::runtime_error);
        EXPECT_EQ(left, 0u);
        EXPECT_EQ(mesh.lastCellUpdates(), 0u);
        for (size_t p = 0; p < mesh.size(); ++p) {
            EXPECT_EQ(mesh.state(p), reference.state(p));
        }
        auto const accept = [](State&) {};
        EXPECT_EQ(mesh.advance(.005, method, 0., 1., true, accept),
            reference.advance(.005, method, 0., 1., true, accept));
        EXPECT_EQ(mesh.lastCellUpdates(), reference.lastCellUpdates());
        for (size_t p = 0; p < mesh.size(); ++p) {
            EXPECT_EQ(mesh.state(p), reference.state(p));
        }
    }
}

TEST(AmrRadiation, StalledOrInvalidClockDoesNotAdvanceCells) {
    amr::Radiation<problems::Moments, 1> mesh(8, 0);
    mesh.initialize([](auto const& x) { return problems::radiationFront((x[0] + .5) / 8, 1.); });
    auto const original = mesh.state(0);
    auto const evolve = [&](double start, double end, int cycles) {
        amr::distributed::evolveRadiation(mesh, {start, end, cycles, true, false});
    };
    EXPECT_THROW(evolve(0., std::numeric_limits<double>::quiet_NaN(), 1), std::invalid_argument);
    EXPECT_THROW(evolve(1., .5, 1), std::invalid_argument);
    EXPECT_THROW(evolve(0., 1., 0), std::invalid_argument);
    // A CFL step cannot advance the physical clock at this magnitude.
    EXPECT_THROW(evolve(0x1p53, 0x1p53 + 2., 1), std::runtime_error);
    EXPECT_EQ(mesh.lastCellUpdates(), 0u);
    EXPECT_EQ(mesh.state(0), original);
}

TEST(AmrRadiation, LandsExactlyOnRequestedIntervalEndpoint) {
    amr::Radiation<problems::Moments, 1> mesh(8, 0);
    mesh.initialize([](auto const&) { return problems::Moments({0., 1.}); });
    // Adding the rounded remainder overshoots by one ulp.
    constexpr amr::distributed::RadiationInterval interval{.00013, .0004, 1, true, false};
    EXPECT_EQ(amr::distributed::evolveRadiation(mesh, interval).time, interval.end);
}

TEST(AmrRadiation, RejectsInvalidHierarchyBeforeAllocation) {
    EXPECT_THROW(amr::Radiation<M1>(8, -1), std::invalid_argument);
    EXPECT_THROW(amr::Radiation<M1>(8, 13), std::invalid_argument);
    EXPECT_THROW(amr::Radiation<M1>(12, 1, LayoutMode::octree, 8), std::invalid_argument);
}

}    // namespace
