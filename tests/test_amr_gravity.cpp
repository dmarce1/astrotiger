#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <unistd.h>

#include "amr_gravity.hpp"
#include "amr_io.hpp"
#include "amr_particles.hpp"
#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#include "cuda_euler_work.hpp"
#include "cuda_hydro.hpp"
#endif
#include "amr_poisson.hpp"
#include "dark_matter.hpp"
#include "dark_matter_detail.hpp"

namespace {

using std::numbers::pi;
using amr::TimeStepping;

TEST(AmrGravity, CompactRowsFollowTheLayoutAndResetOnOwnershipChanges) {
    struct Layout {
        std::array<size_t, 7> owners{1, 0, 1, 0, 0, 1, 0};
        size_t me = 0;
        size_t size() const { return owners.size(); }
        bool owns(size_t p) const { return owners[p] == me; }
    } mesh;
    amr::gravity_work::OwnedPatches owned;
    for (size_t rank : {0, 1, 2, 0}) {
        mesh.me = rank;
        owned.reset(mesh, std::count(mesh.owners.begin(), mesh.owners.end(), rank));
        size_t j = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
            if (mesh.owns(p)) {
                ASSERT_LT(j, owned.size());
                EXPECT_EQ(owned[j++], p);
            }
        }
        EXPECT_EQ(j, owned.size());
    }
    mesh.owners.fill(0);
    owned.reset(mesh, mesh.size());
    for (size_t p = 0; p < mesh.size(); ++p) EXPECT_EQ(owned[p], p);
}

TEST(AmrGravity, CompactAndSerialRowsFoldTheSameRoundedValuesInOrder) {
    constexpr std::array values{0x1p70, 1., -0x1p70, 5., 0x1p54, 1., -0x1p54};
    std::array<long double, 2> direct{}, folded{};
    std::vector<double> empty, rows(2 * values.size());
    for (size_t j = 0; j < values.size(); ++j) {
        std::array const packed{values[j]};
        amr::gravity_work::storeRow(empty, j, direct, packed, -values[j]);
        amr::gravity_work::storeRow(rows, j, folded, packed, -values[j]);
    }
    EXPECT_TRUE(empty.empty());
    for (size_t j = 0; j < values.size(); ++j) {
        folded[0] += rows[2 * j];
        folded[1] += rows[2 * j + 1];
    }
    EXPECT_EQ(direct, folded);
    EXPECT_EQ(direct[0], std::accumulate(values.begin(), values.end(), 0.L));
    EXPECT_EQ(direct[1], -direct[0]);
}

TEST(AmrGravity, IndependentForceBoundsStartFreshAfterFailure) {
    using amr::gravity_work::ForceLoop;
    using Bounds = std::array<double, 4>;
    EXPECT_EQ(ForceLoop(0).maximum([](size_t, Bounds &) { ADD_FAILURE(); }), Bounds{});
    struct Retry {};
    EXPECT_THROW(ForceLoop(11).maximum([](size_t j, Bounds &b) {
        b[0] = 1000;
        if (j == 4) throw Retry{};
    }), Retry);
    auto const maximum = ForceLoop(11).maximum([](size_t j, Bounds &b) {
        b[0] = std::max(b[0], double(j));
        b[1] = std::max(b[1], double(11 - j));
        b[2] = std::max(b[2], j == 3 ? 42. : 0.);
    });
    EXPECT_EQ(maximum, (Bounds{10, 11, 42, 0}));
}

TEST(AmrGravity, PeriodicFourierModeMatchesDiscretePoissonAndGradient) {
    constexpr int n = 8;
    amr::Hydro3D mesh(n, 0);
    auto const &box = mesh.region(0).box;
    auto &rho = mesh.state(0)[3][0];
    forEach(box, [&](auto x) {
        rho[box.flatten(x)] = 1 + 0.25 * std::sin(2 * pi * (x[0] + 0.5) / n);
    });
    double const length = 3;
    double const G = 0.5;
    amr::PeriodicGravity gravity(mesh, length, G);
    ASSERT_EQ(gravity.width(), n);
    EXPECT_LE(gravity.residual(), 1.e-11);
    EXPECT_LT(gravity.potentialEnergy(), 0);
    double const amplitude = 2 * pi * G * 0.25 * length / (n * std::tan(pi / n));
    forEach(box, [&](auto x) {
        auto const &g = gravity.acceleration(0, box.flatten(x));
        EXPECT_NEAR(g[0], amplitude * std::cos(2 * pi * (x[0] + 0.5) / n), 3.e-10);
        EXPECT_NEAR(g[1], 0., 3.e-10);
        EXPECT_NEAR(g[2], 0., 3.e-10);
    });
}

TEST(AmrGravity, NonDyadicPatchWidthPreservesUniformBackground) {
    amr::Hydro3D mesh(12, 0);
    mesh.state(0)[3][0] = 1.;
    amr::PeriodicGravity gravity(mesh, 1., 1.);
    ASSERT_EQ(gravity.width(), 16);
    for (size_t i = 0; i < mesh.cells(); ++i) {
        for (double value : gravity.acceleration(0, i)) {
            EXPECT_NEAR(value, 0., 2.e-14);
        }
    }
}

using Gas = EulerStateHLLC<double, 3>;

Gas stationary(double rho) {
    return Gas({0, 0, 0, rho, 1.5, Gas::entropyTracer(1.5)});
}

void split(auto &mesh) {
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
}

TEST(AmrGravity, ForceLookupCannotCrossPatchBoundaries) {
    amr::Hydro3D mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < .5 ? 2. : 1.); });
    amr::PeriodicGravity gravity(mesh, 1., 1.);
    size_t const n = mesh.region(0).box.volume();
    EXPECT_NO_THROW(gravity.acceleration(0, n - 1));
    EXPECT_THROW(gravity.acceleration(0, n), std::out_of_range);
    EXPECT_THROW(gravity.acceleration(mesh.size(), 0), std::out_of_range);
}

constexpr double kKickTolerance = 256 * std::numeric_limits<double>::epsilon();

// Sum the actual stored energy, independently of the kick work budget.
long double totalEnergy(auto const &mesh, double potential, double length = 1.,
    std::span<dark_matter::Particle const> bodies = {}) {
    long double total = potential;
    for (size_t p = 0; p < mesh.size(); ++p) {
        long double const h = 1.L / (mesh.baseWidth() << mesh.region(p).level);
        for (double e : mesh.state(p)[4][0]) {
            total += h * h * h * e;
        }
    }
    for (auto const &body : bodies) {
        long double const factor = 0.5L * body.mass / (length * length * length);
        for (double v : body.momentum) {
            total += factor * v * v;
        }
    }
    return total;
}

struct KickIntegrals {
    std::array<double, 3> first{}, angular{};
    std::array<double, 5> totals{};

    void check(KickIntegrals const &other) const {
        // Energy changes through gravitational work. The first four fields
        // are the three components of momentum and mass in the unit cube.
        double const tolerance = kKickTolerance * totals[3];
        EXPECT_NEAR(other.totals[3], totals[3], tolerance);
        for (int d = 0; d < 3; ++d) {
            EXPECT_NEAR(other.totals[d], totals[d], tolerance);
            EXPECT_NEAR(other.first[d], first[d], tolerance);
            EXPECT_NEAR(other.angular[d], angular[d], tolerance);
        }
    }
};

// Test the force at the exact DG mass centroids. Integrating x*rho directly
// avoids division by rho. In total-degree storage P1(z), P1(y), P1(x) come first.
template <typename Mesh>
KickIntegrals kickIntegrals(Mesh const &mesh, amr::PeriodicGravity<Mesh> const *gravity = nullptr,
    bool seeded = false) {
    KickIntegrals result;
    result.totals = mesh.totals();
    std::array<double, 3> force{}, torque{}, offset{}, forceNorm{}, torqueNorm{};
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        auto const &u = mesh.state(p);
        double const h = 1. / (mesh.baseWidth() << level), volume = h * h * h;
        forEach(box, [&](auto const &x) {
            auto const i = box.flatten(x);
            auto const moment = [&](int d, int f) {
                return volume * h * ((x[d] + .5) * u[f][0][i] + u[f][3 - d][i] / 6);
            };
            auto const g = gravity ? gravity->acceleration(p, i) : std::array<double, 3>{};
            for (int d = 0; d < 3; ++d) {
                int const j = (d + 1) % 3, k = (d + 2) % 3;
                result.first[d] += moment(d, 3);
                result.angular[d] += moment(j, k) - moment(k, j);
                double const f = volume * u[3][0][i] * g[d];
                double const a = moment(j, 3) * g[k], b = moment(k, 3) * g[j];
                force[d] += f;
                forceNorm[d] += std::abs(f);
                torque[d] += a - b;
                torqueNorm[d] += std::abs(a) + std::abs(b);
                offset[d] += volume * h / 6 * (u[3][3 - j][i] * g[k] - u[3][3 - k][i] * g[j]);
            }
        });
    }
    if (gravity) {
        for (int d = 0; d < 3; ++d) {
            SCOPED_TRACE(d);
            EXPECT_GT(forceNorm[d], 1.e-6);
            EXPECT_LE(std::abs(force[d]), kKickTolerance * forceNorm[d]);
            EXPECT_LE(std::abs(torque[d]), kKickTolerance * torqueNorm[d]);
            if (seeded) {
                // Using only cell centers must give a measurably different torque.
                EXPECT_GT(std::abs(offset[d]), 1.e-7 * torqueNorm[d]);
            }
        }
    }
    return result;
}

TEST(AmrGravity, LiveAbelCorrectionConservesEachPatchWithoutCoolingOneHost) {
    struct Patches {
        enum { hasTracer = true };
        bool expanding = true;
        static bool reacting() { return true; }
        auto const &scale() const { return *this; }
        bool enabled() const { return expanding; }
        size_t size() const { return 3; }
        bool owns(size_t p) const { return p != 1; }
        std::array<std::array<std::array<double, 2>, 1>, 4> gas{};
        auto const &state(size_t p) const {
            EXPECT_NE(p, 1u);
            return gas;
        }
    } mesh;
    mesh.gas[3][0] = {1., 3.};
    // A negative host debit can exceed its entire thermal energy even
    // when the net correction on its patch is positive. The remote row
    // must not participate. A second leaf has an independent debit.
    std::vector<std::vector<double>> work{{-3., 4.}, {}, {1., -1.5}};
    auto const before = work;
    mesh.expanding = false;
    amr::gravity_work::shareCorrection(mesh, work);
    EXPECT_EQ(work, before);
    mesh.expanding = true;
    amr::gravity_work::shareCorrection(mesh, work);
    EXPECT_EQ(work[0], (std::vector<double>{.25, .75}));
    EXPECT_TRUE(work[1].empty());
    EXPECT_EQ(work[2], (std::vector<double>{-.125, -.375}));
    // Equal and opposite work must not manufacture hot and cold cells.
    work[0] = {-3., 3.};
    amr::gravity_work::shareCorrection(mesh, work);
    EXPECT_EQ(work[0], (std::vector<double>{0., 0.}));
}

TEST(AmrGravity, RedistributionProtectsColdCellsAndLeavesOtherFieldsAlone) {
    amr::Hydro3D mesh(4, 0);
    mesh.initialize([](auto) { return stationary(1.); });
    auto &u = mesh.state(0);
    auto const &box = mesh.region(0).box;
    // The fast cell has no resolved heat. One neighbor's kinetic energy
    // consumes most of its apparent thermal reserve at the endpoints.
    u[0][0][0] = 10.;
    u[4][0][0] = 50. + 1.e-13;
    u[0][1][1] = 1.5;
    u[4][1][1] = .125;
    auto const initial = u;
    std::vector<std::vector<double>> work(1, std::vector<double>(mesh.cells()));
    work[0][0] = -.75;
    auto const before = totalEnergy(mesh, 0.);
    amr::gravity_work::apply(mesh, work);
    EXPECT_NEAR(totalEnergy(mesh, 0.), before - .75 / 64, kKickTolerance);
    EXPECT_EQ(u[4][0][0], initial[4][0][0]);
    EXPECT_GT(u[4][0][1] - .125, .5 * 1.5 * 1.5);
    forEach(box, [&](auto const &x) {
        int distance = 0;
        for (int d : x) {
            distance += std::min(d, 4 - d);
        }
        auto const i = box.flatten(x);
        if (distance == 1) {
            EXPECT_LT(u[4][0][i], initial[4][0][i]);
        } else {
            EXPECT_EQ(u[4][0][i], initial[4][0][i]);
        }
    });
    for (size_t f = 0; f < u.size(); ++f) {
        for (size_t m = 0; m < u[f].size(); ++m) {
            if (f != 4 || m != 0) {
                EXPECT_TRUE((u[f][m] == initial[f][m]).min());
            }
        }
    }
    // The six faces alone cannot pay. Use the second shell and leave
    // the much more distant simultaneous credit intact.
    auto const prior = totalEnergy(mesh, 0.);
    work[0].assign(mesh.cells(), 0.);
    work[0][0] = -10.;
    auto const far = box.flatten({2, 2, 2});
    work[0][far] = 10.;
    ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
    EXPECT_NEAR(totalEnergy(mesh, 0.), prior, kKickTolerance);
    EXPECT_EQ(work[0][far], 10.);
    EXPECT_GT(u[4][0][0] - 50., 0.);
    bool usedSecond = false;
    forEach(box, [&](auto const &x) {
        int hops = 0;
        for (int d : x) hops += std::min(d, 4 - d);
        auto const i = box.flatten(x);
        if (hops == 2 && work[0][i] < 0.) usedSecond = true;
        if (hops > 2 && i != far) EXPECT_EQ(work[0][i], 0.);
    });
    EXPECT_TRUE(usedSecond);
    // A truly unaffordable withdrawal must still roll back the credit.
    auto const saved = u[4][0];
    work[0].assign(mesh.cells(), 0.);
    work[0][0] = -1000.;
    work[0][far] = 10.;
    EXPECT_THROW(amr::gravity_work::apply(mesh, work), std::domain_error);
    EXPECT_TRUE((saved == u[4][0]).min());
}

TEST(AmrGravity, DistantHeatCrossesExhaustedSlabsWithoutDrift) {
    amr::Hydro3D mesh(4, 0);
    mesh.initialize([](auto) { return stationary(1.); });
    auto &u = mesh.state(0);
    u[4][0] = 1.;
    auto const initial = u;
    auto const &box = mesh.region(0).box;
    std::vector<std::vector<double>> work(1, std::vector<double>(mesh.cells()));
    double const r = amr::gravity_work::reserve(u, 0);
    constexpr double gap = .125;
    // Periodic in x. Slabs 1 and 3 cannot donate. Slab 2 is reachable
    // by two shortest paths but must only be charged once.
    std::array const input{-r - gap, -r, 3 * r + gap, -r};
    std::array const settled{-r, -r, 3 * r, -r};
    for (int n = 0; n < 32; ++n) {
        forEach(box, [&](auto const &x) { work[0][box.flatten(x)] = input[x[0]]; });
        ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
        EXPECT_EQ(totalEnergy(mesh, 0.), 1.L);
        forEach(box, [&](auto const &x) {
            auto const i = box.flatten(x);
            EXPECT_EQ(work[0][i], settled[x[0]]);
            EXPECT_GT(u[4][0][i], 0.);
            work[0][i] = -settled[x[0]];
        });
        ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
    }
    // This time the immediate and distant payments together cover
    // only half the gap. Even the first payment must not reach the gas.
    std::array const shortfall{-r - gap, -r + gap / 4, -r + gap / 4, -r};
    forEach(box, [&](auto const &x) { work[0][box.flatten(x)] = shortfall[x[0]]; });
    EXPECT_THROW(amr::gravity_work::apply(mesh, work), std::domain_error);
    for (std::size_t f = 0; f < u.size(); ++f)
        for (std::size_t m = 0; m < u[f].size(); ++m)
            EXPECT_TRUE((initial[f][m] == u[f][m]).min());
}

TEST(AmrGravity, DistantHeatUsesBothLeafVolumes) {
    for (bool coarseSink : {false, true}) {
        SCOPED_TRACE(coarseSink);
        amr::Hydro3D mesh(4, 1);
        split(mesh);
        mesh.initialize([](auto) { return stationary(1.); });
        std::vector<std::vector<double>> work(mesh.size());
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto &u = mesh.state(p);
            u[4][0] = 1.;
            work[p].assign(u[4][0].size(), -amr::gravity_work::reserve(u, 0));
        }
        auto const coarse = mesh.region(0).box.flatten({1, 1, 1});
        auto const fine = mesh.region(1).box.flatten({5, 2, 2});
        auto const before = work;
        work[0][coarse] += coarseSink ? -.125 : .25;
        work[1][fine] += coarseSink ? 2. : -1.;
        ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
        long double delta = 0;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            for (std::size_t i = 0; i < work[p].size(); ++i) {
                double const extra = coarseSink && p == 1 && i == fine ? 1. :
                    !coarseSink && p == 0 && i == coarse ? .125 : 0.;
                EXPECT_EQ(work[p][i], before[p][i] + extra);
                EXPECT_GT(mesh.state(p)[4][0][i], 0.);
                delta += (p == 0 ? 1.L : .125L) * (work[p][i] - before[p][i]);
            }
        }
        EXPECT_EQ(delta, .125L);
    }
}

TEST(AmrGravity, SharedPathsChargeOnlyAcceptedHeat) {
    amr::Hydro3D mesh(8, 0);
    auto &u = mesh.state(0);
    for (std::size_t f = 0; f < u.size(); ++f)
        for (std::size_t m = 0; m < u[f].size(); ++m) u[f][m] = 0.;
    u[3][0] = 1.;
    u[4][0] = 1.;
    auto const &box = mesh.region(0).box;
    double const r = amr::gravity_work::reserve(u, 0);
    std::vector<std::vector<double>> work(1, std::vector<double>(mesh.cells(), -r));
    auto &w = work[0];
    // A and B share one relay. Of D's four units, three are offered
    // to A and one to B. Only B takes all of its share and all of F.
    auto const a = box.flatten({0, 0, 0});
    auto const b = box.flatten({1, 7, 0});
    auto const d = box.flatten({1, 1, 0});
    auto const f = box.flatten({3, 7, 0});
    w[a] -= 1.5;
    w[b] -= 4.;
    w[d] += 4.;
    w[f] += 3.;
    ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
    for (std::size_t i = 0; i < w.size(); ++i)
        EXPECT_EQ(w[i], i == d ? 1.5 - r : -r);
    EXPECT_EQ(totalEnergy(mesh, 0.), (1.L - r) + 1.5L / mesh.cells());
}

TEST(AmrGravity, SkipDonorThatCannotRecordEvenTheFullPayment) {
    amr::Hydro3D mesh(8, 0);
    auto &u = mesh.state(0);
    for (std::size_t f = 0; f < u.size(); ++f)
        for (std::size_t m = 0; m < u[f].size(); ++m) u[f][m] = 0.;
    u[3][0] = 1.;
    u[4][0] = 1.;
    auto const &box = mesh.region(0).box;
    double const r = amr::gravity_work::reserve(u, 0);
    std::vector<std::vector<double>> work(1, std::vector<double>(mesh.cells(), -r));
    auto &w = work[0];
    auto const near = box.flatten({2, 0, 0});
    auto const far = box.flatten({3, 0, 0});
    w[0] = std::nextafter(-r, -1.);
    w[near] = 8.;
    w[far] = 0.;
    double const gap = -r - w[0];
    ASSERT_GT(gap, 0.);
    ASSERT_EQ(w[near] - gap, w[near]);
    ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
    EXPECT_EQ(w[0], -r);
    EXPECT_EQ(w[near], 8.);
    EXPECT_EQ(w[far], -gap);
    EXPECT_EQ(u[4][0][far], 1. - gap);
}

TEST(AmrGravity, LastBitReceiptsSurviveColdBindingRemap) {
    // Reproduce the four failing binary64 budgets at the first regrid of
    // the live sigma8=.78, threshold=.58 2LPT case. Each has a 1 or 2 ULP
    // work deficit, yet every individual face contributes less than 1/2 ULP.
    struct Budget {
        double energy, work, reserve;
        int donors;
        bool halfOffer;
    };
    constexpr Budget budgets[] = {
        {0x1.c5328e26399b3p-72, -0x1.7dfcd95610350p-74, 0x1.7dfcd9561034ep-74, 5, true},
        {0x1.6d4713a831700p-73, -0x1.5f6cb67ae7deap-74, 0x1.5f6cb67ae7de9p-74, 5, false},
        {0x1.6d7c3ef59d682p-73, -0x1.5f932ff7b775ep-74, 0x1.5f932ff7b775dp-74, 5, false},
        {0x1.37d6cdaeb1990p-73, -0x1.a0a6482cebed8p-74, 0x1.a0a6482cebed6p-74, 6, false},
    };
    constexpr double ulp = 0x1p-126;
    constexpr double margin = 32 * std::numeric_limits<double>::epsilon();
    for (auto const &b : budgets) {
        SCOPED_TRACE(b.work);
        amr::Hydro3D mesh(4, 0);
        auto &u = mesh.state(0);
        for (std::size_t f = 0; f < u.size(); ++f)
            for (std::size_t m = 0; m < u[f].size(); ++m) u[f][m] = 0.;
        u[3][0] = 1.;
        u[4][0] = 8 * ulp;
        // Set a momentum and a linear energy mode so the existing modal
        // bound gives the measured reserve at precisely the measured E.
        u[4][0][0] = b.energy;
        double const v = std::sqrt(2 * (b.energy - 1.25 * b.reserve));
        u[0][0][0] = v;
        u[4][1][0] = (b.energy - .5 * v * v) - (b.reserve + margin * b.energy);
        if (b.donors == 5) u[4][1][1] = (1 - margin) * u[4][0][1];
        if (b.halfOffer) u[4][0][3] = ulp / (1 - margin);
        ASSERT_EQ(amr::gravity_work::reserve(u, 0), b.reserve);
        ASSERT_LT(b.energy + b.work, b.energy - b.reserve);
        auto const saved = u[4][0];
        std::vector<std::vector<double>> work(1, std::vector<double>(mesh.cells()));
        work[0][0] = b.work;
        ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
        EXPECT_EQ(work[0][0], -b.reserve);
        EXPECT_EQ(u[4][0][0], b.energy - b.reserve);
        long double paid = 0;
        int count = 0;
        for (std::size_t i = 1; i < mesh.cells(); ++i) {
            if (work[0][i] < 0.) ++count;
            EXPECT_LE(work[0][i], 0.);
            EXPECT_GT(u[4][0][i], 0.);
            EXPECT_EQ(b.work - work[0][i], b.work);
            paid += static_cast<long double>(saved[i]) - u[4][0][i];
        }
        EXPECT_EQ(count, b.donors);
        EXPECT_NEAR(paid, -b.reserve - b.work, 8 * std::numeric_limits<double>::epsilon() * saved[2]);
    }
}

TEST(AmrGravity, OneUlpWorkIsSharedConservativelyAcrossLevels) {
    for (bool refined : {false, true}) {
        SCOPED_TRACE(refined);
        amr::Hydro3D mesh(4, refined ? 1 : 0);
        if (refined) split(mesh);
        auto &u = mesh.state(0);
        auto const sink = mesh.region(0).box.flatten({1, 1, 1});
        std::vector<std::vector<double>> work(mesh.size());
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto &fields = mesh.state(p);
            for (std::size_t f = 0; f < fields.size(); ++f)
                for (std::size_t m = 0; m < fields[f].size(); ++m) fields[f][m] = 0.;
            fields[3][0] = 1.;
            fields[4][0] = 0x1p-7;
            work[p].resize(fields[4][0].size());
        }
        if (refined) {
            // Only the four fine cells sharing the +x face can donate.
            u[0][0] = 10.;
            u[4][0] = 50. + 1.e-13;
            u[0][0][sink] = 0.;
        }
        u[4][0][sink] = 1.;
        double const limit = -amr::gravity_work::reserve(u, sink);
        double const debit = std::nextafter(limit, -1.);
        double const shortfall = limit - debit;
        ASSERT_EQ(shortfall, 0x1p-53);
        constexpr int repeats = 32;
        for (int n = 0; n < repeats; ++n) {
            u[4][0][sink] = 1.;
            for (auto &row : work) std::fill(row.begin(), row.end(), 0.);
            work[0][sink] = debit;
            ASSERT_NO_THROW(amr::gravity_work::apply(mesh, work));
            EXPECT_EQ(work[0][sink], limit);
            EXPECT_EQ(u[4][0][sink], 1. + limit);
            EXPECT_GT(u[4][0][sink], 0.);
            int donors = 0;
            long double paid = 0;
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                for (std::size_t i = 0; i < work[p].size(); ++i) {
                    if ((p == 0 && i == sink) || work[p][i] == 0.) continue;
                    ++donors;
                    EXPECT_EQ(p, refined ? 1u : 0u);
                    EXPECT_EQ(work[p][i], refined ? -2 * shortfall : -shortfall / 6);
                    paid -= work[p][i] * (refined ? .125L : 1.L);
                }
            }
            EXPECT_EQ(donors, refined ? 4 : 6);
            EXPECT_EQ(double(paid), shortfall);
        }
        auto const &donor = mesh.state(refined ? 1 : 0)[4][0];
        long double loss = 0;
        for (std::size_t i = 0; i < donor.size(); ++i) {
            if (!refined && i == sink) continue;
            EXPECT_GT(donor[i], 0.);
            loss += (0x1p-7L - donor[i]) * (refined ? .125L : 1.L);
        }
        // Four fine donors pay exactly. Six equal offers round individually
        // when applied to the stored donor energy, by at most half an ULP.
        EXPECT_LE(std::abs(loss - repeats * shortfall), refined ? 0.L : repeats * 6 * 0x1p-61L);
    }
}

TEST(AmrGravity, TinyHeatRequestDoesNotOverflowDonorRatio) {
    amr::Hydro3D mesh(4, 0);
    mesh.initialize([](auto) { return stationary(1.); });
    auto &u = mesh.state(0);
    u[4][0] = 1.e300;
    u[4][0][0] = 1.e-22;
    std::vector<std::vector<double>> work(1, std::vector<double>(mesh.cells()));
    work[0][0] = -2.e-22;
    std::feclearexcept(FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID);
    amr::gravity_work::apply(mesh, work);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_DIVBYZERO | FE_INVALID), 0);
    EXPECT_GT(u[4][0][0], 0.);
    EXPECT_LT(work[0][1], 0.);
}

TEST(AmrGravity, CoarseDebitUsesOnlyTheFourAdjacentFineCells) {
    amr::Hydro3D mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto) { return stationary(1.); });
    auto &coarse = mesh.state(0);
    coarse[0][0] = 10.;
    coarse[4][0] = 50. + 1.e-13;
    auto const &fine = mesh.state(1)[4][0];
    auto const original = fine;
    auto const saved = coarse[4][0];
    std::vector<std::vector<double>> work{std::vector<double>(saved.size()),
        std::vector<double>(fine.size())};
    work[0][mesh.region(0).box.flatten({1, 1, 1})] = -.25;
    auto const before = totalEnergy(mesh, 0.);
    amr::gravity_work::apply(mesh, work);
    EXPECT_NEAR(totalEnergy(mesh, 0.), before - .25 / 64, kKickTolerance);
    EXPECT_TRUE((saved == coarse[4][0]).min());
    auto const &box = mesh.region(1).box;
    forEach(box, [&](auto const &x) {
        auto const i = box.flatten(x);
        bool const donor = x[0] == 4 && x[1] / 2 == 1 && x[2] / 2 == 1;
        EXPECT_NEAR(fine[i], original[i] - (donor ? .5 : 0.), kKickTolerance);
    });
}

TEST(AmrGravity, UnchangedTagsSkipBindingAndConsumeTheOldEndpoint) {
#ifdef OCTOII_CUDA
    astro_cuda::ScopedMode const cpu(astro_cuda::Mode::cpu);
#endif
    using Mesh = amr::Hydro3D;
    Mesh mesh(4, 1);
    mesh.initialize([](auto x) { return stationary(1. + .1 * x[0]); });
    amr::PeriodicGravity field(mesh, 1., .25);
    auto const initial = mesh.totals();
    double const binding = field.potentialEnergy();
    auto const phi = field.potential(0, 0);
    EXPECT_TRUE(mesh.taggedLayout(1.).empty());
    EXPECT_FALSE(field.adapt(1.));
    EXPECT_DOUBLE_EQ(binding, field.potentialEnergy());
    EXPECT_DOUBLE_EQ(phi, field.potential(0, 0));
    EXPECT_EQ(initial, mesh.totals());

    amr::distributed::Endpoint endpoint;
    auto const unexpected = [](auto &, auto &) { FAIL() << "No new field expected"; };
    auto const adapt = [&](double threshold) {
        return amr::distributed::adaptGravity(mesh, threshold, 1., {}, endpoint, unexpected);
    };
    std::move(field).takeEndpoint(endpoint);
    ASSERT_FALSE(endpoint.phi.empty());
    EXPECT_FALSE(adapt(1.));
    EXPECT_TRUE(endpoint.phi.empty());

    for (double threshold : {0., -1., std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::quiet_NaN()}) {
        amr::PeriodicGravity(mesh, 1., .25).takeEndpoint(endpoint);
        EXPECT_THROW(adapt(threshold), std::invalid_argument);
        EXPECT_TRUE(endpoint.phi.empty());
    }
    EXPECT_EQ(initial, mesh.totals());
    Mesh fixed(4, 0);
    fixed.initialize([](auto) { return stationary(1.); });
    amr::PeriodicGravity uniform(fixed, 1., .25);
    EXPECT_FALSE(uniform.adapt(0.));
}

TEST(AmrGravity, AcceptedAndRejectedTagsRespectTheOldBinding) {
#ifdef OCTOII_CUDA
    astro_cuda::ScopedMode const cpu(astro_cuda::Mode::cpu);
#endif
    for (bool feasible : {true, false}) {
        amr::Hydro3D mesh(4, 1);
        mesh.reset({{1, amr::Region<3>(8)}});
        mesh.initialize([=](auto x) {
            // With every family near the same limiting slope there is
            // nowhere to put the clipped moment of the coarsened solution.
            if (feasible) return stationary(1. + .1 * x[0]);
            double const sign = int(8 * x[0]) % 2 ? 1. : -1.;
            return stationary(1. + sign * (1. - 1.e-6) * 2 / 3);
        });
        auto local = mesh;
        amr::PeriodicGravity field(mesh, 1., .25), serial(local, 1., .25);
        auto const energy = totalEnergy(mesh, field.potentialEnergy());
        amr::distributed::Endpoint endpoint;
        std::move(field).takeEndpoint(endpoint);
        int refreshes = 0;
        auto const update = [&](auto &next, auto &out) {
            ++refreshes;
            amr::PeriodicGravity(next, 1., .25).takeEndpoint(out);
        };
        ASSERT_EQ(amr::distributed::adaptGravity(mesh, 10., 1., {}, endpoint, update), feasible);
        EXPECT_TRUE(endpoint.phi.empty());
        EXPECT_EQ(refreshes, int(feasible));
        ASSERT_EQ(serial.adapt(10.), feasible);
        EXPECT_EQ(mesh.cells(), feasible ? 64u : 512u);
        EXPECT_EQ(mesh.totals(), local.totals());
        EXPECT_NEAR(totalEnergy(mesh, serial.potentialEnergy()), energy, kKickTolerance);
        if (!feasible) {
            EXPECT_THROW(serial.regrid({{0, amr::Region<3>(4)}}), std::domain_error);
            EXPECT_EQ(local.cells(), 512u);
        }
    }
}


TEST(AmrGravity, RegridPreservesLocalGasAndBindingEnergyThroughMultipleLevels) {
    using Mesh = amr::Hydro3D;
    Mesh mesh(4, 2);
    mesh.initialize([](auto x) { return stationary(1. + .4 * x[0] * x[1]); });
    mesh.state(0)[3][1][42] += .08;
    mesh.state(0)[0][0][42] = .03;
    mesh.state(0)[1][3][42] = -.01;
    auto const coarse = mesh.layout();
    Mesh::Layout const mixed{{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}};
    // Split a family between patches and collapse two levels in one regrid.
    Mesh::Layout const deep{{2, {{0, 0, 0}, {7, 16, 16}}}, {2, {{7, 0, 0}, {16, 16, 16}}}};
    amr::PeriodicGravity gravity(mesh, 2., .5);
    auto const initial = kickIntegrals(mesh);
    auto const energy = totalEnergy(mesh, gravity.potentialEnergy());
    double const background = mesh.totals()[3];
    auto const combined = [&](size_t p, size_t i) {
        auto const &u = mesh.state(p);
        return u[4][0][i] + .5 * (u[3][0][i] - background) * gravity.potential(p, i);
    };
    for (auto const &next : {mixed, deep}) {
        std::array<double, 64> phi{};
        for (size_t i = 0; i < phi.size(); ++i) {
            phi[i] = gravity.potential(0, i);
        }
        double const previous = gravity.potentialEnergy();
        auto control = mesh;
        control.regrid(next);
        gravity.regrid(next);
        ASSERT_GT(std::abs(previous - gravity.potentialEnergy()), 1.e-7);
        initial.check(kickIntegrals(mesh));
        EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy()), kKickTolerance);
        std::array<long double, 64> restricted{};
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            auto const &u = control.state(p);
            forEach(box, [&](auto x) {
                auto const i = box.flatten(x);
                for (int &d : x) {
                    d >>= level;
                }
                auto const j = coarse[0].box.flatten(x);
                // The parent potential follows the child density contrast.
                double const expected = u[4][0][i] + .5 * (u[3][0][i] - background) * phi[j];
                EXPECT_NEAR(combined(p, i), expected, kKickTolerance);
                restricted[j] += std::ldexp(combined(p, i), -3 * level);
            });
        }
        gravity.regrid(coarse);
        for (size_t i = 0; i < restricted.size(); ++i) {
            EXPECT_NEAR(combined(0, i), restricted[i], kKickTolerance);
        }
        initial.check(kickIntegrals(mesh));
        EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy()), kKickTolerance);
    }
}


TEST(AmrGravity, ResolvingAParticleWellDoesNotHeatUniformColdGas) {
    amr::Hydro3D mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto) {
        constexpr double heat = 1.e-6;
        return Gas({0., 0., 0., 1., heat, Gas::entropyTracer(heat)});
    });
    auto const prior = mesh.layout();
    std::array bodies{dark_matter::Particle{{.23, .43, .62}, {}, .03}};
    amr::PeriodicGravity gravity(mesh, 1., 1., bodies);
    ASSERT_EQ(gravity.width(), 8);
    auto const energy = totalEnergy(mesh, gravity.potentialEnergy(), 1., bodies);
    for (int pass = 0; pass < 3; ++pass) {
        gravity.regrid({{1, {{0, 0, 0}, {8, 8, 8}}}});
        ASSERT_EQ(gravity.width(), 8);
        EXPECT_LE(std::abs(mesh.state(0)[4][0] - 1.e-6).max(), 2.e-15);
        gravity.regrid(prior);
        EXPECT_NEAR(totalEnergy(mesh, gravity.potentialEnergy(), 1., bodies), energy, kKickTolerance);
    }
}

template <typename Mesh>
Mesh firstKick(Mesh const &mesh, amr::PeriodicGravity<Mesh> const &gravity, double dt) {
    auto control = mesh;
    for (size_t p = 0; p < control.size(); ++p) {
        auto &u = control.state(p);
        for (size_t i = 0; i < u[3][0].size(); ++i) {
            auto const g = gravity.acceleration(p, i);
            for (size_t m = 0; m < u[3].size(); ++m) {
                double work = 0.;
                for (int d = 0; d < 3; ++d) {
                    double const dv = .5 * dt * g[d];
                    double const old = u[d][m][i];
                    u[d][m][i] += u[3][m][i] * dv;
                    work += .5 * (old + u[d][m][i]) * dv;
                }
                u[4][m][i] += work;
            }
        }
    }
    return control;
}

template <typename Mesh>
void checkFaceWork(bool mixed, TimeStepping stepping, int species,
    gravity::Method method = gravity::Method::multigrid) {
    SCOPED_TRACE(mixed ? "mixed" : "uniform");
    SCOPED_TRACE(stepping == TimeStepping::subcycle ? "subcycled" : "synchronized");
    SCOPED_TRACE(species);
    Mesh mesh(4, 1);
    if (mixed)
        split(mesh);
    mesh.initialize([](auto x) {
        auto u = stationary(1. + .2 * std::sin(2 * pi * x[0]) +
            .13 * std::cos(2 * pi * x[1]) + .07 * std::sin(2 * pi * x[2]));
        std::array<double, 3> const v{.35, -.21, .12};
        for (int d = 0; d < 3; ++d) {
            u[d] = u[3] * v[d];
            u[4] += .5 * u[d] * v[d];
        }
        return u;
    });
    if (species)
        mesh.initializeSpecies(species);
    constexpr double length = 2., dt = 1. / 2048;
    amr::PeriodicGravity gravity(mesh, length, .5, std::span<dark_matter::Particle>{}, method);
    auto const initial = totalEnergy(mesh, gravity.potentialEnergy());

    // Start a separate hydro drift from the independently boosted state.
    // Capture the actual change in the energy mean for each first kick.
    auto control = firstKick(mesh, gravity, dt);
    struct Balance {
        double density, potential, boost, work = 0;
    };
    std::vector<std::vector<Balance>> cells(mesh.size());
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const &u = mesh.state(p);
        cells[p].resize(u[3][0].size());
        for (size_t i = 0; i < cells[p].size(); ++i) {
            cells[p][i] = {u[3][0][i], gravity.potential(p, i),
                control.state(p)[4][0][i] - u[4][0][i]};
        }
    }
    typename Mesh::Kick const record{{}, 0., true};
    ASSERT_EQ(control.advance(0., dt / length, stepping, record), dt / length);
    ASSERT_EQ(gravity.advance(0., dt, stepping), dt);
    ASSERT_EQ(control.lastFineSteps(), mixed && stepping == TimeStepping::subcycle ? 2 : 1);

    // Each side gets half the work of transporting the same mass. The
    // two density increments differ by eight on a mixed subface.
    int mortars = 0;
    control.visitMassFluxes([&](amr::Cell left, amr::Cell right, double dl, double dr) {
        auto &l = cells[left.patch][left.index];
        auto &r = cells[right.patch][right.index];
        if (left.patch != right.patch) {
            ++mortars;
            if (mesh.region(left.patch).level == 0) {
                EXPECT_DOUBLE_EQ(dl * 8., dr);
            } else {
                EXPECT_DOUBLE_EQ(dr * 8., dl);
            }
        }
        double const drop = .25 * ((l.potential - r.potential) +
            (gravity.potential(left.patch, left.index) -
                gravity.potential(right.patch, right.index)));
        l.density -= dl;
        r.density += dr;
        l.work += drop * dl;
        r.work += drop * dr;
    });
    EXPECT_EQ(mortars, mixed ? 2 * 8 * 8 : 0);
    control.clearMassFluxes();
    double largest = 0;
    for (size_t p = 0; p < mesh.size(); ++p) {
        SCOPED_TRACE(p);
        for (size_t i = 0; i < cells[p].size(); ++i) {
            auto const &cell = cells[p][i];
            largest = std::max(largest, std::abs(cell.work));
            EXPECT_NEAR(control.state(p)[3][0][i], cell.density, 1.e-13) << i;
            EXPECT_NEAR(mesh.state(p)[3][0][i], cell.density, 1.e-13) << i;
            EXPECT_NEAR(mesh.state(p)[4][0][i],
                control.state(p)[4][0][i] - cell.boost + cell.work, 1.e-13) << i;
        }
        ASSERT_EQ(mesh.species(p).size(), species * cells[p].size());
        for (size_t i = 0; i < mesh.species(p).size(); ++i)
            EXPECT_NEAR(mesh.species(p)[i], control.species(p)[i], 1.e-13) << i;
    }
    EXPECT_GT(largest, 1.e-6);
    EXPECT_NEAR(initial, totalEnergy(mesh, gravity.potentialEnergy()), kKickTolerance);
}

TEST(AmrGravity, AcceptedMassTransfersGiveTheWorkInEachCell) {
    for (bool mixed : {false, true}) {
        checkFaceWork<amr::Hydro3D>(mixed, TimeStepping::synchronized, 0);
        checkFaceWork<amr::AderHydro3D>(mixed, TimeStepping::synchronized, 0);
    }
    for (int species : {0, 1, 3}) {
        checkFaceWork<amr::Hydro3D>(true, TimeStepping::subcycle, species);
        checkFaceWork<amr::AderHydro3D>(true, TimeStepping::subcycle, species);
    }
}

#ifdef OCTOII_CUDA
TEST(AmrGravity, CudaMassTransfersCloseEachMixedCell) {
    if (!astro_cuda::available()) {
        GTEST_SKIP();
    }
    astro_cuda::ScopedMode const gpu(astro_cuda::Mode::gpu);
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        auto const completed = astro_cuda::hydro::completedEulerWork();
        auto const before = astro_cuda::hydro::completedMortars();
        checkFaceWork<amr::Hydro3D>(true, mode, 0);
        auto const rk = astro_cuda::hydro::completedMortars();
        EXPECT_GT(rk, before);
        checkFaceWork<amr::AderHydro3D>(true, mode, 0);
        EXPECT_GT(astro_cuda::hydro::completedMortars(), rk);
        EXPECT_EQ(astro_cuda::hydro::completedEulerWork(), completed + 2);
    }
}

template <typename Mesh>
void checkResidentBatch(bool mixed) {
    Mesh mesh(mixed ? 4 : 6, mixed ? 2 : 0, amr::LayoutMode::patch, 2);
    if (mixed) {
        // The four quarters of the periodic box have levels 0, 1, 2, 1.
        // Scramble patch order to exercise the fine-first device offsets.
        mesh.reset({{1, {{2, 0, 0}, {4, 8, 8}}}, {2, {{8, 0, 0}, {12, 16, 16}}},
            {0, {{0, 0, 0}, {1, 4, 4}}}, {1, {{6, 0, 0}, {8, 8, 8}}}});
    }
    mesh.initialize([](auto const &x) {
        auto u = stationary(1. + .15 * std::sin(2 * pi * (x[0] + x[1])) +
            .08 * std::cos(2 * pi * (x[1] + x[2])));
        for (int d = 0; d < 3; ++d) {
            u[d] = .02 * (d + 1) * x[(d + 1) % 3];
            u[4] += .5 * u[d] * u[d] / u[3];
        }
        return u;
    });
    auto host = mesh;
    constexpr double length = 3., constant = .7, dt = 1. / 4096;
    astro_cuda::ScopedMode const gpu(astro_cuda::Mode::gpu);
    amr::PeriodicGravity gravity(mesh, length, constant);
    ASSERT_TRUE(gravity.resident());
    auto const initial = totalEnergy(mesh, gravity.potentialEnergy());
    auto const totals = mesh.totals();
    auto const stepping = mixed ? TimeStepping::subcycle : TimeStepping::synchronized;
    ASSERT_EQ(gravity.advance(0., dt, stepping), dt);
    {
        astro_cuda::ScopedMode const cpu(astro_cuda::Mode::cpu);
        amr::PeriodicGravity reference(host, length, constant);
        ASSERT_FALSE(reference.resident());
        ASSERT_EQ(reference.advance(0., dt, stepping), dt);
        EXPECT_NEAR(gravity.potentialEnergy(), reference.potentialEnergy(), kKickTolerance);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &a = host.state(p);
            auto const &b = mesh.state(p);
            for (std::size_t f = 0; f < a.size(); ++f)
                for (std::size_t m = 0; m < a[f].size(); ++m)
                    EXPECT_LE(std::abs(a[f][m] - b[f][m]).max(), 3.e-12)
                        << "patch " << p << " field " << f << " mode " << m;
        }
    }
    double time = dt;
    for (auto mode : {stepping, TimeStepping::synchronized, stepping}) {
        auto const completed = astro_cuda::hydro::completedEulerWork();
        auto const before = astro_cuda::transfers();
        auto const r = gravity.advanceBatch(time, 1., 3, mode);
        auto const after = astro_cuda::transfers();
        ASSERT_EQ(r.cycles, 3);
        EXPECT_EQ(r.fineSteps, mode == TimeStepping::subcycle ? 12u : 3u);
        EXPECT_EQ(astro_cuda::hydro::completedEulerWork(), completed + r.cycles);
        // The observer sees one DG state. The remaining payload is scalar
        // CFL, force and convergence diagnostics and acceptance flags.
        std::size_t const state = mesh.cells() * sizeof(astro_cuda::hydro::Modes<3, false>);
        EXPECT_EQ(after.bytesToDevice, before.bytesToDevice);
        EXPECT_GE(after.bytesToHost - before.bytesToHost, state);
        EXPECT_LE(after.bytesToHost - before.bytesToHost, state + 64 * r.cycles);
        EXPECT_NEAR(initial, totalEnergy(mesh, r.finalPotential), kKickTolerance);
        auto const now = mesh.totals();
        for (int d = 0; d < 4; ++d)
            EXPECT_NEAR(totals[d], now[d], kKickTolerance);
        time = r.time;
    }
}

TEST(AmrGravity, CudaResidentEulerBatchPublishesOnlyTheRequestedEndpoint) {
    if (!astro_cuda::available()) GTEST_SKIP();
    for (bool mixed : {false, true}) {
        SCOPED_TRACE(mixed);
        checkResidentBatch<amr::Hydro3D>(mixed);
        checkResidentBatch<amr::AderHydro3D>(mixed);
    }
}

template <class Mesh>
void checkResidentParticles(TimeStepping stepping) {
    Mesh mesh(4, 1);
    split(mesh);
    auto const splitLayout = mesh.layout();
    mesh.initialize([](auto x) { return stationary(1. + .25 * x[0] * x[1]); });
    auto host = mesh;
    // Two clouds share a stencil. One crosses a coarse-fine interface
    // while a third wraps the box, all during the first accepted step.
    constexpr double length = 2., dt = 1. / 4096;
    std::array bodies{dark_matter::Particle{{.99998, .28, .53}, {.3, -.1, .05}, .015},
        dark_matter::Particle{{.985, .28, .53}, {-.05, .05, 0}, .02},
        dark_matter::Particle{{1.99999, 1., .51}, {.1, -.05, .2}, .01}};
    auto const start = bodies;
    auto cpuBodies = bodies;
    astro_cuda::ScopedMode const gpu(astro_cuda::Mode::gpu);
    amr::PeriodicGravity gravity(mesh, length, .7, bodies);
    ASSERT_TRUE(gravity.resident());
    auto const initial = totalEnergy(mesh, gravity.potentialEnergy(), length, bodies);
    auto const before = astro_cuda::transfers();
    auto const result = gravity.advanceBatch(0., dt, 1, stepping, false);
    auto const after = astro_cuda::transfers();
    ASSERT_EQ(result.time, dt);
    EXPECT_EQ(result.fineSteps, stepping == TimeStepping::subcycle ? 2u : 1u);
    // The very first ADER tick uploads the fixed predictor table. Neither
    // method should upload a gas coefficient or a particle during a step.
    using Table = astro_cuda::hydro::SpaceTime<3>;
    constexpr size_t setup = std::is_same_v<Mesh, amr::AderHydro3D> ? sizeof(Table) : 0;
    EXPECT_EQ(after.bytesToDevice - before.bytesToDevice, setup);
    EXPECT_LE(after.bytesToHost - before.bytesToHost, 128u);
    EXPECT_EQ(bodies, start);
    ASSERT_TRUE(gravity.adapt(10., false));
    EXPECT_EQ(gravity.width(), 4);
    EXPECT_EQ(bodies, start);
    auto const remapped = astro_cuda::transfers();
    // Only tags and small scalar reports. No particle or cell states.
    EXPECT_LE(remapped.bytesToHost - after.bytesToHost, host.cells() + 128u);
    gravity.publish();
    auto const published = astro_cuda::transfers();
    EXPECT_EQ(published.bytesToHost - remapped.bytesToHost,
        mesh.cells() * sizeof(astro_cuda::hydro::Modes<3, false>) + sizeof(bodies));
    ASSERT_GT(bodies[0].position[0], 1.);
    ASSERT_LT(bodies[2].position[0], .001);
    EXPECT_NEAR(initial, totalEnergy(mesh, gravity.potentialEnergy(), length, bodies), kKickTolerance);
    {
        astro_cuda::ScopedMode const cpu(astro_cuda::Mode::cpu);
        amr::PeriodicGravity reference(host, length, .7, cpuBodies);
        ASSERT_EQ(reference.advance(0., dt, stepping), dt);
        ASSERT_TRUE(reference.adapt(10.));
        EXPECT_NEAR(gravity.potentialEnergy(), reference.potentialEnergy(), kKickTolerance);
        for (size_t a = 0; a < bodies.size(); ++a) {
            EXPECT_EQ(cpuBodies[a].mass, bodies[a].mass);
            for (int d = 0; d < 3; ++d) {
                EXPECT_NEAR(cpuBodies[a].position[d], bodies[a].position[d], kKickTolerance);
                EXPECT_NEAR(cpuBodies[a].momentum[d], bodies[a].momentum[d], kKickTolerance);
            }
        }
        ASSERT_EQ(host.size(), mesh.size());
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const &a = host.state(p);
            auto const &b = mesh.state(p);
            for (size_t f = 0; f < a.size(); ++f)
                for (size_t m = 0; m < a[f].size(); ++m)
                    EXPECT_LE(std::abs(a[f][m] - b[f][m]).max(), 3.e-12)
                        << "patch " << p << " field " << f << " mode " << m;
        }
    }
    auto const reference = kickIntegrals(mesh);
    auto const accepted = bodies;
    for (int pass = 0; pass < 2; ++pass) {
        gravity.regrid(splitLayout, false);
        ASSERT_TRUE(gravity.adapt(10., false));
    }
    gravity.publish();
    EXPECT_EQ(accepted, bodies);
    reference.check(kickIntegrals(mesh));
    EXPECT_NEAR(initial, totalEnergy(mesh, gravity.potentialEnergy(), length, bodies), kKickTolerance);
    gravity.regrid(splitLayout, false);
    auto const batch = gravity.advanceBatch(dt, .1, 3, stepping);
    auto const warm = astro_cuda::transfers();
    ASSERT_EQ(gravity.advanceBatch(batch.time, 1., 2, stepping).cycles, 2);
    auto const final = astro_cuda::transfers();
    EXPECT_EQ(final.bytesToDevice, warm.bytesToDevice);
    EXPECT_LE(final.bytesToHost - warm.bytesToHost,
        mesh.cells() * sizeof(astro_cuda::hydro::Modes<3, false>) + sizeof(bodies) + 2 * 128u);
    ASSERT_EQ(batch.cycles, 3);
    EXPECT_EQ(batch.fineSteps, stepping == TimeStepping::subcycle ? 6u : 3u);
    EXPECT_NEAR(initial, totalEnergy(mesh, gravity.potentialEnergy(), length, bodies), kKickTolerance);
}

TEST(AmrGravity, CudaParticlesAndGasStayResidentThroughAdaptiveRegrids) {
    if (!astro_cuda::available()) GTEST_SKIP();
    for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkResidentParticles<amr::Hydro3D>(stepping);
        checkResidentParticles<amr::AderHydro3D>(stepping);
    }
}

TEST(AmrGravity, CudaCoarseningRepairsOrRejectsClippedParents) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const gpu(astro_cuda::Mode::gpu);
    for (bool feasible : {true, false}) {
        amr::Hydro3D mesh(4, 1);
        mesh.reset({{1, amr::Region<3>(8)}});
        mesh.initialize([=](auto const &x) {
            // The unrestricted projection approaches zero density on
            // one side. A single clipped family can borrow moment capacity.
            // Clipping every family in the same direction is infeasible.
            if (feasible && (x[0] >= .25 || x[1] >= .25 || x[2] >= .25))
                return stationary(1.);
            double const sign = int(8 * x[0]) % 2 ? 1. : -1.;
            auto u = stationary(1. + sign * (1. - 1.e-6) * 2 / 3);
            u[1] = .05 * sign;
            return u;
        });
        amr::PeriodicGravity gravity(mesh, 1., .25);
        auto const before = kickIntegrals(mesh);
        auto const energy = totalEnergy(mesh, gravity.potentialEnergy());
        auto const phi = gravity.potentialEnergy();
        EXPECT_EQ(gravity.adapt(10.), feasible);
        if (feasible) {
            ASSERT_EQ(mesh.cells(), 64u);
            auto const &rho = mesh.state(0).getDensity();
            for (size_t i = 0; i < rho[0].size(); ++i) {
                auto const modes = cell_simd::load<double>(rho, i);
                for (double value : dgLegendre2Bernstein<double, 3, 3>(modes))
                    EXPECT_GE(value, .1 * rho[0][i] - 1.e-13);
            }
        } else {
            EXPECT_THROW(gravity.regrid({{0, amr::Region<3>(4)}}), std::domain_error);
            EXPECT_EQ(mesh.cells(), 512u);
            EXPECT_EQ(gravity.potentialEnergy(), phi);
        }
        before.check(kickIntegrals(mesh));
        EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy()), kKickTolerance);
    }
}

TEST(AmrGravity, CudaMixedRegridCrossesAutomaticSelectionInBothDirections) {
    if (!astro_cuda::available()) GTEST_SKIP();
    astro_cuda::ScopedMode const automatic(astro_cuda::Mode::automatic);
    amr::Hydro3D mesh(8, 1);
    mesh.initialize([](auto x) { return stationary(1. + .125 * x[0]); });
    auto const coarse = mesh.layout();
    std::array bodies{dark_matter::Particle{{.125, .55, .8}, {.01, -.02, .05}, .002}};
    amr::PeriodicGravity gravity(mesh, 1., .5, bodies);
    auto const initial = totalEnergy(mesh, gravity.potentialEnergy(), 1., bodies);
    ASSERT_FALSE(gravity.resident());
    gravity.regrid({{1, {{0, 0, 0}, {16, 16, 16}}}});
    ASSERT_TRUE(gravity.resident());
    ASSERT_EQ(gravity.advanceBatch(0., .0001, 1, TimeStepping::subcycle, false).cycles, 1);
    gravity.regrid(coarse);
    ASSERT_FALSE(gravity.resident());
    EXPECT_GT(bodies[0].position[0], .125);
    EXPECT_NEAR(initial, totalEnergy(mesh, gravity.potentialEnergy(), 1., bodies), kKickTolerance);
}
#endif

TEST(AmrGravity, CellFieldResidualClosesTheOrientedJiangFlux) {
    // Deliberately imperfect potentials. An integral-only check or an
    // assumption that the Poisson residual vanishes would miss this case.
    constexpr int n = 4;
    constexpr double length = 3., constant = .75, h = length / n;
    struct Field {
        std::array<double, 64> values;
        std::span<double const> potentialRow(int i, int j) const {
            return {values.data() + 16 * i + 4 * j, 4};
        }
    } u, v;
    std::array<double, 64> a, b;
    for (int i = 0; i < 64; ++i) {
        a[i] = 1. + (2 * (i % 4) - 3) / 16.;
        b[i] = 1. + (2 * (i / 4 % 4) - 3) / 32.;
        u.values[i] = (2 * (i / 16) - 3) / 16.;
        v.values[i] = ((i / 4 + i) % 2 ? 1. : -1.) / 32.;
    }
    amr::gravity_work::FieldWork work;
    work.deposit(a);
    work.finish(u, n, length, constant, false);
    work.save(u, n, std::span<dark_matter::Particle const>{});
    work.deposit(b);
    work.finish(v, n, length, constant, true);
    std::array<double, 64> divergence{};
    for (int l = 0; l < 64; ++l) {
        for (int stride : {1, 4, 16}) {
            int const r = l + (l / stride % n == n - 1 ? 1 - n : 1) * stride;
            double const flux = (u.values[l] * v.values[r] - v.values[l] * u.values[r]) /
                (8 * pi * constant * h * h);
            divergence[l] += flux;
            divergence[r] -= flux;
        }
    }
    double peak = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        double const delta = .5 * ((b[i] - 1) * v.values[i] - (a[i] - 1) * u.values[i]);
        double const advected = .5 * (u.values[i] + v.values[i]) * (b[i] - a[i]);
        EXPECT_NEAR(delta + divergence[i] + work[i], advected, 2.e-16);
        peak = std::max(peak, std::abs(work[i]));
    }
    EXPECT_GT(peak, 1.e-3);
}

TEST(AmrGravity, ParticleCrossingChargesOnlyTheTwoKickCells) {
    constexpr int n = 4;
    constexpr double dt = 1. / 2048;
    amr::Hydro3D mesh(n, 0);
    mesh.initialize([](auto x) { return stationary(1. + .25 * std::sin(2 * pi * x[0])); });
    std::array bodies{dark_matter::Particle{{.99999, .34, .72}, {.3, .02, -.01}, .015}};
    auto const old = bodies.front();
    amr::PeriodicGravity gravity(mesh, 1., .5, bodies);
    auto const initial = totalEnergy(mesh, gravity.potentialEnergy(), 1., bodies);
    auto const &box = mesh.region(0).box;
    auto control = firstKick(mesh, gravity, dt);
    auto expected = mesh.state(0)[4][0];
    expected -= control.state(0)[4][0];
    std::array<double, 64> mid;
    for (size_t i = 0; i < mid.size(); ++i) {
        mid[i] = .5 * gravity.potential(0, i);
    }
    constexpr auto sync = TimeStepping::synchronized;
    ASSERT_EQ(control.advance(0., dt, sync, {{}, 0., true}), dt);
    ASSERT_EQ(gravity.advance(0., dt, sync), dt);
    expected += control.state(0)[4][0];
    for (size_t i = 0; i < mid.size(); ++i) {
        mid[i] += .5 * gravity.potential(0, i);
    }
    control.visitMassFluxes([&](amr::Cell l, amr::Cell r, double dl, double dr) {
        double const drop = .5 * (mid[l.index] - mid[r.index]);
        expected[l.index] += dl * drop;
        expected[r.index] += dr * drop;
    });
    auto const &next = bodies.front();
    ASSERT_LT(next.position[0], .25);
    auto const potential = [&](auto const &x) {
        double phi = 0;
        dark_matter::detail::Cloud(n, 1.).visit(x, [&](int i, int j, int k, double w) {
            phi += w * mid[box.flatten({i, j, k})];
        });
        return phi;
    };
    double const drop = potential(old.position) - potential(next.position);
    double first = 0, second = 0;
    for (int d = 0; d < 3; ++d) {
        double const drift = (next.position[d] - old.position[d] + (d == 0)) / dt;
        first += drift * drift - old.momentum[d] * old.momentum[d];
        second += next.momentum[d] * next.momentum[d] - drift * drift;
    }
    double const scale = .5 * old.mass * n * n * n;
    expected[box.flatten({3, 1, 2})] += scale * (drop - first);
    expected[box.flatten({0, 1, 2})] += scale * (drop - second);
    EXPECT_GT(std::abs(drop), 1.e-6);
    EXPECT_LE(std::abs(mesh.state(0)[4][0] - expected).max(), 3.e-13);
    EXPECT_NEAR(totalEnergy(mesh, gravity.potentialEnergy(), 1., bodies), initial, kKickTolerance);
}

template <typename Mesh>
void checkCentroidKicks(bool mixed, TimeStepping stepping) {
    SCOPED_TRACE(mixed ? "mixed" : "uniform");
    SCOPED_TRACE(stepping == TimeStepping::subcycle ? "subcycled" : "synchronized");
    Mesh mesh(4, 1);
    if (mixed) {
        split(mesh);
    }
    mesh.initialize([](auto const &) { return stationary(1.); });
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        auto &u = mesh.state(p);
        double const h = 1. / (mesh.baseWidth() << level);
        forEach(box, [&](auto const &x) {
            auto const i = box.flatten(x);
            auto const center = [&](int d) { return h * (x[d] + .5); };
            bool const clump = center(0) < .25 && center(1) > .5 && center(2) < .25;
            u[3][0][i] = 1. + .45 * center(0) + .65 * center(1) + center(2) + (clump ? 3. : 0.);
            for (int d = 0; d < 3; ++d) {
                u[3][3 - d][i] = .09 * std::cos(2 * pi * center((d + 1) % 3));
            }
            u[0][0][i] = .25;
            u[4][0][i] += .5 * .25 * .25 / u[3][0][i];
        });
    }
    constexpr double length = 2., dt = 1. / 2048;
    amr::PeriodicGravity gravity(mesh, length, .5);
    auto const initial = kickIntegrals(mesh, &gravity, true);
    auto const energy = totalEnergy(mesh, gravity.potentialEnergy());

    // Replay transport from the independently boosted state. This includes
    // the actual periodic fluxes at every RK stage or ADER quadrature time.
    auto control = firstKick(mesh, gravity, dt);
    initial.check(kickIntegrals(control));
    ASSERT_EQ(control.advance(0., dt / length, stepping), dt / length);
    auto const drift = kickIntegrals(control);
    EXPECT_GT(std::abs(drift.first[0] - initial.first[0] - initial.totals[0] * dt / length), 1.e-8);
    ASSERT_EQ(gravity.advance(0., dt, stepping), dt);
    EXPECT_EQ(mesh.lastFineSteps(), mixed && stepping == TimeStepping::subcycle ? 2 : 1);
    drift.check(kickIntegrals(mesh, &gravity));
    EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy()), kKickTolerance);
    if (mixed) {
        for (double threshold : {10., 1.e-4}) {
            double const before = gravity.potentialEnergy();
            ASSERT_TRUE(gravity.adapt(threshold));
            EXPECT_GT(std::abs(gravity.potentialEnergy() - before), 1.e-6);
            drift.check(kickIntegrals(mesh, &gravity));
            EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy()), kKickTolerance);
        }
    }
}

TEST(AmrGravity, CentroidForceTorqueAndPeriodicDrift) {
    checkCentroidKicks<amr::Hydro3D>(false, TimeStepping::synchronized);
    checkCentroidKicks<amr::AderHydro3D>(false, TimeStepping::synchronized);
    for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkCentroidKicks<amr::Hydro3D>(true, stepping);
        checkCentroidKicks<amr::AderHydro3D>(true, stepping);
    }
}

template <typename Mesh>
void checkIsolatedDrift() {
    // Place the seven-point Laplacian of a single potential spike inside
    // the fine patch. Both the potential gradient and the moving gas have
    // compact support. For this short step the periodic seams stay quiet.
    using Box = amr::Region<3>;
    Box const middle({2, 2, 2}, {6, 6, 6});
    typename Mesh::Layout layout{{1, amr::refine(middle)}};
    for (auto const &box : amr::subtract(Box(8), middle)) {
        layout.push_back({0, box});
    }
    Mesh mesh(8, 1);
    mesh.reset(layout);
    mesh.initialize([](auto const &) { return stationary(1.); });
    auto &fine = mesh.state(0);
    auto const &box = mesh.region(0).box;
    forEach(box, [&](auto const &x) {
        int const radius = std::abs(x[0] - 7) + std::abs(x[1] - 8) + std::abs(x[2] - 7);
        auto const i = box.flatten(x);
        fine[3][0][i] = radius == 0 ? 1.75 : radius == 1 ? .875 : 1.;
        if (radius == 0) {
            fine[0][0][i] = .25;
            fine[1][0][i] = -.125;
            fine[2][0][i] = .0625;
            fine[4][0][i] += (.25 * .25 + .125 * .125 + .0625 * .0625) / (2 * 1.75);
        }
    });
    constexpr double length = 3., dt = 1. / 4096;
    amr::PeriodicGravity gravity(mesh, length, 1.);
    ASSERT_EQ(gravity.width(), 16);
    EXPECT_GT(std::abs(gravity.acceleration(0, box.flatten({8, 8, 7}))[0]), .01);
    auto expected = kickIntegrals(mesh);
    auto const energy = totalEnergy(mesh, gravity.potentialEnergy());
    for (int d = 0; d < 3; ++d) {
        expected.first[d] += dt / length * expected.totals[d];
    }
    ASSERT_EQ(gravity.advance(0., dt, TimeStepping::subcycle), dt);
    ASSERT_EQ(mesh.lastFineSteps(), 2);
    expected.check(kickIntegrals(mesh, &gravity));
    EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy()), kKickTolerance);
}

TEST(AmrGravity, MovingMassAndSpinWithQuietPeriodicSeams) {
    checkIsolatedDrift<amr::Hydro3D>();
    checkIsolatedDrift<amr::AderHydro3D>();
}

template <typename Mesh>
void checkGravity(TimeStepping stepping) {
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
    amr::PeriodicGravity gravity(mesh, 3., 1.);
    ASSERT_EQ(gravity.width(), 8);
    double const dt = 1.e-6;
    std::array<double, 2> expected{};
    for (size_t p = 0; p < mesh.size(); ++p) {
        expected[p] = mesh.state(p)[3][0][0] * gravity.acceleration(p, 0)[0] * dt;
        ASSERT_GT(std::abs(expected[p]), 1.e-7);
    }
    // A stationary contact has no momentum source except self-gravity.
    // The first-order impulse uses the physical dt on both leaf levels.
    ASSERT_EQ(gravity.advance(0., dt, stepping), dt);
    EXPECT_EQ(mesh.lastFineSteps(), stepping == TimeStepping::subcycle ? 2 : 1);
    for (size_t p = 0; p < mesh.size(); ++p) {
        EXPECT_NEAR(mesh.state(p)[0][0][0], expected[p], 1.e-10);
    }
    auto const totals = mesh.totals();
    EXPECT_NEAR(totals[3], 1.5, 1.e-12);
    for (int d = 0; d < 3; ++d) {
        EXPECT_NEAR(totals[d], 0., 1.e-12);
    }
    ASSERT_TRUE(gravity.adapt(10.));
    EXPECT_EQ(gravity.width(), 4);
    EXPECT_LT(gravity.potentialEnergy(), 0.);
    EXPECT_EQ(gravity.advance(dt, 2 * dt, stepping), dt);
    EXPECT_NEAR(mesh.totals()[3], 1.5, 1.e-12);
}

TEST(AmrGravity, SynchronizedAndSubcycledPatchKicksUseThePhysicalStep) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkGravity<amr::Hydro3D>(mode);
        checkGravity<amr::AderHydro3D>(mode);
    }
}

template <typename Mesh>
void checkWorker(TimeStepping stepping) {
    Mesh reference(4, 1);
    split(reference);
    reference.initialize([](auto x) { return stationary(1 + 0.125 * std::sin(2 * pi * x[0])); });
    typename Mesh::Layout const layout{reference.region(0), reference.region(1)};
    // Exercise the ownership, halo and gravity collective paths on the
    // standalone test runtime. A new batch must reconstruct the same force.
    Mesh worker(4, 1, layout, {0, 0});
    for (size_t p = 0; p < worker.size(); ++p) {
        worker.state(p) = reference.state(p);
    }
    constexpr double length = 3, constant = 0.25;
    amr::PeriodicGravity gravity(reference, length, constant);
    double time = 0;
    for (double end : {1.e-5, 2.e-5}) {
        double const initial = gravity.potentialEnergy();
        auto const energy = totalEnergy(worker, initial);
        double const dt = gravity.advance(time, end, stepping);
        auto const result = amr::distributed::evolveGravity(
            worker, time, end, 1, stepping, length, constant);
        EXPECT_EQ(result.time, Mesh::Grid::stepEndTime(time, dt, end));
        EXPECT_EQ(result.cycles, 1);
        EXPECT_EQ(result.fineSteps, size_t(reference.lastFineSteps()));
        EXPECT_EQ(result.updates, reference.lastCellUpdates());
        EXPECT_EQ(result.poissonWidth, gravity.width());
        EXPECT_NEAR(result.initialPotential, initial, 1.e-12);
        EXPECT_NEAR(result.finalPotential, gravity.potentialEnergy(), 1.e-12);
        EXPECT_NEAR(energy, totalEnergy(worker, result.finalPotential), kKickTolerance);
        EXPECT_LE(result.residual, 1.e-11);
        EXPECT_EQ(result.gravityBytes, 0u);
        EXPECT_EQ(result.gravityPackets, 0u);
        for (size_t p = 0; p < worker.size(); ++p) {
            auto const &a = worker.state(p);
            auto const &b = reference.state(p);
            for (size_t f = 0; f < a.size(); ++f) {
                for (size_t m = 0; m < a[f].size(); ++m) {
                    EXPECT_LE(std::abs(a[f][m] - b[f][m]).max(), 3.e-12);
                }
            }
        }
        time = result.time;
    }
}

TEST(AmrGravity, OwnerBatchesPreserveEveryModeAndGravityDiagnostics) {
    for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkWorker<amr::Hydro3D>(stepping);
        checkWorker<amr::AderHydro3D>(stepping);
    }
}

template <typename Mesh>
void checkFailedKick(Mesh &mesh, TimeStepping stepping) {
    mesh.initialize([](auto) { return stationary(1.); });
    auto const before = mesh.totals();
    typename Mesh::Kick const source{[](size_t p, auto &u, double half) {
        u[0][0] += half;
        if (p == 1) {
            throw std::runtime_error("Failed half kick");
        }
    }, 1.};
    constexpr double dt = 1.e-4;
    EXPECT_THROW(mesh.advance(0., dt, stepping, source), std::runtime_error);
    EXPECT_EQ(mesh.totals(), before);
    EXPECT_EQ(mesh.lastCellUpdates(), 0u);
    EXPECT_EQ(mesh.lastFineSteps(), 0);
    ASSERT_EQ(mesh.advance(0., dt, stepping), dt);
    EXPECT_NEAR(mesh.totals()[0], 0., 1.e-14);
    EXPECT_EQ(mesh.lastFineSteps(), stepping == TimeStepping::subcycle ? 2 : 1);
}

TEST(AmrGravity, InvalidStepInputsLeaveTheAcceptedCountsIntact) {
    using Mesh = amr::Hydro3D;
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto) { return stationary(1.); });
    constexpr double dt = 1.e-4;
    ASSERT_EQ(mesh.advance(0., dt, TimeStepping::subcycle), dt);
    auto const updates = mesh.lastCellUpdates();
    auto const before = mesh.totals();
    Mesh::Kick const source{[](size_t, auto &, double) {
        throw std::logic_error("Invalid acceleration reached the source");
    }, -1.};
    EXPECT_THROW(mesh.advance(dt, 2 * dt, TimeStepping::synchronized, source),
        std::invalid_argument);
    EXPECT_THROW(mesh.advance(dt, std::numeric_limits<double>::infinity()), std::invalid_argument);
    EXPECT_THROW(mesh.advance(dt, dt), std::runtime_error);
    EXPECT_EQ(mesh.totals(), before);
    EXPECT_EQ(mesh.lastFineSteps(), 2);
    EXPECT_EQ(mesh.lastCellUpdates(), updates);
}

template <typename Mesh>
void checkKickOwners(TimeStepping stepping) {
    Mesh mesh(4, 1);
    split(mesh);
    checkFailedKick(mesh, stepping);
    // Exercise the collective failure path with both patches on one owner.
    typename Mesh::Layout const layout{mesh.region(0), mesh.region(1)};
    Mesh worker(4, 1, layout, {0, 0});
    checkFailedKick(worker, stepping);
}

TEST(AmrGravity, FailedKickRestoresStateAndUpdateCounts) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkKickOwners<amr::Hydro3D>(mode);
        checkKickOwners<amr::AderHydro3D>(mode);
    }
}

template <typename Mesh>
void checkRetry(TimeStepping stepping) {
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto) { return stationary(1.); });
    constexpr double dt = 1.e-4;
    typename Mesh::Kick const source{[](size_t p, auto &u, double half) {
        u[0][0] += half;
        if (p == 1 && half > 0.375 * dt) {
            throw typename Mesh::Grid::InvalidMean{};
        }
    }, 1.};
    ASSERT_EQ(mesh.advance(0., dt, stepping, source), dt / 2);
    EXPECT_NEAR(mesh.totals()[0], dt / 4, 1.e-14);
}

TEST(AmrGravity, RetryDiscardsEveryRejectedImpulse) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkRetry<amr::Hydro3D>(mode);
        checkRetry<amr::AderHydro3D>(mode);
    }
}

template <typename Mesh>
void checkMixedGravity(TimeStepping stepping, gravity::Method method = gravity::Method::multigrid) {
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
    constexpr double length = 3, volume = length * length * length;
    std::vector<dark_matter::Particle> bodies{
        {{0.73, 1.9, 0.12}, {}, 0.25}, {{1.8, 0.3, 1.5}, {}, 0.125}};
    amr::PeriodicGravity gravity(mesh, length, 1., bodies, method);
    ASSERT_EQ(gravity.width(), 8);
    double const dt = 1.e-5;
    auto const energy = totalEnergy(mesh, gravity.potentialEnergy(), length, bodies);
    auto const check = [&] {
        EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy(), length, bodies),
            kKickTolerance);
        auto const gas = mesh.totals();
        EXPECT_NEAR(gas[3], 1.5, 1.e-12);
        EXPECT_GT(std::abs(gas[0]), 1.e-9);
        for (int d = 0; d < 3; ++d) {
            double total = volume * gas[d];
            for (auto const &body : bodies) {
                total += body.mass * body.momentum[d];
            }
            EXPECT_NEAR(total, 0., 1.e-11);
        }
    };
    ASSERT_EQ(gravity.advance(0., dt, stepping), dt);
    EXPECT_NE(bodies[0].position[0], 0.73);
    EXPECT_NE(bodies[1].position[0], 1.8);
    check();
    auto const before = bodies;
    ASSERT_TRUE(gravity.adapt(10.));
    ASSERT_EQ(gravity.width(), 4);
    EXPECT_EQ(before, bodies);
    check();
    ASSERT_EQ(gravity.advance(dt, 2 * dt, stepping), dt);
    check();
}

TEST(AmrGravity, FmmFaceWorkAndParticleRemapping) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkFaceWork<amr::Hydro3D>(true, mode, 0, gravity::Method::fmm);
        checkFaceWork<amr::AderHydro3D>(true, mode, 0, gravity::Method::fmm);
        checkMixedGravity<amr::Hydro3D>(mode, gravity::Method::fmm);
        checkMixedGravity<amr::AderHydro3D>(mode, gravity::Method::fmm);
    }
}

#ifdef OCTOII_GRAVITY_FFTW
TEST(AmrGravity, P3mMixedGasExchangeAndRemapping) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkMixedGravity<amr::Hydro3D>(mode, gravity::Method::p3m);
        checkMixedGravity<amr::AderHydro3D>(mode, gravity::Method::p3m);
    }
}

template <typename Mesh>
void checkP3mSeam(TimeStepping stepping) {
    // A uniform gas contributes only a removed zero mode. Its first response
    // to the particles affects their second kick, but cannot change the drift.
    Mesh mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto) { return stationary(1.); });
    constexpr double length = 2., volume = length * length * length, G = .75, dt = 1. / 2048;
    std::array bodies{dark_matter::Particle{{1.99994, .42, .61}, {.25, -.05, .125}, .006},
        dark_matter::Particle{{.055, .5, .586}, {-.125, .015, .02}, .009}};
    auto reference = bodies;
    auto const before = bodies;
    constexpr auto method = gravity::Method::p3m;
    amr::PeriodicGravity mixed(mesh, length, G, bodies, method);
    ASSERT_EQ(mixed.width(), 8);
    dark_matter::Evolution standalone(reference, mixed.width(), length, G, 2, method);
    EXPECT_NEAR(volume * mixed.potentialEnergy(), standalone.potentialEnergy(), kKickTolerance);
    auto const energy = totalEnergy(mesh, mixed.potentialEnergy(), length, bodies);
    cosmology::State state{1., 0.};
    ASSERT_EQ(standalone.advance({}, state, dt), dt);
    ASSERT_EQ(mixed.advance(0., dt, stepping), dt);
    ASSERT_LT(bodies[0].position[0], .001);
    for (size_t i = 0; i < bodies.size(); ++i)
        for (int d = 0; d < 3; ++d)
            EXPECT_NEAR(bodies[i].position[d], reference[i].position[d], 2.e-15);
    auto const gas = mesh.totals();
    for (int d = 0; d < 3; ++d) {
        double delta = volume * gas[d];
        for (size_t i = 0; i < bodies.size(); ++i)
            delta += bodies[i].mass * (bodies[i].momentum[d] - before[i].momentum[d]);
        EXPECT_NEAR(delta, 0., kKickTolerance);
    }
    EXPECT_NEAR(totalEnergy(mesh, mixed.potentialEnergy(), length, bodies), energy, kKickTolerance);

    // Coarsening doubles the softening length and moves the pair into the core.
    // The binding must be accounted for again at unchanged phase coordinates.
    auto const moved = bodies;
    mixed.regrid({{0, amr::Region<3>(4)}});
    ASSERT_EQ(mixed.width(), 4);
    EXPECT_EQ(bodies, moved);
    EXPECT_NEAR(totalEnergy(mesh, mixed.potentialEnergy(), length, bodies), energy, kKickTolerance);
}

TEST(AmrGravity, P3mClosePairAcrossCoarseFinePeriodicSeam) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkP3mSeam<amr::Hydro3D>(mode);
        checkP3mSeam<amr::AderHydro3D>(mode);
    }
}

TEST(AmrGravity, P3mMovingPairSharesBindingChangeBetweenKickCells) {
    // Both particles cross from the same cell into the same neighbor. Obtain
    // the particle-only correction independently by subtracting all mesh
    // binding (gas plus CIC) from the full diagnostic at each endpoint.
    constexpr int n = 8, cells = n * n * n;
    constexpr double dt = 1. / 2048;
    constexpr auto sync = TimeStepping::synchronized;
    amr::Hydro3D mesh(n, 0);
    mesh.initialize([](auto x) { return stationary(1. + .25 * std::sin(2 * pi * x[0])); });
    std::array bodies{dark_matter::Particle{{.99994, .285, .705}, {.25, .125, .0625}, .004},
        dark_matter::Particle{{.99989, .355, .73}, {.3125, -.0625, .125}, .006}};
    auto const old = bodies;
    amr::PeriodicGravity mixed(mesh, 1., .5, bodies, gravity::Method::p3m);
    auto const &box = mesh.region(0).box;
    auto const gather = [&](auto const &x, auto const &phi) {
        double value = 0;
        dark_matter::detail::Cloud(n, 1.).visit(x, [&](int i, int j, int k, double w) {
            value += w * phi(box.flatten({i, j, k}));
        });
        return value;
    };
    auto const correction = [&] {
        auto const phi = [&](size_t i) { return mixed.potential(0, i); };
        long double value = mixed.potentialEnergy();
        for (int i = 0; i < cells; ++i)
            value -= .5L * mesh.state(0)[3][0][i] * phi(i) / cells;
        for (auto const &body : bodies)
            value -= .5L * body.mass * gather(body.position, phi);
        return value;
    };
    auto const initial = correction();
    std::array<double, cells> mid;
    for (int i = 0; i < cells; ++i) mid[i] = .5 * mixed.potential(0, i);
    auto control = firstKick(mesh, mixed, dt);
    auto expected = mesh.state(0)[4][0];
    expected -= control.state(0)[4][0];
    ASSERT_EQ(control.advance(0., dt, sync, {{}, 0., true}), dt);
    ASSERT_EQ(mixed.advance(0., dt, sync), dt);
    expected += control.state(0)[4][0];
    for (int i = 0; i < cells; ++i) mid[i] += .5 * mixed.potential(0, i);
    control.visitMassFluxes([&](amr::Cell l, amr::Cell r, double dl, double dr) {
        double const drop = .5 * (mid[l.index] - mid[r.index]);
        expected[l.index] += dl * drop;
        expected[r.index] += dr * drop;
    });
    double const delta = double(initial - correction());
    ASSERT_GT(std::abs(delta), 1.e-11);
    double left = .5 * delta, right = .5 * delta;
    auto const phi = [&](size_t i) { return mid[i]; };
    for (size_t i = 0; i < bodies.size(); ++i) {
        auto const &a = old[i];
        auto const &b = bodies[i];
        ASSERT_LT(b.position[0], 1. / n);
        double const drop = gather(a.position, phi) - gather(b.position, phi);
        left += .5 * a.mass * drop;
        right += .5 * a.mass * drop;
        for (int d = 0; d < 3; ++d) {
            double const v = (b.position[d] - a.position[d] + (d == 0)) / dt;
            left -= .5 * a.mass * (v * v - a.momentum[d] * a.momentum[d]);
            right -= .5 * a.mass * (b.momentum[d] * b.momentum[d] - v * v);
        }
    }
    expected[box.flatten({n - 1, 2, 5})] += cells * left;
    expected[box.flatten({0, 2, 5})] += cells * right;
    EXPECT_LE(std::abs(mesh.state(0)[4][0] - expected).max(), 1.e-12);
}
#endif

TEST(AmrGravity, DarkMatterExchangesMomentumWithGasAcrossLevelsAndRemeshing) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        checkMixedGravity<amr::Hydro3D>(mode);
        checkMixedGravity<amr::AderHydro3D>(mode);
    }
}

TEST(AmrGravity, JointGasParticleMomentsIncludePhysicalVolumeAndSeamFlux) {
    amr::Hydro3D mesh(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(1. + x[0] * x[2]); });
    constexpr double length = 3, dt = 1. / 2048;
    constexpr auto mode = TimeStepping::subcycle;
    std::array bodies{dark_matter::Particle{{.71, 1.8, .21}, {.25, -.5, 0}, .25},
        dark_matter::Particle{{1.9, .3, 1.5}, {.5, -.25, .75}, .125}};
    amr::PeriodicGravity gravity(mesh, length, 1., bodies);
    auto const both = [&] {
        auto result = kickIntegrals(mesh);
        for (auto const &body : bodies) {
            double const m = body.mass / (length * length * length);
            result.totals[3] += m;
            for (int d = 0; d < 3; ++d) {
                int const j = (d + 1) % 3, k = (d + 2) % 3;
                result.totals[d] += m * body.momentum[d];
                result.first[d] += m / length * body.position[d];
                result.angular[d] += m / length * (body.position[j] * body.momentum[k] -
                    body.position[k] * body.momentum[j]);
            }
        }
        return result;
    };
    auto expected = both();
    auto const energy = totalEnergy(mesh, gravity.potentialEnergy(), length, bodies);
    auto control = firstKick(mesh, gravity, dt);
    auto const kicked = kickIntegrals(control);
    ASSERT_EQ(control.advance(0., dt / length, mode), dt / length);
    auto const drift = kickIntegrals(control);
    for (int d = 0; d < 3; ++d) {
        // Particles stay in the box and coast with the momentum left
        // after subtracting the kicked gas from the total.
        expected.first[d] += drift.first[d] - kicked.first[d] +
            dt / length * (expected.totals[d] - kicked.totals[d]);
        expected.angular[d] += drift.angular[d] - kicked.angular[d];
    }
    ASSERT_EQ(gravity.advance(0., dt, mode), dt);
    expected.check(both());
    EXPECT_NEAR(energy, totalEnergy(mesh, gravity.potentialEnergy(), length, bodies),
        kKickTolerance);
}

TEST(AmrGravity, ParticleOwnershipUsesHalfOpenMixedLevelLeaves) {
    amr::Hydro3D mesh(4, 1);
    split(mesh);
    auto const patch = [&](double x) {
        return amr::distributed::particlePatch(mesh, 3., {x, 1., 2.});
    };
    EXPECT_EQ(patch(0.), 0u);
    EXPECT_EQ(patch(std::nextafter(1.5, 0.)), 0u);
    EXPECT_EQ(patch(1.5), 1u);
    EXPECT_EQ(patch(std::nextafter(1.5, 3.)), 1u);
    EXPECT_EQ(patch(std::nextafter(3., 0.)), 1u);
    EXPECT_THROW(patch(3.), std::invalid_argument);
    EXPECT_THROW(patch(-0.01), std::invalid_argument);
}

TEST(AmrGravity, RegridBindingRetainsTinyParticleMass) {
#ifdef OCTOII_CUDA
    if (astro_cuda::enabled(64)) GTEST_SKIP() << "Host binding paths only";
#endif
    namespace d = amr::distributed;
    using dark_matter::Particle;
    amr::Hydro3D mesh(4, 0);
    // Cell centres avoid any interpolation error. The gas perturbation
    // supplies a finite potential independent of the tiny test masses.
    auto &rho = mesh.state(0)[3][0];
    rho = 1.;
    rho[0] += 1.;
    constexpr double tiny = std::numeric_limits<double>::denorm_min();
    std::array particles{Particle{{.125, .125, .125}, {}, tiny},
        Particle{{.125, .125, .125}, {}, 3 * tiny},
        Particle{{.125, .125, .125}, {}, .015625}};
    amr::PeriodicGravity field(mesh, 1., 64., particles);
    double const phi = field.potential(0, 0);
    ASSERT_TRUE(std::isfinite(phi));
    ASSERT_LT(phi, -4.);
    d::Endpoint endpoint;
    std::move(field).takeEndpoint(endpoint);
    ASSERT_EQ(endpoint.particles.size(), particles.size());

    std::vector<d::Body> owned;
    for (size_t i = 0; i < particles.size(); ++i)
        owned.push_back({i, particles[i]});
    d::ParticleBatch batch(owned, 1., particles);
    d::Result traffic{};
    std::vector<double> const potentials(particles.size(), phi);
    std::vector<double> const forces(3 * particles.size());
    batch.reduce(mesh, forces, potentials, {}, traffic, [](auto, double) {});
    std::vector<double> values;
    std::move(batch).bindings(values);
    ASSERT_EQ(values.size(), particles.size());
    for (size_t i = 0; i < particles.size(); ++i) {
        double const expected = double(.5L * particles[i].mass * phi);
        ASSERT_LT(expected, 0.);
        EXPECT_EQ(endpoint.particles[i], expected);
        EXPECT_EQ(values[i], expected);
    }
}

TEST(AmrGravity, ThreeOwnersRouteParticlesAndReuseStableIds) {
    using amr::distributed::ParticleBatch;
    using dark_matter::Particle;
    using Buffers = amr::distributed::GravityBuffers;
    struct Mesh : amr::Hydro3D {
        Mesh() : amr::Hydro3D(4, 1) {}
        size_t owner(size_t p) const { return p; }
    } mesh;
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {6, 8, 8}}},
        {1, {{6, 0, 0}, {8, 8, 8}}}});
    // IDs 0, 1 and 2 move 1->2, 0->1 and 2->0 (periodic). ID 6 moves 1->0
    // so the console must merge arrivals in a different order than received.
    constexpr double length = 3.;
    std::array const initial{Particle{{2.125, 1., 1.}, {.25, 0, 0}, 1.},
        Particle{{1.375, 1., 1.}, {.25, 0, 0}, 2.}, Particle{{2.875, 1., 1.}, {.25, .5, -.25}, 3.},
        Particle{{1.875, 1., 1.}, {}, 4.}, Particle{{.375, 2., 1.}, {}, 5.},
        Particle{{2.625, 2., 1.}, {}, 6.}, Particle{{1.625, 1., 1.}, {-.25, 0, 0}, 7.}};
    std::array<std::vector<amr::distributed::Body>, 3> local;
    for (size_t i = 0; i < initial.size(); ++i) {
        auto const p = amr::distributed::particlePatch(mesh, length, initial[i].position);
        local[p].push_back({i, initial[i]});
    }
    std::array batch{ParticleBatch(local[0], length, initial), ParticleBatch(local[1], length, {}),
        ParticleBatch(local[2], length, {})};
    std::array<amr::distributed::Result, 3> report{};
    auto expected = initial;
    // Initialize, cross the seams, then drift again in the new owner order.
    for (int step = 0; step < 3; ++step) {
        SCOPED_TRACE(step);
        double const dt = step ? 1. : 0.;
        std::array packets{Buffers(3), Buffers(3), Buffers(3)};
        for (size_t i = 0; i < 3; ++i) {
            std::vector<double> const forces(step ? 3 * batch[i].size() : 0);
            batch[i].route(mesh, i, dt, 0.5 * dt, forces, packets[i], report[i]);
            for (size_t j = 0; j < 3; ++j) {
                bool const moved = step == 1 && ((i == 0 && j == 1) ||
                    (i == 1 && j != 1) || (i == 2 && j == 0));
                EXPECT_EQ(packets[i][j].size(), moved ? amr::distributed::bodySize + 3 : 0);
            }
            for (size_t j = 0; j < i; ++j) {
                packets[i][j].swap(packets[j][i]);
            }
        }
        for (size_t i = 0; i < 3; ++i) {
            batch[i].receive(packets[i]);
            ASSERT_EQ(batch[i].previous().size(), step ? batch[i].size() : 0);
        }
        std::array<size_t, 3> counts{};
        for (size_t id = 0; id < expected.size(); ++id) {
            auto &x = expected[id].position;
            auto const before = x;
            for (int d = 0; d < 3; ++d) {
                x[d] = std::fmod(x[d] + dt * expected[id].momentum[d], length);
            }
            size_t const i = x[0] < 1.5 ? 0 : (x[0] < 2.25 ? 1 : 2);
            size_t const j = counts[i]++;
            ASSERT_LT(j, local[i].size());
            EXPECT_EQ(local[i][j].id, id);
            EXPECT_EQ(local[i][j].particle, expected[id]);
            if (step) {
                EXPECT_EQ(batch[i].previous()[j], before);
            }
        }
        for (size_t i = 0; i < 3; ++i) {
            EXPECT_EQ(local[i].size(), counts[i]);
        }
    }
    EXPECT_EQ(report[0].particleMigrations, 1u);
    EXPECT_EQ(report[1].particleMigrations, 2u);
    EXPECT_EQ(report[2].particleMigrations, 1u);
    EXPECT_EQ(report[0].remoteParticleSteps, 0u);
    EXPECT_EQ(report[1].remoteParticleSteps, 5u);
    EXPECT_EQ(report[2].remoteParticleSteps, 4u);
}

TEST(AmrGravity, PeriodicSlabMatchesEverySerialCellAndReusesStorage) {
    // A one-site run exercises the distributed arithmetic independently
    // of HPX. The multi-locality comparisons also exercise halo and coarse transfers.
#ifdef OCTOII_CUDA
    // Compare the two host reduction orders bit for bit even when CUDA
    // is forced. CudaGravity checks the device reduction against the CPU.
    astro_cuda::ScopedMode const cpu(astro_cuda::Mode::cpu);
#endif
    for (int cycles : {0, 24}) {
        SCOPED_TRACE(cycles);
        for (int n : {2, 4, 8, 16, 32}) {
            SCOPED_TRACE(n);
            constexpr double length = 2.75, constant = 0.75;
            gravity::Solver reference(n, length, {.boundary = gravity::Boundary::periodic,
                .gravitationalConstant = constant, .tolerance = 1.e-11, .symmetricCycles = cycles});
            amr::distributed::PeriodicPoisson solver(n, length, constant, cycles);
            auto source = solver.scalarSource();
            ASSERT_EQ(solver.firstPlane(), 0);
            ASSERT_EQ(solver.planeCount(), n);
            ASSERT_EQ(source.size(), size_t(n) * n * n);
            for (int i = 0; i < n; ++i) {
                EXPECT_EQ(solver.owner(i), 0u);
            }
            for (int pass : {1, 0, 2}) {
                SCOPED_TRACE(pass);
                for (size_t i = 0; i < source.size(); ++i) {
                    source[i] = 1. + 0.125 * pass * std::sin((i + 1.) * 0.1234);
                }
                source.front() += 10 * pass;
                source.back() += 0.5 * pass;
                double const mean = double(std::accumulate(source.begin(), source.end(), 0.L) /
                    source.size());
                auto const expected = reference.solve(source).final;
                amr::distributed::Result traffic;
                EXPECT_EQ(solver.solve(traffic), expected.relativeResidual);
                EXPECT_EQ(solver.background(), mean);
                EXPECT_EQ(traffic.poissonCycles, size_t(expected.cycles));
                EXPECT_EQ(traffic.poissonCells, pass ? source.size() : 0);
                EXPECT_EQ(traffic.poissonBytes, 0u);
                EXPECT_EQ(traffic.poissonPackets, 0u);
                EXPECT_EQ(traffic.gravityBytes, 0u);
                EXPECT_EQ(traffic.gravityPackets, 0u);
                for (int i : {-1, n}) {
                    for (int j = 0; j < n; ++j) {
                        auto const row = reference.potentialRow((i + n) % n, j);
                        ASSERT_TRUE(std::ranges::equal(solver.potentialRow(i, j), row));
                        for (int k = 0; k < n; ++k) {
                            ASSERT_EQ(solver.potential(i, j, k), row[k]);
                        }
                    }
                }
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        for (int k = 0; k < n; ++k) {
                            ASSERT_EQ(solver.potential(i, j, k), reference.potential(i, j, k));
                            ASSERT_EQ(solver.acceleration(i, j, k), reference.acceleration(i, j, k));
                        }
                    }
                }
            }
        }
    }
}

TEST(AmrGravity, PeriodicSlabRejectsInvalidInputAndRecovers) {
    using amr::distributed::PeriodicPoisson;
    EXPECT_THROW(PeriodicPoisson(6, 1., 1.), std::invalid_argument);
    EXPECT_THROW(PeriodicPoisson(4, 0., 1.), std::invalid_argument);
    EXPECT_THROW(PeriodicPoisson(4, 1., 1., -1), std::invalid_argument);
    PeriodicPoisson solver(4, 1., 1.);
    amr::distributed::Result traffic;
    auto rho = solver.scalarSource();
    rho[5] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(solver.solve(traffic), std::invalid_argument);
    std::fill(rho.begin(), rho.end(), 3.);
    EXPECT_EQ(solver.solve(traffic), 0.);
    EXPECT_TRUE(std::ranges::all_of(rho, [](double x) { return x == 0.; }));
}

TEST(AmrGravity, ParticleLimitedBatchesPreserveTheCoupledSolution) {
    for (auto mode : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        amr::Hydro3D reference(4, 1);
        split(reference);
        reference.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
        amr::Hydro3D worker(4, 1, reference.layout(), {0, 0});
        for (size_t p = 0; p < worker.size(); ++p) {
            worker.state(p) = reference.state(p);
        }
        std::array bodies{dark_matter::Particle{{0.99, 0.5, 0.5}, {100., 0., 0.}, 1.e-5}};
        auto remote = bodies;
        // This is a bitwise test of batching on the owner path. Keep the
        // one-step reference on that same field reduction even when CUDA
        // is forced. The resident path is compared independently above.
        amr::distributed::Result referenceTraffic;
        amr::PeriodicGravity gravity(reference, 1., 1., &referenceTraffic, bodies, true);
        auto const energy = totalEnergy(reference, gravity.potentialEnergy(), 1., bodies);
        double time = 0.;
        for (int batch = 0; batch < 2; ++batch) {
            auto const result = amr::distributed::evolveGravity(
                worker, time, 0.1, 2, mode, 1., 1., true, remote);
            ASSERT_EQ(result.cycles, 2);
            EXPECT_EQ(result.initialPotential, gravity.potentialEnergy());
            for (int step = 0; step < 2; ++step) {
                double const dt = gravity.advance(time, 0.1, mode);
                EXPECT_NEAR(dt, 0.0005, 1.e-7);
                time += dt;
            }
            EXPECT_EQ(result.time, time);
            EXPECT_EQ(result.finalPotential, gravity.potentialEnergy());
            EXPECT_EQ(remote, bodies);
            EXPECT_EQ(worker.totals(), reference.totals());
            EXPECT_NEAR(energy, totalEnergy(worker, result.finalPotential, 1., remote),
                kKickTolerance);
        }
        EXPECT_LT(remote[0].position[0], 0.25);
    }
}

TEST(AmrGravity, FastDarkMatterLimitsTheAcceptedGasStep) {
    amr::Hydro3D mesh(2, 0, amr::LayoutMode::patch, 2);
    mesh.initialize([](auto) { return stationary(1.); });
    std::array bodies{dark_matter::Particle{{0.99, 0.5, 0.5}, {100., 0, 0}, 1.e-5}};
    amr::PeriodicGravity gravity(mesh, 1., 1., bodies);
    ASSERT_EQ(gravity.width(), 4);
    double const dt = gravity.advance(0., 0.1, TimeStepping::synchronized);
    EXPECT_NEAR(dt, 0.001, 1.e-15);
    EXPECT_NEAR(bodies[0].position[0], 0.09, 1.e-12);
}

TEST(AmrGravity, RejectsAnExpandingBackground) {
    amr::Hydro3D mesh(4, 0, amr::LayoutMode::patch, 4, {}, {.rate = 1});
    EXPECT_THROW(amr::PeriodicGravity(mesh, 1., 1.), std::invalid_argument);
}

TEST(AmrGravity, CheckpointRestoresFieldAndRejectsDifferentGravity) {
    auto const path = std::filesystem::path(testing::TempDir()) /
        ("octoII_amr_gravity_" + std::to_string(getpid()) + ".chk.h5");
    amr::GravityCheckpoint const config{3., 0.25};
    amr::AderHydro3D mesh(4, 1), restored(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
    amr::PeriodicGravity first(mesh, config.length, config.constant);
    auto const mode = TimeStepping::subcycle;
    auto const energy = totalEnergy(mesh, first.potentialEnergy());
    double const time = first.advance(0., 1.e-4, mode);
    ASSERT_TRUE(first.adapt(10.));
    amr::writeCheckpoint(mesh, path.string(), 1, time, config);
    EXPECT_THROW(amr::readCheckpoint(restored, path.string()), std::runtime_error);
    for (auto const other : {amr::GravityCheckpoint{1., 0.25}, amr::GravityCheckpoint{3., 1.},
             amr::GravityCheckpoint{3., 0.25, nullptr, gravity::Method::fmm}}) {
        EXPECT_THROW(amr::readCheckpoint(restored, path.string(), 1., other), std::runtime_error);
    }
    auto const step = amr::readCheckpoint(restored, path.string(), 1., config);
    ASSERT_EQ(step.time, time);
    amr::PeriodicGravity resumed(restored, config.length, config.constant);
    EXPECT_NEAR(energy, totalEnergy(restored, resumed.potentialEnergy()), kKickTolerance);
    EXPECT_EQ(first.advance(time, 2.e-4, mode), resumed.advance(time, 2.e-4, mode));
    EXPECT_NEAR(energy, totalEnergy(restored, resumed.potentialEnergy()), kKickTolerance);
    ASSERT_EQ(restored.size(), mesh.size());
    for (size_t p = 0; p < mesh.size(); ++p) {
        for (size_t f = 0; f < mesh.state(p).size(); ++f) {
            for (size_t m = 0; m < mesh.state(p)[f].size(); ++m) {
                EXPECT_TRUE((mesh.state(p)[f][m] == restored.state(p)[f][m]).min());
            }
        }
    }
    amr::writeCheckpoint(mesh, path.string(), 2, 2.e-4);
    EXPECT_THROW(amr::readCheckpoint(restored, path.string(), 1., config), std::runtime_error);
    std::filesystem::remove(path);
}

TEST(AmrGravity, MixedCheckpointRestoresBothStatesAndRejectsCorruptOrMissingParticles) {
    auto const path = (std::filesystem::path(testing::TempDir()) /
        ("octoII_amr_dm_" + std::to_string(getpid()) + ".chk.h5")).string();
    amr::Hydro3D mesh(4, 1), restored(4, 1);
    split(mesh);
    mesh.initialize([](auto x) { return stationary(x[0] < 0.5 ? 2. : 1.); });
    std::vector<dark_matter::Particle> bodies{
        {{0.73, 1.9, 0.12}, {0.1, -0.2, 0.}, 0.25}, {{1.8, 0.3, 1.5}, {0., 0., 0.3}, 0.125}};
    std::vector<dark_matter::Particle> incoming{bodies.back()};
    amr::GravityCheckpoint const gas{3., 0.25}, mixed{3., 0.25, &bodies}, load{3., 0.25, &incoming};
    amr::PeriodicGravity first(mesh, mixed.length, mixed.constant, bodies);
    constexpr auto mode = TimeStepping::subcycle;
    double const time = first.advance(0., 1.e-4, mode);
    amr::writeCheckpoint(mesh, path, 1, time, gas);
    EXPECT_THROW(amr::readCheckpoint(restored, path, 1., load), std::runtime_error);
    amr::writeCheckpoint(mesh, path, 1, time, mixed);
    EXPECT_THROW(amr::readCheckpoint(restored, path, 1., gas), std::runtime_error);
    auto const step = amr::readCheckpoint(restored, path, 1., load);
    ASSERT_EQ(step.cycle, 1);
    ASSERT_EQ(step.time, time);
    ASSERT_EQ(incoming, bodies);
    ASSERT_EQ(restored.size(), mesh.size());
    {
        amr::PeriodicGravity resumed(restored, load.length, load.constant, incoming);
        EXPECT_EQ(first.advance(time, 2.e-4, mode), resumed.advance(time, 2.e-4, mode));
        EXPECT_EQ(incoming, bodies);
        EXPECT_EQ(restored.totals(), mesh.totals());
    }

    // An invalid mass must not rewind the gas or replace the caller's particles.
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto bad = bodies;
        bad.back().mass = -1.;
        file.openDataSet("particles").write(bad.data(), H5::PredType::NATIVE_DOUBLE);
    }
    EXPECT_THROW(amr::readCheckpoint(restored, path, 1., load), std::invalid_argument);
    EXPECT_EQ(incoming, bodies);
    EXPECT_EQ(restored.totals(), mesh.totals());
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        int const downgraded = 6;
        file.openAttribute("octoII_amr_version").write(H5::PredType::NATIVE_INT, &downgraded);
    }
    EXPECT_THROW(amr::readCheckpoint(restored, path, 1., gas), std::runtime_error);
    std::filesystem::remove(path);
}

#ifdef OCTOII_GRAVITY_FFTW
TEST(AmrGravity, FiniteCellForceWhenPeriodicGridForcesOverflow) {
    // Projecting this period-three pattern from six to eight cells gives
    // [4.75, 1.75, .75, 1.75] twice. Its nonconstant part is a single
    // cosine plus a Nyquist term (zero centered gradient). At x=1,3 the
    // grid force magnitude 4G/pi overflows, but every cell average fits.
    amr::Hydro3D mesh(6, 0, amr::LayoutMode::patch, 6);
    auto const &box = mesh.region(0).box;
    auto &rho = mesh.state(0)[3][0];
    constexpr double density[]{4.75, .25, 1.75};
    constexpr double factor[]{-.25, -.5, .75};
    forEach(box, [&](auto x) { rho[box.flatten(x)] = density[x[0] % 3]; });
    for (double const constant : {1., 1.6e308}) {
        std::feclearexcept(FE_INVALID | FE_OVERFLOW);
        amr::PeriodicGravity field(mesh, 1., constant, {}, gravity::Method::fft);
        ASSERT_EQ(field.width(), 8);
        EXPECT_EQ(std::fetestexcept(FE_INVALID | FE_OVERFLOW), 0);
        forEach(box, [&](auto x) {
            auto const g = field.acceleration(0, box.flatten(x));
            EXPECT_NEAR(g[0] / constant, 4 / pi * factor[x[0] % 3], 1.e-13);
            EXPECT_NEAR(g[1] / constant, 0., 1.e-13);
            EXPECT_NEAR(g[2] / constant, 0., 1.e-13);
        });
    }
}
#endif

}    // namespace
