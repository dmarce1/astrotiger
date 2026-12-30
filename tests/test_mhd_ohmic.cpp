#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <gtest/gtest.h>
#include <unistd.h>

#include "amr_io.hpp"
#include "amr_mhd.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace {
constexpr double k = 2 * std::numbers::pi;
constexpr double amplitude = 0.3;
constexpr auto patch = amr::LayoutMode::patch;
using Planar = amr::MHD<2, 3>;

template <int D>
void wave(amr::MHD<D, 3> &grid) {
    grid.initialize(
        [](auto const &x) {
            if constexpr (D == 2)
                return mhd::alfvenWave(x);
            else
                return mhd::alfvenWave3D(x);
        },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<D>);
}

template <int D, int N>
auto mean(amr::MHD<D, N> const &grid, size_t p, size_t q) {
    MHDState<double, D> u;
    for (int f = 0; f < u.fieldCount(); ++f)
        u[f] = grid.state(p)[f][0][q];
    EXPECT_TRUE(u.sanityCheck());
    return u;
}

// By and Bz form a force-free helix. The former is a CT curl and the
// latter a total-degree DG variable. Both decay with exactly the same rate.
template <int N>
double decay(int n) {
    constexpr double eta = 0.01, end = 0.02;
    using State = MHDState<double, 2>;
    amr::MHD<2, N> grid(n, 0, patch, 2, eta);
    grid.initialize(
        [](auto const &x) {
            double const a = k * x[0];
            return State::fromPrimitive(
                1, {}, 1, {0, amplitude * std::sin(a), amplitude * std::cos(a)});
        },
        [](auto const &x) { return std::array{amplitude * std::cos(k * x[0]) / k}; }, {});
    double const energy = grid.totals()[4];
    double time = 0;
    while (time < end)
        time += grid.advance(time, end);
    double const angle = k / (2 * n);
    double const b = amplitude * std::exp(-eta * k * k * end) * (std::sin(angle) / angle);
    // Pressure recovered from the conserved mean includes the unresolved
    // magnetic variance. Using the sinc-corrected B removes this bias.
    double const pressure =
        1 + 0.5 * (State::adiabaticIndex() - 1) * (amplitude * amplitude - b * b);
    double error = 0, thermal = 0;
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &box = grid.region(p).box;
        forEach(box, [&](auto const &x) {
            auto const u = mean(grid, p, box.flatten(x));
            double const a = k * (x[0] + 0.5) / n;
            error += std::abs(u[6] - b * std::sin(a)) + std::abs(u[7] - b * std::cos(a));
            thermal += std::abs(u.getPressure() - pressure);
        });
    }
    EXPECT_NEAR(grid.totals()[4], energy, 1.e-12);
    EXPECT_LT(grid.maxMagneticDivergence(), 2.e-12);
    EXPECT_LT(grid.maxNormalJump(), 2.e-12);
    EXPECT_LT(thermal / (n * n), 2.e-4);
    return error / (n * n);
}

TEST(Ohmic, ForceFreeDecayHeatsGas) {
    double const coarse = decay<3>(8);
    double const fine = decay<3>(16);
    EXPECT_LT(fine, 0.4 * coarse);
    EXPECT_LT(fine, 1.e-4);
    EXPECT_LT(decay<2>(16), 1.e-3);
}

TEST(Ohmic, NonuniformPoyntingFlux) {
    // At t = 0 only the resistive flux contributes to dE/dt. For
    // Bz = a cos(kx), dE/dt = -eta a^2 k^2 cos(2kx).
    constexpr int n = 32;
    constexpr double eta = 0.01;
    Planar grid(n, 0, patch, 2, eta);
    grid.initialize(
        [](auto const &x) {
            double const b = amplitude * std::cos(k * x[0]);
            return Planar::State::fromPrimitive(1, {}, 1 - 0.5 * b * b, {0, 0, b});
        },
        [](auto const &) { return std::array{0.}; }, {});
    ASSERT_EQ(grid.size(), 1u);
    auto const before = grid.state(0)[4][0];
    double const dt = grid.advance(0, 1.e-6);
    double const average = std::sin(k / n) / (k / n);
    auto const &box = grid.region(0).box;
    double error = 0;
    forEach(box, [&](auto const &x) {
        double const a = k * (x[0] + 0.5) / n;
        auto const q = box.flatten(x);
        double const change = (grid.state(0)[4][0][q] - before[q]) / dt;
        error += std::abs(change + eta * amplitude * amplitude * k * k * average * std::cos(2 * a));
    });
    EXPECT_LT(error / (n * n), 1.e-3);
}

TEST(Ohmic, InputsAndIdealLimit) {
    for (double eta : {-1., std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::quiet_NaN()}) {
        EXPECT_THROW(Planar(4, 0, patch, 2, eta), std::invalid_argument);
    }
    auto const saved = globalOptions.hydro.mhdCleaning;
    globalOptions.hydro.mhdCleaning = MhdCleaning::glm;
    EXPECT_THROW(Planar(4, 0, patch, 2, 0.1), std::invalid_argument);
    globalOptions.hydro.mhdCleaning = saved;
    Planar a(4, 0, patch, 2), b(4, 0, patch, 2, 0), c(4, 0, patch, 2, 0.01);
    wave(a);
    wave(b);
    wave(c);
    auto const dt = a.advance(0, 1);
    EXPECT_EQ(dt, b.advance(0, 1));
    EXPECT_LT(c.advance(0, 1), dt);
    EXPECT_EQ(a.potential(0), b.potential(0));
    for (size_t f = 0; f < a.state(0).size(); ++f)
        for (size_t m = 0; m < a.state(0)[f].size(); ++m)
            EXPECT_TRUE((a.state(0)[f][m] == b.state(0)[f][m]).min());
}

template <int D>
double dampedWave(int n, bool subcycle) {
    constexpr double eta = 0.005, end = 0.01;
    using Grid = amr::MHD<D, 3>;
    Grid grid(n, subcycle, patch, 2, eta);
    wave(grid);
    auto const totals = grid.totals();
    if (subcycle) {
        amr::PointD<D> hi{};
        hi.fill(n / 2);
        amr::Region<D> const root(n), corner({}, hi);
        typename Grid::Layout layout;
        for (auto const &box : amr::subtract(root, corner))
            layout.push_back({0, box});
        layout.push_back({1, amr::refine(corner)});
        EXPECT_TRUE(grid.regrid(layout));
        EXPECT_GT(grid.coarseFineFaces(), 0u);
    }
    double time = 0;
    while (time < end) {
        typename Grid::CTChecks checks;
        auto const dt = grid.advance(time, end, amr::TimeStepping::subcycle, subcycle ? &checks : nullptr);
        time += dt;
        if (subcycle) {
            EXPECT_EQ(checks.stages.count, 8u);
            EXPECT_EQ(checks.intermediate.count, 1u);
            EXPECT_EQ(checks.closing.count, 1u);
            for (auto const &m : {checks.stages, checks.intermediate, checks.closing}) {
                EXPECT_LT(m.divergence, 2.e-12);
                EXPECT_LT(m.jump, 2.e-12);
                EXPECT_LT(m.coarseFineJump, 2.e-12);
            }
        }
    }
    double error = 0;
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &[level, box] = grid.region(p);
        double const h = 1. / (n << level);
        mhd::AlfvenCellReference<D> const reference(h, time, eta);
        forEach(box, [&](auto const &point) {
            std::array<double, D> x;
            for (int i = 0; i < D; ++i)
                x[i] = (point[i] + 0.5) * h;
            error += std::pow(h, D) * reference(mean(grid, p, box.flatten(point)), x).wave;
        });
    }
    if (subcycle)
        EXPECT_TRUE(grid.regrid({{0, amr::Region<D>(n)}}));
    auto const final = grid.totals();
    for (size_t i = 0; i < totals.size(); ++i)
        EXPECT_NEAR(final[i], totals[i], 2.e-12);
    EXPECT_LT(grid.maxMagneticDivergence(), 2.e-12);
    EXPECT_LT(grid.maxNormalJump(), 2.e-12);
    return error;
}

TEST(Ohmic, WaveConvergesAndFineSubstepsRemainSolenoidal) {
    for (bool local : {false, true}) {
        double const a = dampedWave<2>(8, local);
        double const b = dampedWave<2>(16, local);
        EXPECT_LT(b, 0.45 * a);
        double const c = dampedWave<3>(4, local);
        double const d = dampedWave<3>(8, local);
        EXPECT_LT(d, 0.45 * c);
    }
}

TEST(Ohmic, TwoLevelsUseFinestParabolicBound) {
    constexpr double eta = 0.8;
    Planar grid(4, 2, patch, 2, eta);
    wave(grid);
    auto const initial = grid.totals();
    Planar::Layout layout;
    amr::Region<2> outer(4);
    for (int l = 0; l < 2; ++l) {
        int const a = (2 << l) - 1;
        amr::Region<2> const inner({a, a}, {a + 2, a + 2});
        for (auto const &box : amr::subtract(outer, inner))
            layout.push_back({l, box});
        outer = amr::refine(inner);
    }
    layout.push_back({2, outer});
    ASSERT_TRUE(grid.regrid(layout));
    double time = 0;
    constexpr double h = 1. / 16;
    for (int step = 0; step < 4; ++step) {
        Planar::CTChecks checks;
        double const dt = grid.advance(time, 1, amr::TimeStepping::subcycle, &checks);
        ASSERT_GT(dt, 0);
        EXPECT_EQ(grid.lastFineSteps(), 4);
        EXPECT_LE(dt / grid.lastFineSteps(), h * h / (4 * 2 * 81 * eta));
        EXPECT_EQ(checks.stages.count, 18u);
        EXPECT_EQ(checks.intermediate.count, 3u);
        EXPECT_EQ(checks.closing.count, 3u);
        for (auto const &m : {checks.stages, checks.intermediate, checks.closing}) {
            EXPECT_LT(m.divergence, 2.e-12);
            EXPECT_LT(m.jump, 2.e-12);
            EXPECT_LT(m.coarseFineJump, 2.e-12);
        }
        time += dt;
    }
    EXPECT_NEAR(grid.totals()[4], initial[4], 2.e-12);
}

TEST(Ohmic, RestartRequiresSameDiffusivity) {
    auto const path = std::filesystem::path(testing::TempDir()) /
        ("octoII_ohmic_" + std::to_string(getpid()) + ".chk.h5");
    Planar source(4, 0, patch, 2, 0.01), same(4, 0, patch, 2, 0.01),
        other(4, 0, patch, 2, 0.02), ideal(4, 0, patch, 2);
    wave(source);
    double const t = source.advance(0, 0.1);
    amr::writeCheckpoint(source, path.string(), 1, t);
    EXPECT_THROW(amr::readCheckpoint(other, path.string()), std::runtime_error);
    EXPECT_THROW(amr::readCheckpoint(ideal, path.string()), std::runtime_error);
    amr::readCheckpoint(same, path.string());
    EXPECT_EQ(source.advance(t, 0.1), same.advance(t, 0.1));
    EXPECT_EQ(source.potential(0), same.potential(0));
    EXPECT_EQ(source.totals(), same.totals());
    wave(ideal);
    amr::writeCheckpoint(ideal, path.string(), 0, 0);
    EXPECT_THROW(amr::readCheckpoint(same, path.string()), std::runtime_error);
    EXPECT_NO_THROW(amr::readCheckpoint(ideal, path.string()));
    std::error_code ec;
    EXPECT_TRUE(std::filesystem::remove(path, ec));
}
}    // namespace
