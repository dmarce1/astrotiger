#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "linear_gr_svt.hpp"

namespace {

using namespace linear_gr::svt;
using Matter = linear_gr::poisson::detail::Matter;
constexpr double pi = std::numbers::pi;
constexpr double k = 2 * pi;

// Use physical grid samples, independent of the internal Fourier basis.
template <int D>
struct Samples {
    using Field = std::array<State, 1>;
    using Gradient = std::array<Derivatives<D>, 1>;
    std::vector<Field> cells;
    std::vector<Gradient> du;
    Solver<D, 1> solver;

    explicit Samples(int n)
      : cells(D == 1 ? n : D == 2 ? n * n : n * n * n), du(cells.size()), solver(n, 1.) {}

    void solve(auto matter) {
        solver.solve(matter, [&](auto c, int) -> auto & { return cells[c][0].geometry; },
            [&](auto c, int) -> auto & { return du[c][0]; });
    }
};

TEST(LinearGrSvt, UniformExtremeOffDiagonalStressDoesNotRadiate) {
    Samples<1> s(4);
    // Exercise the source interface directly. Both mixed components are
    // finite and constant, so subtracting their mean must leave exact zero.
    for (double sign : {1., -1.}) {
        s.solve([&](int, int) {
            return Matter{0x1p1023, {0., 0x1p1023, sign * 0x1p1023}, {0., 1., sign}};
        });
        s.solver.advance(0.01, 1., s.cells, s.du);
        for (auto const &cell : s.cells) {
            EXPECT_EQ(cell[0].geometry.dt, Spatial{});
        }
    }
}

TEST(LinearGrSvt, RecoveredValenciaStressCanExceedHalfRange) {
    // A weak plus wave swaps the two transverse metric coefficients.
    // The repeated hot state has equal physical momentum along y and z.
    // Shrink the box with the energy scale to keep the shift perturbative.
    constexpr double length = 2.2e-153, amplitude = 1.e-4;
    constexpr double energy = (1 - 1.5e-9) * std::numeric_limits<double>::max();
    constexpr double momentum = (1 - 2.e-10) * energy;
    Dg<1, 1> grid(4, {}, length);
    grid.initialize([](auto const &x) {
        State u{};
        double const h = x[0] < length / 2 ? amplitude : -amplitude;
        u.geometry.h[3] = h;
        u.geometry.h[5] = -h;
        double const volume = std::sqrt(1 - h * h);
        double const mass = 1.e-7 * energy;
        u.fluid = {0., volume * momentum * std::sqrt((1 + h) / 2),
            volume * momentum * std::sqrt((1 - h) / 2), volume * mass, volume * (energy - mass)};
        return u;
    });
    std::array<Matter, 4> source{};
    int c = 0;
    grid.forEachNode([&](auto const &, State const &u, double, auto const &) {
        valencia::Point const gas(Metric{}(u.geometry), u.fluid, 5. / 3);
        auto const &v = gas.primitive.velocity;
        double const a = gas.momentum[1] * v[2], b = gas.momentum[2] * v[1];
        EXPECT_TRUE(std::isfinite(a) && std::isfinite(b));
        EXPECT_GT(a, std::numeric_limits<double>::max() - b);
        EXPECT_GT(gas.primitive.pressure, 0.);
        double const h = u.geometry.h[3];
        EXPECT_LT((1 + h) * v[1] * v[1] + (1 - h) * v[2] * v[2], 1.);
        EXPECT_LT(std::abs(u.geometry.shift[1]), 0.1);
        source[c++] = {gas.energy, gas.momentum, v};
    });
    // Isolate one tensor stage from the gas flux update. The symmetric
    // yz component is identical in all cells, hence no cross acceleration.
    Samples<1> s(4);
    s.solve([&](int i, int) { return source[i]; });
    s.solver.advance(0.01, 1., s.cells, s.du);
    for (auto const &cell : s.cells) {
        EXPECT_EQ(cell[0].geometry.dt[4], 0.);
    }
}

TEST(LinearGrSvt, ExtremeLongitudinalMomentum) {
    // J_x = 0.75 U cos(4 pi x) gives d_t Psi = -0.75 U sin(4 pi x).
    // Its unnormalized Fourier coefficient would be 3 U.
    constexpr double unit = 0x1p1023;
    Samples<1> s(8);
    s.solve([](int i, int) {
        double const x = i % 2 ? 0. : (i % 4 ? -1. : 1.);
        return Matter{1.5 * unit, {0.75 * unit * x, 0, 0}, {0.45 * x, 0, 0}};
    });
    for (int i = 0; i < 8; ++i) {
        double const y = i % 2 ? (i % 4 == 1 ? -0.75 : 0.75) : 0.;
        EXPECT_NEAR(s.du[i][0].psiTime / unit, y, 1.e-14);
    }
}

TEST(LinearGrSvt, ExtremeTransverseDrive) {
    // Only +/- k survive the zero and Nyquist cuts. At x=0 the
    // reconstructed TT acceleration is 16 pi * (S_yy / 2) * (2 / 4).
    constexpr double unit = 0x1p1023, dt = 1. / 128;
    std::array<std::array<State, 1>, 4> cells{};
    std::array<std::array<Derivatives<1>, 1>, 4> du{};
    Solver<1, 1> solver(4, 0.125);
    solver.solve([](int i, int) {
        return Matter{1.5 * unit, {0, i == 0 ? 1.25 * unit : 0., 0}, {0, i == 0 ? 0.75 : 0., 0}};
    }, [&](int i, int) -> auto & { return cells[i][0].geometry; },
        [&](int i, int) -> auto & { return du[i][0]; });
    solver.advance(dt, 1., cells, du);
    auto const &g = cells[0][0].geometry;
    EXPECT_NEAR(g.dt[3] / unit, dt * 4 * pi * 1.25 * 0.75, 1.e-15);
    EXPECT_EQ(g.dt[5], -g.dt[3]);
    EXPECT_NEAR(g.shift[1] / unit, -8 * pi * 1.25 / (64 * k * k), 1.e-16);
}

TEST(LinearGrSvt, ScalarLimitAndTransverseShift) {
    constexpr int n = 15;
    Samples<1> s(n);
    constexpr double a = 1.e-4;
    s.solve([](int c, int) {
        double const e = a * std::cos(k * c / n);
        return Matter{0.001 + e, {2 * e, e, -3 * e}, {}};
    });
    for (int c = 0; c < n; ++c) {
        double const psi = -4 * pi * a * std::cos(k * c / n) / (k * k);
        double const dx = 4 * pi * a * std::sin(k * c / n) / k;
        auto const &g = s.cells[c][0].geometry;
        auto const &d = s.du[c][0];
        EXPECT_NEAR(g.psi, psi, 1.e-17);
        EXPECT_NEAR(g.phi, psi, 1.e-17);
        EXPECT_NEAR(d.psiTime, -2 * dx, 1.e-17);
        EXPECT_NEAR(g.shift[0], 0., 1.e-17);
        EXPECT_NEAR(g.shift[1], 4 * psi, 1.e-17);
        EXPECT_NEAR(g.shift[2], -12 * psi, 1.e-17);
        EXPECT_NEAR(d.shift[0][1], 4 * dx, 1.e-17);
    }
}

TEST(LinearGrSvt, ShiftAndWaveEnterValenciaSlice) {
    Geometry u;
    u.shift[1] = 0.03;
    u.dt[3] = 0.04;
    u.dt[5] = -0.04;
    Derivatives<1> du;
    du.shift[0][1] = 0.07;
    auto const g = slice(u, du);
    double const alpha = std::sqrt(1 + 0.03 * 0.03);
    EXPECT_NEAR(std::exp(g[fo_ccz4::logAlpha]), alpha, 1.e-15);
    EXPECT_DOUBLE_EQ(g[fo_ccz4::beta + 1], 0.03);
    EXPECT_NEAR(g[fo_ccz4::A], 0.03 * 0.07 / (alpha * alpha), 1.e-15);
    EXPECT_NEAR(g[fo_ccz4::at(0, 1)], 0.035 / alpha, 1.e-15);
    EXPECT_NEAR(g[fo_ccz4::at(1, 1)], -0.02 / alpha, 1.e-15);
    EXPECT_NEAR(g[fo_ccz4::at(2, 2)], 0.02 / alpha, 1.e-15);
    EXPECT_NEAR(g[fo_ccz4::K], 0., 1.e-15);
    u.h[1] = 1.2;
    EXPECT_THROW(Metric::validate(u), std::domain_error);
    u.h = {};
    u.dt[4] = std::numeric_limits<double>::infinity();
    EXPECT_THROW(Metric::validate(u), std::domain_error);
}

// A steady transverse beam has Syy = 4 Szz = 2 Syz. The forced oscillator
// solution is 16 pi S^TT (1-cos(kt))/k^2 for zero initial wave data.
TEST(LinearGrSvt, StressDrivesBothPolarizations) {
    constexpr int n = 11;
    Samples<1> s(n);
    constexpr double a = 0.001;
    s.solve([](int c, int) {
        double const e = a * (2 + std::cos(k * c / n));
        return Matter{e, {0., 0.4 * e, 0.2 * e}, {0., 0.4, 0.2}};
    });
    constexpr int steps = 200;
    for (int step = 0; step < steps; ++step) {
        for (double f : {1., 0.25, 2. / 3}) {
            s.solver.advance(0.25 / steps, f, s.cells, s.du);
        }
    }
    for (int c = 0; c < n; ++c) {
        auto const &u = s.cells[c][0].geometry;
        double const response = 16 * pi * a * std::cos(k * c / n) / (k * k);
        EXPECT_NEAR(u.h[0], 0., 1.e-16);
        EXPECT_NEAR(u.h[3], 0.06 * response, 1.e-12);
        EXPECT_NEAR(u.h[4], 0.08 * response, 1.e-12);
        EXPECT_NEAR(u.h[5], -0.06 * response, 1.e-12);
        EXPECT_NEAR(u.dt[4], k * 0.08 * response, 3.e-11);
    }
}

double freeWave(int steps) {
    constexpr double a = 1.e-4, time = 0.125;
    Dg<1, 1> grid(16);
    grid.initialize([](auto const &x) {
        State u{};
        u.geometry.h[4] = a * std::cos(k * x[0]);
        u.geometry.dt[4] = k * a * std::sin(k * x[0]);
        return u;
    });
    for (int i = 0; i < steps; ++i) {
        grid.step(time / steps);
    }
    double error = 0.;
    grid.forEachNode([&](auto const &x, State const &u, double, auto const &d) {
        double const phase = k * (x[0] - time);
        EXPECT_EQ(u.fluid, valencia::Conserved{});
        EXPECT_EQ(u.geometry.psi, 0.);
        EXPECT_NEAR(d.h[0][4], -u.geometry.dt[4], 1.e-16);
        error = std::max(error, std::abs(u.geometry.h[4] - a * std::cos(phase)));
    });
    grid.initialize([](auto const &) { return State{}; });
    grid.forEachNode([](auto const &, State const &u, double, auto const &) {
        EXPECT_EQ(u.geometry.h, Spatial{});
        EXPECT_EQ(u.geometry.dt, Spatial{});
    });
    return error;
}

TEST(LinearGrSvt, VacuumWaveTravelsAtLightSpeedAndConvergesInTime) {
    double const coarse = freeWave(8);
    double const fine = freeWave(16);
    EXPECT_LT(fine, coarse / 7.);
    EXPECT_LT(fine, 5.e-10);
}

TEST(LinearGrSvt, ObliqueProjectionUsesAllThreeAxes) {
    constexpr int n = 7;
    Samples<3> s(n);
    auto mode = [](int c) {
        return std::cos(k * (c / (n * n) - 2 * (c / n % n) + c % n) / n);
    };
    for (int c = 0; c < n * n * n; ++c) {
        // Arbitrary symmetric data including trace and longitudinal parts.
        s.cells[c][0].geometry.h[1] = 0.001 * mode(c);
    }
    s.solver.initialize(s.cells, s.du);
    s.solve([&](int c, int) {
        double const e = 0.001 * mode(c);
        return Matter{0.01 + e, {e, 0., 0.}, {}};
    });
    for (int c = 0; c < n * n * n; ++c) {
        auto const &u = s.cells[c][0].geometry;
        auto const &g = s.du[c][0];
        auto const &h = u.h;
        double const b = -16 * pi * 0.001 * mode(c) / (6 * k * k);
        EXPECT_NEAR(u.shift[0], b * 5 / 6, 1.e-16);
        EXPECT_NEAR(u.shift[1], b / 3, 1.e-16);
        EXPECT_NEAR(u.shift[2], -b / 6, 1.e-16);
        EXPECT_NEAR(g.shift[0][0] + g.shift[1][1] + g.shift[2][2], 0., 1.e-16);
        EXPECT_NEAR(h[0] + h[3] + h[5], 0., 1.e-16);
        EXPECT_NEAR(h[0] - 2 * h[1] + h[2], 0., 1.e-16);
        EXPECT_NEAR(h[1] - 2 * h[3] + h[4], 0., 1.e-16);
        EXPECT_NEAR(h[2] - 2 * h[4] + h[5], 0., 1.e-16);
        EXPECT_NEAR(h[1], 0.001 * mode(c) * 5 / 18, 1.e-16);
    }
}

TEST(LinearGrSvt, HomogeneousAndNyquistModesDoNotRadiate) {
    Samples<2> s(6);
    for (int c = 0; c < 36; ++c) {
        s.cells[c][0].geometry.h[0] = (c % 2 ? 0.03 : 0.01);
    }
    s.solver.initialize(s.cells, s.du);
    s.solve([](int c, int) {
        double const a = c % 2 ? 0.1 : 0.2;
        return Matter{a, {a * 0.2, 0., 0.}, {0.2, 0., 0.}};
    });
    s.solver.advance(0.01, 1., s.cells, s.du);
    for (auto const &cell : s.cells) {
        auto const &u = cell[0].geometry;
        EXPECT_NEAR(u.shift[0], 0., 1.e-16);
        EXPECT_NEAR(u.h[0], 0., 1.e-16);
        EXPECT_NEAR(u.dt[0], 0., 1.e-16);
    }
}

template <int D, int N>
void coupled(int cells) {
    Dg<D, N> grid(cells);
    grid.initialize([](auto const &x) {
        double const c = std::cos(k * x[0]);
        valencia::Primitive const v{0.001 + 0.0001 * c, {0., 0.04 * c, 0.02 * c}, 1.e-5};
        return State{{}, valencia::fromPrimitive(fo_ccz4::minkowski(), v, 5. / 3)};
    });
    auto mass = [&] {
        double total = 0.;
        grid.forEachNode([&](auto const &, State const &u, double w, auto const &) {
            total += w * u.fluid[valencia::mass];
        });
        return total;
    };
    double const before = mass();
    for (int i = 0; i < 3; ++i) {
        grid.step(grid.stableStep());
    }
    double shift = 0., wave = 0., flow = 0.;
    grid.forEachNode([&](auto const &x, State const &u, double w, auto const &) {
        shift += w * u.geometry.shift[1] * std::cos(k * x[0]);
        wave += w * u.geometry.h[4] * std::cos(2 * k * x[0]);
        flow += w * u.fluid[0] * std::sin(k * x[0]);
    });
    EXPECT_NEAR(mass() / before, 1., 2.e-12);
    EXPECT_LT(shift, 0.);
    EXPECT_GT(wave, 0.);
    EXPECT_LT(flow, 0.);
}

TEST(LinearGrSvt, CoupledInfallAndConservation) {
    coupled<1, 4>(8);
    coupled<2, 3>(6);
    coupled<3, 2>(6);
}

} // namespace
