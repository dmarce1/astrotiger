#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "linear_gr_poisson_dg.hpp"

namespace {

using namespace linear_gr::poisson;
constexpr double pi = std::numbers::pi;

TEST(LinearGrPoisson, CompactStateAndMetric) {
    EXPECT_EQ(sizeof(State), 7 * sizeof(double));
    Derivatives<2> const du{{0.01, -0.04}, {0.02, 0.03}, -0.05};
    auto const g = slice({-0.02, 0.03}, du);
    EXPECT_NEAR(std::exp(g[fo_ccz4::logAlpha]), std::sqrt(0.96), 1.e-15);
    EXPECT_NEAR(std::exp(-2 * g[fo_ccz4::logPhi]), 0.94, 1.e-15);
    EXPECT_DOUBLE_EQ(g[fo_ccz4::A], 0.01 / 0.96);
    EXPECT_DOUBLE_EQ(g[fo_ccz4::P + 1], 0.03 / 0.94);
    EXPECT_NEAR(g[fo_ccz4::K], -0.15 / (std::sqrt(0.96) * 0.94), 1.e-15);
    EXPECT_EQ(g[fo_ccz4::A + 2], 0.);
    EXPECT_EQ(g[fo_ccz4::beta], 0.);
    EXPECT_THROW(Metric{}({-0.5, 0}), std::domain_error);
    EXPECT_THROW(Metric{}({0, 0.5}), std::domain_error);
    EXPECT_THROW(Metric{}({0, std::numeric_limits<double>::quiet_NaN()}), std::domain_error);
}

template <int N>
void checkEnergySolve(int cells) {
    Solver<1, N> solver(cells, 2.75);
    std::vector<Potentials> full(cells * N), trial(cells * N);
    std::vector<Derivatives<1>> gradients(cells * N);
    for (double background : {0., 0.01, 0x1p40}) {
        SCOPED_TRACE(::testing::Message() << N << " nodes, " << cells << " cells, " << background);
        auto matter = [&](int i, int p) {
            double const e = background == 0 ? 0. : background + ((5 * i + 3 * p) % 7) * 0x1p-10;
            return detail::Matter{e, {0.2, -0.1, 0.4}, {0.1, 0.2, -0.1}};
        };
        solver.solve(matter, [&](int i, int p) -> auto & { return full[i * N + p]; },
            [&](int i, int p) -> auto & { return gradients[i * N + p]; });

        int reads = 0, derivativeCalls = 0;
        std::fill(trial.begin(), trial.end(), Potentials{42., std::numeric_limits<double>::quiet_NaN()});
        auto source = [&](int i, int p) {
            ++reads;
            return matter(i, p);
        };
        auto derivative = [&](int i, int p) -> auto & {
            ++derivativeCalls;
            return gradients[i * N + p];
        };
        solver.template solve<true>(source,
            [&](int i, int p) -> auto & { return trial[i * N + p]; }, derivative);
        EXPECT_EQ(reads, cells * N);
        EXPECT_EQ(derivativeCalls, 0);
        for (int i = 0; i < cells * N; ++i) {
            EXPECT_EQ(trial[i].phi, 42.);
            EXPECT_EQ(std::bit_cast<std::uint64_t>(trial[i].psi),
                std::bit_cast<std::uint64_t>(full[i].psi)) << i;
        }
    }
}

TEST(LinearGrPoisson, ExtremePlaneSources) {
    // Uniform flows can overflow 2 S_x v^x or E + S_y v^y before removal
    // of the homogeneous mode. Reversing S_x also stresses the mean.
    constexpr double unit = 0x1p1023, s = 343. / 256, length = 0.125;
    std::array<Potentials, 4> f;
    std::array<Derivatives<1>, 4> g;
    Solver<1, 1> solver(4, length);
    for (int mode : {0, 1, 2}) {
        solver.solve([&](int i, int) {
            double const sign = mode == 2 && (i == 1 || i == 2) ? -1. : 1.;
            detail::Matter m{1.5 * unit, {}, {}};
            m.velocity[mode % 2] = sign * 0.875;
            m.momentum[mode % 2] = sign * s * unit;
            return m;
        }, [&](int i, int) -> auto & { return f[i]; }, [&](int i, int) -> auto & { return g[i]; });
        for (int i = 0; i < 4; ++i) {
            EXPECT_EQ(f[i].phi, 0.);
            EXPECT_EQ(f[i].psi, 0.);
            EXPECT_EQ(g[i].phi[0], 0.);
            EXPECT_EQ(g[i].psi[0], 0.);
            double const rate = mode == 2 ? (i < 2 ? -0.5 : 0.5) * pi * length * s : 0.;
            EXPECT_NEAR(g[i].psiTime / unit, rate, 1.e-15);
        }
    }
}

TEST(LinearGrPoisson, ExtremeDensityContrast) {
    Solver<1, 1> solver(4, 0.125);
    std::array<Potentials, 4> f, trial;
    std::array<Derivatives<1>, 4> g;
    auto matter = [](int i, int) {
        return detail::Matter{(i == 0 ? 0.25 : 1.5) * 0x1p1023, {}, {}};
    };
    auto derivative = [&](int i, int) -> auto & { return g[i]; };
    solver.solve(matter, [&](int i, int) -> auto & { return f[i]; }, derivative);
    solver.solve<true>(matter, [&](int i, int) -> auto & { return trial[i]; }, derivative);
    for (int i = 0; i < 4; ++i) {
        EXPECT_TRUE(std::isfinite(f[i].psi));
        EXPECT_EQ(f[i].phi, f[i].psi);
        EXPECT_EQ(f[i].psi, trial[i].psi);
    }
    EXPECT_GT(f[0].psi, 0.);
}

TEST(LinearGrPoisson, EnergyOnlyMatchesFullSolveBitwise) {
    for (int cells : {1, 2, 13}) {
        checkEnergySolve<1>(cells);
        checkEnergySolve<2>(cells);
        checkEnergySolve<3>(cells);
        checkEnergySolve<4>(cells);
    }
}

// A moving plane wave with longitudinal and transverse kinetic stress.
// Isotropic pressure cancels. The momentum constraint fixes d_t Psi.
template <int N>
double error(int cells) {
    constexpr double length = 2.5, k = 2 * pi / length, v = 0.4, w = -0.3;
    using Rule = DgNodal<double, 1, N, detail::rule<N>>;
    auto x = [=](int i, int p) {
        return length * (i + 0.5 * (1 + Rule::nodes[p])) / cells;
    };
    auto matter = [&](int i, int p) {
        double const e = 1. + 0.01 * std::cos(k * x(i, p));
        return detail::Matter{e, {v * e, w * e, 0.}, {v, w, 0.}};
    };
    std::vector<Potentials> f(cells * N);
    std::vector<Derivatives<1>> g(cells * N);
    Solver<1, N> solver(cells, length);
    solver.solve(matter, [&](int i, int p) -> auto & { return f[i * N + p]; },
        [&](int i, int p) -> auto & { return g[i * N + p]; });
    double peak = 0, mean = 0;
    for (int i = 0; i < cells; ++i) {
        for (int p = 0; p < N; ++p) {
            double const psi = -4 * pi * 0.01 * std::cos(k * x(i, p)) / (k * k);
            double const dx = 4 * pi * 0.01 * std::sin(k * x(i, p)) / k;
            double const factor = 1 - 2 * v * v + w * w;
            auto const &a = f[i * N + p];
            auto const &b = g[i * N + p];
            mean += Rule::weights[p] * a.psi;
            peak = std::max({peak, std::abs(a.psi - psi), std::abs(a.phi - factor * psi),
                std::abs(b.psi[0] - dx), std::abs(b.phi[0] - factor * dx),
                std::abs(b.psiTime + v * dx)});
        }
    }
    EXPECT_NEAR(mean / (2 * cells), 0., 1.e-14);
    return peak;
}

TEST(LinearGrPoisson, PlaneWaveRefinesAtAllOrders) {
    EXPECT_LT(error<1>(32), error<1>(16) / 3.);
    EXPECT_LT(error<2>(32), error<2>(16) / 3.);
    EXPECT_LT(error<3>(32), error<3>(16) / 6.);
    EXPECT_LT(error<4>(32), error<4>(16) / 12.);
    EXPECT_LT(error<4>(32), 1.e-7);
}

TEST(LinearGrPoisson, UniformFlowAndVacuumAreStationary) {
    for (auto const &fluid : {valencia::Conserved{}, valencia::fromPrimitive(
             fo_ccz4::minkowski(), {0.002, {0.4, -0.3, 0.1}, 0.001}, 5. / 3)}) {
        Dg<1, 3> grid(7);
        grid.initialize([&](auto const &) { return State{{}, fluid}; });
        grid.step(grid.stableStep());
        grid.forEachNode([&](auto const &, State const &u, double, auto const &du) {
            EXPECT_EQ(u.geometry.phi, 0.);
            EXPECT_EQ(u.geometry.psi, 0.);
            EXPECT_EQ(du.psiTime, 0.);
            EXPECT_EQ(u.fluid, fluid);
        });
    }
}

template <int D, int N>
void infall(int cells) {
    constexpr double k = 2 * pi;
    Dg<D, N> grid(cells);
    auto phase = [](auto const &x) { return k * (x[0] + x[1] + x[2]); };
    grid.initialize([&](auto const &x) {
        double const rho = 0.001 + 1.e-4 * std::cos(phase(x));
        return State{{}, valencia::fromPrimitive(fo_ccz4::minkowski(),
            {rho, {}, 1.e-5}, 5. / 3)};
    });
    double mass = 0, initial = 0;
    grid.forEachNode([&](auto const &x, State const &u, double weight, auto const &du) {
        mass += weight * u.fluid[valencia::mass];
        initial += weight * u.geometry.psi * std::cos(phase(x));
        EXPECT_NEAR(u.geometry.phi, u.geometry.psi, 1.e-15);
        EXPECT_NEAR(du.psiTime, 0., 1.e-15);
    });
    EXPECT_LT(initial, 0.);
    for (int s = 0; s < 4; ++s) {
        grid.step(grid.stableStep());
    }
    double final = 0, potential = 0, rate = 0, energy = 0;
    std::array<double, D> flow{};
    grid.forEachNode([&](auto const &x, State const &u, double weight, auto const &du) {
        final += weight * u.fluid[valencia::mass];
        potential += weight * u.geometry.psi * std::cos(phase(x));
        if constexpr (N == 1) {
            double const volume = std::pow(1 - 2 * u.geometry.psi, 1.5);
            energy += weight * std::cos(phase(x)) *
                (u.fluid[valencia::mass] + u.fluid[valencia::tau]) / volume;
        }
        rate += weight * du.psiTime * std::cos(phase(x));
        for (int d = 0; d < D; ++d) {
            flow[d] += weight * u.fluid[d] * std::sin(phase(x));
        }
    });
    EXPECT_NEAR(final / mass, 1., 1.e-12);
    for (double motion : flow) {
        EXPECT_LT(motion, 0.);
    }
    EXPECT_LT(rate, 0.);
    if constexpr (N == 1) {
        // First-order HLL diffusion can outweigh the early growth. Check
        // the final constraint directly: the second difference of midpoint
        // values equals h^2 times the source averaged with (1,6,1)/8.
        double const c = std::cos(k / cells);
        double const laplace = 2 * (c - 1) * cells * cells;
        EXPECT_NEAR(laplace * potential, 4 * pi * energy * (3 + c) / 4, 1.e-15);
        EXPECT_NE(potential, initial);
    } else {
        EXPECT_LT(potential, initial);
    }
}

TEST(LinearGrPoisson, TwoWayEvolutionConservesBaryons) {
    infall<1, 1>(32);
    infall<1, 2>(16);
    infall<1, 3>(16);
    infall<1, 4>(16);
}

TEST(LinearGrPoisson, ConstrainedMetricPreservesProperAtmosphereFloors) {
    Parameters params;
    params.atmosphere = {1.e-6, 1.e-7};
    Dg<1, 2> grid(4, params);
    // A homogeneous source has zero mean-subtracted potential. Removing
    // the initial positive Psi increases the proper volume of every node.
    grid.initialize([](auto const &) { return State{{0., 0.01}, {}}; });
    auto const check = [&] {
        double mass = 0, energy = 0;
        grid.forEachNode([&](auto const &, State const &u, double weight, auto const &) {
            EXPECT_DOUBLE_EQ(u.geometry.psi, 0.);
            valencia::Point const gas(Metric{}(u.geometry), u.fluid, params.gamma);
            EXPECT_DOUBLE_EQ(gas.primitive.rho, params.atmosphere.density);
            EXPECT_DOUBLE_EQ(gas.primitive.pressure, params.atmosphere.pressure);
            mass += weight * u.fluid[valencia::mass];
            energy += weight * u.fluid[valencia::tau];
        });
        EXPECT_NEAR(mass, grid.statistics().massChange, 1.e-20);
        EXPECT_NEAR(energy, grid.statistics().energyChange, 1.e-21);
    };
    check();
    grid.step(grid.stableStep(0.1));
    check();
}

TEST(LinearGrPoisson, SubcellsAndAtmosphereAccountForMass) {
    Parameters params;
    params.atmosphere = {1.e-6, 1.e-7, 1.1};
    Dg<1, 4> grid(4, params);
    grid.initialize([&](auto const &x) {
        if (x[0] < 0.5) {
            return State{};
        }
        return State{{}, valencia::fromPrimitive(fo_ccz4::minkowski(),
            {1.e-4, {}, 1.e-5}, params.gamma)};
    });
    auto mass = [&] {
        double total = 0;
        grid.forEachNode([&](auto const &, State const &u, double weight, auto const &) {
            total += weight * u.fluid[valencia::mass];
        });
        return total - grid.statistics().massChange;
    };
    double const initial = mass();
    EXPECT_GT(grid.statistics().atmosphereResets, 0u);
    grid.step(grid.stableStep(0.1));
    EXPECT_GT(grid.statistics().limitedCells, 0u);
    EXPECT_NEAR(mass(), initial, 1.e-18);
}

TEST(LinearGrPoisson, RejectsInvalidStates) {
    using Grid = Dg<1, 2>;
    EXPECT_THROW(Grid(0), std::invalid_argument);
    EXPECT_THROW(Grid(8, {.gamma = 1}), std::invalid_argument);
    EXPECT_THROW(Grid(8, {}, -1), std::invalid_argument);
    Grid grid(8);
    EXPECT_THROW(grid.step(0.1), std::logic_error);
    grid.initialize([](auto const &) { return State{}; });
    EXPECT_THROW(grid.step(0), std::invalid_argument);
    EXPECT_THROW(grid.stableStep(2), std::invalid_argument);
}

#ifdef OCTOII_POISSON_FFTW

TEST(LinearGrPoisson, ObliqueStressAndMomentumProjection) {
    constexpr int n = 9;
    constexpr double k = 2 * pi;
    constexpr double v = 0.4, w = 0.2, z = 0.1;
    auto phase = [](int c) { return k * (c / n + 2. * (c % n)) / n; };
    std::array<Potentials, n * n> f;
    std::array<Derivatives<2>, n * n> g;
    Solver<2, 1> solver(n, 1);
    solver.solve([&](int c, int) {
        double const e = 1 + 0.1 * std::cos(phase(c));
        return detail::Matter{e, {v * e, w * e, z * e}, {v, w, z}};
    }, [&](int c, int) -> auto & { return f[c]; }, [&](int c, int) -> auto & { return g[c]; });
    for (int c = 0; c < n * n; ++c) {
        double const psi = -4 * pi * 0.1 * std::cos(phase(c)) / (5 * k * k);
        double const dx = 4 * pi * 0.1 * std::sin(phase(c)) / (5 * k);
        double const factor = 1 + v * v + w * w + z * z - 3 * (v + 2 * w) * (v + 2 * w) / 5;
        EXPECT_NEAR(f[c].psi, psi, 1.e-14);
        EXPECT_NEAR(f[c].phi, factor * psi, 1.e-14);
        EXPECT_NEAR(g[c].psi[0], dx, 1.e-14);
        EXPECT_NEAR(g[c].phi[1], 2 * factor * dx, 1.e-14);
        EXPECT_NEAR(g[c].psiTime, -(v + 2 * w) * dx, 1.e-14);
    }
}

TEST(LinearGrPoisson, OddNyquistDerivativesVanish) {
    constexpr int n = 4;
    Solver<3, 1> solver(n, 1);
    std::array<Potentials, n * n * n> f;
    std::array<Derivatives<3>, n * n * n> g;
    solver.solve([](int c, int) {
        double const e = 1 + ((c % 2) ? -0.125 : 0.125);
        return detail::Matter{e, {0., 0., 0.5 * e}, {0., 0., 0.5}};
    }, [&](int c, int) -> auto & { return f[c]; }, [&](int c, int) -> auto & { return g[c]; });
    for (int c = 0; c < n * n * n; ++c) {
        double const psi = ((c % 2) ? 0.5 : -0.5) / (pi * n * n);
        EXPECT_NEAR(f[c].psi, psi, 1.e-15);
        EXPECT_NEAR(f[c].phi, 0.5 * psi, 1.e-15);
        EXPECT_EQ(g[c].psi[2], 0.);
        EXPECT_EQ(g[c].psiTime, 0.);
    }
}

TEST(LinearGrPoisson, ObliqueInfall) {
    infall<2, 3>(8);
    infall<3, 2>(6);
}

#endif

} // namespace
