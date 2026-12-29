#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "dust.hpp"

namespace {

using Gas = amr::Hydro3D;
using Vector = dust::Vector;
constexpr double gammaMinusOne = Gas::State::kGammaMinusOne;
constexpr dust::Grain grain{.003, 2.5};

Gas::State material(double rho, Vector v, double heat) {
    Gas::State g;
    g.setDensity(rho);
    for (int d = 0; d < 3; ++d) {
        g[d] = rho * v[d];
        g[4] += .5 * g[d] * v[d];
    }
    g[4] += heat;
    g.setTau(g.entropyTracer(heat));
    return g;
}

auto rest(std::array<double, 3> const&) {
    return material(1, {}, 1);
}

void fill(dust::Mesh& mesh, dust::State u) {
    for (std::size_t i = 0; i < mesh.size(); ++i)
        mesh[i] = u;
}

auto totals(auto const& gas, dust::Mesh const& mesh) {
    auto result = gas.totals();
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (auto const& u : mesh.cell(i)) {
            if (!u.rho)
                continue;
            for (int d = 0; d < 3; ++d) {
                double const dp = u.momentum[d] / mesh.size();
                result[d] += dp;
                result[4] += .5 * dp * u.momentum[d] / u.rho;
            }
        }
    return result;
}

TEST(Dust, BackwardEulerSlipAndFrictionalHeating) {
    constexpr double gasRho = 2., dustRho = .25, heat = 3.;
    constexpr Vector gasV{.25, -.125, .0625}, dustV{.125, .125, -.25};
    double const vth = std::sqrt(8 * gammaMinusOne * heat / (std::numbers::pi * gasRho));
    double const stop = grain.radius * grain.materialDensity / ((gasRho + dustRho) * vth);
    for (double stiffness : {0., 1.e-8, .5, 1., 100., 1.e30}) {
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize([&](auto const&) { return material(gasRho, gasV, heat); });
        dust::Mesh mesh(2);
        fill(mesh, {dustRho, {dustRho * dustV[0], dustRho * dustV[1], dustRho * dustV[2]}});
        auto const initial = totals(gas, mesh);
        dust::Hydro(gas, mesh, grain).exchange(stiffness * stop);
        auto const final = totals(gas, mesh);
        auto const& g = gas.state(0);
        double const decay = 1 / (1 + stiffness);
        double loss = 0;
        for (int d = 0; d < 3; ++d) {
            double const slip = dustV[d] - gasV[d];
            EXPECT_NEAR(mesh[0].momentum[d] / dustRho - g[d][0][0] / gasRho, decay * slip, 3.e-15);
            loss += .5 * gasRho * dustRho / (gasRho + dustRho) * slip * slip * (1 - decay * decay);
        }
        EXPECT_NEAR(std::pow(g[5][0][0], Gas::State::kGamma), heat + loss, 2.e-14);
        for (int f = 0; f < 5; ++f)
            EXPECT_NEAR(final[f], initial[f], 2.e-14);
    }
}

TEST(Dust, OppositeFineStreamsShareOneImplicitCoarseVelocity) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(4);
    for (std::size_t i = 0; i < mesh.size(); ++i)
        mesh[i] = {1., {i % 2 ? .25 : -.25, 0, 0}};
    dust::Hydro(gas, mesh, grain).exchange(1.e20);
    for (std::size_t i = 0; i < mesh.size(); ++i)
        EXPECT_NEAR(mesh[i].momentum[0], 0., 1.e-15);
    EXPECT_NEAR(gas.state(0)[0][0][0], 0., 1.e-15);
    EXPECT_NEAR(gas.state(0)[4][0][0], 1 + .03125, 2.e-15);
}

TEST(Dust, HeavyRestingDustReceivesGasMomentum) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    for (int n : {1, 2, 4}) {
        gas.initialize([](auto const&) { return material(1., {.25, 0, 0}, 1.); });
        dust::Mesh mesh(n);
        fill(mesh, {1.e20, {}});
        dust::Hydro(gas, mesh, grain).exchange(1.);
        EXPECT_NEAR(mesh[0].momentum[0], .25, 1.e-15);
        EXPECT_NEAR(gas.state(0)[0][0][0], 0., 1.e-15);
        EXPECT_NEAR(gas.state(0)[4][0][0], 1.03125, 2.e-15);
    }
}

TEST(Dust, LightFineDonorTransfersMomentumInEveryCorner) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    dust::Mesh mesh(4);
    constexpr double heavy = 1.e20;
    constexpr double momentum = .25;
    // One gas volume and eight dust volumes of 1/8 each share a final
    // velocity. The moving cell can be the first or last in the traversal.
    constexpr double speed = momentum / (8 + 1 + 7 * heavy);
    for (int corner = 0; corner < 8; ++corner) {
        SCOPED_TRACE(corner);
        gas.initialize(rest);
        fill(mesh, {heavy, {}});
        auto const donor = mesh.index({corner / 4, (corner / 2) % 2, corner % 2});
        mesh[donor] = {1., {momentum, 0, 0}};
        auto const initial = totals(gas, mesh);
        EXPECT_DOUBLE_EQ(initial[0], momentum / 64);
        dust::Hydro(gas, mesh, grain).exchange(1.e20);
        auto const final = totals(gas, mesh);
        EXPECT_NEAR(final[0], initial[0], 1.e-17);
        EXPECT_NEAR(final[4], initial[4], 2.e-15);
        EXPECT_NEAR(gas.state(0)[0][0][0], speed, 1.e-14 * speed);
        for (int j = 0; j < 8; ++j) {
            auto const i = mesh.index({j / 4, (j / 2) % 2, j % 2});
            if (i != donor)
                EXPECT_NEAR(mesh[i].momentum[0], heavy * speed, 1.e-16);
        }
    }
}

TEST(Dust, HeatedEpsteinBoxConvergesToContinuousSolution) {
    // DUSTYBOX with rho_g = rho_d = 1 and a variable thermal speed.
    // e_inf = e + w^2/4.  z = sqrt(e/e_inf) satisfies z' = rate*(1-z^2).
    constexpr double initialSlip = .5, heat = 1., duration = .003;
    constexpr double equilibrium = heat + initialSlip * initialSlip / 4.;
    double const rate = 2 * std::sqrt(8 * gammaMinusOne * equilibrium / std::numbers::pi) /
        (grain.materialDensity * grain.radius);
    double const exact = initialSlip /
        (std::cosh(rate * duration) + std::sqrt(heat / equilibrium) * std::sinh(rate * duration));
    double previous = 0;
    for (int steps : {16, 32, 64, 128}) {
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize(rest);
        dust::Mesh mesh(4);
        fill(mesh, {1, {initialSlip, 0, 0}});
        dust::Hydro solver(gas, mesh, grain);
        for (int j = 0; j < steps; ++j)
            solver.exchange(duration / steps);
        double const slip = mesh[0].momentum[0] - gas.state(0)[0][0][0];
        double const error = std::abs(slip - exact);
        if (previous) {
            EXPECT_GT(previous / error, 1.9);
            EXPECT_LT(previous / error, 2.1);
        }
        previous = error;
    }
    EXPECT_LT(previous, .001);
}

TEST(Dust, CoarseDustSolvesAllFineGasEquationsSimultaneously) {
    Gas gas(4, 0, amr::LayoutMode::octree, 2);
    gas.initialize(rest);
    dust::Mesh mesh(1);
    mesh[0] = {.5, {.0625, 0, 0}};
    constexpr double dt = .01;
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto& u = gas.state(p);
        double const heat = 1. + p;
        u[4][0] = heat;
        u[5][0] = Gas::State::entropyTracer(heat);
    }
    auto const initial = totals(gas, mesh);
    dust::Hydro(gas, mesh, grain).exchange(dt);
    double const vd = mesh[0].momentum[0] / mesh[0].rho;
    for (std::size_t p = 0; p < gas.size(); ++p) {
        double const k = dt * mesh[0].rho / (grain.materialDensity * grain.radius) *
            std::sqrt(8 * gammaMinusOne * (1 + p) / std::numbers::pi);
        auto const& u = gas.state(p);
        for (double v : u[0][0])
            EXPECT_NEAR(v, k * (vd - v), 2.e-15);
        EXPECT_GE(u[4][0][0] - .5 * std::pow(u[0][0][0], 2), 1. + p);
    }
    auto const final = totals(gas, mesh);
    for (int f = 0; f < 5; ++f)
        EXPECT_NEAR(final[f], initial[f], 2.e-14);
}

TEST(Dust, AllSizesSatisfyTheSameImplicitStepAcrossUnequalMeshes) {
    constexpr double dt = .002;
    constexpr std::array sizes{grain, dust::Grain{.0004, 1.}, dust::Grain{.08, 3.}};
    auto const heat = [](std::size_t i) { return 1. + .125 * i; };
    auto const initialGas = [&](std::size_t i) {
        return material(1. + .25 * (i % 3), {.03125 * i, -.125, .0625}, heat(i));
    };
    for (int width : {1, 2, 4}) {
        SCOPED_TRACE(width);
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        gas.initialize(rest);
        auto& g = gas.state(0);
        for (std::size_t i = 0; i < 8; ++i) {
            auto const u = initialGas(i);
            for (int f = 0; f < 6; ++f)
                g[f][0][i] = u[f];
        }
        dust::Mesh mesh(width, sizes.size());
        for (std::size_t j = 0; j < mesh.size(); ++j) {
            mesh(j, 0) = {.25, {.03125, .015625, -.0625}};
            mesh(j, 1) = {1. + .125 * (j % 5), {-.25, .125, .0625}};
            if (j % 3 != 1)
                mesh(j, 2) = {.125, {.015625, -.03125, .0078125}};
        }
        auto const old = mesh;
        auto const before = totals(gas, mesh);
        dust::Hydro(gas, mesh, sizes).exchange(dt);

        // Integrate the pair forces over the common fine lattice using the
        // old gas temperature and the final velocities of both fluids.
        std::array<Vector, 8> gasImpulse{};
        std::vector<std::array<Vector, sizes.size()>> dustImpulse(mesh.size());
        int const n = std::max(2, width);
        double const volume = 1. / (n * n * n);
        forEach(amr::Region<3>(n), [&](auto const& x) {
            auto const i = gas.region(0).box.flatten({2 * x[0] / n, 2 * x[1] / n, 2 * x[2] / n});
            auto const j = mesh.index({width * x[0] / n, width * x[1] / n, width * x[2] / n});
            double const rho = g[3][0][i];
            double const thermal =
                std::sqrt(8 * gammaMinusOne * heat(i) / (std::numbers::pi * rho));
            for (std::size_t s = 0; s < sizes.size(); ++s) {
                auto const& u = mesh(j, s);
                double const k =
                    volume * dt * rho * thermal / (sizes[s].radius * sizes[s].materialDensity);
                for (int d = 0; d < 3; ++d) {
                    double const dp = k * (u.momentum[d] - u.rho * g[d][0][i] / rho);
                    gasImpulse[i][d] += dp;
                    dustImpulse[j][s][d] -= dp;
                }
            }
        });
        for (std::size_t i = 0; i < 8; ++i) {
            auto const u = initialGas(i);
            EXPECT_EQ(g[3][0][i], u[3]);
            double internal = g[4][0][i];
            for (int d = 0; d < 3; ++d) {
                EXPECT_NEAR(g[d][0][i] - u[d], 8 * gasImpulse[i][d], 2.e-14);
                internal -= .5 * g[d][0][i] * g[d][0][i] / u[3];
            }
            EXPECT_GE(internal, heat(i));
            EXPECT_NEAR(std::pow(g[5][0][i], Gas::State::kGamma), internal, 2.e-14);
        }
        for (std::size_t j = 0; j < mesh.size(); ++j)
            for (std::size_t s = 0; s < sizes.size(); ++s) {
                EXPECT_EQ(mesh(j, s).rho, old(j, s).rho);
                for (int d = 0; d < 3; ++d)
                    EXPECT_NEAR(mesh(j, s).momentum[d] - old(j, s).momentum[d],
                        mesh.size() * dustImpulse[j][s][d], 2.e-14);
            }
        auto const after = totals(gas, mesh);
        for (int f = 0; f < 5; ++f)
            EXPECT_NEAR(after[f], before[f], 5.e-14);
    }
}

// Exercise every input permutation on equal cells and on both sides
// of a coarse/fine interface. Grains 1 and 3 have identical parameters.
// Their relative density changes by cell, and some ties need momentum.
TEST(Dust, PermutationsPreserveEveryDragCoefficient) {
    constexpr std::array sizes{dust::Grain{.004, 1.}, dust::Grain{.002, 2.},
        dust::Grain{.004, 3.}, dust::Grain{.002, 2.}};
    using Order = std::array<std::size_t, sizes.size()>;
    constexpr Order identity{0, 1, 2, 3};
    for (int width : {1, 2, 4}) {
        Gas gas(2, 0, amr::LayoutMode::patch, 2);
        dust::Mesh mesh(width, sizes.size());
        auto const solve = [&](Order const &input) {
            gas.initialize([](auto const &x) {
                return material(1. + x[0], {.13, -.27, .0625}, 2. + x[1]);
            });
            auto table = sizes;
            for (std::size_t k = 0; k < input.size(); ++k) {
                auto const j = input[k];
                table[k] = sizes[j];
                for (std::size_t i = 0; i < mesh.size(); ++i) {
                    double const rho = i % 3 ? .07 * ((i + j) % 4) : .12;
                    mesh(i, k) = {rho, {rho * (.13 * j - .31), rho * (.037 * i), -.05 * rho}};
                }
            }
            dust::Hydro solveDrag(gas, mesh, table);
            solveDrag.exchange(.0037);
            solveDrag.exchange(3.);
        };
        solve(identity);
        auto const reference = gas.state(0);
        auto const expected = mesh;
        auto const check = [](double a, double b) {
            EXPECT_EQ(std::bit_cast<std::uint64_t>(a), std::bit_cast<std::uint64_t>(b));
        };
        auto input = identity;
        while (std::next_permutation(input.begin(), input.end())) {
            solve(input);
            for (int f = 0; f < 6; ++f)
                for (std::size_t m = 0; m < reference[f].size(); ++m)
                    for (std::size_t i = 0; i < reference[f][m].size(); ++i)
                        check(gas.state(0)[f][m][i], reference[f][m][i]);
            for (std::size_t i = 0; i < mesh.size(); ++i)
                for (std::size_t k = 0; k < input.size(); ++k) {
                    auto const &u = mesh(i, k);
                    auto const &v = expected(i, input[k]);
                    check(u.rho, v.rho);
                    for (int d = 0; d < 3; ++d) check(u.momentum[d], v.momentum[d]);
                }
        }
    }
}

TEST(Dust, BinOrderDoesNotChangeStiffRecoilOrBallisticLimit) {
    for (int width : {1, 2, 4})
        for (int light : {0, 1}) {
            Gas gas(2, 0, amr::LayoutMode::patch, 2);
            gas.initialize(rest);
            std::array<dust::Grain, 3> sizes{grain, grain, dust::Grain{1.e30, 1.}};
            sizes[light].radius *= .25;
            dust::Mesh mesh(width, sizes.size());
            for (std::size_t i = 0; i < mesh.size(); ++i) {
                mesh(i, light) = {1., {.25, 0, 0}};
                mesh(i, 1 - light) = {1.e20, {}};
                mesh(i, 2) = {1., {-.125, 0, 0}};
            }
            auto const initial = totals(gas, mesh);
            dust::Hydro(gas, mesh, sizes).exchange(1.e12);
            EXPECT_NEAR(mesh(0, light).momentum[0], 0., 1.e-15);
            EXPECT_NEAR(mesh(0, 1 - light).momentum[0], .25, 1.e-15);
            EXPECT_NEAR(mesh(0, 2).momentum[0], -.125, 1.e-15);
            auto const final = totals(gas, mesh);
            EXPECT_NEAR(final[0], initial[0], 2.e-15);
            EXPECT_NEAR(final[4], initial[4], 2.e-15);
        }
}

TEST(Dust, TinyColumnAndDensityGiveFiniteGasDrag) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    constexpr std::array sizes{dust::Grain{1.e-307, 1.}, dust::Grain{1., 1.}};
    dust::Mesh mesh(1, sizes.size());
    mesh(0, 0) = {1.e-307, {}};
    mesh(0, 1) = {1., {.25, 0., 0.}};
    auto const initial = totals(gas, mesh);
    // dt/a overflows for the first population, but its gas drag is finite.
    dust::Hydro(gas, mesh, sizes).exchange(32.);
    auto const final = totals(gas, mesh);
    EXPECT_NEAR(final[0], initial[0], 1.e-15);
    EXPECT_NEAR(final[4], initial[4], 2.e-15);
    EXPECT_GT(mesh(0, 1).momentum[0], .125);
}

// Benitez-Llambay, Krapp & Pessah (2019), equations 41-48, with
// exp(s t + i k z). The equilibrium adiabatic sound speed is one.
// Changes in the Epstein rate multiply a first-order slip, so the
// linear mode uses the equilibrium rates even in a heated gas.
TEST(Dust, TwoSizeAcousticWaveConvergesUnderJointRefinement) {
    using Complex = std::complex<double>;
    constexpr double k = 2 * std::numbers::pi, amplitude = 1.e-5, end = .0625;
    constexpr std::array mass{.25, .5}, stop{1., .125};
    constexpr double gamma = Gas::State::kGamma;
    double const thermal = std::sqrt(8 / (std::numbers::pi * gamma));
    std::array sizes{dust::Grain{thermal * stop[0], 1.}, dust::Grain{thermal * stop[1], 1.}};
    auto const inertia = [&](Complex s) {
        return 1. + mass[0] / (1. + s * stop[0]) + mass[1] / (1. + s * stop[1]);
    };
    Complex s{0., -k};
    for (int j = 0; j < 32; ++j) s = Complex{0., -k} / std::sqrt(inertia(s));
    ASSERT_LT(std::abs(s * s * inertia(s) + k * k), 1.e-12);
    ASSERT_LT(s.real(), 0.);
    Complex const velocity = Complex{0., 1.} * s / k;

    auto const error = [&](int n) {
        Gas gas(n, 0, amr::LayoutMode::patch, 2);
        gas.initialize([&](auto const& x) {
            auto const wave = std::polar(amplitude, k * x[2]);
            double const rho = 1. + wave.real();
            return material(rho, {0., 0., (velocity * wave).real() / rho},
                (1. / gamma + wave.real()) / gammaMinusOne);
        });
        dust::Mesh mesh(n, sizes.size());
        double const half = .5 * k / n;
        auto const exact = [&](std::size_t i, std::size_t bin, double time) {
            auto const wave = std::polar(amplitude * std::sin(half) / half, (2 * (i % n) + 1) * half);
            auto const mode = mass[bin] * wave * std::exp(s * time) / (1. + s * stop[bin]);
            return dust::State{mass[bin] + mode.real(), {0., 0., (velocity * mode).real()}};
        };
        for (std::size_t i = 0; i < mesh.size(); ++i)
            for (std::size_t bin = 0; bin < sizes.size(); ++bin)
                mesh(i, bin) = exact(i, bin, 0.);
        dust::Hydro solver(gas, mesh, sizes);
        for (double t = 0; t < end;)
            t += solver.advance(t, std::min(end, t + 2 * end / n));
        std::array<double, 2> sum{};
        for (std::size_t i = 0; i < mesh.size(); ++i)
            for (std::size_t bin = 0; bin < sizes.size(); ++bin) {
                auto const ref = exact(i, bin, end);
                auto const& u = mesh(i, bin);
                sum[bin] += std::abs(u.rho - ref.rho) + std::abs(u.momentum[2] - ref.momentum[2]);
            }
        for (std::size_t bin = 0; bin < sizes.size(); ++bin)
            sum[bin] /= amplitude * mass[bin] * mesh.size();
        return sum;
    };
    auto const coarse = error(6), fine = error(12);
    for (std::size_t bin = 0; bin < sizes.size(); ++bin) {
        EXPECT_LT(fine[bin], coarse[bin]) << bin;
        EXPECT_LT(fine[bin], .15) << bin;
    }
}

TEST(Dust, GrainTableMustMatchMeshAndValidateEveryBin) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(2, 2);
    std::array sizes{grain, grain};
    EXPECT_THROW(dust::Hydro(gas, mesh, grain), std::invalid_argument);
    EXPECT_THROW(dust::Hydro(gas, mesh, std::span<dust::Grain const>{}), std::invalid_argument);
    sizes[1].radius = 0.;
    EXPECT_THROW(dust::Hydro(gas, mesh, sizes), std::invalid_argument);
    sizes[1] = grain;
    dust::Hydro solver(gas, mesh, sizes);
    sizes[1].radius = 0.;    // The solver owns its grain configuration.
    auto const before = totals(gas, mesh);
    solver.exchange(.01);
    EXPECT_EQ(totals(gas, mesh), before);
    mesh(7, 1).momentum[0] = .125;
    EXPECT_THROW(solver.exchange(.01), std::domain_error);
}

TEST(Dust, CoarseDustAtRestInBoostedCounterflow) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    constexpr double bulk = 16.;
    gas.initialize([](auto const&) { return material(1, {bulk, 0, 0}, 1); });
    auto& g = gas.state(0);
    for (std::size_t i = 0; i < 8; ++i) {
        double const speed = bulk + (i % 2 ? .125 : -.125);
        g[0][0][i] = speed;
        g[4][0][i] = 1. + .5 * speed * speed;
    }
    dust::Mesh mesh(1);
    mesh[0] = {.5, {.5 * bulk, 0, 0}};
    dust::Hydro(gas, mesh, grain).exchange(1.e25);
    EXPECT_DOUBLE_EQ(mesh[0].momentum[0], .5 * bulk);
    for (std::size_t i = 0; i < 8; ++i) {
        EXPECT_DOUBLE_EQ(g[0][0][i], bulk);
        EXPECT_NEAR(g[4][0][i] - .5 * bulk * bulk, 1. + 1. / 128, 2.e-13);
        EXPECT_NEAR(std::pow(g[5][0][i], Gas::State::kGamma), 1. + 1. / 128, 2.e-14);
    }
}

TEST(Dust, GasVelocityTranslationPreservesInternalEnergySlopes) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    auto& g = gas.state(0);
    g[3][1][0] = .125;
    g[0][1][0] = .0625;
    g[4][1][0] = .03125;
    dust::Mesh mesh(6);
    fill(mesh, {1, {.25, 0, 0}});
    dust::Hydro(gas, mesh, grain).exchange(.025);
    double const dv = g[0][0][0];
    EXPECT_GT(dv, 0.);
    EXPECT_NEAR(g[0][1][0], .0625 + dv * .125, 2.e-15);
    EXPECT_NEAR(g[4][1][0], .03125 + dv * .0625 + .5 * .125 * dv * dv, 2.e-15);
}

TEST(Dust, VacuumComovingAndInvalidInputs) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(4), bad(3);
    mesh[0].rho = .25;
    dust::Hydro solver(gas, mesh, grain);
    auto const initial = totals(gas, mesh);
    solver.exchange(1.);
    EXPECT_EQ(totals(gas, mesh), initial);
    EXPECT_THROW(solver.exchange(-1.), std::invalid_argument);
    EXPECT_THROW(solver.exchange(std::numeric_limits<double>::infinity()), std::invalid_argument);
    EXPECT_THROW(dust::Hydro(gas, bad, grain), std::invalid_argument);
    EXPECT_THROW(dust::Hydro(gas, mesh, dust::Grain{0, 1}), std::invalid_argument);
    mesh[0].rho = -1;
    EXPECT_THROW(solver.exchange(.1), std::domain_error);
}

TEST(Dust, RejectDriverOvershootBeforeMovingDust) {
    Gas gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize(rest);
    dust::Mesh mesh(2);
    mesh[0] = {1., {.25, 0, 0}};
    dust::Hydro solver(gas, mesh, grain);
    struct Driver {
        double advance(double time, double end, amr::TimeStepping) {
            return 2 * (end - time);
        }
    } driver;
    // The proposed step is below the CFL limit but exceeds the requested end.
    EXPECT_THROW(solver.advanceWith(driver, 1., 1.125), std::runtime_error);
    EXPECT_EQ(mesh[0].rho, 1.);
    EXPECT_EQ(mesh[0].momentum[0], .25);
    EXPECT_EQ(mesh[mesh.index({1, 0, 0})].rho, 0.);
}

TEST(Dust, StandaloneAderAdvanceRespectsDustCfl) {
    amr::AderHydro3D gas(2, 0, amr::LayoutMode::patch, 2);
    gas.initialize([](auto const&) { return material(1, {.5, 0, 0}, .01); });
    dust::Mesh mesh(16);
    fill(mesh, {.5, {.24, 0, 0}});
    double const limit = mesh.timeStep();
    auto const initial = totals(gas, mesh);
    double const dt = dust::Hydro(gas, mesh, grain).advance(0., 1.);
    EXPECT_GT(dt, 0.);
    EXPECT_LE(dt, limit);
    EXPECT_GT(mesh[0].momentum[0], .24);
    auto const final = totals(gas, mesh);
    for (int f = 0; f < 5; ++f)
        EXPECT_NEAR(final[f], initial[f], 2.e-13);
}

}    // namespace
