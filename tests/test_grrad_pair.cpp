#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_spectrum.hpp"

namespace {

using namespace grrad;
using Band = radiation::FrequencyGroup;
using Solver = radiation::MultigroupExchange<1>;
constexpr auto full = radiation::Compton::full;
constexpr auto none = radiation::Redistribution::none;
constexpr double inf = std::numeric_limits<double>::infinity();

fo_ccz4::State metric(bool curved) {
    fo_ccz4::AdmData a;
    a.lapse = .72;
    a.shift = {-.06, .01, .02};
    a.spatial = {1.5, .25, -.2, 1.2, .15, 2.};
    if (curved) {
        a.extrinsic = {.15, -.07, .04, -.09, .03, .05};
        a.dLapse = {.06, -.02, .01};
        a.dSpatial[0] = {.02, .08, -.04, .06, -.03, .1};
    }
    return fo_ccz4::fromAdm(a);
}

struct GrRadPair : testing::Test {
    ThermalPairs const eos{.5, 4. / 3};
    Constants const c = getCodeConstants();
    double const rest = radiation::electronMass() / c.kB;
    double const density = c.aR * std::pow(.4 * rest, 4) / (.02 * eos.rest);
    static constexpr std::array epsilon{.6, 1.8};

    auto bands(double chi = 1, double edge = 1.2) const {
        return std::array{Band{edge * rest, 0, chi}, Band{inf, 0, chi}};
    }

    valencia::Primitive state(Frame const &frame, double rho, double z, double v) const {
        return {rho, frame.toCoord({v, -.07, .12}), rho * eos.rest * (1 + z) * .4};
    }
};

TEST_F(GrRadPair, RestMassInertiaAndStressInMovingCoordinates) {
    auto const g = metric(true);
    Frame const frame(g);
    double const z = 75, rho = .014;
    auto const v = state(frame, rho, z, .48);
    auto const u = eos.fromPrimitive(g, v, z);
    double const w = lorentz(frame.toLocal(v.velocity));
    double const inertia = w * w * (rho * (1 + eos.rest * z) + 4 * v.pressure);
    double const d = frame.volume * rho * w;
    auto const momentum = frame.lower(frame.toLocal(v.velocity));
    EXPECT_NEAR(u[valencia::mass], d, 1.e-14 * d);
    EXPECT_NEAR(u[valencia::tau], frame.volume * (inertia - v.pressure) - d, 1.e-14 * d);
    auto const gas = eos.recover(g, u, d * z);
    EXPECT_NEAR(gas.primitive.rho, rho, 1.e-14 * rho);
    EXPECT_NEAR(gas.primitive.pressure, v.pressure, 2.e-14 * rho);
    EXPECT_NEAR(gas.energy, inertia - v.pressure, 1.e-14 * rho);
    for (int j = 0; j < 3; ++j) {
        EXPECT_NEAR(u[j], frame.volume * inertia * momentum[j], 1.e-14 * d);
        EXPECT_NEAR(gas.primitive.velocity[j], v.velocity[j], 1.e-14);
        auto const f = gas.flux(g, u, j);
        double const speed = frame.adm.lapse * v.velocity[j] - frame.adm.shift[j];
        double const pressure = frame.adm.lapse * frame.volume * v.pressure;
        EXPECT_NEAR(f[valencia::mass], d * speed, 1.e-14 * d);
        EXPECT_NEAR(f[valencia::tau], u[valencia::tau] * speed + pressure * v.velocity[j], 1.e-14 * d);
        EXPECT_NEAR(f[j], u[j] * speed + pressure, 1.e-14 * d);
    }
    EXPECT_THROW(eos.recover(g, u, -d), std::domain_error);
    EXPECT_THROW(eos.recover(g, u, 1000 * d), std::domain_error);
}

TEST(GrRadPairTransport, GrayM1RejectsNegativeTrialEnergyWithZeroPairs) {
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::K] = -6;
    ThermalPairs const eos(.5, 9. / 8);
    std::array<Cell, 1> const cells{Cell{g, eos.fromPrimitive(g, {1, {}, .125}, 0)}};
    std::array<Cell, 1> next{};
    std::array<double, 1> q{}, out{};
    State const u{1, 0, 0, 0};
    State updated{};
    Transport tr(1, false, 8);
    auto advance = [&](double dt, auto const &model) {
        advanceCoupled(tr, {1, 1, 1}, {}, dt, cells, u, next, updated, model);
    };
    PairCurrent const pairs{eos, q, out};
    // Isotropic pressure gives dE/dt = K E/3 = -2, while gas tau remains positive.
    EXPECT_THROW(advance(1, Opacity{0, 0, 1, eos.gamma}), std::domain_error);
    EXPECT_THROW(advance(1, pairs), std::domain_error);
    advance(.25, pairs);
    EXPECT_NEAR(updated[0], .5, 1.e-14);
    EXPECT_EQ(out[0], 0);
}

TEST_F(GrRadPair, CurvedTransportMatchesFrozenMixtureAndAdvectsCurrent) {
    // At frozen chemistry, D_eff=D+2bQ and tau_eff=tau-2bQ must solve
    // ordinary Valencia, including all geometric sources and backreaction.
    constexpr std::size_t n = 5;
    std::array<Cell, n> cells, ref, next, expected;
    std::array<double, n> q{}, out{}, flux{};
    std::array<double, 8 * n> u{}, photons{}, reference{};
    auto const g = metric(true);
    Frame const frame(g);
    Transport tr(1, false, 8);
    auto const groups = bands();
    for (std::size_t i = 0; i < n; ++i) {
        double const z = 7. + 9 * i;
        auto v = state(frame, .001 * (1 + .2 * i), z, .1 * i - .2);
        cells[i] = {g, eos.fromPrimitive(g, v, z)};
        q[i] = cells[i].gas[valencia::mass] * z;
        flux[i] = q[i] * (frame.adm.lapse * v.velocity[0] - frame.adm.shift[0]);
        v.rho *= 1 + eos.rest * z;
        ref[i] = {g, valencia::fromPrimitive(g, v, eos.gamma)};
        u[8 * i] = 1.e-5 * (i + 1);
        u[8 * i + 4] = 2.e-5;
    }
    constexpr double dt = .003;
    advanceCoupled(tr, {n, 1, 1}, {1, 0, 0}, dt, cells, u, next, photons,
        PairCurrent{eos, q, out}, false, {}, groups);
    advanceCoupled(tr, {n, 1, 1}, {1, 0, 0}, dt, ref, u, expected, reference,
        Opacity{0, 0, 1, eos.gamma}, false, {}, groups);
    double const speed = std::max(frame.speed(0), fo_ccz4::maxSpeed(g, 0, {}));
    EXPECT_EQ(photons, reference);
    EXPECT_NE(photons, u);
    EXPECT_NE(next[0].geometry, g);
    for (std::size_t i = 0; i < n; ++i) {
        auto const l = (i + n - 1) % n, r = (i + 1) % n;
        double const advected = q[i] + .5 * dt *
            (flux[l] - flux[r] + speed * (q[l] + q[r] - 2 * q[i]));
        EXPECT_NEAR(out[i], advected, 2.e-15);
        auto gas = next[i].gas;
        gas[valencia::mass] += eos.rest * out[i];
        gas[valencia::tau] -= eos.rest * out[i];
        for (int j = 0; j < 5; ++j) {
            EXPECT_NEAR(gas[j], expected[i].gas[j], 2.e-17);
        }
        for (std::size_t j = 0; j < g.size(); ++j) {
            EXPECT_NEAR(next[i].geometry[j], expected[i].geometry[j], 2.e-15);
        }
    }
}

TEST_F(GrRadPair, MovingPeriodicCreationAnnihilationAndFourMomentum) {
    Transport tr(1, false, 8);
    Solver solver(bands(), none, full);
    std::array<Solver::Moments, 2> scratch;
    constexpr std::size_t n = 5;
    std::array<Cell, n> cells, next, transported;
    std::array<double, n> q{}, out{}, advected{};
    std::array<double, 8 * n> u{}, updated{}, streamed{};
    auto const g = metric(false);
    Frame const frame(g);
    for (std::size_t i = 0; i < n; ++i) {
        double const z = i < 2 ? 0 : 1. + .3 * i;
        auto const v = state(frame, density * (1 + .05 * i), z, .18 - .05 * i);
        cells[i] = {g, eos.fromPrimitive(g, v, z)};
        q[i] = cells[i].gas[valencia::mass] * z;
        u[8 * i] = .00001 * frame.volume * density;
        u[8 * i + 4] = (i < 2 ? .0007 : .00001) * frame.volume * density;
    }
    auto const totals = [&] {
        // Net lepton charge follows D. Each photon pair lost to the reaction
        // makes one positron. No absorption, emission or frequency drift.
        std::array<double, 6> sum{};
        for (std::size_t i = 0; i < n; ++i) {
            auto const &gas = cells[i].gas;
            sum[4] += gas[valencia::mass];
            sum[5] += eos.rest * q[i];
            for (int k = 0; k < 4; ++k) {
                sum[k] += gas[k ? k - 1 : valencia::tau] + u[8 * i + k] + u[8 * i + 4 + k];
            }
            sum[5] += u[8 * i] / epsilon[0] + u[8 * i + 4] / epsilon[1];
        }
        return sum;
    };
    auto const start = totals();
    double const scale = start[4];
    for (int step = 0; step < 3; ++step) {
        advanceCoupled(tr, {n, 1, 1}, {1, 0, 0}, .02, cells, u, transported, streamed,
            PairCurrent{eos, q, advected}, true, {}, solver.groups());
        advanceSpectral(tr, {n, 1, 1}, {1, 0, 0}, .02, cells, u, next, updated,
            solver, scratch, PairCurrent{eos, q, out});
        EXPECT_GT(out[0], advected[0]);
        EXPECT_LT(out[3], advected[3]);
        EXPECT_GT(std::abs(next[0].gas[0] - transported[0].gas[0]), 1.e-13 * scale);
        EXPECT_NE(streamed, updated);
        for (std::size_t i = 0; i < n; ++i) {
            EXPECT_EQ(next[i].gas[valencia::mass], transported[i].gas[valencia::mass]);
            EXPECT_GT(eos.recover(g, next[i].gas, out[i]).primitive.pressure, 0);
        }
        cells.swap(next);
        q.swap(out);
        u.swap(updated);
        auto const end = totals();
        for (int k = 0; k < 6; ++k) {
            EXPECT_NEAR(end[k], start[k], k == 5 ? 2.e-12 * start[5] : 5.e-15 * scale) << k;
        }
    }
}

TEST_F(GrRadPair, StiffAnnihilationSurvivesAnExplicitOverstep) {
    Transport tr(1, false, 8);
    Solver solver(bands(200), none, full);
    std::array<Solver::Moments, 2> scratch{};
    std::array<Cell, 2> cells, next;
    std::array<double, 2> q{}, out{};
    std::array<double, 16> u{}, updated{};
    constexpr double dt = .06;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        double const z = .06 + .01 * i;
        cells[i].gas = eos.fromPrimitive(cells[i].geometry,
            {density, {}, .2 * density * eos.rest * (1 + z)}, z);
        q[i] = density * z;
    }
    std::array<double, 1> rate{q[0] / density};
    spectrumRate(Frame(cells[0].geometry), solver, scratch, cells[0].gas, eos.mu, eos.gamma, 0, rate);
    ASSERT_LT(q[0] + dt * density * rate[0], 0);
    advanceSpectral(tr, {2, 1, 1}, {1, 0, 0}, dt, cells, u, next, updated, solver, scratch,
        PairCurrent{eos, q, out});
    double energy = 0, count = 0;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        EXPECT_GT(out[i], 0);
        EXPECT_LT(out[i], q[i]);
        EXPECT_GT(updated[8 * i + 4], 0);
        energy += next[i].gas[valencia::tau] - cells[i].gas[valencia::tau]
            + updated[8 * i] + updated[8 * i + 4];
        count += eos.rest * (out[i] - q[i]) + updated[8 * i] / epsilon[0]
            + updated[8 * i + 4] / epsilon[1];
        EXPECT_GT(eos.recover(next[i].geometry, next[i].gas, out[i]).primitive.pressure, 0);
    }
    EXPECT_NEAR(energy, 0, 1.e-14 * density);
    EXPECT_NEAR(count, 0, 1.e-14 * density);
}

TEST_F(GrRadPair, BelowThresholdMatchesPairFreeStepAndRejectsInvalidLayouts) {
    Transport tr(1, false, 8);
    Solver solver(bands(1, .4), none, full);
    std::array<Solver::Moments, 2> scratch{};
    std::array<Cell, 3> cells, next, ref;
    std::array<double, 3> q{}, out{};
    std::array<double, 24> u{}, updated{}, expected{};
    for (std::size_t i = 0; i < cells.size(); ++i) {
        auto &cell = cells[i];
        cell.geometry = metric(true);
        cell.gas = valencia::fromPrimitive(cell.geometry,
            state(Frame(cell.geometry), density, 0, .1 * i), eos.gamma);
        u[8 * i] = density * 1.e-6 * (1 + i);
        u[8 * i + 4] = density * 3.e-6;
    }
    auto const step = [&](Solver &model, PairCurrent pairs, double dt) {
        advanceSpectral(tr, {3, 1, 1}, {1, 0, 0}, dt, cells, u, next, updated,
            model, scratch, pairs);
    };
    PairCurrent const pairs{eos, q, out};
    Solver kinetic(bands(), none, full, radiation::PairModel{{1., 2.}});
    radiation::PairModel atoms;
    atoms.positronium = true;
    Solver bound(bands(), none, full, atoms);
    EXPECT_THROW(step(kinetic, pairs, .01), std::invalid_argument);
    EXPECT_THROW(step(bound, pairs, .01), std::invalid_argument);
    EXPECT_THROW(step(solver, {eos, q, q}, .01), std::invalid_argument);
    EXPECT_THROW(step(solver, {eos, q, std::span(u).subspan(1, 3)}, .01), std::invalid_argument);
    EXPECT_THROW(step(solver, {eos, std::span(updated).last(3), out}, .01), std::invalid_argument);
    EXPECT_THROW(step(solver, {eos, q, std::span(out).first(2)}, .01), std::invalid_argument);
    EXPECT_THROW(step(solver, pairs, 2), std::domain_error);
    step(solver, pairs, 0);
    EXPECT_EQ(updated, u);
    EXPECT_EQ(out, q);
    step(solver, pairs, .01);
    advanceSpectral(tr, {3, 1, 1}, {1, 0, 0}, .01, cells, u, ref, expected,
        solver, scratch, eos.mu, eos.gamma);
    EXPECT_EQ(out, q);
    for (std::size_t i = 0; i < u.size(); ++i) {
        EXPECT_NEAR(updated[i], expected[i], 2.e-15 * density);
    }
    for (std::size_t i = 0; i < cells.size(); ++i) {
        for (int k = 0; k < 5; ++k) {
            EXPECT_NEAR(next[i].gas[k], ref[i].gas[k], 2.e-15 * density);
        }
    }
}

template <int rank>
void checkAngularRank(ThermalPairs const &eos, std::span<Band const> bands, double rho) {
    using Collision = radiation::MultigroupExchange<rank>;
    Transport tr(rank, false, 8);
    Collision solver(bands, none, full);
    std::array<typename Collision::Moments, 2> scratch;
    std::array<Cell, 2> cells, next;
    std::array<double, 2> q{}, out{};
    std::vector<double> u(4 * tr.fields()), updated(u.size());
    for (std::size_t i = 0; i < cells.size(); ++i) {
        auto &cell = cells[i];
        cell.geometry = metric(true);
        Frame const frame(cell.geometry);
        cell.gas = eos.fromPrimitive(cell.geometry,
            {rho, frame.toCoord({.05, -.03, .01}), rho * eos.rest * .4}, 0);
        for (int b = 0; b < 2; ++b) {
            tr.isotropic(frame, (i + b + 1.) * 1.e-5 * rho,
                std::span(u).subspan((2 * i + b) * tr.fields(), tr.fields()));
        }
    }
    constexpr double dt = .001;
    advanceSpectral(tr, {2, 1, 1}, {1, 0, 0}, dt, cells, u, next, updated, solver, scratch,
        PairCurrent{eos, q, out}, false);
    for (std::size_t i = 0; i < cells.size(); ++i) {
        EXPECT_GT(out[i], 0);
        EXPECT_NE(next[i].geometry, cells[i].geometry);
        EXPECT_GT(eos.recover(next[i].geometry, next[i].gas, out[i]).primitive.pressure, 0);
    }
    if constexpr (rank == 1) {
        // Check the backward Euler residual in the advanced frame. Global
        // conservation alone cannot detect a wrong proper time or density.
        std::array<Cell, 2> advected;
        std::array<double, 2> transported{};
        std::vector<double> streamed(u.size());
        advanceCoupled(tr, {2, 1, 1}, {1, 0, 0}, dt, cells, u, advected, streamed,
            PairCurrent{eos, q, transported}, false, {}, bands);
        for (std::size_t i = 0; i < cells.size(); ++i) {
            Frame const frame(next[i].geometry);
            double const d = next[i].gas[valencia::mass];
            std::array<double, 1> rate{out[i] / d};
            for (int b = 0; b < 2; ++b) {
                tr.unpack(frame, std::span(updated).subspan(8 * i + 4 * b, 4), scratch[b]);
            }
            auto const gain = spectrumRate(frame, solver, scratch, next[i].gas,
                eos.mu, eos.gamma, 0, rate);
            EXPECT_NEAR(out[i] - transported[i], dt * d * rate[0], 1.e-10 * out[i]);
            for (int k = 0; k < 5; ++k) {
                EXPECT_NEAR(next[i].gas[k] - advected[i].gas[k], dt * gain[k], 5.e-15 * rho);
            }
            for (int b = 0; b < 2; ++b) {
                State packed{};
                tr.pack(frame, scratch[b], packed);
                for (int k = 0; k < 4; ++k) {
                    auto const j = 8 * i + 4 * b + k;
                    EXPECT_NEAR(updated[j] - streamed[j], dt * packed[k], 1.e-17 * rho);
                }
            }
        }
    }
}

TEST_F(GrRadPair, CurvedDynamicProductionAllAngularRanks) {
    checkAngularRank<1>(eos, bands(), density);
    checkAngularRank<2>(eos, bands(), density);
    checkAngularRank<3>(eos, bands(), density);
    checkAngularRank<4>(eos, bands(), density);
}

} // namespace
