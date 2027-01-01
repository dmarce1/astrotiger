#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>

#include <gtest/gtest.h>

#include "balance.hpp"
#include "gap_feedback_volume.hpp"
#include "grmhd.hpp"
#include "stellar_magnetosphere.hpp"
#include "stellar_magnetosphere_geometry.hpp"

namespace {

using namespace stellar;
using namespace ffe::gr;

void compare(Magnetosphere const &a, Magnetosphere const &b) {
    auto const grid = a.mesh().grid();
    for (int i = 0; i < grid.radial; ++i) {
        for (int j = 0; j < grid.polar; ++j) {
            for (int k = 0; k < grid.azimuth; ++k) {
                auto const x = a.fields(i, j, k), y = b.fields(i, j, k);
                ASSERT_EQ(x.e.x, y.e.x);
                ASSERT_EQ(x.e.y, y.e.y);
                ASSERT_EQ(x.e.z, y.e.z);
                ASSERT_EQ(x.b.x, y.b.x);
                ASSERT_EQ(x.b.y, y.b.y);
                ASSERT_EQ(x.b.z, y.b.z);
            }
        }
    }
}

stellar::Budget run(System &system, double end, double fraction = 1) {
    stellar::Budget sum;
    while (system.exterior().time() < end) {
        sum += system.step<true>(std::min(end - system.exterior().time(), fraction * system.maxStep()));
    }
    return sum;
}

void checkLive(stellar::Diagnostics const &d, stellar::Budget const &sum) {
    EXPECT_NEAR(d.change.energy, -sum.surface.energy, 1.e-12 * std::abs(sum.surface.energy) + 1.e-24);
    EXPECT_NEAR(d.change.angular, -sum.surface.angular, 1.e-12 * std::abs(sum.surface.angular) + 1.e-24);
    EXPECT_LT(sum.workError, 2.e-12 * std::abs(sum.surface.energy) + 1.e-23);
    EXPECT_LT(d.maxTangentialJump, 1.e-14);
    EXPECT_LT(d.maxNormalJump, 1.e-13);
    EXPECT_LT(d.maxFluxDefect, 1.e-13);
    EXPECT_LT(d.field.maxDivB, 1.e-11);
    EXPECT_LT(d.field.maxEB, 1.e-12);
    EXPECT_GT(d.maxSpinChange, 0.);
    EXPECT_GT(d.windingEnergy, 0.);
}

// Test-only read-only boundary. Copies two small planes so that the
// optional observer can check every input again at the moment it is used.
struct CheckTrace {
    int stages{}, samples{}, current{};
    bool marked{}, tracked{};
    std::array<ffe::Fields, 72> copy{};

    template <int Stage, bool Track>
    double advance(Mesh const &mesh, std::span<ffe::Fields const> in, double) {
        EXPECT_EQ(Stage, stages + 1);
        EXPECT_EQ(Track, tracked);
        ++stages;
        current = 0;
        EXPECT_EQ(in.size(), marked ? 72U : 36U);
        if (in.size() == (marked ? 72U : 36U)) {
            std::copy(in.begin(), in.end(), copy.begin());
        }
        EXPECT_EQ(mesh.grid().radial, 3);
        return 0;
    }
    ffe::Vector electric(Point const &g, ffe::Vector b, int, int) const {
        double const v = (0.1 * g.c + g.beta) / g.alpha;
        return {v * b.y, -v * b.x, 0};
    }
    void escape(double) {}
    void correction(double) {}
    CheckTrace &stellarBalance() { return *this; }

    template <int Stage>
    void sample(Mesh const &mesh, int i, int j, double, ffe::Fields, ffe::Fields f,
        ffe::Vector, ffe::Vector, ffe::Vector, ffe::Vector, ffe::Vector) {
        EXPECT_EQ(Stage, stages);
        EXPECT_EQ(current / 36, i);
        EXPECT_EQ(current % 36 / 6, j);
        if (i == 0 || (i == 1 && marked)) {
            auto const &g = mesh.point(i, j);
            auto const ref = copy[current];
            EXPECT_EQ(f.b.x, ref.b.x);
            EXPECT_EQ(f.b.y, ref.b.y);
            EXPECT_EQ(f.b.z, ref.b.z);
            EXPECT_EQ(f.e.x, ref.e.x);
            EXPECT_EQ(f.e.y, ref.e.y);
            EXPECT_EQ(f.e.z, ref.e.z);
            EXPECT_EQ(g.density(f.b).x, g.density(ref.b).x);
            EXPECT_EQ(g.density(f.e).x, g.density(ref.e).x);
            EXPECT_EQ(g.covector(g.magnetic(f)).z, g.c * (g.alpha * ref.b.z));
            EXPECT_EQ(g.covector(g.electric(f)).z, g.c * (g.alpha * ref.e.z));
        }
        ++current;
        ++samples;
    }
};

struct CheckPair : CheckTrace {
    using TwoPlaneTrace = void;
};

template <bool Track>
void compareTraces() {
    Grid const grid{3, 6, 6, 2};
    auto const mesh = flatMesh(grid, 1);
    Dipole const dipole{0.05, 0.7};
    Magnetosphere plain(mesh, 0.1, dipole);
    auto single = plain, pair = plain;
    CheckTrace one;
    CheckPair two;
    two.marked = true;
    one.tracked = two.tracked = Track;
    double const dt = 0.5 * mesh.maxStep();
    plain.step<Track>(dt);
    single.step<Track>(dt, one);
    pair.step<Track>(dt, two);
    EXPECT_EQ(one.stages, 3);
    EXPECT_EQ(two.stages, 3);
    EXPECT_EQ(one.samples, Track ? 324 : 0);
    EXPECT_EQ(two.samples, Track ? 324 : 0);
    EXPECT_EQ(plain.time(), single.time());
    EXPECT_EQ(plain.time(), pair.time());
    compare(plain, single);
    compare(plain, pair);
}

TEST(Surface, MinimumRadialGrid) {
    compareTraces<false>();
    compareTraces<true>();
}



TEST(Surface, PrescribedMatchesAnalyticAndSampledDipole) {
    stellar::Setup s;
    s.mode = Mode::prescribed;
    auto const mesh = flatMesh(s.grid, 1);
    Dipole const dipole{0.05, 0};
    auto system = System::dipole(s, dipole);
    Magnetosphere reference(mesh, s.omega, dipole);
    auto sampled = Magnetosphere::fromPotential(mesh, s.omega,
        [&](Mesh const &m, int i, int j, int) {
            double const sine = std::sin(m.theta(j));
            return ffe::Vector{0, 0, (dipole.moment / m.point(i, j).r) * (sine * sine)};
        });
    for (int k = 0; k < 8; ++k) {
        auto const a = system.step<true>(system.maxStep());
        auto const b = reference.step<true>(system.maxStep());
        sampled.step(system.maxStep());
        EXPECT_NEAR(a.surface.energy, b.injected, 1.e-18);
        EXPECT_EQ(a.removed.energy, b.killingLoss);
        EXPECT_EQ(a.escaped.energy, b.escaped);
    }
    compare(reference, system.exterior());
    compare(reference, sampled);
    auto const d = system.diagnostics();
    EXPECT_EQ(d.maxSpinChange, 0.);
    EXPECT_EQ(d.change.angular, 0.);
    EXPECT_GT(std::abs(reference.flux(0).torque), 0.);
}

TEST(Surface, WindIsLoadedAndResponds) {
    stellar::Setup s;
    s.grid = {33, 10, 8, 2};
    s.shells = 16;
    auto live = System::wind(s);
    auto plain = System::wind(s);
    s.mode = Mode::prescribed;
    auto fixed = System::wind(s);
    EXPECT_EQ(fixed.mode(), Mode::prescribed);
    EXPECT_EQ(live.mode(), Mode::live);
    auto const initial = live.diagnostics();
    auto const torque = live.exterior().flux(0).torque;
    EXPECT_NEAR(torque, 8 * std::numbers::pi / 3 * 0.25 * 0.25 * s.omega, 1.e-5);
    stellar::Budget sum;
    for (int k = 0; k < 20; ++k) {
        double const dt = live.maxStep();
        sum += live.step<true>(dt);
        plain.step(dt);
        fixed.step(dt);
    }
    compare(live.exterior(), plain.exterior());
    auto const d = live.diagnostics();
    checkLive(d, sum);
    EXPECT_LT(d.change.angular, 0.);
    EXPECT_LT(d.change.energy, 0.);
    EXPECT_NEAR(d.star.angular - initial.star.angular, d.change.angular, 1.e-14);
    EXPECT_NEAR(d.star.energy - initial.star.energy, d.change.energy, 1.e-13);
    EXPECT_LT(live.omega(4), fixed.omega(4));
    EXPECT_LT(live.exterior().flux(0).power, fixed.exterior().flux(0).power);
    EXPECT_NE(live.exterior().fields(1, 4, 0).e.y, fixed.exterior().fields(1, 4, 0).e.y);
}

TEST(Surface, FloorAndZeroSpin) {
    stellar::Setup s;
    s.omega = 0;
    s.floor = 2;
    auto z = System::wind(s);
    auto const before = z.diagnostics();
    EXPECT_GT(before.initialFloor.energy, 0.);
    auto const b = run(z, 0.05);
    auto const d = z.diagnostics();
    EXPECT_NEAR(b.surface.angular, 0., 1.e-15);
    EXPECT_NEAR(d.change.energy, 0., 1.e-15);
    EXPECT_EQ(before.initialFloor.energy, d.initialFloor.energy);
    EXPECT_NEAR(d.maxSpinChange, 0., 1.e-14);
}

TEST(Surface, InvalidInput) {
    stellar::Setup s;
    auto system = System::wind(s);
    EXPECT_THROW(system.step(2 * system.maxStep()), std::invalid_argument);
    EXPECT_THROW(system.step(0), std::invalid_argument);
    EXPECT_THROW(Magnetosphere::fromPotential(flatMesh(s.grid, 1), 0.,
        [](Mesh const &, int, int, int) {
            return ffe::Vector{0, std::numeric_limits<double>::quiet_NaN(), 0};
        }), std::invalid_argument);
    s.shells = -1;
    EXPECT_THROW(System::wind(s), std::invalid_argument);
    s.shells = 3;
    s.floor = -1;
    EXPECT_THROW(System::dipole(s, {1., 0.}), std::invalid_argument);
}

Exchange residual(stellar::Diagnostics const &start, stellar::Diagnostics const &d, stellar::Budget const &b) {
    return {d.exterior.energy - start.exterior.energy + d.change.energy + b.escaped.energy + b.removed.energy,
        d.exterior.angular - start.exterior.angular + d.change.angular + b.escaped.angular + b.removed.angular};
}

// Compare the raw physical balance to independently integrated stage terms.
// Never substitute a closure remainder for one of the measured contributions.
struct RunBalance {
    Exchange change, numerical;
};

RunBalance traceBalance(stellar::Setup s, bool magnetic, double fraction, bool match = false) {
    auto system = magnetic ? System::magnetic(s, 0.005)
                           : System::dipole(s, {0.05, std::numbers::pi / 4});
    auto const initial = system.diagnostics();
    double const end = magnetic ? 0.5 : 0.1;
    stellar::Budget b;
    Balance parts;
    while (system.exterior().time() < end) {
        b += system.auditStep(std::min(end - system.exterior().time(), fraction * system.maxStep()), parts);
    }
    auto const d = system.diagnostics();
    checkLive(d, b);
    if (match) {
        auto plain = magnetic ? System::magnetic(s, 0.005)
                              : System::dipole(s, {0.05, std::numbers::pi / 4});
        auto const reference = run(plain, end, fraction);
        compare(system.exterior(), plain.exterior());
        EXPECT_EQ(plain.diagnostics().change.angular, d.change.angular);
        EXPECT_EQ(plain.diagnostics().change.energy, d.change.energy);
        EXPECT_EQ(reference.surface.angular, b.surface.angular);
        EXPECT_EQ(reference.surface.energy, b.surface.energy);
        EXPECT_EQ(reference.escaped.angular, b.escaped.angular);
        EXPECT_EQ(reference.escaped.energy, b.escaped.energy);
        EXPECT_EQ(reference.removed.angular, b.removed.angular);
        EXPECT_EQ(reference.removed.energy, b.removed.energy);
        EXPECT_EQ(reference.reaction.energy, b.reaction.energy);
        EXPECT_EQ(reference.reaction.angular, b.reaction.angular);
        EXPECT_EQ(reference.outgoing.energy, b.outgoing.energy);
        EXPECT_EQ(reference.outgoing.angular, b.outgoing.angular);
        auto fast = magnetic ? System::magnetic(s, 0.005)
                             : System::dipole(s, {0.05, std::numbers::pi / 4});
        while (fast.exterior().time() < end) {
            fast.step(std::min(end - fast.exterior().time(), fraction * fast.maxStep()));
        }
        compare(fast.exterior(), system.exterior());
        EXPECT_EQ(fast.diagnostics().change.angular, d.change.angular);
        EXPECT_EQ(fast.diagnostics().change.energy, d.change.energy);
    }
    auto const r = residual(initial, d, b);
    Exchange numerical;
    auto row = [&](char q, double Exchange::*member, double scale) {
        double const field = d.exterior.*member - initial.exterior.*member;
        numerical.*member = field + d.change.*member + b.outgoing.*member + b.removed.*member;
        double const defect = r.*member + b.reaction.*member - parts.conductor.*member
            - parts.penalty.*member - parts.poles.*member - parts.time.*member;
        std::cout << (s.surfaceInertia ? "reaction " : "balance ") << (magnetic ? "magnetic" : "tilted")
                  << " nr=" << s.grid.radial << " nt=" << s.grid.polar << " np=" << s.grid.azimuth
                  << " ratio=" << s.polarRatio << " cfl=" << fraction << ' ' << q
                  << " star=" << d.change.*member << " surface=" << b.surface.*member
                  << " field=" << field << " escaped=" << b.escaped.*member << " removed=" << b.removed.*member
                  << " outgoing=" << b.outgoing.*member << " raw=" << r.*member
                  << " numerical=" << numerical.*member << " reaction=" << b.reaction.*member
                  << " conductor=" << parts.conductor.*member << " penalty=" << parts.penalty.*member
                  << " poles=" << parts.poles.*member << " time=" << parts.time.*member
                  << " defect=" << defect << '\n';
        EXPECT_NEAR(b.outgoing.*member + parts.penalty.*member, b.escaped.*member, 2.e-12 * scale);
        EXPECT_LT(std::abs(defect), 2.e-12 * scale);
        if (s.surfaceInertia) {
            // Different constructions. One sees the actual post-blend
            // electric field, the other uses only input-stage rates.
            EXPECT_NEAR(b.reaction.*member, parts.conductor.*member, 1.e-5 * std::abs(b.surface.*member));
        } else {
            EXPECT_EQ(b.reaction.*member, 0.);
        }
    };
    row('K', &Exchange::energy, initial.exterior.energy);
    row('J', &Exchange::angular, s.grid.outer * initial.exterior.energy);
    return {d.change, numerical};
}

void matched(stellar::Setup s, bool magnetic, double fraction, bool checkStep = false) {
    auto const before = traceBalance(s, magnetic, fraction, checkStep);
    s.surfaceInertia = true;
    auto const after = traceBalance(s, magnetic, fraction, checkStep);
    EXPECT_NE(before.change.angular, after.change.angular);
    EXPECT_NE(before.change.energy, after.change.energy);
    if (s.grid.radial == (magnetic ? 65 : 49) && s.grid.polar == (magnetic ? 40 : 12)) {
        // Compare both evolutions with the same numerical boundary flux.
        EXPECT_LT(std::abs(after.numerical.energy), std::abs(before.numerical.energy));
        EXPECT_LT(std::abs(after.numerical.angular), std::abs(before.numerical.angular));
        EXPECT_LT(std::abs(after.numerical.energy), 0.05 * std::abs(after.change.energy));
        EXPECT_LT(std::abs(after.numerical.angular), 0.01 * std::abs(after.change.angular));
    }
}

TEST(Surface, StellarBalance) {
    for (bool magnetic : {false, true}) {
        stellar::Setup s;
        if (magnetic) {
            s.omega = 0.01509;
            s.grid.outer = 36;
        }
        for (double fraction : {1., 0.5, 0.25}) {
            matched(s, magnetic, fraction, fraction == 1);
        }
        for (int n : {1, 2, 4}) {
            if (magnetic) {
                s.grid = {16 * n + 1, 10 * n, 8, 36};
            } else {
                if (n == 2) {
                    continue;    // default grid already measured
                }
                s.grid = {12 * n + 1, 12, 12, 2};
            }
            matched(s, magnetic, 1);
        }
    }
}

TEST(Surface, AngularBalance) {
    stellar::Setup s;
    for (int n : {24, 48}) {
        s.grid = {49, n, 12, 2};
        matched(s, false, 1);
    }
    s.grid = {25, 12, 12, 2};
    s.polarRatio = 3;
    matched(s, false, 1, true);
}

TEST(Surface, ReactionRequiresLiveStar) {
    stellar::Setup s;
    s.mode = Mode::prescribed;
    auto base = System::wind(s);
    s.surfaceInertia = true;
    auto prescribed = System::wind(s);
    auto const a = run(base, 0.05);
    auto const b = run(prescribed, 0.05);
    compare(base.exterior(), prescribed.exterior());
    EXPECT_EQ(a.surface.energy, b.surface.energy);
    EXPECT_EQ(a.outgoing.angular, b.outgoing.angular);
    EXPECT_EQ(b.reaction.energy, 0.);
    EXPECT_EQ(b.reaction.angular, 0.);
}

void auditDipole(System &system, double end) {
    auto const initial = system.diagnostics();
    auto const b = run(system, end);
    auto const d = system.diagnostics();
    checkLive(d, b);
    EXPECT_GT(b.surface.angular, 0.);
    auto const r = residual(initial, d, b);
    auto const grid = system.exterior().mesh().grid();
    auto row = [&](char q, double star, double field, double transfer, double escaped, double removed, double error) {
        std::cout << "nr=" << grid.radial << " nt=" << grid.polar << ' ' << q << " star=" << star
                  << " field=" << field << " transfer=" << transfer << " escaped=" << escaped
                  << " removed=" << removed << " residual=" << error << '\n';
    };
    row('K', d.change.energy, d.exterior.energy - initial.exterior.energy, b.surface.energy, b.escaped.energy,
        b.removed.energy, r.energy);
    row('J', d.change.angular, d.exterior.angular - initial.exterior.angular, b.surface.angular, b.escaped.angular,
        b.removed.angular, r.angular);
}

TEST(Surface, AlignedTiltAndReversedSpin) {
    for (double tilt : {0., 0.7}) {
        stellar::Setup s;
        auto forward = System::dipole(s, {0.05, tilt});
        s.omega *= -1;
        auto reverse = System::dipole(s, {0.05, tilt});
        auto const a = run(forward, 0.07);
        auto const b = run(reverse, 0.07);
        checkLive(forward.diagnostics(), a);
        checkLive(reverse.diagnostics(), b);
        EXPECT_GT(a.surface.energy, 0.);
        EXPECT_NEAR(a.surface.angular, -b.surface.angular, 1.e-17);
        EXPECT_NEAR(a.surface.energy, b.surface.energy, 1.e-17);
    }
    for (int nr : {13, 25, 49}) {
        stellar::Setup s;
        s.grid.radial = nr;
        auto tilted = System::dipole(s, {0.05, std::numbers::pi / 4});
        auditDipole(tilted, 0.1);
    }
}

TEST(Surface, MagneticEquilibrium) {
    for (int scale : {1, 2, 4}) {
        stellar::Setup s;
        s.grid = {16 * scale + 1, 10 * scale, 8, 36};
        s.omega = 0.01509;
        auto system = System::magnetic(s, 0.005);
        auto const &g = system.exterior().mesh().point(0, 2);
        EXPECT_LT(g.alpha, 1.);
        EXPECT_NE(g.beta, 0.);
        EXPECT_NE(g.tilt, 0.);
        auditDipole(system, 0.5);
    }
}

TEST(Surface, RestrictedTraction) {
    for (int ratio : {2, 3}) {
        stellar::Setup s;
        s.polarRatio = ratio;
        auto system = System::dipole(s, {0.05, 0.7});
        auto const b = run(system, 0.05);
        checkLive(system.diagnostics(), b);
        EXPECT_EQ(system.omega(0), system.omega(ratio - 1));
        EXPECT_NE(system.omega(0), system.omega(ratio));
    }
    stellar::Setup invalid;
    invalid.polarRatio = 5;
    EXPECT_THROW(System::wind(invalid), std::invalid_argument);
}

// Keep the geometric test independent of the stationary shell. Use densitized
// fields with zero spatial curls and exactly zero transport current.
TEST(Surface, EvolvingCurrentAndStress) {
    using namespace fo_ccz4;
    auto g = minkowski();
    g[at(0, 1)] = 0.125;
    Electromagnetic const f(g, {0, 0.25, 0}, {1, 0, 0});
    auto const j = f.current(g, 0.4, {}, {});
    EXPECT_DOUBLE_EQ(j[0], -0.0625);
    EXPECT_DOUBLE_EQ(j[1], 0.);
    EXPECT_DOUBLE_EQ(j[2], -0.1);
    auto rate = rhs(g, {});
    double const ebRate = 0.25 * rate[metric(0, 1)] - j[0];
    EXPECT_NEAR(ebRate, 0., 1.e-15);
    Parameters p;
    p.frozenShift = false;
    State stress{};
    f.addSource(stress, p);
    double const factor = 8 * std::numbers::pi;
    EXPECT_NEAR(stress[K], -factor * 17. / 32, 1.e-14);
    EXPECT_NEAR(stress[theta], -factor * 17. / 32, 1.e-14);
    EXPECT_NEAR(stress[gammaHat + 2], factor / 2, 1.e-14);
    EXPECT_EQ(stress[driver + 2], stress[gammaHat + 2]);
    EXPECT_NEAR(stress[at(0, 0)] + stress[at(1, 1)] + stress[at(2, 2)], 0., 1.e-14);
    EXPECT_NEAR(stress[at(0, 0)] - stress[at(2, 2)], factor, 1.e-14);
    EXPECT_NEAR(stress[at(1, 1)] - stress[at(2, 2)], factor / 16, 1.e-14);
}

TEST(Surface, MagneticExpansion) {
    using namespace fo_ccz4;
    // Bianchi I data with B parallel to z and isotropic initial expansion.
    constexpr double field = 0.05, pi = std::numbers::pi;
    auto measure = [&](int steps) {
        auto g = minkowski();
        g[K] = -std::sqrt(12 * pi) * field;
        double const dt = 0.8 / steps;
        double work = 0;
        for (int n = 0; n < steps; ++n) {
            auto const base = g;
            for (double w : {1., 0.25, 2. / 3}) {
                Electromagnetic const f(g, {}, {0, 0, field});
                auto rate = rhs(g, {});
                f.addSource(rate);
                work += dt * (w == 2. / 3 ? 2. / 3 : 1. / 6) * f.geometricWork(g);
                for (std::size_t i = 0; i < g.size(); ++i) {
                    g[i] = (1 - w) * base[i] + w * (g[i] + dt * rate[i]);
                }
            }
            project(g);
        }
        Electromagnetic const f(g, {}, {0, 0, field});
        auto const residual = constraints(g, {});
        double const h = residual.hamiltonian - 16 * pi * f.energy;
        double const balance = f.energy * f.volume - 0.5 * field * field - work;
        EXPECT_GT(f.volume, 1.);
        EXPECT_LT(g[metric(2, 2)], g[metric(0, 0)]);
        EXPECT_NEAR(g[metric(0, 0)], g[metric(1, 1)], 1.e-14);
        EXPECT_LT(work, 0.);
        EXPECT_NEAR(residual.momentum[0], 0., 1.e-14);
        std::cout << "expansion steps=" << steps << " H=" << h << " dE=" << balance << '\n';
        return std::pair{std::abs(h), std::abs(balance)};
    };
    auto const a = measure(8), b = measure(16), c = measure(32);
    EXPECT_LT(b.first, 0.2 * a.first);
    EXPECT_LT(c.first, 0.2 * b.first);
    EXPECT_LT(b.second, 0.2 * a.second);
    EXPECT_LT(c.second, 0.2 * b.second);
}

// Independently form the physical stress using the full Valencia flux in
// the orthonormal frame. Include both the oblate normal and frame dragging.
TEST(Surface, ValenciaTraction) {
    auto const flat = fo_ccz4::minkowski();
    Point const g{8., 0.76, -0.07, 0.2, 10., 6., 0.13};
    constexpr double omega = 0.02;
    double const v = (g.c * omega + g.beta) / g.alpha;
    for (double polarity : {-1., 1.}) {
        ffe::Vector const b{0.2 * polarity, 0.07, -0.17};
        ffe::Fields const f{{v * b.y, -v * b.x, 0}, b};
        auto const flux = outward(g, f);
        grmhd::Primitive const q{0.1, {0, 0, v}, 0.01, {b.x, b.y, b.z}, 0};
        auto const u = grmhd::fromPrimitive(flat, q, 2);
        grmhd::Point const gas(flat, u, 2);
        auto const x = gas.flux(flat, u, 0), y = gas.flux(flat, u, 1);
        double const area = g.b * g.c;
        double const torque = g.alpha * g.c * area * (x[2] - g.tilt * y[2]);
        double const power = g.alpha * g.alpha * area *
            (x[grmhd::tau] - g.tilt * y[grmhd::tau]) - g.beta * torque / g.c;
        EXPECT_NEAR(flux.torque, torque, 2.e-14);
        EXPECT_NEAR(flux.power, power, 1.e-15);
        EXPECT_NEAR(power, omega * torque, 1.e-15);
    }
}

// A weak, outgoing Michel state loads initially untwisted matter. Before
// curvature or the back wall matters, planar impedance matching predicts
// the velocity at the discontinuity. Sample actual coupled traces.
TEST(Surface, EarlyReflectionAndBalance) {
    constexpr double flux = 0.5;
    double const va = flux / std::sqrt(1.2 + flux * flux);
    double const ratio = (1 - va) / (1 + va);
    Exchange previous{1, 1};
    double heat0 = 0, torque0 = 0, delta = 0;
    for (int n : {12, 24, 48, 96, 192}) {
        stellar::Setup s;
        s.grid = {n + 1, 6, 6, 1.25};
        s.shells = 2 * n;
        s.omega = 0.002;
        auto system = System::wind(s, flux);
        auto const initial = system.diagnostics();
        auto sum = run(system, 0.04);
        double const early = 2 * system.omega(2) / s.omega - 1;
        // Keep the original split step and sample every accepted endpoint.
        auto d = system.diagnostics();
        auto r = residual(initial, d, sum);
        auto const first = sum;
        stellar::Budget second;
        Exchange integral;
        while (system.exterior().time() < 0.08) {
            double const dt = std::min(0.08 - system.exterior().time(), system.maxStep());
            second += system.step<true>(dt);
            sum = first;
            sum += second;
            d = system.diagnostics();
            auto const next = residual(initial, d, sum);
            integral.energy += 0.5 * dt * (r.energy * r.energy + next.energy * next.energy);
            integral.angular += 0.5 * dt * (r.angular * r.angular + next.angular * next.angular);
            r = next;
        }
        checkLive(d, sum);
        double const reflected = 2 * system.omega(2) / s.omega - 1;
        double const heat = d.thermalExcess - initial.thermalExcess;
        double const cells = va * 0.08 * n / 0.25;
        Exchange const rms{std::sqrt(integral.energy / 0.04) / std::abs(sum.surface.energy),
            std::sqrt(integral.angular / 0.04) / std::abs(sum.surface.angular)};
        double const endpoint = std::abs(r.energy / sum.surface.energy) + std::abs(r.angular / sum.surface.angular);
        std::cout << "n=" << n << " earlier=" << early << " amplitude=" << reflected << " planar=" << ratio
                  << " torque=" << sum.surface.angular / 0.08 << " dE=" << r.energy << " dJ=" << r.angular
                  << " heat=" << heat << " endpoint=" << endpoint << " cells=" << cells
                  << " rmsK=" << rms.energy << " rmsJ=" << rms.angular << '\n';
        EXPECT_GT(heat, 0.);
        EXPECT_LT(endpoint, 1.);
        if (n == 48) {
            EXPECT_NEAR(reflected, ratio, 0.06);
        }
        if (cells >= 6) {
            EXPECT_LT(rms.energy, previous.energy);
            EXPECT_LT(rms.angular, previous.angular);
            previous = rms;
            if (cells >= 12) {
                EXPECT_LT(heat, heat0);
            }
            heat0 = heat;
        }
        if (n >= 48) {
            EXPECT_LT(std::abs(torque0 - sum.surface.angular), delta);
        }
        delta = std::abs(torque0 - sum.surface.angular);
        torque0 = sum.surface.angular;
    }
}

TEST(Surface, AngularQuadratureAndFieldPolarity) {
    stellar::Setup s;
    s.shells = 8;
    double const analytic = 8 * std::numbers::pi / 3 * 0.25 * 0.25 * s.omega;
    double previous = 1;
    for (int n : {6, 12, 24}) {
        s.grid = {13, n, 6, 1.5};
        auto a = System::wind(s, 0.25);
        auto b = System::wind(s, -0.25);
        double const error = std::abs(a.exterior().flux(0).torque - analytic);
        EXPECT_LT(error, 0.1 * previous);
        previous = error;
        auto const x = run(a, 0.04);
        auto const y = run(b, 0.04);
        EXPECT_EQ(x.surface.angular, y.surface.angular);
        EXPECT_EQ(x.surface.energy, y.surface.energy);
        EXPECT_EQ(a.omega(n / 2), b.omega(n / 2));
        std::cout << "nt=" << n << " initial error=" << error
                  << " mean torque=" << x.surface.angular / 0.04 << '\n';
    }
}

TEST(Surface, IndependentTimeAndBoxControls) {
    stellar::Setup s;
    s.grid = {17, 8, 8, 1.5};
    s.shells = 8;
    auto a = System::wind(s), b = System::wind(s), c = System::wind(s);
    double const ta = run(a, 0.06).surface.angular;
    double const tb = run(b, 0.06, 0.5).surface.angular;
    double const tc = run(c, 0.06, 0.25).surface.angular;
    std::cout << "dt torque differences " << ta - tb << ' ' << tb - tc << '\n';
    EXPECT_LT(std::abs(tb - tc), 0.3 * std::abs(ta - tb));
    s.grid.radial = 33;
    s.grid.outer = 2.;
    auto large = System::wind(s);
    EXPECT_NEAR(run(large, 0.06).surface.angular, ta, 1.e-13);
}

// A prescribed voltage tests the policy contract without a kinetic solver.
// Enforcing ideal E.B after the patch would erase this exact signal.
struct Voltage {
    double limit;
    int calls{};
    double maxStep(gap::Site const &) const { return limit; }
    gap::Return advance(gap::Drive const &drive) {
        ++calls;
        gap::Return r;
        r.voltage = 0.002 * drive.length;
        return r;
    }
};

void volumeStages(bool inertia) {
    stellar::Setup s;
    s.grid = {9, 6, 6, 2};
    s.shells = 5;
    s.surfaceInertia = inertia;
    auto star = System::wind(s);
    auto &m = star.exterior();
    auto const dt = 0.25 * star.maxStep();
    gap::Patches<Voltage> sites(m);
    for (int i : {1, 7}) {
        sites.add(gap::Site(m, {i, 2, 1}, {1., 1.}, s.omega, 2.), {dt});
    }
    EXPECT_THROW(star.step<true>(2 * dt, sites), std::invalid_argument);
    EXPECT_EQ(m.time(), 0.);
    EXPECT_EQ(star.omega(2), s.omega);
    auto const b = star.step<true>(dt, sites);
    EXPECT_NEAR(star.diagnostics().change.angular, -b.surface.angular, 1.e-16);
    EXPECT_NEAR(star.diagnostics().change.energy, -b.surface.energy, 1.e-16);
    EXPECT_LT(star.omega(2), s.omega);
    if (inertia) {
        EXPECT_NE(b.reaction.angular, 0.);
        EXPECT_NE(b.reaction.energy, 0.);
        EXPECT_GT(b.outgoing.energy, 0.);
        EXPECT_GT(b.outgoing.angular, 0.);
    }
    for (std::size_t k = 0; k < sites.size(); ++k) {
        auto const &site = sites[k];
        EXPECT_EQ(site.backend.calls, 1);
        auto const cell = site.site.cell;
        auto const f = m.fields(cell.i, cell.j, cell.k);
        auto const &g = m.mesh().point(cell.i, cell.j);
        EXPECT_NEAR(dot(f.e, gap::Axis::from(g, f.b).s), 0.002, 1.e-15);
        auto const side = m.fields(cell.i, cell.j, cell.k + 1);
        EXPECT_NEAR(dot(side.e, side.b), 0., 1.e-15);
    }
    EXPECT_LT(m.diagnostics().maxDivB, 1.e-12);
    auto other = System::wind(s);
    EXPECT_THROW(other.step(dt, sites), std::invalid_argument);
    EXPECT_EQ(other.omega(2), s.omega);
    EXPECT_DOUBLE_EQ(other.exterior().time(), 0.);
    gap::Patches<Voltage> untracked(other.exterior());
    for (int i : {1, 7}) {
        untracked.add(gap::Site(other.exterior(), {i, 2, 1}, {1., 1.}, s.omega, 2.), {dt});
    }
    other.step(dt, untracked);
    compare(m, other.exterior());
    EXPECT_EQ(star.diagnostics().change.angular, other.diagnostics().change.angular);
    EXPECT_EQ(star.diagnostics().change.energy, other.diagnostics().change.energy);
}

TEST(Surface, VolumeStages) {
    volumeStages(false);
}

TEST(Surface, ReactionWithVolume) {
    volumeStages(true);
}

TEST(Surface, EmptyVolumePreservesBothConductors) {
    stellar::Setup s;
    s.grid = {9, 6, 6, 2};
    s.shells = 5;
    Dipole const dipole{0.05, 0.6};
    auto a = System::dipole(s, dipole), b = System::dipole(s, dipole);
    gap::Patches<Voltage> sites(a.exterior());
    Magnetosphere fixed(flatMesh(s.grid, 1), s.omega, dipole);
    Magnetosphere control(flatMesh(s.grid, 1), s.omega, dipole);
    gap::Patches<Voltage> empty(fixed);
    auto const dt = a.maxStep();
    for (int k = 0; k < 4; ++k) {
        a.step(dt, sites);
        b.step(dt);
        auto const x = fixed.stepVolume<true>(dt, empty);
        auto const y = control.step<true>(dt);
        EXPECT_EQ(x.injected, y.injected);
        EXPECT_EQ(x.escaped, y.escaped);
        EXPECT_EQ(x.killingLoss, y.killingLoss);
    }
    compare(a.exterior(), b.exterior());
    compare(fixed, control);
    empty.add(gap::Site(fixed, {1, 1, 2}, {1., 1.}, s.omega, 2.), {dt});
    fixed.stepVolume(dt, empty);
    EXPECT_EQ(empty[0].backend.calls, 1);
}

}    // namespace
