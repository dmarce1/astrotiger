#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "coord/modal_hydro.hpp"
#include "coord/outer_transport.hpp"

namespace {

namespace cf = coord::forest;
using coord::outer::FiniteShell;
using coord::outer::RadialTransport;
using coord::outer::shells;
using Rule = dg_detail::Rule<20, Quadrature::gaussLegendre>;
constexpr double eps = std::numeric_limits<double>::epsilon();
constexpr double sphere = 4 * std::numbers::pi;

TEST(ShellForest, ConnectedBall) {
    auto domain = shells(FiniteShell(2, 8), 2, 0.5);
    ASSERT_EQ(domain.mesh.roots(), 19u);
    ASSERT_EQ(domain.roots.size(), 19u);
    // Refine the three positive wedges in the first shell. This leaves
    // angular flips and both directions of coarse/fine radial contacts.
    std::vector<int> levels(19);
    levels[7] = levels[9] = levels[11] = 1;
    auto leaves = cf::uniform<3>(levels);
    int boundaries = 0, radial = 0, flipped = 0, hanging = 0;
    cf::plan(
        domain.mesh, leaves,
        [&](cf::Mortar<3> const &m) {
            auto const &left = leaves[m.owner];
            auto const &right = leaves[m.peer];
            auto const &a = domain.roots[left.root];
            auto const &b = domain.roots[right.root];
            bool const onSphere = m.rootSeam && left.root && right.root && m.ownerFace < 2;
            if (onSphere) {
                ++radial;
                hanging += m.tile >= 0;
                EXPECT_EQ(m.peerFace, 1 - m.ownerFace);
                EXPECT_EQ(m.orientation, cf::Orientation<3>{});
            }
            if (left.root && right.root && m.orientation.axis[1] < 0)
                ++flipped;
            for (double u : {-1., -0.25, 1.}) {
                for (double v : {-1., 0.625, 1.}) {
                    auto const p = cf::ownerPoint(m, left, a, {u, v});
                    auto const q = cf::peerPoint(m, right, b, {u, v});
                    auto const n = p.unitNormal();
                    auto const other = q.unitNormal();
                    double const r = std::hypot(p.x[0], p.x[1], p.x[2]);
                    for (int d = 0; d < 3; ++d) {
                        EXPECT_NEAR(p.x[d], q.x[d], 64 * eps * r);
                        EXPECT_NEAR(p.area[d], -q.area[d], 64 * eps * p.measure());
                        EXPECT_NEAR(n[d], -other[d], 64 * eps);
                        if (onSphere) {
                            EXPECT_NEAR(n[d], (m.ownerFace ? 1 : -1) * p.x[d] / r, 64 * eps);
                        }
                    }
                }
            }
        },
        [&](cf::Index, cf::RootFace f) {
            ++boundaries;
            EXPECT_GE(f.root, 13u);
            EXPECT_EQ(f.face, 1);
        });
    EXPECT_EQ(boundaries, 6);
    EXPECT_EQ(radial, 30);
    EXPECT_EQ(hanging, 24);
    EXPECT_GT(flipped, 0);

    // Independently integrate the mapped Jacobian in each region.
    std::array<double, 3> volume{};
    for (cf::Index id = 0; id < domain.mesh.roots(); ++id) {
        auto const &root = domain.roots[id];
        int const region = id == 0 ? 0 : (id - 1) / 6;
        volume[region] += coord::cellMeasure<Rule>(root, {});
        if (region == 0)
            continue;
        double const width = region == 1 ? 2. : 4.;
        for (double u : {-1., 0., 0.75}) {
            auto const g = coord::evaluate(root, {}, {0.375, u, 1.});
            EXPECT_NEAR(g.inverseNormalScale(0) * width, 2., 32 * eps);
        }
    }
    for (int j = 0; j < 3; ++j) {
        double const exact = sphere * std::array{8., 56., 448.}[j] / 3;
        EXPECT_NEAR(volume[j], exact, 512 * eps * exact);
    }

    // Nonzero transverse flux through wedge seams, using the unmodified 03 operator.
    using Op = coord::modal::Operator<3, 2, coord::modal::Advection<3>>;
    Op const op(domain.mesh, std::move(domain.roots), std::move(leaves), {{{0.5, -0.25, 0.125}}});
    Op::Field u(op.size());
    for (auto &cell : u)
        cell[0][0] = 1;
    Op::Scratch work;
    auto const step = op.advance(u, work, 0., 1., 0.4,
        [](auto, auto const &, double, auto const &) { return Op::State{1}; });
    EXPECT_GT(step.dt, 0);
    EXPECT_EQ(step.retries, 0);
    EXPECT_NEAR(step.boundary[0], 0., 1024 * eps * sphere * 64 * step.dt);
    for (auto const &cell : u)
        for (int k = 0; k < Op::Cell::count; ++k)
            ASSERT_NEAR(cell[k][0], k == 0 ? 1. : 0., 2048 * eps);
}

TEST(ShellForest, FiniteInnerAndOuterFaces) {
    auto const domain = shells(FiniteShell(2, 8), 3);
    ASSERT_EQ(domain.roots.size(), 18u);
    auto const leaves = cf::uniform<3>(std::vector<int>(18, 1));
    std::array<double, 2> areas{};
    std::array<int, 2> counts{};
    cf::plan(
        domain.mesh, leaves, [](auto const &) {},
        [&](cf::Index i, cf::RootFace f) {
            ASSERT_TRUE(f.face == 0 || f.face == 1);
            auto const &root = domain.roots[f.root];
            auto const box = cf::bounds(leaves[i]);
            areas[f.face] += coord::faceMeasure<Rule>(root, box, f.face);
            ++counts[f.face];
            auto const p = coord::facePoint(root, box, f.face, {0.25, -0.75});
            auto const n = p.unitNormal();
            for (int d = 0; d < 3; ++d)
                EXPECT_NEAR(p.x[d], (f.face ? 8 : -2) * n[d], 64 * eps);
        });
    for (int f = 0; f < 2; ++f) {
        EXPECT_EQ(counts[f], 24);
        double const area = sphere * (f ? 64 : 4);
        EXPECT_NEAR(areas[f], area, 64 * eps * area);
    }
}

TEST(ShellForest, SetupAndCfl) {
    FiniteShell const shell(2, 4);
    EXPECT_THROW(shells(shell, 0), std::invalid_argument);
    EXPECT_THROW(shells(shell, 1, 2), std::invalid_argument);
    EXPECT_THROW(shells(shell, std::numeric_limits<int>::max()), std::invalid_argument);
    EXPECT_THROW(RadialTransport(shell, 2, 15, 1), std::invalid_argument);
    EXPECT_THROW(RadialTransport(shell, 2, 0, 0), std::invalid_argument);
    RadialTransport flow(shell, 1, 1, 2);
    EXPECT_EQ(flow.maxDt(), 0.5);
    auto const source = [](cf::Index i, double t) { return i + 1. + t; };
    EXPECT_THROW(flow.advance(0, 0.50001, source), std::invalid_argument);
    std::array<double, 2> incomplete{};
    EXPECT_THROW(flow.advance(0, 0.25, source, incomplete), std::invalid_argument);
    EXPECT_EQ(flow.energy(), 0);
    // CFL one shifts exactly one leaf. The earlier part of the inflow is farther out.
    auto const initial = flow.advance(0, 0.5, source);
    EXPECT_EQ(initial.escaped, 0);
    auto const second = flow.advance(0.5, 0.5, source);
    EXPECT_EQ(second.escaped, 0);
    auto const u = flow.state();
    ASSERT_EQ(u.size(), 48u);
    for (cf::Index i = 0; i < u.size(); i += 2) {
        EXPECT_NEAR(u[i].mean, i + 1.75, 64 * eps);
        EXPECT_NEAR(u[i + 1].mean, i + 1.25, 64 * eps);
        EXPECT_NEAR(u[i + 1].slope, -0.25, 64 * eps);
    }
    EXPECT_DOUBLE_EQ(flow.advance(1, 0.5, source).escaped, initial.injected);
}

TEST(ShellPulse, OneIlluminatedColumn) {
    RadialTransport flow(FiniteShell(2, 4), 3, 2, 2);
    // Root 3, Morton (0,1,2). Its angular footprint is [-1/2,0] x [0,1/2].
    constexpr cf::Index pixel = 3 * 64 + 34;
    double const omega = std::atan(0.25 / std::sqrt(1.5));
    double const dt = flow.maxDt();
    double transmitted = 0;
    for (int k = 0; k < 48; ++k) {
        auto const budget =
            flow.advance(k * dt, dt, [](cf::Index i, double) { return i == pixel ? 1. : 0.; });
        EXPECT_NEAR(budget.injected, 2 * dt * omega, 64 * eps * dt);
        transmitted += budget.escaped;
    }
    EXPECT_GT(transmitted, 0);
    EXPECT_NEAR(transmitted + flow.energy(), 96 * dt * omega, 128 * eps);
    // Only the same angular pixel in each layer can receive this signal.
    auto const u = flow.state();
    int lit = 0;
    for (cf::Index i = 0; i < u.size(); ++i) {
        bool const expected = ((i % (6 * 64)) & ~9u) == pixel;
        ASSERT_EQ(u[i].mean > 0, expected);
        lit += expected;
    }
    EXPECT_EQ(lit, 12);
}

constexpr double speed = 2;    // Dimensionless transport speed.
constexpr double exactEnergy = speed * sphere * 128 / 315;

double pulse(double time) {
    double const shape = std::max(0., 4 * time * (1 - time));
    return shape * shape * shape * shape;
}

struct Norms {
    double l1 = 0, l2 = 0, volume = 0;

    void add(double error, double weight) {
        l1 += std::abs(error) * weight;
        l2 += error * error * weight;
        volume += weight;
    }
    void finish() {
        l1 /= volume;
        l2 = std::sqrt(l2 / volume);
    }
};

// Physical E errors when the peak is at r=3. Every fourth radial leaf
// begins a new root. Include both sides of those seams in the second norm.
std::array<Norms, 2> spatialErrors(RadialTransport const &flow) {
    std::array<Norms, 2> result{};
    std::size_t k = 0;
    flow.visit([&](auto, double a, double b, double omega, auto q) {
        EXPECT_GE(q.mean, std::abs(q.slope));
        bool const seam =
            (k % 4 == 0 && a > flow.faces().front()) || (k % 4 == 3 && b < flow.faces().back());
        ++k;
        using Gauss = dg_detail::Rule<8, Quadrature::gaussLegendre>;
        for (std::size_t j = 0; j < Gauss::nodes.size(); ++j) {
            double const z = double(Gauss::nodes[j]);
            double const r = a + 0.5 * (b - a) * (1 + z);
            double const exact = pulse(1 - (r - 2) / speed);
            double const error = (q.mean + z * q.slope - exact) / (r * r);
            double const weight = omega * 0.5 * (b - a) * double(Gauss::weights[j]) * r * r;
            result[0].add(error, weight);
            if (seam)
                result[1].add(error, weight);
        }
    });
    EXPECT_NEAR(result[0].volume, sphere * 56 / 3, 2048 * eps * sphere * 56 / 3);
    for (auto &norm : result)
        norm.finish();
    return result;
}

struct Observer {
    double energy = 0, first = 0, second = 0, error = 0;
    double peak = 0, peakTime = 0, left = 0, previous = 0;

    void add(double t, double dt, double amount, double exactTime) {
        double const normalized = amount / (dt * speed * sphere);
        energy += amount;
        first += (t - exactTime) * amount;
        second += (t - exactTime) * (t - exactTime) * amount;
        error += dt * std::abs(normalized - pulse(t - exactTime + 0.5));
        // Interpolate a local maximum from three consecutive interval averages.
        if (previous > left && previous >= normalized) {
            double const slope = 0.5 * (normalized - left);
            double const shift = slope / (2 * previous - left - normalized);
            double const height = previous + 0.5 * shift * slope;
            if (height > peak) {
                peak = height;
                peakTime = t + dt * (shift - 1);
            }
        }
        left = previous;
        previous = normalized;
    }
};

struct Errors {
    std::array<Norms, 2> spatial;
    std::array<Observer, 3> signal{};
};

Errors propagate(int layers) {
    RadialTransport near(FiniteShell(2, 4), layers, 2, speed);
    RadialTransport far(FiniteShell(2, 8), 2 * layers, 2, speed);
    int const n = 4 * layers;
    EXPECT_EQ(near.faces().size(), n + 1u);
    EXPECT_EQ(far.faces().size(), 2 * n + 1u);
    EXPECT_EQ(near.state().size(), 96u * n);
    double const limit = 2 * std::expm1(std::numbers::ln2 / layers) / (4 * speed);
    EXPECT_NEAR(near.maxDt(), limit, 4 * eps);
    EXPECT_NEAR(far.maxDt(), limit, 4 * eps);
    // The observers are fixed physical spheres, including the short domain's exit.
    std::array const face{n / 2, 3 * n / 4, n};
    std::array const radius{2 * std::numbers::sqrt2, 2 * std::exp2(0.75), 4.};
    std::array<double, 3> arrival{};
    for (int j = 0; j < 3; ++j) {
        EXPECT_NEAR(near.faces()[face[j]], radius[j], 8 * eps);
        EXPECT_NEAR(far.faces()[face[j]], radius[j], 8 * eps);
        arrival[j] = 0.5 + (radius[j] - 2) / speed;
    }
    auto const inflow = [](auto, double time) { return pulse(time); };
    int const steps = 2 * int(std::ceil(0.5 / (0.85 * std::min(near.maxDt(), far.maxDt()))));
    double const dt = 1. / steps;
    std::vector<double> small(n + 1), large(2 * n + 1);
    double injected = 0, escaped = 0, extended = 0, influence = 0, budget = 0;
    Errors errors{};
    for (int step = 0; step < 5 * steps / 2; ++step) {
        double const t = step * dt;
        auto const a = near.advance(t, dt, inflow, small);
        auto const b = far.advance(t, dt, inflow, large);
        injected += a.injected;
        escaped += a.escaped;
        extended += b.escaped;
        EXPECT_EQ(a.injected, b.injected);
        EXPECT_EQ(a.escaped, small.back());
        for (int j = 0; j < 3; ++j) {
            errors.signal[j].add(t + dt / 2, dt, small[face[j]], arrival[j]);
            influence = std::max(
                influence, std::abs(small[face[j]] - large[face[j]]) / (dt * speed * sphere));
        }
        if (step + 1 == steps)
            errors.spatial = spatialErrors(near);
        // Audit while the pulse straddles the short exit as well as after passage.
        if (step + 1 == 3 * steps / 2) {
            EXPECT_NEAR(escaped, 0.5 * exactEnergy, exactEnergy / (n * n));
            budget = std::max(std::abs(near.energy() + escaped - injected),
                std::abs(far.energy() + extended - injected));
        }
    }
    double const remaining = near.energy(), retained = far.energy();
    budget = std::max({budget, std::abs(remaining + escaped - injected),
        std::abs(retained + extended - injected)});
    EXPECT_LT(budget, 2048 * eps * exactEnergy);
    EXPECT_LT(influence, 2048 * eps);
    EXPECT_NEAR(injected, exactEnergy, 1e-7 * exactEnergy);
    EXPECT_LT(remaining, 1e-9 * exactEnergy);
    EXPECT_LT(extended, 1e-9 * exactEnergy);
    EXPECT_NEAR(escaped, retained, 2e-9 * exactEnergy);
    std::cout << std::setprecision(11) << "radial cells=" << n << " dt=" << dt
              << " maxDt=" << near.maxDt() << " input=" << injected << " short exit=" << escaped
              << " left=" << remaining << " long exit=" << extended << " budget=" << budget
              << " influence=" << influence << '\n';
    for (auto const &norm : errors.spatial)
        std::cout << "volume=" << norm.volume << " L1=" << norm.l1 << " L2=" << norm.l2 << '\n';
    for (int j = 0; j < 3; ++j) {
        auto const &signal = errors.signal[j];
        double const offset = signal.first / signal.energy;
        double const width = std::sqrt(signal.second / signal.energy - offset * offset);
        double const phase = signal.peakTime - arrival[j];
        std::cout << "r=" << radius[j] << " peak time=" << signal.peakTime << " phase=" << phase
                  << " peak=" << signal.peak << " width=" << width << " centroid error=" << offset
                  << " signal L1=" << signal.error << '\n';
        EXPECT_NEAR(signal.energy, injected, 1e-9 * exactEnergy);
        EXPECT_NEAR(signal.peak, 1, 2. / (n * n));
        EXPECT_NEAR(phase, 0, 0.1 / (n * n));
        EXPECT_NEAR(width, 0.5 / std::sqrt(11.), 0.5 / (n * n));
        EXPECT_LT(signal.error, 1.5 / (n * n));
    }
    return errors;
}

TEST(ShellPulse, ConvergenceAndBoundaryDependence) {
    Errors previous{};
    for (int layers : {8, 16, 32}) {
        auto const current = propagate(layers);
        if (layers > 8) {
            for (int j = 0; j < 2; ++j) {
                EXPECT_GT(previous.spatial[j].l1, 3 * current.spatial[j].l1);
                EXPECT_GT(previous.spatial[j].l2, 3 * current.spatial[j].l2);
            }
            for (int j = 0; j < 3; ++j)
                EXPECT_GT(previous.signal[j].error, 3 * current.signal[j].error);
        }
        previous = current;
    }
}

}    // namespace
