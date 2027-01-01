// Prescribed fields with real LLF fluxes, RK stages and synchronized transfers.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/gravity_modal.hpp"
#include "coord/gravity_reference.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace grav = coord::gravity_reference;
namespace ca = coord::adaptivity;
using cf::Index;
using Coupling = grav::Prescribed<2, 2>;
using Op = Coupling::Op;
using State = Op::State;
using Field = Op::Field;
using Vec = Point<2>;
using CheckRule = dg_detail::Rule<18, Quadrature::gaussLegendre>;

constexpr auto copy = [](auto, auto const &, double, auto const &inner) { return inner; };

// Symmetric fixed point masses above and below the plane. No out-of-plane force.
struct Pair {
    double offset;

    grav::Field operator()(Vec const &x) const {
        static constexpr std::array points{grav::Source{{0.125, -0.25, 1.2}, 0.3},
            grav::Source{{0.125, -0.25, -1.2}, 0.3}};
        auto result = grav::direct(points, {x[0], x[1], 0}, 1);
        result.potential += offset;
        return result;
    }
};

// Independent analytic distances, unshifted gauge and a higher-order volume rule.
double phi(Vec const &x) {
    double const a = x[0] - 0.125, b = x[1] + 0.25;
    return -0.6 / std::sqrt(a * a + b * b + 1.44);
}

void volume(Op const &op, Index i, auto const &visit) {
    auto const box = cf::bounds(op.leaf(i));
    quadrature<2, CheckRule>([&](Vec const &s, double w) {
        auto const g = evaluate(op.root(i), box, s);
        visit(s, g.x, w * g.J);
    });
}

double potential(Op const &op, Field const &u) {
    long double sum = 0;
    for (Index i = 0; i < op.size(); ++i)
        volume(op, i, [&](Vec const &s, Vec const &x, double dv) {
            sum += dv * phi(x) * Op::Cell::value(u[i], s).getDensity();
        });
    return double(sum);
}

struct Fluxes {
    std::vector<double> &out;
    double &hanging;
    double &boundaryPhi;

    void operator()(Op::Mortar const &m, FacePoint<2> const &p, State const &f) const {
        double const e = f.getEnergy() + phi(p.x) * f.getDensity();
        out[m.owner] += e;
        out[m.peer] -= e;
        if (m.tile >= 0 && m.ownerFace / 2 == 0)
            hanging += std::abs(phi(p.x) * f.getDensity());
    }

    void boundary(Index i, FacePoint<2> const &p, State const &f) const {
        double const flux = phi(p.x) * f.getDensity();
        boundaryPhi += flux;
        out[i] += f.getEnergy() + flux;
    }
};

struct Errors {
    double tile = 0, energy = 0, force = 0, torque = 0, hanging = 0, remap = 0;
    double gasChange = 0;
    int stages = 0;
};

void checkStep(Op const &op, Field &u, Coupling::Scratch &work, double &time,
    Pair const &gravity, Errors &errors) {
    auto const before = totals(op, u);
    double const start = potential(op, u);
    Field previous = u, hydro;
    double phiOut = 0;
    auto const audit = [&](int s, Op::Step const &trial, Op::Balance const &rates,
                           Field const &stage, Field const &rhs, double outflow) {
        require(s == errors.stages % 3 && trial.retries == 0, "unexpected trial or stage");
        ++errors.stages;
        // Replay gas alone from the previous accepted stage. Independently
        // assemble augmented face energy and compare each physical cell rate.
        std::vector<double> out(op.size());
        double boundaryPhi = 0;
        auto const gasRates = op.residual(previous, hydro, time, copy, cm::NoSource{},
            Fluxes{out, errors.hanging, boundaryPhi});
        op.solve(hydro);
        near(outflow, boundaryPhi + gravity.offset * gasRates.boundary.getDensity(),
            1024 * eps * (1 + std::abs(outflow)), "external potential flux");
        phiOut += trial.dt * Rk3Stage3<double>::b(s) * boundaryPhi;
        Vec impulse{};
        double torque = 0;
        for (Index i = 0; i < op.size(); ++i) {
            double change = 0;
            Vec force{};
            volume(op, i, [&](Vec const &t, Vec const &x, double dv) {
                auto const v = Op::Cell::value(previous[i], t);
                auto const d = Op::Cell::value(rhs[i], t);
                auto const h = Op::Cell::value(hydro[i], t);
                double const a = x[0] - 0.125, b = x[1] + 0.25;
                double const r2 = a * a + b * b + 1.44;
                double const factor = -0.6 * v.getDensity() * dv / (r2 * std::sqrt(r2));
                force[0] += factor * a;
                force[1] += factor * b;
                torque += dv * (a * (d[1] - h[1]) - b * (d[0] - h[0]));
                change += dv * (d.getEnergy() + phi(x) * d.getDensity());
            });
            double const scale = 1 + std::abs(out[i]) + std::abs(change);
            near(change + out[i], 0., 512 * eps * scale, "local augmented energy rate");
            errors.tile = std::max(errors.tile, std::abs(change + out[i]));
            auto const total = op.cell(i).integral(rhs[i]);
            auto const bare = op.cell(i).integral(hydro[i]);
            for (int a = 0; a < 2; ++a) {
                impulse[a] += force[a];
                double const defect = total[a] - bare[a] - force[a];
                near(defect, 0., 512 * eps * (1 + std::abs(force[a])), "cell force rate");
                errors.force = std::max(errors.force, std::abs(defect));
            }
        }
        for (int a = 0; a < 2; ++a)
            near(impulse[a], rates.source[a], 1024 * eps, "total force rate");
        errors.torque = std::max(errors.torque, std::abs(torque));
        previous = stage;
    };
    auto const step = Coupling::advance(op, u, work, time, 0.002, 0.53, copy, gravity, audit);
    auto const after = totals(op, u);
    auto const &gas = step.gas;
    time += gas.dt;
    require(gas.dt == 0.002 && gas.minTheta == 1, "accepted physical step");
    for (int f = 0; f < Op::fields; ++f)
        near(after[f] - before[f] + gas.boundary[f] - gas.source[f], 0.,
            256 * eps * (1 + std::abs(before[f])), "accepted gas balance");
    near(step.potentialOutflow, phiOut + gravity.offset * gas.boundary.getDensity(),
        256 * eps * (1 + std::abs(step.potentialOutflow)), "accepted boundary transport");
    double const delta = potential(op, u) - start;
    double const error = after[3] - before[3] + delta + gas.boundary.getEnergy() + phiOut;
    near(error, 0., 256 * eps * (1 + std::abs(before[3]) + std::abs(start)), "step energy");
    require(std::abs(phiOut) > 1.e-6 && std::abs(gas.source.getEnergy()) > 1.e-6,
        "vacuous work test");
    errors.energy = std::max(errors.energy, std::abs(error));
}

Field ring(Pair gravity, int level, double &torque) {
    auto const mesh = cf::polar<2>();
    auto const build = [&](auto leaves) {
        return Op(mesh, {Root<2>::annulus(0, 0.65, 1.7)}, std::move(leaves));
    };
    int const n = 1 << level;
    auto op = build(cf::uniform<2>(std::array{level}));
    auto u = op.project([](Vec const &x) {
        return gas<2>(1 + 0.1 * x[0] - 0.04 * x[1],
            {0.18 + 0.06 * x[0], -0.07 + 0.06 * x[1]}, 0.7 + 0.03 * x[1]);
    });
    Coupling::Scratch work;
    Errors errors;
    double time = 0;
    int splits = 0, merges = 0;
    for (int band : {2, 1, -1}) {
        std::vector<ca::Tag> tags(op.size());
        for (Index i = 0; i < op.size(); ++i) {
            auto const &leaf = op.leaf(i);
            tags[i] = leaf.level > level ? ca::Tag::coarsen :
                leaf.lower[0] / (n / 4) == band ? ca::Tag::refine : ca::Tag::keep;
        }
        auto const q0 = totals(op, u);
        double const w0 = potential(op, u);
        auto const budget = Coupling::regrid(op, u, tags, build, gravity);
        splits += budget.splits;
        merges += budget.merges;
        auto const q1 = totals(op, u);
        double const dw = potential(op, u) - w0;
        double const dE = q1[3] - q0[3];
        errors.gasChange = std::max(errors.gasChange, std::abs(dE));
        errors.remap = std::max(errors.remap, std::abs(dE + dw));
        for (int f = 0; f < Op::fields; ++f) {
            double const e = q1[f] - q0[f] + (f == 3 ? dw : 0.);
            double const tol = 256 * eps * (1 + std::abs(q0[f]));
            near(e, 0., tol, "synchronized remap");
            near(e, budget.delta[f], tol, "reported family budget");
        }
        checkStep(op, u, work, time, gravity, errors);
    }
    require(splits == n * n / 2 && splits == merges && op.size() == std::size_t(n * n) &&
            errors.stages == 9,
        "missing synchronized adaptation");
    require(errors.hanging > 0.01 && errors.gasChange > 1.e-10, "missing seam or remap work");
    torque = errors.torque;
    std::cout << "n=" << n << " offset=" << gravity.offset << " stages=" << errors.stages
              << " splits=" << splits << " merges=" << merges << " hanging=" << errors.hanging
              << " cellRateError=" << errors.tile << " forceError=" << errors.force
              << " projectedTorque=" << errors.torque << " energyError=" << errors.energy
              << " remapError=" << errors.remap << " remapGasChange=" << errors.gasChange << '\n';
    return u;
}

void offsets() {
    double torque = 0;
    auto const u = ring({0}, 2, torque);
    auto const v = ring({8}, 2, torque);
    double worst = 0;
    for (Index i = 0; i < u.size(); ++i)
        for (int k = 0; k < Op::Cell::count; ++k)
            for (int f = 0; f < Op::fields; ++f) {
                near(u[i][k][f], v[i][k][f], 512 * eps * (1 + std::abs(u[i][k][f])),
                    "offset dependence");
                worst = std::max(worst, std::abs(u[i][k][f] - v[i][k][f]));
            }
    std::cout << "maxOffsetDifference=" << worst << '\n';
    for (int level : {3, 4}) {
        double const previous = torque;
        ring({0}, level, torque);
        require(torque < previous / 4, "projected central torque convergence");
    }
}

// Constant acceleration has an exact spatially uniform accelerating solution.
// The first SSP stage is a forward Euler kick. At the end of the step the
// energy includes both the linear and the quadratic kinetic energy increments.
void uniformAcceleration() {
    using Ball = grav::Prescribed<3, 2>;
    auto const mesh = cf::coreWedges<3>();
    Ball::Op op(mesh, wedges<3>(), cf::uniform<3>(std::array{0, 1, 0, 0, 0, 0, 0}));
    constexpr Point<3> velocity{0.13, -0.09, 0.23};
    constexpr Point<3> g{-0.21, 0.27, 0.32};
    auto const gravity = [&](Point<3> const &x) {
        return grav::Field{-(g[0] * x[0] + g[1] * x[1] + g[2] * x[2]), g};
    };
    auto const initial = gas<3>(1.2, velocity, 0.75);
    auto u = op.project([&](auto const &) { return initial; });
    Ball::Scratch scratch;
    auto const step = Ball::advance(op, u, scratch, 0., 0.003, 0.5, copy, gravity);
    double const dt = step.gas.dt;
    require(dt > 0 && !step.gas.retries, "uniform acceleration step");
    auto finalVelocity = velocity;
    for (int i = 0; i < 3; ++i) finalVelocity[i] += dt * g[i];
    auto const expected = gas<3>(1.2, finalVelocity, 0.75);
    double const volume = 32 * std::numbers::pi / 3;
    for (int a = 0; a < 3; ++a)
        near(step.gas.source[a], 1.2 * volume * g[a] * dt, 2048 * eps, "sphere impulse");
    double const work = volume * (expected.getEnergy() - initial.getEnergy());
    near(step.gas.source.getEnergy(), work, 2048 * eps, "kinetic work");
    near(step.potentialOutflow, -work, 2048 * eps, "sphere boundary work");
    for (auto const &cell : u)
        for (int k = 0; k < Ball::Cell::count; ++k)
            for (int f = 0; f < Ball::Op::fields; ++f)
                near(cell[k][f], k ? 0. : expected[f], 2048 * eps, "uniform accelerated state");
    std::cout << "ball dt=" << dt << " kineticWork=" << work
              << " workError=" << step.gas.source.getEnergy() - work << '\n';
}

void equilibria() {
    using Rotate = grav::Prescribed<2, 3>;
    cf::Connectivity<2> mesh(1);
    auto leaves = cf::uniform<2>(std::array{1});
    auto const tags = std::array{ca::Tag::keep, ca::Tag::refine, ca::Tag::keep, ca::Tag::keep};
    Rotate::Op op(mesh, {Root<2>::affine(0, {-1, -1}, {1, 1})},
        ca::adapt<2>(mesh, leaves, tags));
    // Solid rotation at omega=1/4 and radial hydrostatic balance use the same field.
    auto const gravity = [](Vec const &x) {
        return grav::Field{(x[0] * x[0] + x[1] * x[1]) / 32, {-x[0] / 16, -x[1] / 16, 0}};
    };
    auto const verify = [&](Rotate::Op const &grid, auto u) {
        auto const initial = u;
        Rotate::Scratch scratch;
        double time = 0;
        for (int i = 0; i < 4; ++i) {
            auto const step = Rotate::advance(grid, u, scratch, time, 0.01, 0.6, copy, gravity);
            time += step.gas.dt;
            near(step.gas.source.getEnergy(), 0., 128 * eps, "equilibrium source work");
        }
        for (Index i = 0; i < grid.size(); ++i)
            for (int k = 0; k < Rotate::Cell::count; ++k)
                for (int f = 0; f < Rotate::Op::fields; ++f)
                    near(u[i][k][f], initial[i][k][f], 512 * eps, "stationary equilibrium");
    };
    verify(op, op.project([](Vec const &x) { return gas<2>(1., {-x[1] / 4, x[0] / 4}); }));
    // One annulus, so the projected entropy tracer has no radial jump.
    Rotate::Op annulus(cf::polar<2>(), {Root<2>::annulus(0, 0.5, 2.)},
        cf::uniform<2>(std::array{0}));
    verify(annulus, annulus.project([&](Vec const &x) {
        return gas<2>(1., {}, 1 - gravity(x).potential);
    }));
}

void rollback() {
    cf::Connectivity<2> mesh(1);
    auto const build = [&](auto leaves) {
        return Op(mesh, {Root<2>::affine(0, {-1, -1}, {1, 1})}, std::move(leaves));
    };
    auto op = build(cf::uniform<2>(std::array{0}));
    // A strong kick raises the next stage CFL. Discard all work and boundary
    // transport from rejected trials, then compare with the accepted dt alone.
    auto const strong = [](Vec x) { return grav::Field{-7 * x[0], {7, 0, 0}}; };
    Field trial(1);
    trial[0][0] = gas<2>(1., {0.1, 0});
    auto fresh = trial;
    Coupling::Scratch scratch;
    auto const retry = Coupling::advance(op, trial, scratch, 0., 1., 0.5, copy, strong);
    auto const once = Coupling::advance(op, fresh, scratch, 0., retry.gas.dt, 0.5, copy, strong);
    require(retry.gas.retries > 0 && once.gas.retries == 0 && trial == fresh &&
            retry.potentialOutflow == once.potentialOutflow && retry.gas.source == once.gas.source,
        "rejected trial leaked into accepted work");
    Field u(1);
    u[0][0] = gas<2>(1, {1, 0}, 0.5);
    u[0][1][0] = 0.5;
    u[0][1].setEnergy(0.5);
    // Thermal energy stays positive but the modal enclosure needs scaling.
    auto const original = u;
    bool rejected = false;
    try {
        Coupling::advance(op, u, scratch, 0., 1.e-6, 0.5, copy, Pair{0});
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && u == original, "limited gravity trial was published");
    // Smooth gas but unresolved potential. Prolongation alone cannot
    // preserve the weighted integral to roundoff with this affine rule.
    u[0][1] = State{};
    auto const previous = u;
    rejected = false;
    try {
        Coupling::regrid(op, u, std::array{ca::Tag::refine}, build, Pair{0});
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && u == previous && op.size() == 1, "bad gravity transfer was published");
}

}    // namespace

int main() {
    std::cout << std::setprecision(9);
    offsets();
    uniformAcceleration();
    equilibria();
    rollback();
}
