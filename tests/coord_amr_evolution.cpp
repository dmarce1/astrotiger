// Synchronized Euler contact crossing a reversed, changing core/wedge interface.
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

#include "coord/amr_modal.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace ca = coord::adaptivity;
using Op = cm::Operator<2, 2>;
using State = Op::State;
using cf::Index;
using ca::Tag;

constexpr Point<2> velocity{0.54, 1.};
constexpr double finish = 0.25;

double radius2(Point<2> const &x, double t) {
    double const dx = x[0] + 0.14 - velocity[0] * t;
    double const dy = x[1] - 0.38 - velocity[1] * t;
    return dx * dx + dy * dy;
}

State exact(Point<2> const &x, double t) {
    return gas<2>(1 + 0.2 * std::exp(-32 * radius2(x, t)), velocity, 0.3);
}

struct Norm {
    long double volume = 0, absolute = 0, square = 0;
    void add(double dv, double e) {
        volume += dv;
        absolute += dv * std::abs(e);
        square += dv * e * e;
    }
};

using Errors = std::array<double, 4>;

Errors measure(Op const &op, Op::Field const &u) {
    std::vector<bool> seam(op.size());
    for (auto const &m : op.faces())
        if (m.rootSeam) seam[m.owner] = seam[m.peer] = true;
    Norm all, band;
    double peak = 0, peakY = 0;
    for (Index i = 0; i < op.size(); ++i) {
        auto const &leaf = op.leaf(i);
        double const h = 1. / (1 << leaf.level);
        quadrature<2, dg_detail::Rule<12, Quadrature::gaussLegendre>>(
            [&](Point<2> const &s, double w) {
                // Independent chart, determinant and linear basis.
                double const a = (2 * leaf.lower[0] + 1 + s[0]) * h - 1;
                double const b = (2 * leaf.lower[1] + 1 + s[1]) * h - 1;
                Point<2> x{0.5 * a, 0.5 * b};
                double jac = 0.25;
                if (leaf.root) {
                    double const extent = 2. / std::sqrt(1 + b * b) - 0.5;
                    double const r = 0.5 + 0.5 * (1 + a) * extent;
                    jac = 0.5 * extent * r;
                    if (leaf.root == 1) x = {r, r * b};
                    if (leaf.root == 2) x = {-r, -r * b};
                    if (leaf.root == 3) x = {-r * b, r};
                    if (leaf.root == 4) x = {r * b, -r};
                }
                double const rho = u[i][0].getDensity() + s[1] * u[i][1].getDensity() +
                    s[0] * u[i][2].getDensity();
                if (rho > peak) {
                    peak = rho;
                    peakY = x[1];
                }
                double const error = rho - exact(x, finish).getDensity();
                double const dv = w * h * h * jac;
                all.add(dv, error);
                if (seam[i]) band.add(dv, error);
            });
    }
    require(peakY > 0.5 && peak > 1.1, "contact failed to cross +Y seam");
    near(all.volume, 4 * std::numbers::pi, 256 * eps, "independent disk area");
    return {double(all.absolute / all.volume), std::sqrt(double(all.square / all.volume)),
        double(band.absolute / band.volume), std::sqrt(double(band.square / band.volume))};
}

Errors run(int level) {
    auto const mesh = cf::coreWedges<2>();
    auto const roots = wedges<2>();
    auto const build = [&](auto leaves) { return Op(mesh, roots, std::move(leaves)); };
    auto op = build(cf::uniform<2>(std::vector<int>(5, level)));
    auto u = op.project([](auto const &x) { return exact(x, 0.); });
    auto const initial = totals(op, u);
    std::array<long double, Op::fields> flux{}, remapped{};
    int splits = 0, merges = 0, steps = 0, seamChanges = 0, previous = -1;
    bool centerOnTile = false;
    double time = 0.;
    auto const regrid = [&] {
        std::vector<Tag> tags(op.size());
        for (Index i = 0; i < op.size(); ++i) {
            auto const &leaf = op.leaf(i);
            auto const x = evaluate(op.root(i), cf::bounds(leaf), {}).x;
            // The wedge has larger physical cells than the central square.
            double const r2 = radius2(x, time);
            int const goal = level + int(r2 < 0.36 * 0.36) +
                int(leaf.root == 3 && r2 < 0.24 * 0.24);
            tags[i] = goal > leaf.level ? Tag::refine :
                goal < leaf.level ? Tag::coarsen : Tag::keep;
        }
        auto const budget = ca::regrid<2>(op, u, tags, build, ca::ModalTransfer<2, 2>{});
        splits += budget.splits;
        merges += budget.merges;
        for (int f = 0; f < Op::fields; ++f) remapped[f] += budget.delta[f];
        int hanging = 0;
        centerOnTile = false;
        double span = 0.;
        for (auto const &m : op.faces()) {
            auto const a = op.leaf(m.owner).root, b = op.leaf(m.peer).root;
            if (!((a == 0 && b == 3) || (a == 3 && b == 0))) continue;
            require(m.orientation.axis[0] == -1, "reversed core wedge orientation");
            hanging += m.tile >= 0;
            auto const i = m.owner;
            double const h = 1. / (1 << op.leaf(i).level);
            span += h * (m.tile >= 0 ? 0.5 : 1.);
            if (m.tile >= 0) {
                auto const mid = cf::ownerPoint(m, op.leaf(i), op.root(i), {0.});
                double const crossingX = -0.14 + 0.12 * velocity[0];
                if (std::abs(mid.x[0] - crossingX) < 0.25 * h) centerOnTile = true;
            }
        }
        near(span, 1., 8 * eps, "complete +Y face");
        if (previous >= 0 && previous != hanging) ++seamChanges;
        previous = hanging;
    };
    regrid();
    regrid();
    auto const bc = [](auto, auto const &p, double t, auto const &) { return exact(p.x, t); };
    Op::Scratch work;
    bool crossed = false;
    for (int event = 1; event <= 8; ++event) {
        double const end = finish * event / 8;
        while (time < end) {
            auto const step = op.advance(u, work, time, end - time, 0.62, bc);
            require(step.minTheta == 1 && step.dt > 0 && !step.retries, "smooth RK step");
            for (int f = 0; f < Op::fields; ++f) flux[f] += step.boundary[f];
            if (time < 0.12 && time + step.dt >= 0.12) crossed = centerOnTile;
            time += step.dt;
            ++steps;
        }
        regrid();
    }
    auto const final = totals(op, u);
    long double worst = 0;
    for (int f = 0; f < Op::fields; ++f) {
        auto const defect = final[f] - initial[f] + flux[f];
        auto const scale = 1 + std::abs(initial[f]) + std::abs(flux[f]);
        near(defect, 0., (128 + 8 * steps) * eps * scale, "global physical budget");
        near(remapped[f], 0., 128 * eps * scale, "cumulative remap budget");
        worst = std::max(worst, std::abs(defect));
    }
    auto const errors = measure(op, u);
    std::cout << "n=" << (1 << level) << " steps=" << steps << " leaves=" << op.size()
              << " splits=" << splits << " merges=" << merges << " seamChanges=" << seamChanges
              << " crossed=" << crossed << " maxBudget=" << worst << " L1,L2 global,seam=";
    for (double e : errors) std::cout << ' ' << e;
    std::cout << std::endl;
    require(crossed && merges && splits && seamChanges, "dynamic 2:1 seam coverage");
    return errors;
}

}    // namespace

int main() {
    std::cout << std::setprecision(8);
    Errors prev{};
    for (int l : {2, 3, 4}) {
        auto const errors = run(l);
        if (l > 2) {
            for (std::size_t k = 0; k < errors.size(); ++k)
                require(std::log2(prev[k] / errors[k]) > 1.1, "physical convergence rate");
        }
        prev = errors;
    }
}
