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

#include "coord/amr_checkpoint_disk.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace ca = coord::adaptivity;
using Op = cm::Operator<2, 2>;
using State = Op::State;
using cf::Index;
using Run = ca::DiskEuler;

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
    int seamChanges = 0, previous = -1;
    bool centerOnTile = false;
    auto const inspectSeam = [&](Op const &op) {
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
    Run simulation(Run::Parameters{.level = level}, inspectSeam);
    auto const &op = simulation.op();
    auto const &u = simulation.field();
    auto const &h = simulation.ledger();
    Op::Scratch work;
    bool crossed = false;
    while (!simulation.finished()) {
        auto const time = h.time;
        auto const event = h.event;
        simulation.advance(work);
        require(h.minTheta == 1 && h.lastDt > 0 && !h.retries, "smooth RK step");
        if (time < 0.12 && h.time >= 0.12) crossed = centerOnTile;
        if (h.event != event) inspectSeam(op);
    }
    require(h.time == finish && h.event == 8, "exact final synchronization");
    auto const final = totals(op, u);
    long double worst = 0;
    for (int f = 0; f < Op::fields; ++f) {
        auto const defect = final[f] - h.initial[f] + h.boundary[f];
        auto const scale = 1 + std::abs(h.initial[f]) + std::abs(h.boundary[f]);
        near(defect, 0., (128 + 8 * h.steps) * eps * scale, "global physical budget");
        near(h.remap[f], 0., 128 * eps * scale, "cumulative remap budget");
        worst = std::max(worst, std::abs(defect));
    }
    auto const errors = measure(op, u);
    std::cout << "n=" << (1 << level) << " steps=" << h.steps << " leaves=" << op.size()
              << " splits=" << h.splits << " merges=" << h.merges << " seamChanges=" << seamChanges
              << " crossed=" << crossed << " maxBudget=" << worst << " L1,L2 global,seam=";
    for (double e : errors) std::cout << ' ' << e;
    std::cout << std::endl;
    require(crossed && h.merges && h.splits && seamChanges, "dynamic 2:1 seam coverage");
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
