// Synchronized Euler transport through a circular, changing 2:1 interface.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "coord/amr.hpp"
#include "coord_weno_step.hpp"

namespace {

using namespace check_modal;
namespace ca = coord::adaptivity;
namespace cw = coord::weno;
using ca::Tag;
using cf::Index;
using Op = cw::Operator<2, 3>;
using State = Op::State;
using Field = Op::Field;
using Leaf = Op::Leaf;
using Totals = std::array<long double, Op::fields>;

static_assert(!std::is_constructible_v<cw::Transfer<Op>, Op &&, Field const &>);
static_assert(!std::is_constructible_v<cw::Transfer<Op>, Op const &, Field &&>);

Op build(std::vector<Leaf> leaves) {
    cf::Connectivity<2> mesh(2);
    mesh.connect({0, 1}, {1, 0});
    for (Index r : {0, 1}) mesh.periodic({r, 2}, {r, 3});
    return Op(mesh, {Root<2>::annulus(0, 0.5, 1.), Root<2>::annulus(1, 1., 1.5)},
        std::move(leaves));
}

// Independent polar coordinates and volume. The first angular edge is +x.
struct Sector {
    double dr, angle, r, phi;

    explicit Sector(Leaf const &leaf)
      : dr(0.5 / (1 << leaf.level))
      , angle(2 * std::numbers::pi / (1 << leaf.level))
      , r(0.5 * (1 + leaf.root) + dr * (leaf.lower[0] + 0.5))
      , phi(angle * (leaf.lower[1] + 0.5)) {}

    double volume() const { return angle * r * dr; }
    double meanR2() const { return r * r + dr * dr / 4; }
    double meanXY() const { return meanR2() * std::sin(2 * phi) * std::sin(angle) / (2 * angle); }
    Point<2> center() const { return {r * std::cos(phi), r * std::sin(phi)}; }
};

Totals integrals(Op const &op, Field const &u) {
    Totals q{};
    for (Index i = 0; i < op.size(); ++i) {
        double const area = Sector(op.leaf(i)).volume();
        for (int f = 0; f < Op::fields; ++f) q[f] += area * u[i][f];
    }
    return q;
}

constexpr Point<2> velocity{0.95, 0.4};
constexpr double crossing = 0.09, finish = 0.2;
constexpr int intervals = 6;

double distance2(Point<2> x, double t) {
    x[0] -= 0.8 + (t - crossing) * velocity[0];
    x[1] -= 0.6 + (t - crossing) * velocity[1];
    return x[0] * x[0] + x[1] * x[1];
}

State exact(Point<2> const &x, double t) {
    return gas<2>(1 + 0.2 * std::exp(-4 * distance2(x, t)), velocity, 0.3);
}

// Evaluate a prescribed moving mask at base-cell centers. All siblings vote
// together. Alternating the refined side tests both directions on the same arc.
auto tagsFor(Op const &op, int level, int event, double t) {
    std::vector<Tag> tags(op.size());
    for (Index i = 0; i < op.size(); ++i) {
        auto base = op.leaf(i);
        bool const fine = base.level == level + 1;
        if (fine) {
            --base.level;
            for (int &x : base.lower) x >>= 1;
        }
        require(base.level == level, "unexpected refinement depth");
        bool const wanted = base.root == Index(event % 2) &&
            distance2(Sector(base).center(), t) < 0.5 * 0.5;
        tags[i] = wanted == fine ? Tag::keep : wanted ? Tag::refine : Tag::coarsen;
    }
    return tags;
}

struct Checks {
    double condition = 0, meanError = 0, rho = 1.e30, pressure = 1.e30;
    int splits = 0, merges = 0, hanging = 0, crossings = 0;
    Totals transfer{}, discrepancy{};
};

// A fresh quadratic with known physical averages probes every rebuilt fit,
// including unchanged cells whose donor indices or neighbors have changed.
void checkFits(Op const &op, Field const &u, Checks &stats) {
    Field probe(op.size());
    for (Index i = 0; i < op.size(); ++i) {
        Sector const s(op.leaf(i));
        near(op.cell(i).volume(), s.volume(), 128 * eps * s.volume(), "sector area");
        probe[i].setDensity(1 + s.meanR2() + s.meanXY());
    }
    for (Index i = 0; i < op.size(); ++i) {
        auto const &fit = op.fit(i);
        require(!fit.fallback() && fit.rank() == 5, "regrid lost quadratic stencil");
        stats.condition = std::max(stats.condition, fit.condition());
        Sector const s(op.leaf(i));
        auto const x = s.center();
        auto const p = op.polynomial(i, probe);
        double const value = p.value(op.moments(i), x).getDensity();
        near(value, 1 + s.r * s.r + x[0] * x[1], 2.e-12, "stale WENO fit");
        Op::Modes modes;
        require(op.reconstruct(i, u, modes) == 1, "unexpected limiting after transfer");
        auto const mean = op.cell(i).mean(modes);
        for (int f = 0; f < Op::fields; ++f)
            stats.meanError = std::max(stats.meanError, std::abs(mean[f] - u[i][f]));
        require(op.admissible(i, u[i]), "invalid transferred mean");
    }
}

// Identify the tile covering the exact crossing from its angular interval.
// Both root boundaries have r=1. Angular periodic links are outside this band.
auto seamBand(Op const &op, int event, Checks &stats, Index &tile) {
    std::vector<bool> seam(op.size());
    int cover = 0;
    double length = 0;
    for (auto const &m : op.faces()) {
        auto const &a = op.leaf(m.owner);
        auto const &b = op.leaf(m.peer);
        if (a.root == b.root) continue;
        seam[m.owner] = seam[m.peer] = true;
        Sector const s(b);
        auto const point = cf::ownerPoint(m, a, op.root(m.owner), {});
        near(point.measure(), 0.5 * s.angle, 16 * eps, "wrong arc measure");
        near(std::hypot(point.x[0], point.x[1]), 1., 16 * eps, "wrong radial seam");
        length += 2 * point.measure();
        if (m.tile < 0) continue;
        require(b.root == Index(event % 2) && b.level == a.level + 1, "wrong fine side");
        ++stats.hanging;
        if (std::abs(s.phi - std::atan2(0.6, 0.8)) < 0.5 * s.angle) {
            tile = m.peer;
            ++cover;
        }
    }
    near(length, 2 * std::numbers::pi, 128 * eps, "incomplete circle");
    require(cover == 1, "contact center missed hanging tile");
    return seam;
}

// Space-time integral on the physical unit arc, positive radially outward.
double arcMass(Sector const &s, double a, double b) {
    double mass = 0;
    quadrature<2, dg_detail::Rule<12, Quadrature::gaussLegendre>>(
        [&](Point<2> const &z, double w) {
            double const phi = s.phi + 0.5 * s.angle * z[0];
            Point<2> const x{std::cos(phi), std::sin(phi)};
            auto const v = exact(x, a + 0.5 * (b - a) * (1 + z[1]));
            mass += w * (x[0] * v[0] + x[1] * v[1]);
        });
    return 0.25 * s.angle * (b - a) * mass;
}

check_weno::Errors measure(Op const &op, Field const &u, std::vector<bool> const &seam,
    Checks &stats) {
    check_weno::Errors error;
    for (Index i = 0; i < op.size(); ++i) {
        Sector const s(op.leaf(i));
        Op::Modes modes;
        require(op.reconstruct(i, u, modes) == 1, "invalid accepted contact");
        long double q = 0;
        quadrature<2, dg_detail::Rule<12, Quadrature::gaussLegendre>>(
            [&](Point<2> const &z, double w) {
                double const r = s.r + 0.5 * s.dr * z[0], phi = s.phi + 0.5 * s.angle * z[1];
                Point<2> const x{r * std::cos(phi), r * std::sin(phi)};
                q += w * r * s.dr * s.angle * 0.25 * exact(x, finish).getDensity();
                auto const v = Op::Cell::value(modes, z);
                require(v.getDensity() > 0 && v.getPressure() > 0, "contact positivity");
                stats.rho = std::min(stats.rho, v.getDensity());
                stats.pressure = std::min(stats.pressure, v.getPressure());
            });
        double const e = u[i].getDensity() - q / s.volume();
        error.global.add(s.volume(), e);
        if (seam[i]) error.seam.add(s.volume(), e);
    }
    near(error.global.volume, 2 * std::numbers::pi, 128 * eps, "total annulus area");
    return error;
}

Index peakRoot(Op const &op, Field const &u) {
    auto const it = std::max_element(u.begin(), u.end(),
        [](State const &a, State const &b) { return a.getDensity() < b.getDensity(); });
    return op.leaf(it - u.begin()).root;
}

check_weno::Errors run(int level) {
    auto op = build(cf::uniform<2>(std::array{level, level}));
    auto u = op.project([](auto const &x) { return exact(x, 0.); });
    auto const initial = integrals(op, u);
    check_weno::Ledger<Op> ledger;
    Checks stats;
    check_weno::Errors error;
    for (int event = 0; event < intervals; ++event) {
        double const t = finish * event / intervals;
        double const end = finish * (event + 1) / intervals;
        auto const before = integrals(op, u);
        auto const tags = tagsFor(op, level, event, t);
        auto const budget = ca::regrid<2>(op, u, tags, build, cw::Transfer{op, u});
        require(budget.splits && (!event || budget.merges) && !budget.limited,
            "missing split or merge");
        stats.splits += budget.splits;
        stats.merges += budget.merges;
        auto const after = integrals(op, u);
        for (int f = 0; f < Op::fields; ++f) {
            auto const delta = after[f] - before[f];
            stats.transfer[f] += std::abs(delta);
            stats.discrepancy[f] += std::abs(delta - budget.delta[f]);
        }
        checkFits(op, u, stats);
        Index tile = 0;
        auto const seam = seamBand(op, event, stats, tile);
        if (!event) require(peakRoot(op, u) == 0, "initial contact outside");
        double flux = 0;
        auto const audit = [&](int stage, auto const &m, State const &f) {
            if (m.peer == tile && m.rootSeam && m.tile >= 0 && m.peerFace / 2 == 0)
                flux += Rk3Stage3<double>::b(stage) * f.getDensity();
        };
        auto const accepted = [&](double a, double b) {
            if (a < crossing && b > crossing) {
                ++stats.crossings;
                auto const &fine = op.leaf(tile);
                double const mass = (b - a) * (fine.root ? flux : -flux);
                double const ref = arcMass(Sector(fine), a, b);
                std::cout << "crossing=[" << a << ',' << b << "] mass=" << mass
                          << " ref=" << ref << std::endl;
                require(ref > 0 && std::abs(mass - ref) < 0.06 * ref, "contact arc flux");
            }
            flux = 0;
        };
        check_weno::advance(op, u, seam, t, end, exact, ledger, accepted, audit);
        if (event == intervals - 1) error = measure(op, u, seam, stats);
    }
    require(stats.crossings == 1 && peakRoot(op, u) == 1, "contact did not cross");
    require(!ledger.limited && stats.meanError < 256 * eps, "smooth mean or limiter");
    auto const final = integrals(op, u);
    long double worst = 0;
    for (int f = 0; f < Op::fields; ++f) {
        auto const defect = final[f] - initial[f] + ledger.outward[f];
        auto const scale = 1 + std::abs(initial[f]) + std::abs(ledger.outward[f]);
        near(defect, 0., (256 + 24 * ledger.steps) * eps * scale, "physical budget");
        near(stats.transfer[f], 0., 128 * eps * scale, "transfer budget");
        near(stats.discrepancy[f], 0., 128 * eps * scale, "transfer accounting");
        worst = std::max(worst, std::abs(defect));
    }
    std::cout << "n=" << (1 << level) << " steps=" << ledger.steps << " splits=" << stats.splits
              << " merges=" << stats.merges << " tiles=" << stats.hanging
              << " crossings=" << stats.crossings << " maxCond=" << stats.condition
              << " mean=" << stats.meanError << " rhoMin=" << stats.rho << " pMin=" << stats.pressure
              << " transfer=" << *std::max_element(stats.transfer.begin(), stats.transfer.end())
              << " massOut=" << ledger.outward[2] << " budget=" << worst;
    return error;
}

void rollback() {
    auto const leaves = cf::uniform<2>(std::array{3, 3});
    auto op = build(leaves);
    Field u(op.size());
    Index early = 0, late = 0;
    // The base sectors have dr=1/16. The innermost means of r^2-offset
    // are positive but the inner half of such a sector has a negative mean.
    constexpr double offset = 0.25 + 0.375 / 16;
    for (Index i = 0; i < op.size(); ++i) {
        auto const &leaf = op.leaf(i);
        u[i] = gas<2>(Sector(leaf).meanR2() - offset, {});
        require(op.admissible(i, u[i]), "invalid rollback input");
        if (leaf.root == 0 && leaf.lower == std::array{7, 0}) early = i;
        if (leaf.root == 0 && leaf.lower == std::array{0, 7}) late = i;
    }
    require(early < late, "rollback order");
    auto const child = [&](Index i, int bits) {
        auto const leaf = op.leaf(i).child(bits);
        auto const p = op.polynomial(i, u);
        auto const cell = cw::Moments<2>::cell(op.root(i), leaf);
        double const rho = p.average(op.moments(i), cell).getDensity();
        near(rho, Sector(leaf).meanR2() - offset, 256 * eps, "child mean");
        return rho;
    };
    for (int b = 0; b < 4; ++b) require(child(early, b) > 0, "early child");
    require(child(late, 0) < 0, "negative later child");

    std::vector<Tag> tags(op.size(), Tag::keep);
    tags[early] = tags[late] = Tag::refine;
    auto const unchanged = [&](auto const &attempt) {
        Field const original = u;
        auto const *const data = u.data();
        auto const *const faces = op.faces().data();
        auto const *const fits = &op.fit(0);
        auto const before = op.polynomial(0, u);
        attempt();
        require(u.data() == data && u == original && op.size() == u.size() &&
                op.faces().data() == faces && &op.fit(0) == fits &&
                op.polynomial(0, u).coefficient == before.coefficient, "partial publication");
    };
    unchanged([&] {
        try {
            ca::regrid<2>(op, u, tags, build, cw::Transfer{op, u});
        } catch (std::domain_error const &e) {
            require(std::string_view(e.what()) == "Rejected mapped transfer", "wrong rejection");
            return;
        }
        throw std::runtime_error("inadmissible child published");
    });
    // A policy borrowing a distinct field is invalid even for identical data.
    auto const mismatch = [&] {
        auto const other = u;
        try {
            ca::regrid<2>(op, u, tags, build, cw::Transfer{op, other});
        } catch (std::invalid_argument const &e) {
            require(std::string_view(e.what()) == "Stale WENO transfer", "wrong stale rejection");
            return;
        }
        throw std::runtime_error("unrelated field accepted");
    };
    tags[late] = Tag::keep;
    unchanged(mismatch);
    auto const original = u[early];
    auto const split = ca::regrid<2>(op, u, tags, build, cw::Transfer{op, u});
    require(split.splits == 1 && op.size() == leaves.size() + 3, "retry split");
    tags.assign(op.size(), Tag::keep);
    std::fill_n(tags.begin() + early, 4, Tag::coarsen);
    unchanged(mismatch);
    auto const merge = ca::regrid<2>(op, u, tags, build, cw::Transfer{op, u});
    require(merge.merges == 1 && op.size() == leaves.size(), "retry merge");
    for (int f = 0; f < Op::fields; ++f)
        near(u[early][f], original[f], 128 * eps, "recovered family mean");
    std::cout << "late child=" << child(late, 0) << " parent=" << u[late].getDensity()
              << " rejected=3 recovered=2\n";
}

}    // namespace

int main(int argc, char **argv) {
    require(argc == 2, "expected WENO regrid case");
    std::cout << std::setprecision(8);
    std::string_view const name(argv[1]);
    if (name == "rollback") {
        rollback();
        return 0;
    }
    require(name == "regrid", "unknown WENO regrid case");
    check_weno::Errors previous;
    for (int l : {3, 4, 5}) {
        auto const e = run(l);
        e.report(previous, 1.5);
        previous = e;
    }
}
