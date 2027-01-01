// In-process migration over real, dynamically balanced mapped forests.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <source_location>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/particle_ballistic.hpp"

namespace {

using coord::adaptivity::Tag;
using coord::forest::Index;
using coord::forest::Leaf;
using coord::forest::uniform;
using coord::particle::Ballistic;
using coord::particle::Body;

void require(bool ok, std::source_location where = std::source_location::current()) {
    if (!ok) {
        std::cerr << where.function_name() << " line " << where.line() << '\n';
        throw std::runtime_error("Ballistic regression");
    }
}

void reject(auto const &f) {
    try {
        f();
    } catch (std::invalid_argument const &) {
        return;
    }
    require(false);
}

template <int D>
auto live(Ballistic<D> const &run) {
    std::vector<Body<D>> all;
    Index site = 0;
    for (auto const &bucket : run.buckets()) {
        for (std::size_t i = 0; i < bucket.size(); ++i) {
            auto const &[p, leaf] = bucket[i];
            require(i == 0 || bucket[i - 1].body.id < p.id);
            require(leaf < run.leaves().size() && run.owners()[leaf] == site);
            all.push_back(p);
        }
        ++site;
    }
    std::sort(all.begin(), all.end(), [](auto const &a, auto const &b) { return a.id < b.id; });
    return all;
}

template <int D>
Leaf<D> leafOf(Ballistic<D> const &run, std::size_t id) {
    for (auto const &bucket : run.buckets())
        for (auto const &[p, i] : bucket)
            if (p.id == id) return run.leaves().at(i);
    throw std::runtime_error("Missing particle");
}

// Dyadic fixtures make the mass, momentum and kinetic energy sums exact.
template <int D>
auto totals(std::vector<Body<D>> const &records) {
    std::array<double, D + 2> q{};
    for (auto const &p : records) {
        q[0] += p.mass;
        for (int i = 0; i < D; ++i) {
            q[1 + i] += p.mass * p.velocity[i];
            q.back() += .5 * p.mass * p.velocity[i] * p.velocity[i];
        }
    }
    return q;
}

template <int D>
auto tags(Ballistic<D> const &run, Tag tag = Tag::keep) {
    return std::vector<Tag>(run.leaves().size(), tag);
}

constexpr auto byRoot = [](auto leaves) {
    std::vector<Index> result;
    for (auto const &l : leaves) result.push_back(l.root == 1);
    return result;
};

void ball() {
    auto const initial = uniform<3>(std::array{0, 0, 0, 0, 0, 0, 0});
    constexpr std::size_t wide = (std::size_t{1} << 53) - 1;
    std::vector<Body<3>> const input{
        {3, {.25, .125, .25}, {.25, 0, 0}, .5},
        {4, {.25, .25, .25}, {.25, .25, .25}, 2},
        {10, {1, .75, .125}, {0, .25, 0}, 1},
        {40, {-1, 0, 0}, {}, 4},
        {wide, {}, {0, 0, -1}, 8}};
    Ballistic<3> run(.5, 2, initial, byRoot(initial), 2, input);
    require(live(run) == input);
    auto const first = run.advance(1);
    require(!first.packets && first.escaped.empty());
    require(leafOf(run, 3).root == 0 && leafOf(run, 4).root == 0);
    require(leafOf(run, 10).root == 1);
    auto split = tags(run);
    split[1] = Tag::refine;
    auto const atSeam = live(run);
    require(!run.adapt(split, 2, byRoot).migrated);
    require(run.leaves().size() == 14 && live(run) == atSeam);
    // Two small IDs travel together to +x, one record travels back from +x.
    auto const second = run.advance(1);
    require(second.migrated == 3 && second.packets == 2 && second.words == 15 + 8);
    require(second.escaped.empty() && totals(live(run)) == totals(input));
    auto const child = leafOf(run, 3);
    require(child.root == 1 && child.level == 1 && child.lower == std::array{0, 1, 1});
    require(leafOf(run, 4).root == 1 && leafOf(run, 10).root == 3);
    require(leafOf(run, wide).root == 6);
    auto const saved = live(run);
    for (std::size_t i = 0; i < input.size(); ++i) {
        auto expected = input[i];
        for (int d = 0; d < 3; ++d) expected.x[d] += 2 * expected.velocity[d];
        require(expected == saved[i]);
    }
    auto deeper = tags(run);
    deeper[1 + 6] = Tag::refine;
    auto const swapped = [](auto leaves) {
        auto owner = byRoot(leaves);
        for (auto &s : owner) s ^= 1;
        return owner;
    };
    auto const changed = run.adapt(deeper, 3, swapped);
    require(changed.migrated == input.size() && changed.packets == 2 && changed.words == 38);
    require(run.buckets()[2].empty() && live(run) == saved);
    require(leafOf(run, 3).level == 2);
    // Splitting child 6 forces the core and both positive tangential neighbors.
    require(run.leaves().size() == 14 + 4 * 7);
    int hanging = 0;
    coord::forest::plan(coord::forest::coreWedges<3>(), run.leaves(),
        [&](auto const &m) { hanging += m.rootSeam && m.tile >= 0; }, [](auto, auto) {});
    require(hanging > 0);
    auto const restoredLayout = run.leaves();
    Ballistic<3> restart(.5, 2, restoredLayout, std::vector<Index>(restoredLayout.size()), 1, saved);
    for (auto const &p : saved) {
        auto const a = leafOf(run, p.id), b = leafOf(restart, p.id);
        require(a.root == b.root && a.level == b.level && a.lower == b.lower);
    }
    for (int i = 0; i < 2; ++i) {
        auto const coarsen = tags(run, Tag::coarsen);
        auto const result = run.adapt(coarsen, 2, byRoot);
        require(result.escaped.empty() && live(run) == saved);
    }
    require(run.leaves().size() == initial.size() && leafOf(run, 3).level == 0);
    auto const exits = run.advance(1);
    auto const repeated = restart.advance(1);
    require(exits.escaped.size() == 1 && repeated.escaped.size() == 1);
    require(exits.escaped[0].elapsed == 0 && exits.escaped[0].body == saved.back());
    require(repeated.escaped[0].body == saved.back() && repeated.escaped[0].elapsed == 0);
    auto final = live(run);
    require(final == live(restart));
    final.push_back(exits.escaped[0].body);
    require(totals(final) == totals(input));
    for (std::size_t i = 0; i < input.size(); ++i) require(final.at(i).id == input[i].id);
    require(final.size() == input.size());
    std::cout << "Ball leaves 7 -> 14 -> 42 -> 7, hanging seam tiles " << hanging
              << ", split migration " << changed.migrated << " records in " << changed.packets
              << " simulated packets (" << changed.words << " words)\n";
}

void disk() {
    auto const leaves = uniform<2>(std::array{0, 1, 0, 0, 0});
    std::vector<Body<2>> const input{
        {0, {.75, .5625}, {.5, .375}, 1},
        {1, {-2, 0}, {4, 0}, 2}};
    Ballistic<2> run(.5, 2.5, leaves, byRoot(leaves), 2, input);
    auto split = tags(run);
    split[1 + 3] = Tag::refine;
    auto const assign = [](auto cells) {
        std::vector<Index> out;
        for (auto const &c : cells) out.push_back(c.level == 2);
        return out;
    };
    require(run.adapt(split, 2, assign).migrated == 1);
    require(leafOf(run, 0).level == 1);
    auto const step = run.advance(1);
    // q_t=3/4, s=1/2, b=(.5+2.5/1.25)/2. A curved hanging interface.
    auto const h = leafOf(run, 0);
    require(h.root == 1 && h.level == 2 && h.lower == std::array{2, 3});
    require(leafOf(run, 1).root == 1 && step.migrated == 2 && step.packets == 1);
    auto const before = live(run);
    auto const oldSize = run.leaves().size();
    reject([&] { (void)run.adapt(tags(run, Tag::coarsen), 1, [](auto cells) {
        return std::vector<Index>(cells.size(), 1);
    }); });
    reject([&] { (void)run.adapt({}, 2, assign); });
    reject([&] { (void)run.advance(-1); });
    require(run.leaves().size() == oldSize && live(run) == before);
    auto const escape = run.advance(1);
    require(escape.escaped.size() == 1 && escape.escaped.front().elapsed == .125);
    require(escape.escaped.front().body.x == coord::Point<2>{2.5, 0});
    require(leafOf(run, 0).lower == std::array{3, 3});
    auto bad = input;
    bad[1].id = 0;
    reject([&] { Ballistic<2>(.5, 2.5, leaves, byRoot(leaves), 2, bad); });
    bad = input;
    bad[1].x = {3, 0};
    reject([&] { Ballistic<2>(.5, 2.5, leaves, byRoot(leaves), 2, bad); });
    bad = input;
    bad[0].velocity[1] = std::numeric_limits<double>::infinity();
    reject([&] { Ballistic<2>(.5, 2.5, leaves, byRoot(leaves), 2, bad); });
}

void boundary() {
    auto const leaves = uniform<2>(std::array{0, 0, 0, 0, 0});
    std::array<Body<2>, 1> const track{{{1, {}, {1, 0}, 1}}};
    Ballistic<2> run(.5, 2, leaves, byRoot(leaves), 2, track);
    // Within the time allowance but beyond the +x root's spatial allowance.
    auto const justPast = run.advance(2 + 0x1p-46);
    require(justPast.escaped.size() == 1 && justPast.escaped[0].elapsed == 2);
    require(live(run).empty() && run.advance(1).escaped.empty());
    auto const inside = std::nextafter(2., 0.);
    std::array<Body<2>, 1> const outward{{{2, {inside, 0}, {1, 0}, 1}}};
    Ballistic<2> near(.5, 2, leaves, byRoot(leaves), 2, outward);
    auto const fast = near.advance(1);
    require(fast.escaped.size() == 1 && fast.escaped[0].elapsed == 2 - inside);
}

void cylinder() {
    auto const leaves = uniform<3>(std::array{0, 0, 0, 0, 0});
    constexpr double x = 2 - 0x1p-32;
    std::vector<Body<3>> const input{
        {1, {2, 0, .25}, {0, 1, 1}, 1},
        {2, {x, 0, .5}, {0, 1, 0}, 2},
        {3, {2, 0, 0}, {-1, 0, 0}, 4},
        {4, {.25, .25, .25}, {0, 0, 4.75}, 8},
        {5, {.25, .25, -.5}, {0, 0, -7}, 16},
        {6, {0, 0, 1.25}, {3, 4, 2.5}, 32}};
    Ballistic<3> run(.5, 2, leaves, byRoot(leaves), 2, input, std::array{-.75, 1.5});
    auto const report = run.advance(1);
    require(report.escaped.size() == 3 && report.escaped[0].elapsed == 0);
    require(report.escaped[0].body == input[0] && report.escaped[1].body.id == 2);
    double const grazing = std::sqrt((2 - x) * (2 + x));
    require(std::abs(report.escaped[1].elapsed - grazing) < 1.e-14);
    auto const &oblique = report.escaped.back();
    require(oblique.body.id == 6 && oblique.elapsed == .4);
    require(std::abs(oblique.body.x[0] - 1.2) < 1.e-14 && oblique.body.x[1] == 1.6);
    require(oblique.body.x[2] == 0);
    auto budget = live(run);
    for (auto const &exit : report.escaped) budget.push_back(exit.body);
    require(totals(budget) == totals(input));
    auto split = tags(run);
    split[0] = Tag::refine;
    auto const exchanged = run.adapt(split, 2, [](auto cells) {
        std::vector<Index> owner;
        for (auto const &leaf : cells) owner.push_back(leaf.lower[2]);
        return owner;
    });
    require(exchanged.migrated == 2);
    std::size_t transfers = 0;
    for (int k = 1; k <= 32; ++k) {
        auto const records = live(run);
        require(records.size() == (k <= 4 ? 3u : 2u));
        auto const offset = records.size() - 2;
        for (std::size_t j = 0; j < 2; ++j) {
            auto expected = input[3 + j];
            auto &z = expected.x[2];
            z += k * expected.velocity[2];
            z -= 2.25 * std::floor((z + .75) / 2.25);
            require(records[offset + j] == expected);
        }
        auto const step = run.advance(1);
        transfers += step.migrated;
        require(step.escaped.size() == (k == 4 ? 1u : 0u));
        if (k == 4) require(step.escaped.front().body.id == 3);
    }
    require(transfers > 0);
    std::cout << "Cylinder 32 wrap checks in each direction, " << transfers
              << " transfers, grazing exit t=" << grazing << '\n';

    // Reject an unrepresentable axial position even on the escape path.
    std::array<Body<3>, 2> const excessive{{
        {1, {.25, .25, 0}, {.5, 0, 0}, 1},
        {2, {}, {1, 0, std::numeric_limits<double>::max()}, 1}}};
    Ballistic<3> overflow(.5, 2, leaves, byRoot(leaves), 2, excessive, std::array{-.75, 1.5});
    auto const before = live(overflow);
    reject([&] { (void)overflow.advance(3); });
    require(live(overflow) == before);
}

}    // namespace

int main() {
    ball();
    disk();
    boundary();
    cylinder();
}
