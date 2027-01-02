// Local transaction fixture. The three in-process participants exercise the
// vote and publication protocol without emulating an HPX transport.
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include "coord/amr_checkpoint.hpp"
#include "coord/amr_transaction.hpp"
#include "coord_modal_common.hpp"

namespace {

namespace ca = coord::adaptivity;
using Run = ca::DiskEuler;
using Count = Run::Count;
using Op = Run::Op;
using Index = Op::Index;
using Site = ca::DiskTransaction<std::vector<Index>>;
using Ticket = Site::Ticket;
using Grid = Site::Layout;
using check_modal::require;

constexpr Index sites = 3;    // Sites 0 and 1 own rows. Site 2 is always empty.
using Participants = std::array<Site, sites>;

template <class Error>
void refused(auto const &operation) {
    try {
        operation();
    } catch (Error const &) {
        return;
    }
    throw std::runtime_error("Expected rejected disk operation");
}

bool same(Op::Modes const &a, Op::Modes const &b) {
    static_assert(sizeof(a) == 120);
    return std::memcmp(&a, &b, sizeof(a)) == 0;
}

bool sameKeys(Grid const &grid, Op const &op) {
    if (grid.leaves.size() != op.size()) return false;
    for (Index i = 0; i < op.size(); ++i) {
        auto const &a = grid.leaves[i];
        auto const &b = op.leaf(i);
        if (a.root != b.root || a.level != b.level || a.lower != b.lower) return false;
    }
    return true;
}

Grid placement(Op const &op, Index rank, Index reverse) {
    Grid grid;
    grid.leaves.reserve(op.size());
    grid.owners.reserve(op.size());
    for (Index i = 0; i < op.size(); ++i) {
        grid.leaves.push_back(op.leaf(i));
        grid.owners.push_back((i % 2) ^ reverse);
        if (grid.owners.back() == rank) grid.routes.push_back(i);
    }
    return grid;
}

Site start(Run const &run, Count identity, Index rank, Index reverse) {
    auto grid = placement(run.op(), rank, reverse);
    Op::Field field;
    field.reserve(grid.routes.size());
    for (Index i : grid.routes) field.push_back(run.field()[i]);
    return Site(identity, rank, sites, run.parameters(),
        {std::move(grid), std::move(field), run.ledger()});
}

Ticket begin(Participants &group) {
    auto const id = group[0].begin();
    for (Index p = 1; p < sites; ++p) require(group[p].begin() == id, "different attempt");
    return id;
}

// Recover the serial step input by key. Neither rank order nor local slot
// alone identifies a coefficient row. Check the empty participant as well.
Op::Field gather(Participants const &group, Op const &op) {
    Op::Field field(op.size());
    auto const &first = group[0].accepted();
    for (Index rank = 0; rank < sites; ++rank) {
        auto const &s = group[rank].accepted();
        require(group[rank].generation() == group[0].generation() &&
            s.ledger == first.ledger && sameKeys(s.layout, op) &&
            s.layout.owners == first.layout.owners, "divergent accepted metadata");
        std::size_t slot = 0;
        for (Index i = 0; i < op.size(); ++i) {
            if (s.layout.owners[i] != rank) continue;
            require(rank != 2 && s.layout.routes.at(slot) == i, "bad local route");
            field[i] = s.field.at(slot++);
        }
        require(slot == s.field.size() && slot == s.layout.routes.size(), "extra local row");
    }
    return field;
}

void compare(Participants const &group, Run const &reference) {
    auto const field = gather(group, reference.op());
    require(group[0].accepted().ledger == reference.ledger(), "ledger differs from serial");
    for (Index i = 0; i < field.size(); ++i)
        require(same(field[i], reference.field()[i]), "mode bits differ from serial");
}

struct Snapshot {
    Site::Endpoint value;
    Count generation;
    Op::Modes const *field;
    Op::Leaf const *keys;
    Index const *owners;
    Index const *routes;

    explicit Snapshot(Site const &site)
      : value(site.accepted())
      , generation(site.generation())
      , field(site.accepted().field.data())
      , keys(site.accepted().layout.leaves.data())
      , owners(site.accepted().layout.owners.data())
      , routes(site.accepted().layout.routes.data()) {}

    void unchanged(Site const &site) const {
        auto const &now = site.accepted();
        require(now.field.data() == field && now.layout.leaves.data() == keys &&
            now.layout.owners.data() == owners && now.layout.routes.data() == routes &&
            site.generation() == generation && now.ledger == value.ledger &&
            now.layout.routes == value.layout.routes && now.layout.owners == value.layout.owners &&
            now.layout.leaves.size() == value.layout.leaves.size() &&
            now.field.size() == value.field.size(), "rejection replaced live storage");
        for (Index i = 0; i < now.layout.leaves.size(); ++i) {
            auto const &a = now.layout.leaves[i];
            auto const &b = value.layout.leaves[i];
            require(a.root == b.root && a.level == b.level && a.lower == b.lower, "changed key");
        }
        for (Index i = 0; i < now.field.size(); ++i)
            require(same(now.field[i], value.field[i]), "rejection changed a live coefficient");
    }
};

struct Candidate {
    Run::Ledger ledger;
    Op::Field field;
};

// Repeat the RK work from the accepted shards. The serial run supplies only
// the requested target geometry, never the endpoint rows or budget.
Candidate evolve(Participants const &group, Ticket id, Op const &op, Op const &target,
    Run::Parameters const &p, Op::Scratch &work) {
    auto field = gather(group, op);
    auto h = group[0].accepted().ledger;
    auto const stop = p.eventTime(h.event + 1);
    auto const step = op.advance(field, work, h.time, group[0].cap(id), p.cfl,
        [&](auto, auto const &point, double t, auto const &) { return p.exact(point.x, t); });
    require(!step.retries && step.minTheta == 1., "unexpected serial stage rejection or limit");
    h.time = step.dt == stop - h.time ? stop : h.time + step.dt;
    h.lastDt = step.dt;
    ++h.steps;
    for (int f = 0; f < Op::fields; ++f) {
        h.boundary[f] += step.boundary[f];
        h.source[f] += step.source[f];
    }
    if (h.time == stop) {
        ++h.event;
        if (!sameKeys(group[0].accepted().layout, target)) {
            auto trial = ca::remap<2>(op, field, target, ca::ModalTransfer<2, 2>{});
            auto const &b = trial.budget;
            h.splits += b.splits;
            h.merges += b.merges;
            h.limited += b.limited;
            require(!b.limited && b.minTheta == 1., "unexpected limited transfer");
            for (int f = 0; f < Op::fields; ++f) {
                h.remap[f] += b.delta[f];
                h.limiter[f] += b.limiterDelta[f];
            }
            field.swap(trial.field);
        }
    }
    return {h, std::move(field)};
}

enum class Fault { none, missing, duplicate, owner, sibling, transfer, plan, clock, budget, veto };

struct Row {
    Index global, writer;
    unsigned members;
};

// Test-only input to the local assembly callback. The real packet format,
// ordering and network fault handling belong to the forest exchange.
std::vector<Row> feed(Grid const &old, Grid const &next) {
    std::vector<Row> rows;
    rows.reserve(next.leaves.size());
    ca::forEachFamily<2>(old.leaves, next.leaves, [&](Index i, Index take, Index j, Index put) {
        Index const writer = take == 1 ? old.owners[i] : next.owners[j];
        for (Index k = 0; k < put; ++k) rows.push_back({j + k, writer, (1u << take) - 1});
    });
    return rows;
}

struct Refusal {};

bool prepare(Participants &group, Ticket id, Op const &op, Candidate const &candidate,
    Index reverse, Fault fault) {
    auto const &old = group[0].accepted().layout;
    auto const next = placement(op, 0, reverse);
    bool const changed = !sameKeys(old, op) || old.owners != next.owners;
    auto rows = feed(old, next);
    auto const last = rows.back().global;
    Index damaged = last;
    switch (fault) {
    case Fault::missing: rows.pop_back(); break;
    case Fault::duplicate: rows.back() = rows[rows.size() - 2]; break;
    case Fault::owner: rows.back().writer ^= 1; break;
    case Fault::sibling:
        for (auto &r : rows) {
            if (r.members == 15) {
                r.members &= ~8u;
                damaged = r.global;
                break;
            }
        }
        break;
    default: break;
    }

    // Prepare the damaged participant last, after the other sites are ready.
    Index const late = fault == Fault::veto ? 2 : next.owners[damaged];
    Count const generation = group[0].generation() + changed;
    bool yes = true;
    for (Index n = 1; n <= sites; ++n) {
        Index const rank = (late + n) % sites;
        auto &site = group[rank];
        try {
            Op::Field local;
            if (rank != 2) local.reserve(next.leaves.size() / 2 + 1);
            ca::forEachFamily<2>(old.leaves, next.leaves,
                [&](Index i, Index take, Index j, Index put) {
                    for (Index k = j; k < j + put; ++k) {
                        if (next.owners[k] != rank) continue;
                        if (k >= rows.size() || rows[k].global != k ||
                            rows[k].writer != (take == 4 ? rank : old.owners[i]) ||
                            rows[k].members != (take == 4 ? 15u : 1u))
                            throw Refusal{};
                        auto &u = local.emplace_back(candidate.field[k]);
                        if (fault == Fault::transfer && k == last) u[0].setDensity(-1.);
                        if (coord::modal::Euler<2>{}.limit(op.cell(k), u) != 1.) throw Refusal{};
                    }
                });
            std::optional<Grid> replacement;
            if (changed) replacement.emplace(placement(op, rank, reverse));
            if (fault == Fault::plan && rank == late) {
                require(bool(replacement), "plan fault needs a changed layout");
                replacement->owners[last] = sites;
                refused<std::invalid_argument>([&] {
                    site.prepare(id, candidate.ledger, std::move(local), std::move(replacement));
                });
                throw Refusal{};
            }
            if ((fault == Fault::clock || fault == Fault::budget) && rank == late) {
                auto corrupt = candidate.ledger;
                if (fault == Fault::clock) --corrupt.event;
                else ++corrupt.splits;
                refused<std::invalid_argument>([&] {
                    site.prepare(id, corrupt, std::move(local), std::move(replacement));
                });
                throw Refusal{};
            }
            require(site.prepare(id, candidate.ledger, std::move(local), std::move(replacement)) ==
                generation, "different prospective generation");
            if (fault == Fault::veto && rank == late) throw Refusal{};
        } catch (Refusal const &) {
            require(n == sites, "unexpected early rejection");
            yes = false;
        }
    }
    for (auto const &site : group) {
        if (yes || &site != &group[late] || fault == Fault::veto)
            require(site.ready(id, generation), "participant never reached ready vote");
        require(!site.ready(id, generation + 1), "wrong generation ready");
    }
    if (!yes) {
        for (auto &site : group) site.reject(id);
        return false;
    }

    for (auto &site : group) {
        require(site.publish(id, generation), "publication refused after ready vote");
        refused<std::logic_error>([&] { (void)site.accepted(); });
        refused<std::logic_error>([&] { (void)site.generation(); });
        refused<std::logic_error>([&] { site.begin(); });
    }
    for (auto &site : group) site.confirm(id);
    return true;
}

void disk() {
    Run::Parameters const parameters{};
    Run reference(parameters);
    Participants group{start(reference, 11, 0, 0), start(reference, 11, 1, 0),
        start(reference, 11, 2, 0)};
    Op op = reference.op();
    Op::Scratch serial, scratch;
    compare(group, reference);
    bool refusedEvent = false, missingSibling = false, noop = false, reversed = false;
    Index reverse = 0;
    int rejected = 0;
    while (!reference.finished()) {
        auto const previous = reference.ledger();
        reference.advance(serial);
        auto const &h = reference.ledger();
        bool const event = h.event != previous.event;
        bool const topology = h.splits != previous.splits || h.merges != previous.merges;
        // Leave the first scheduled no-op untouched. At the next unchanged
        // event reverse every owner while keeping the same leaf identities.
        bool const move = event && !topology && noop && !reversed;
        if (move) reverse ^= 1;
        auto const generation = group[0].generation();
        auto id = begin(group);
        auto trial = evolve(group, id, op, reference.op(), parameters, scratch);
        auto const fail = [&](Fault fault) {
            std::array const before{Snapshot(group[0]), Snapshot(group[1]), Snapshot(group[2])};
            require(!prepare(group, id, reference.op(), trial, reverse, fault), "fault accepted");
            for (Index r = 0; r < sites; ++r) before[r].unchanged(group[r]);
            ++rejected;
            auto const old = id;
            id = begin(group);
            require(id.run == old.run && id.step == old.step && id.generation == old.generation &&
                id.attempt > old.attempt, "discarded trial reused");
            refused<std::logic_error>([&] { group[0].cap(old); });
            trial = evolve(group, id, op, reference.op(), parameters, scratch);
        };
        if (h.steps == 16) {
            require(event && topology && h.event == 2 && h.time == 0.0625 &&
                reference.op().size() == 113, "wrong event-2 control");
            for (auto fault : {Fault::missing, Fault::duplicate, Fault::owner,
                     Fault::transfer, Fault::plan, Fault::clock, Fault::budget, Fault::veto})
                fail(fault);
            refusedEvent = true;
        }
        if (!missingSibling && h.merges > previous.merges) {
            fail(Fault::sibling);
            missingSibling = true;
        }
        if (move) fail(Fault::veto);
        require(prepare(group, id, reference.op(), trial, reverse, Fault::none), "good vote failed");
        require(group[0].generation() == generation + (topology || move), "wrong generation");
        if (topology) op = reference.op();
        if (move) reversed = true;
        if (event && !topology && !move) noop = true;
        compare(group, reference);
    }
    auto const &h = reference.ledger();
    require(refusedEvent && missingSibling && noop && reversed && h.steps == 64 &&
        h.event == 8 && h.time == 0.25 && h.splits == 17 && h.merges == 3 &&
        h.retries == 0 && h.minTheta == 1. && rejected == 10, "disk coverage");
    for (auto &site : group) refused<std::logic_error>([&] { site.begin(); });
    std::cout << "accepted=" << h.steps << " event2=113 rejected=" << rejected
              << " generations=" << group[0].generation() << '\n';
}

struct Folder {
    std::filesystem::path path = std::filesystem::temp_directory_path() /
        ("coord_transaction_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Folder() { require(std::filesystem::create_directory(path), "exclusive test directory"); }
    ~Folder() {
        std::error_code ignored;
        std::filesystem::remove_all(path, ignored);
    }
};

void controls() {
    Run::Parameters const p{};
    Run run(p);
    Op::Scratch scratch;
    while (run.ledger().steps < 9) run.advance(scratch);
    require(run.ledger().event == 1, "between-event control");
    auto site = start(run, 31, 0, 0);
    Snapshot const before(site);
    auto const first = site.begin();
    auto id = first;
    // Reject an actual CFL-selected dt below the event cap. A failed attempt
    // consumes its number even if there is no change to the accepted ledger.
    run.advance(scratch);
    double dt = run.ledger().lastDt;
    require(dt < site.cap(id), "need a CFL bound smaller than the event cap");
    for (int i = 0; i < 12; ++i) {
        auto const retired = id;
        id = site.retry(id, dt);
        dt *= 0.5;
        require(id.attempt > retired.attempt && site.cap(id) == dt, "wrong retry cap or ID");
        refused<std::logic_error>([&] { site.retry(retired, dt); });
    }
    refused<std::domain_error>([&] { site.retry(id, dt); });
    before.unchanged(site);
    auto const next = site.begin();
    require(next.attempt > id.attempt && next.step == first.step, "attempt counter reset");
    refused<std::logic_error>([&] { site.begin(); });
    site.reject(next, true);
    require(site.poisoned(), "failed stream reusable");
    refused<std::logic_error>([&] { site.begin(); });
    before.unchanged(site);
    refused<std::overflow_error>([] { ca::detail::nextDiskCounter(std::numeric_limits<Count>::max()); });

    // The same checkpoint, owner map, step and ordinal cannot resurrect a
    // ticket from the previous run. The v1 file itself contains no ticket.
    Folder const tmp;
    auto const path = (tmp.path / "state.h5").string();
    ca::DiskCheckpoint::save(path, run);
    auto original = start(run, 32, 0, 0);
    auto const stale = original.begin();
    original.reject(stale);
    auto restored = ca::DiskCheckpoint::load(path, p);
    auto resumed = start(restored, 33, 0, 0);
    auto const fresh = resumed.begin();
    require(stale.run != fresh.run && stale.generation == fresh.generation &&
        stale.attempt == fresh.attempt && stale.step == fresh.step, "restore identity control");
    refused<std::logic_error>([&] { resumed.cap(stale); });
    require(!resumed.publish(stale, 0), "published stale run");
    resumed.reject(fresh);
}

void reducedStep() {
    Run::Parameters const p{};
    Run run(p);
    Op::Scratch work;
    auto const initial = run.ledger();
    auto grid = placement(run.op(), 0, 0);
    grid.routes.clear();
    for (Index i = 0; i < run.op().size(); ++i) {
        grid.owners[i] = 0;
        grid.routes.push_back(i);
    }
    Site site(42, 0, 1, p, {std::move(grid), run.field(), initial});
    auto const first = site.begin();
    auto const boundary = [&](auto, auto const &point, double t, auto const &) {
        return p.exact(point.x, t);
    };
    auto field = site.accepted().field;
    auto const failed = run.op().advance(field, work, 0., site.cap(first), p.cfl, boundary);
    // Inject a negative numerical vote after valid stage work, then compare
    // the repeated step with a fresh solve using the same reduced bound.
    auto const id = site.retry(first, failed.dt);
    field = site.accepted().field;
    auto const step = run.op().advance(field, work, 0., site.cap(id), p.cfl, boundary);
    Op::Scratch clean;
    auto expected = run.field();
    auto const control = run.op().advance(expected, clean, 0., 0.5 * failed.dt, p.cfl, boundary);
    require(step.dt == control.dt && step.minTheta == control.minTheta &&
        step.boundary == control.boundary && step.source == control.source &&
        !step.retries && !control.retries, "reduced step changed");
    auto ledger = initial;
    ledger.steps = 1;
    ledger.time = ledger.lastDt = step.dt;
    ledger.retries = 1;
    for (int f = 0; f < Op::fields; ++f) ledger.boundary[f] += step.boundary[f];
    require(site.prepare(id, ledger, std::move(field)) == 0 && site.ready(id, 0) &&
        !site.ready(first, 0) && !site.publish(first, 0) && site.publish(id, 0), "retry publication");
    site.confirm(id);
    require(site.accepted().ledger == ledger, "lost retry accounting");
    for (Index i = 0; i < expected.size(); ++i)
        require(same(site.accepted().field[i], expected[i]), "retry contaminated output");
}

void signedZeros() {
    // A separate synthetic transport control uses a real no-op event. Move
    // the tagged row to another owner and check its representation there.
    Run::Parameters const p{};
    Run before(p);
    Run::Op::Scratch scratch;
    while (before.ledger().steps < 7) before.advance(scratch);
    Run after = before;
    after.advance(scratch);
    Participants group{start(before, 73, 0, 0), start(before, 73, 1, 0), start(before, 73, 2, 0)};
    auto const id = begin(group);
    Candidate trial{after.ledger(), after.field()};
    require(!before.ledger().event && after.ledger().event == 1 &&
        sameKeys(group[0].accepted().layout, after.op()) &&
        group[0].accepted().layout.owners[0] == 0, "need an unchanged first event");
    trial.field[0][1][0] = -0.;
    trial.field[0][2][0] = 0.;
    require(prepare(group, id, after.op(), trial, 1, Fault::none), "signed zero vote");
    auto const &receiver = group[1].accepted();
    auto const &row = receiver.field.front();
    require(receiver.layout.routes.front() == 0 && group[1].generation() == 1 &&
        std::bit_cast<std::uint64_t>(row[1][0]) == (std::uint64_t{1} << 63) &&
        std::bit_cast<std::uint64_t>(row[2][0]) == 0, "lost zero sign");
}

}    // namespace

int main() {
    disk();
    controls();
    reducedStep();
    signedZeros();
}
