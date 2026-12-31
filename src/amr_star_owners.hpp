// Formation at a synchronized resident-gravity endpoint. No particle or gas
// field is gathered on the console during evolution.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_particles.hpp"
#include "amr_resident.hpp"
#include "amr_star_formation.hpp"
#include "amr_stellar_light.hpp"

namespace problems::stellar {

namespace d = amr::distributed;
namespace sf = star_formation::detail;
using Packet = std::vector<double>;
using Buffers = d::GravityBuffers;

// Join local failures before any owner enters the next exchange. The three
// status words also carry level bounds or a global no-creation decision.
inline std::array<double, 4> vote(auto work) {
    std::exception_ptr failure;
    std::array<double, 4> status{};
    try {
        work(status);
    } catch (...) {
        failure = std::current_exception();
        status[0] = 1;
    }
    status = d::maximum(status);
    if (status[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("A peer rejected the star formation step");
    }
    return status;
}

// One exactly representable word identifies the donor, normal component
// and whether a coarse receiver needs the two conservative means.
inline double key(std::size_t patches, std::size_t p, std::size_t i, int axis, bool restricted) {
    return double(6 * (i * patches + p) + 2 * axis + restricted);
}

struct Stencils {
    Buffers keys;
    std::vector<std::vector<std::array<double, 2>>> values;

    std::array<double, 2> operator()(auto const &mesh, std::size_t p, std::size_t i,
        int axis, bool restricted) const {
        if (mesh.owns(p)) return sf::LocalValues{}(mesh, p, i, axis, restricted);
        auto const peer = mesh.owner(p);
        auto const &table = keys[peer];
        auto const k = key(mesh.size(), p, i, axis, restricted);
        auto const it = std::lower_bound(table.begin(), table.end(), k);
        if (it == table.end() || *it != k)
            throw std::runtime_error("Missing star formation stencil");
        return values[peer][it - table.begin()];
    }

    void prepare(auto const &mesh, double length, star_formation::Model const &model,
        std::array<double, 4> &status) {
        keys.resize(d::sites());
        // Only a patch boundary can require a remote stencil. The global
        // bounds also serve as an empty-work vote for high density cuts.
        auto const request = [&](auto const &grid, std::size_t p, std::size_t i, int axis, bool fine) {
            if (!grid.owns(p)) {
                keys[grid.owner(p)].push_back(key(grid.size(), p, i, axis, fine));
                status[3] = 1;
            }
            return std::array<double, 2>{0., 1.};
        };
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            if (std::size_t(box.volume()) > (std::size_t{1} << 53) / 6 / mesh.size())
                throw std::overflow_error("AMR star formation stencil exceeds packet precision");
            if (!mesh.owns(p)) continue;
            int const n = mesh.baseWidth() * amr::refinementPower(level);
            double const dx = length / n, volume = dx * dx * dx;
            auto const &rho = mesh.state(p)[3][0];
            forEach(box, [&](auto const &x) {
                if (!sf::possible(model, rho[box.flatten(x)], volume)) return;
                status[1] = std::max(status[1], double(mesh.maxLevel() + 1 - level));
                status[2] = std::max(status[2], double(level + 1));
                for (int axis = 0; axis < 3; ++axis) {
                    for (int side : {-1, 1}) {
                        int const j = x[axis] + side;
                        if (j >= box.lowerBound(axis) && j < box.upperBound(axis)) continue;
                        auto y = x;
                        y[axis] = j < 0 ? n - 1 : j == n ? 0 : j;
                        sf::neighbor(mesh, level, y, axis, request);
                    }
                }
            });
        }
        for (auto &row : keys) {
            std::sort(row.begin(), row.end());
            row.erase(std::unique(row.begin(), row.end()), row.end());
        }
    }
};

inline void answer(auto const &mesh, Packet const &requests, Packet &out) {
    out.reserve(requests.size());
    for (double value : requests) {
        auto const k = d::particleId(value);
        auto const p = k / 6 % mesh.size(), cell = k / 6 / mesh.size();
        if (!mesh.owns(p) || cell >= std::size_t(mesh.region(p).box.volume()))
            throw std::runtime_error("Invalid stellar donor cell");
        auto const [momentum, rho] = sf::LocalValues{}(mesh, p, cell, k / 2 % 3, k % 2);
        if (k % 2) {
            out.push_back(momentum);
            out.push_back(rho);
        } else {
            out.push_back(rho > 0 ? momentum / rho : 0.);
        }
    }
}

struct Crossing {
    std::size_t id;
    dark_matter::Vector position;
    double mass;
};

// Route each crossing cloud just once per destination, even if several
// corners and AMR levels need it. The receiving owner deposits in ID order.
inline void sendClouds(auto const &mesh, double length, int lo, int hi, Buffers &out) {
    auto const me = d::rank();
    std::vector<std::size_t> seen(out.size(), d::resident->count);
    std::vector<d::ParticleIds> ids(out.size());
    std::vector<dark_matter::detail::Cloud> clouds;
    for (int level = lo; level <= hi; ++level)
        clouds.emplace_back(mesh.baseWidth() * amr::refinementPower(level), length);
    for (auto const &[id, body] : d::resident->bodies) {
        for (int level = lo; level <= hi; ++level) {
            clouds[level - lo].visit(body.position, [&](int i, int j, int k, double weight) {
                if (!weight) return;
                auto const [p, cell] = mesh.locateCell(level, {i, j, k});
                auto const peer = mesh.owner(p);
                if (peer == me || seen[peer] == id || mesh.region(p).level != level) return;
                seen[peer] = id;
                auto &row = out[peer];
                ids[peer].append(row, id);
                row.insert(row.end(), body.position.begin(), body.position.end());
                row.push_back(body.mass);
            });
        }
    }
}

inline void receive(Buffers const &packets, Stencils &stencils, std::vector<Crossing> &ghosts) {
    stencils.values.resize(packets.size());
    for (std::size_t peer = 0; peer < packets.size(); ++peer) {
        std::span<double const> in(packets[peer]);
        auto &values = stencils.values[peer];
        values.reserve(stencils.keys[peer].size());
        for (double k : stencils.keys[peer]) {
            bool const pair = std::size_t(k) % 2;
            if (in.size() < 1u + pair) throw std::runtime_error("Incomplete stellar stencil");
            values.push_back({in[0], pair ? in[1] : 1.});
            in = in.subspan(1 + pair);
        }
        d::ParticleIds::visit(in, 4, [&](std::size_t id, auto row) {
            if (id >= d::resident->count || !(row[3] > 0))
                throw std::runtime_error("Invalid stellar particle cloud");
            ghosts.push_back({id, {row[0], row[1], row[2]}, row[3]});
        });
    }
    std::sort(ghosts.begin(), ghosts.end(), [](auto const &a, auto const &b) { return a.id < b.id; });
}

// A rank can own several disjoint segments of the serial order. Exchange
// one count and one prefix per productive patch, never a list of stars.
inline void runs(std::span<sf::Event const> events, auto apply) {
    while (!events.empty()) {
        std::size_t n = 1;
        while (n < events.size() && events[n].patch == events[0].patch) ++n;
        apply(events.first(n));
        events = events.subspan(n);
    }
}

inline bool select(auto const &mesh, double length, double dt, star_formation::Model const &model,
    d::Result &traffic, std::vector<sf::Event> &events, Buffers &counts) {
    Stencils stencils;
    Buffers queries;
    auto const bounds = vote([&](auto &status) {
        stencils.prepare(mesh, length, model, status);
        if (status[3]) queries = stencils.keys;
        else queries.resize(d::sites());
    });
    if (!bounds[2]) return false;
    if (bounds[3]) queries = d::exchangeGravity(std::move(queries), traffic);
    Buffers out;
    vote([&](auto &) {
        out.resize(d::sites());
        for (std::size_t peer = 0; peer < queries.size(); ++peer)
            answer(mesh, queries[peer], out[peer]);
        queries.clear();
        sendClouds(mesh, length, mesh.maxLevel() + 1 - int(bounds[1]), int(bounds[2]) - 1, out);
    });
    auto incoming = d::exchangeGravity(std::move(out), traffic);
    auto const status = vote([&](auto &flags) {
        std::vector<Crossing> ghosts;
        receive(incoming, stencils, ghosts);
        incoming.clear();
        double const cooling = getOptions().starFormation.coolingTime;
        auto const visit = [&](auto add) {
            auto it = ghosts.begin();
            for (auto const &[id, particle] : d::resident->bodies) {
                while (it != ghosts.end() && it->id < id) add(*it++);
                add(particle);
            }
            while (it != ghosts.end()) add(*it++);
        };
        events = sf::select(mesh, length, dt, model, [cooling](auto, auto) {
            return cooling < 0 ? std::numeric_limits<double>::infinity() : cooling;
        }, stencils, visit);
        flags[1] = !events.empty();
        counts.resize(d::sites());
        runs(events, [&](auto batch) {
            counts[0].push_back(double(batch.front().patch));
            counts[0].push_back(double(batch.size()));
        });
    });
    return status[1] != 0;
}

inline Buffers number(auto const &mesh, Buffers const &counts) {
    struct Run {
        std::size_t patch, count;
    };
    std::vector<Run> patches;
    for (std::size_t peer = 0; peer < counts.size(); ++peer) {
        auto const &row = counts[peer];
        if (row.size() % 2) throw std::runtime_error("Incomplete star counts");
        for (std::size_t j = 0; j < row.size(); j += 2) {
            auto const p = d::particleId(row[j]), count = d::particleId(row[j + 1]);
            if (p >= mesh.size() || mesh.owner(p) != peer || !count ||
                    count > std::size_t(mesh.region(p).box.volume()))
                throw std::runtime_error("Invalid stellar patch count");
            patches.push_back({p, count});
        }
    }
    std::sort(patches.begin(), patches.end(), [&](Run a, Run b) {
        int const x = mesh.region(a.patch).level, y = mesh.region(b.patch).level;
        return x == y ? a.patch < b.patch : x < y;
    });
    Buffers offsets(counts.size(), Packet(1));
    auto next = d::resident->count;
    auto previous = mesh.size();
    for (auto const &[p, count] : patches) {
        if (p == previous || count >= (std::size_t{1} << 53) - next)
            throw std::overflow_error("Invalid distributed stellar ID range");
        offsets[mesh.owner(p)].push_back(double(next));
        next += count;
        previous = p;
    }
    for (auto &row : offsets) row.front() = double(next);
    return offsets;
}

inline Packet prefixes(auto const &mesh, Buffers out, d::Result &traffic) {
    auto const root = d::rank() == 0;
    Packet own;
    if (root) own.swap(out[0]);
    auto counts = d::exchangeGravity(std::move(out), traffic);
    vote([&](auto &) {
        if (root) {
            counts[0].swap(own);
            out = number(mesh, counts);
            own.swap(out[0]);
        } else {
            out = Buffers(d::sites());
        }
    });
    auto rows = d::exchangeGravity(std::move(out), traffic);
    return root ? std::move(own) : std::move(rows[0]);
}

inline bool create(auto &mesh, double length, double dt, star_formation::Model const &model,
    d::Result &result, auto &gravity) {
    OCTOII_APEX_PHASE(timer, "stars.create");
    if (!model.efficiency) return false;
    std::vector<sf::Event> events;
    Buffers counts;
    if (!select(std::as_const(mesh), length, dt, model, result, events, counts)) return false;
    auto const offsets = prefixes(mesh, std::move(counts), result);

    // Drop the old field before growth. The driver rebuilds it on every
    // site using the new ID intervals, even on an idle owner.
    gravity.reset();
    auto &store = *d::resident;
    std::optional<sf::Metals> metals;
    std::size_t next = 0;
    vote([&](auto &) {
        next = d::particleId(offsets.at(0));
        std::size_t i = 1, first = store.count;
        runs(events, [&](auto batch) {
            auto const id = d::particleId(offsets.at(i++));
            if (id < first || id + batch.size() > next)
                throw std::runtime_error("Invalid stellar birth prefix");
            first = id + batch.size();
        });
        if (i != offsets.size() || next <= store.count)
            throw std::runtime_error("Invalid stellar census");
        if (events.empty()) return;
        metals.emplace();
        auto &bodies = store.bodies;
        auto const need = bodies.size() + events.size();
        if (need > bodies.capacity())
            bodies.reserve(std::max(need, bodies.size() + bodies.size() / 2));
        mixed::reserveBirths(events.size());
    });
    std::size_t i = 1;
    runs(events, [&](auto batch) {
        auto id = std::size_t(offsets[i++]);
        sf::apply(mesh, length, result.time, batch, *metals, [&](auto const &body, auto const &birth) {
            mixed::recordBirth(id, birth);
            store.bodies.push_back({id++, body});
        });
    });
    store.count = next;
    return true;
}

inline bool form(auto &mesh, double length, double dt, star_formation::Model const &model,
    d::Result &result, auto &gravity) {
    bool const created = create(mesh, length, dt, model, result, gravity);
    auto &store = *d::resident;
    if (!model.feedback.active()) return created;
    if (store.count == store.cold) {
        if (model.feedback.uv) advanceUV(mesh, length, dt, model.feedback, false);
        return created;
    }

    auto *light = model.feedback.uv ? &d::lightMesh(d::stellarLightKey()) : nullptr;
    auto const deposit = [&] {
        auto const bodies = store.stellarBodies();
        bool returned = false;
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            assert(bodies[i].id == store.births[i].id);
            returned |= sf::depositFeedback(mesh, length, result.time, dt, model.feedback,
                bodies[i].particle, store.births[i].birth, light);
        }
        return returned;
    };
    // Creation already committed every owner to a rebuild. Only a
    // feedback-only step needs another vote, including idle owners.
    bool rebuild = created;
    if (created || !model.feedback.gas())
        deposit();
    else
        rebuild = vote([&](auto &flags) { flags[1] = deposit(); })[1] != 0;
    if (light) advanceUV(mesh, length, dt, model.feedback, true);
    return rebuild;
}

}    // namespace problems::stellar
