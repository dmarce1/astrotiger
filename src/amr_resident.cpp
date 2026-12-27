// Collective 2LPT start and bounded particle I/O for synchronized AMR.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_lpt.hpp"
#include "amr_particles.hpp"
#include "amr_resident.hpp"
#include "amr_workers.hpp"
#include "dark_matter_stream.hpp"

namespace problems::mixed {

namespace d = amr::distributed;
namespace c = hpx::collectives;
using dark_matter::Particle;
using dark_matter::Vector;
using Buffers = d::GravityBuffers;
using Packet = std::vector<double>;

void checked(auto const &work) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    if (d::maximum({double(bool(error)), 0, 0, 0})[0]) {
        if (error) std::rethrow_exception(error);
        throw std::runtime_error("A peer rejected the distributed AMR particle state");
    }
}

struct Moments {
    gravity::KickMoments gas;
    double energy = 0;

    void serialize(auto &ar, unsigned) {
        ar & gas.mass & gas.force & gas.torque & gas.geometry.first;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j <= i; ++j)
                ar & gas.geometry.second[i][j];
        ar & energy;
    }
};

struct Totals {
    ParticleTotals value;
    long double energy = 0;

    void serialize(auto &ar, unsigned) {
        ar & value.mass & value.momentum & energy;
    }
};

// Complete the same ordered long-double folds as the local solver. Only
// the accumulated moments cross each ID boundary, including the last one.
struct Store final : d::ParticleStore {
    c::channel_communicator chain = c::create_channel_communicator("/astrotiger/mixed/ordered/",
        c::num_sites_arg{d::sites()}, c::this_site_arg{d::rank()}).get();

    template <class Row>
    void ordered(Row &row, std::size_t tag, auto const &append) const {
        auto const me = d::rank(), sites = d::sites();
        auto const from = c::that_site_arg{me ? me - 1 : sites - 1};
        auto const to = c::that_site_arg{(me + 1) % sites};
        if (me) row = c::get<Row>(chain, from, c::tag_arg{tag}).get();
        append(row);
        c::set(chain, to, std::move(row), c::tag_arg{tag}).get();
        if (!me) row = c::get<Row>(chain, from, c::tag_arg{tag}).get();
    }

    void fold(gravity::KickMoments gas, d::Result &traffic) override {
        checked([&] {
            for (auto const &s : samples)
                if (!s.mass) throw std::runtime_error("Missing AMR particle moment");
        });
        Moments row{gas};
        ordered(row, 0, [&](Moments &r) {
            for (auto const &s : samples) {
                r.gas.add(s.x, s.mass, s.force);
                r.energy += s.mass * s.potential;
            }
        });
        moments = row.gas;
        potential = row.energy;
        traffic.gravityBytes += 16 * sizeof(long double) + sizeof(double);
        ++traffic.gravityPackets;
    }

    Buffers transfer(Buffers out) const override;
    void visitBinding(BindingVisitor const &add) const override;
};

std::unique_ptr<Store> state;

void close() {
    d::resident = nullptr;
    state.reset();
}

// Lagrangian IDs are already contiguous when entering the first interval.
// The final momentum diagnostic needs neither the positions nor a checkpoint.
Totals totals() {
    auto const &s = *state;
    Totals row;
    if (s.repartition) {
        s.ordered(row, 1, [&](Totals &r) {
            for (auto const &body : s.bodies) r.value.append({&body.particle, 1}, r.energy);
        });
    } else {
        Buffers out(d::sites());
        auto const width = s.block();
        auto const first = s.start(d::rank());
        std::vector<std::array<double, 4>> values;
        checked([&] {
            values.resize(s.start(d::rank() + 1) - first);
            for (auto const &[id, body] : s.bodies) {
                auto const &p = body.momentum;
                if (id / width == d::rank()) {
                    values.at(id - first) = {p[0], p[1], p[2], body.mass};
                } else {
                    auto &v = out.at(id / width);
                    v.insert(v.end(), {double(id), p[0], p[1], p[2], body.mass});
                }
            }
        });
        auto const in = s.transfer(std::move(out));
        checked([&] {
            for (auto const &packet : in) {
                if (packet.size() % 5) throw std::runtime_error("Short particle diagnostic packet");
                for (std::size_t i = 0; i < packet.size(); i += 5) {
                    auto &slot = values.at(d::particleId(packet[i]) - first);
                    if (slot[3]) throw std::runtime_error("Duplicate particle diagnostic");
                    std::copy_n(packet.data() + i + 1, 4, slot.begin());
                }
            }
            for (auto const &v : values)
                if (!v[3]) throw std::runtime_error("Missing particle diagnostic");
        });
        s.ordered(row, 1, [&](Totals &r) {
            for (auto const &v : values) {
                Particle const body{{}, {v[0], v[1], v[2]}, v[3]};
                r.value.append({&body, 1}, r.energy);
            }
        });
    }
    return row;
}

// Partition by x plane, with one extra plane on each of the first
// remainder sites. The lattice and the gas mesh need not have equal widths.
struct Planes {
    std::size_t width, sites;
    std::size_t first(std::size_t site) const {
        return width / sites * site + std::min(width % sites, site);
    }
    std::size_t owner(std::size_t i) const {
        auto const n = width / sites, r = width % sites;
        return i < (n + 1) * r ? i / (n + 1) : r + (i - (n + 1) * r) / n;
    }
};

// On two sites every nonlocal packet already has the root as one
// endpoint. Otherwise the collective exchanges only presence flags,
// and the payload goes straight to the peer over its HPX channel.
Buffers Store::transfer(Buffers out) const {
    if (out.size() <= 2) return d::exchange(std::move(out));
    auto const me = d::rank();
    Buffers flags(out.size());
    for (std::size_t peer = 0; peer < flags.size(); ++peer)
        if (peer != me && !out[peer].empty()) flags[peer].push_back(1.);
    auto const expected = d::exchange(std::move(flags));
    std::vector<hpx::future<void>> sends;
    for (std::size_t i = 0; i < out.size(); ++i)
        if (i != me && !out[i].empty())
            sends.push_back(c::set(chain, c::that_site_arg{i}, std::move(out[i]), c::tag_arg{2}));
    for (std::size_t i = 0; i < out.size(); ++i) {
        if (i == me) continue;
        if (!expected[i].empty())
            out[i] = c::get<Packet>(chain, c::that_site_arg{i}, c::tag_arg{2}).get();
        else
            out[i].clear();
    }
    for (auto &send : sends) send.get();
    return out;
}

Packet open(std::size_t count, int width, double length, double gravity, double internal) {
    if (state) throw std::logic_error("Nested distributed particle session");
    state = std::make_unique<Store>();
    d::resident = state.get();
    state->count = count;
    if (!width) return {};    // Restart. Stream the original ID intervals instead.
#ifndef ASTROTIGER_DISTRIBUTED_2LPT
    throw std::invalid_argument("Distributed 2LPT requires ASTROTIGER_DISTRIBUTED_2LPT=ON");
#else
    auto const &o = getOptions();
    auto slab = dark_matter::generate2LptSlab(o.lpt, o.lptEpoch, o.grid.boxLength, count, gravity);
    auto const me = d::rank();
    Planes const layout{std::size_t(width), d::sites()};
    auto const first = layout.first(me), end = layout.first(me + 1);
    auto const projection = gasProjection(width, length, internal);
    Buffers outgoing(layout.sites);
    Packet gas;
    checked([&] {
        if (slab.firstId > count || slab.particles.size() > count - slab.firstId)
            throw std::runtime_error("Invalid AMR 2LPT slab");
        // All particles of a generated lattice have equal mass. Check the
        // split collectively before routing, but deposit with the full mass.
        if (!slab.particles.empty()) {
            double const mass = slab.particles.front().mass * projection.cold;
            if (!(mass > 0 && std::isfinite(mass)))
                throw std::invalid_argument("Invalid cold particle mass after 2LPT split");
        }
        gas.resize(4 + 5 * (end - first) * width * width);
        gas[0] = double(slab.firstId);
        gas[1] = double(slab.particles.size());
        for (auto &body : slab.particles) {
            projection.convert(body);
            auto const &x = body.position;
            auto const &p = body.momentum;
            double const u = x[0] * projection.cloud.inverseSpacing - 0.5;
            int const i = int(std::floor(u));
            auto const left = layout.owner(i < 0 ? width - 1 : i);
            auto const right = layout.owner(i + 1 == width ? 0 : i + 1);
            auto const send = [&](std::size_t dest) {
                if (dest == me) return;
                auto &packet = outgoing[dest];
                if (packet.empty()) {
                    gas[3] += 1 + (layout.sites > 2);
                    packet.push_back(body.mass);    // Uniform lattice mass.
                }
                packet.insert(packet.end(), {x[0], x[1], x[2], p[0], p[1], p[2]});
            };
            send(left);
            if (right != left && u != i) send(right);
        }
        dark_matter::validate(slab.particles, length);
        for (auto const &v : outgoing)
            if (!v.empty()) gas[2] += double((v.size() + (layout.sites > 2)) * sizeof(double));
    });
    auto incoming = state->transfer(std::move(outgoing));
    auto const add = [&](int i, int j, int k, double rho, double energy, Vector const &p) {
        if (std::size_t(i) < first || std::size_t(i) >= end) return;
        auto *cell = gas.data() + 4 + 5 * (((i - first) * width + j) * width + k);
        for (int d = 0; d < 3; ++d) cell[d] += rho * p[d];
        cell[3] += rho;
        cell[4] += rho * energy;
    };
    // Source rank and local lattice index together are global ID order.
    // Pre-summing a halo plane would change rounding at seams.
    for (std::size_t peer = 0; peer < incoming.size(); ++peer) {
        if (peer == me) {
            for (auto const &body : slab.particles) projection.deposit(body, add);
        } else if (!incoming[peer].empty()) {
            auto const &packet = incoming[peer];
            if ((packet.size() - 1) % 6) throw std::runtime_error("Incomplete crossing cloud");
            for (std::size_t i = 1; i < packet.size(); i += 6) {
                auto const *v = packet.data() + i;
                projection.deposit({{v[0], v[1], v[2]}, {v[3], v[4], v[5]}, packet[0]}, add);
            }
        }
    }
    incoming.clear();
    auto &bodies = state->bodies;
    bodies.reserve(slab.particles.size());
    for (auto &body : slab.particles) {
        body.mass *= projection.cold;
        bodies.push_back({slab.firstId + bodies.size(), body});
    }
    return gas;
#endif
}

void load(std::size_t first, Packet rows) {
    auto &bodies = state->bodies;
    if (rows.size() % 7 || first != state->start(d::rank()) + bodies.size() ||
        first + rows.size() / 7 > state->start(d::rank() + 1))
        throw std::runtime_error("Invalid AMR particle restart interval");
    for (std::size_t i = 0; i < rows.size(); i += 7) {
        auto const *v = rows.data() + i;
        bodies.push_back({first++, {{v[0], v[1], v[2]}, {v[3], v[4], v[5]}, v[6]}});
    }
}

Packet fetch(std::size_t first, std::size_t last) {
    auto const &bodies = state->bodies;
    auto const less = [](auto const &body, std::size_t id) { return body.id < id; };
    auto it = std::lower_bound(bodies.begin(), bodies.end(), first, less);
    auto const end = std::lower_bound(it, bodies.end(), last, less);
    Packet rows;
    rows.reserve((end - it) * d::bodySize);
    for (; it != end; ++it) d::packBody(rows, *it);
    return rows;
}

Packet binding(std::size_t first, std::size_t last) {
    auto const start = state->start(d::rank());
    Packet packet;
    packet.reserve(4 * (last - first));
    for (auto id = first; id < last; ++id) {
        auto const &x = state->samples.at(id - start).x;
        packet.insert(packet.end(), {x[0], x[1], x[2], state->binding.at(id - start)});
    }
    return packet;
}

}    // namespace problems::mixed

HPX_PLAIN_ACTION(problems::mixed::open, openAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::close, closeAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::load, loadAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::fetch, fetchAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::binding, bindingAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::totals, totalAmrParticles_action);

namespace problems {
namespace mixed {

// One driver joins every dispatched action before starting another phase,
// including when a data check on the console throws.
template <class Action>
void all(auto const &consume, auto... args) {
    auto const &targets = d::workerTargets();
    using Future = decltype(hpx::async<Action>(targets.front(), args...));
    std::vector<Future> pending;
    pending.reserve(targets.size());
    for (auto const &target : targets)
        pending.push_back(hpx::async<Action>(target, args...));
    std::exception_ptr error;
    for (std::size_t i = 0; i < pending.size(); ++i) {
        try {
            consume(i, pending[i].get());
        } catch (...) {
            if (!error) error = std::current_exception();
        }
    }
    if (error) std::rethrow_exception(error);
}

void Store::visitBinding(BindingVisitor const &add) const {
    auto const &targets = d::workerTargets();
    for (std::size_t site = 0; site < targets.size(); ++site) {
        for (auto first = start(site); first < start(site + 1); ) {
            auto const last = std::min(first + 8192, start(site + 1));
            auto const rows = site ?
                hpx::async<bindingAmrParticles_action>(targets[site], first, last).get() :
                mixed::binding(first, last);
            if (rows.size() != 4 * (last - first))
                throw std::runtime_error("Invalid AMR regrid binding interval");
            for (std::size_t i = 0; i < rows.size(); i += 4)
                add({rows[i], rows[i+1], rows[i+2]}, rows[i+3]);
            first = last;
        }
    }
}

}    // namespace mixed

ResidentSession::~ResidentSession() {
    if (!count_) return;
    for (auto const &target : amr::distributed::workerTargets()) {
        try {
            hpx::async<closeAmrParticles_action>(target).get();
        } catch (...) {
            std::fprintf(stderr, "Failed to release AMR particle owner\n");
        }
    }
}

void ResidentSession::initialize(int width, double length, double gravity, double internal,
    Cell const &store) {
    auto const count = getOptions().initial.particleCount;
    if (!count || count >= (std::size_t{1} << 53))
        throw std::invalid_argument("Invalid distributed AMR lattice size");
    count_ = count;
    mixed::Planes const layout{std::size_t(width), amr::distributed::sites()};
    std::size_t next = 0, local = 0, bytes = 0, packets = 0;
    mixed::all<openAmrParticles_action>([&](std::size_t site, mixed::Packet const &gas) {
        auto const first = layout.first(site), end = layout.first(site + 1);
        if (gas.size() != 4 + 5 * (end - first) * width * width || gas[0] != double(next))
            throw std::runtime_error("Invalid distributed 2LPT gas slab");
        next += amr::distributed::particleId(gas[1]);
        if (!site) local = next;
        bytes += std::size_t(gas[2]) + (site ? sizeof(double) * gas.size() : 0);
        packets += std::size_t(gas[3]) + (site != 0);
        auto const *cell = gas.data() + 4;
        for (std::size_t i = first; i < end; ++i)
            for (int j = 0; j < width; ++j)
                for (int k = 0; k < width; ++k, cell += 5) store(int(i), j, k, cell);
    }, count_, width, length, gravity, internal);
    if (next != count_) throw std::runtime_error("Incomplete distributed AMR lattice");
    std::printf("lpt_local_particles=%zu lpt_remote_particles=%zu lpt_remote_cells=%zu "
                "lpt_deposit_bytes=%zu lpt_deposit_packets=%zu\n",
        local, count_ - local, (layout.width - layout.first(1)) * width * width, bytes, packets);
}

void ResidentSession::beginRead(std::size_t count) {
    if (!count || count >= (std::size_t{1} << 53))
        throw std::invalid_argument("Invalid AMR restart particle count");
    count_ = count;
    mixed::all<openAmrParticles_action>([](auto, auto const &) {}, count_, 0, 0., 0., 0.);
}

void ResidentSession::load(std::size_t first, std::span<Particle const> block) {
    auto const &owners = amr::distributed::workerTargets();
    peak_ = std::max(peak_, block.size());
    while (!block.empty()) {
        auto const site = first / mixed::state->block();
        auto const part = block.first(std::min(block.size(), mixed::state->start(site + 1) - first));
        mixed::Packet rows;
        rows.reserve(part.size() * 7);
        for (auto const &[x, p, mass] : part)
            rows.insert(rows.end(), {x[0], x[1], x[2], p[0], p[1], p[2], mass});
        if (site) hpx::async<loadAmrParticles_action>(owners[site], first, std::move(rows)).get();
        else mixed::load(first, std::move(rows));
        first += part.size();
        block = block.subspan(part.size());
    }
}

void ResidentSession::fetch(std::size_t first, std::span<Particle> block) {
    peak_ = std::max(peak_, block.size());
    std::fill(block.begin(), block.end(), Particle{});
    std::size_t received = 0;
    mixed::all<fetchAmrParticles_action>([&](std::size_t, mixed::Packet const &rows) {
        std::span<double const> packet(rows);
        while (!packet.empty()) {
            auto const [id, body] = amr::distributed::unpackBody(packet);
            if (id - first >= block.size() || block[id - first].mass)
                throw std::runtime_error("Invalid AMR snapshot particle ID");
            block[id - first] = body;
            ++received;
        }
    }, first, first + block.size());
    if (received != block.size()) throw std::runtime_error("Incomplete AMR particle snapshot");
}

ParticleTotals ResidentSession::totals() const {
    ParticleTotals result;
    mixed::all<totalAmrParticles_action>([&](std::size_t site, mixed::Totals const &row) {
        if (!site) {
            result = row.value;
            result.kinetic = 0.5L * row.energy;
        }
    });
    return result;
}

ParticleTotals ResidentSession::snapshot(std::string const &base, dark_matter::Snapshot step) {
    ParticleCsv csv(base, step);
    std::vector<Particle> buffer(blockSize());
    ParticleTotals result;
    long double energy = 0;
    for (std::size_t first = 0; first < count_; first += buffer.size()) {
        auto const block = std::span(buffer).first(std::min(buffer.size(), count_ - first));
        fetch(first, block);
        csv.append(block);
        result.append(block, energy);
    }
    csv.finish();
    result.kinetic = 0.5L * energy;
    return result;
}

}    // namespace problems
