// Collective 2LPT start and bounded particle I/O for synchronized AMR.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

#include "amr_gas.hpp"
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

// HPX channel get copies its value from a const reference. Share the
// vector locally across that copy, but serialize just the vector itself.
struct ChannelPacket {
    std::shared_ptr<Packet> data = std::make_shared<Packet>();

    void serialize(auto &ar, unsigned) {
        ar & *data;
    }
};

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
    long double energy = 0, stellar = 0;

    void append(std::size_t id, Particle const &body, std::size_t cold) {
        value.append({&body, 1}, energy);
        if (id >= cold) stellar += body.mass;
    }

    void serialize(auto &ar, unsigned) {
        ar & value.mass & value.momentum & energy;
        if (getOptions().starFormation.enabled) ar & stellar;
    }
};

// Complete the same ordered long-double folds as the local solver. Only
// the accumulated moments cross each ID boundary, including the last one.
struct Store final : d::ParticleStore {
    c::channel_communicator chain = c::create_channel_communicator("/octoII/mixed/ordered/",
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
                r.energy += dark_matter::detail::bindingEnergy(s.mass, s.potential);
            }
        });
        moments = row.gas;
        // Only the initial gas sums passed through binary64. Keep their
        // precision locally without adding a field to the ordered messages.
        moments.packed = gas.packed;
        potential = row.energy;
        traffic.gravityBytes += 16 * sizeof(long double) + sizeof(double);
        ++traffic.gravityPackets;
    }

    Buffers transfer(Buffers out) const override;
};

std::unique_ptr<Store> state;

// Reserve before voting on a source step. Feedback moves the records
// with the stellar suffix. Otherwise they stay on the creating locality.
void reserveBirths(std::size_t extra) {
    auto &records = state->births;
    auto const limit = records.max_size();
    if (extra > limit - records.size())
        throw std::length_error("Too many resident star records");
    auto const required = records.size() + extra;
    if (required > records.capacity()) {
        auto const n = records.capacity();
        records.reserve(std::max(required, n + std::min(n / 2, limit - n)));
    }
}

void recordBirth(std::size_t id, star_formation::Birth birth) {
    auto &records = state->births;
    assert(id >= state->cold && (records.empty() || records.back().id < id));
    assert(records.size() < records.capacity());
    records.push_back({id, birth});
}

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
            for (auto const &[id, body] : s.bodies) r.append(id, body, s.cold);
        });
    } else {
        Buffers out(d::sites());
        auto const width = s.block();
        auto const first = s.start(d::rank());
        std::vector<std::array<double, 4>> values;
        checked([&] {
            values.resize(s.start(d::rank() + 1) - first);
            std::vector<d::ParticleIds> ids(out.size());
            for (auto const &[id, body] : s.bodies) {
                auto const &p = body.momentum;
                if (id / width == d::rank()) {
                    values.at(id - first) = {p[0], p[1], p[2], body.mass};
                } else {
                    auto &v = out.at(id / width);
                    ids[id / width].append(v, id);
                    v.insert(v.end(), {p[0], p[1], p[2], body.mass});
                }
            }
        });
        auto const in = s.transfer(std::move(out));
        checked([&] {
            for (auto const &packet : in) {
                std::span<double const> in(packet);
                d::ParticleIds::visit(in, 4, [&](std::size_t id, auto row) {
                    auto &slot = values.at(id - first);
                    if (slot[3]) throw std::runtime_error("Duplicate particle diagnostic");
                    std::copy_n(row.data(), 4, slot.begin());
                });
            }
            for (auto const &v : values)
                if (!v[3]) throw std::runtime_error("Missing particle diagnostic");
        });
        s.ordered(row, 1, [&](Totals &r) {
            auto id = first;
            for (auto const &v : values) {
                Particle const body{{}, {v[0], v[1], v[2]}, v[3]};
                r.append(id++, body, s.cold);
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
    for (std::size_t i = 0; i < out.size(); ++i) {
        if (i == me || out[i].empty()) continue;
        ChannelPacket packet{std::make_shared<Packet>(std::move(out[i]))};
        sends.push_back(c::set(chain, c::that_site_arg{i}, std::move(packet), c::tag_arg{2}));
    }

    // Finish this tag before propagating the first failure. A retry must
    // not consume a packet from the failed exchange.
    std::exception_ptr error;
    auto const finish = [&](auto const &work) {
        try {
            work();
        } catch (...) {
            if (!error) error = std::current_exception();
        }
    };
    for (std::size_t i = 0; i < out.size(); ++i) {
        if (i == me) continue;
        if (expected[i].empty()) {
            out[i].clear();
            continue;
        }
        finish([&] {
            auto packet = c::get<ChannelPacket>(chain, c::that_site_arg{i}, c::tag_arg{2}).get();
            out[i] = std::move(*packet.data);
        });
    }
    for (auto &send : sends) finish([&] { send.get(); });
    if (error) std::rethrow_exception(error);
    return out;
}

Packet open(std::size_t count, std::size_t cold, int width, double length, double gravity, double internal) {
    if (state) throw std::logic_error("Nested distributed particle session");
    state = std::make_unique<Store>();
    d::resident = state.get();
    state->count = count;
    state->cold = cold;
    if (!width) return {};    // Restart. Stream the original ID intervals instead.
#ifndef OCTOII_DISTRIBUTED_2LPT
    throw std::invalid_argument("Distributed 2LPT requires OCTOII_DISTRIBUTED_2LPT=ON");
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
    checked([&] {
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
    });
    // Transfer only intersections of this slab with other owners' leaves.
    // The action reply is fixed-size, independent of the mesh volume.
    installPlanes(width, first, end, gas);
    return Packet(gas.begin(), gas.begin() + 4);
#endif
}

// Number of original cold particles in an ID interval of length n.
std::size_t prefix(std::size_t first, std::size_t n, std::size_t cold) {
    return first < cold ? std::min(n, cold - first) : 0;
}

void load(std::size_t first, Packet rows) {
    auto &s = *state;
    auto const end = s.start(d::rank() + 1);
    if (first != s.start(d::rank()) + s.bodies.size() || first > end)
        throw std::runtime_error("Invalid AMR particle restart interval");
    auto const cold = prefix(first, rows.size() / 7, s.cold);
    auto const extra = rows.size() - 7 * cold;
    auto const stars = extra / 10;
    if (extra % 10 || cold + stars > end - first)
        throw std::runtime_error("Invalid AMR particle restart block");
    if (stars) reserveBirths(stars);
    for (std::size_t i = 0; i < rows.size(); ) {
        auto const *v = rows.data() + i;
        s.bodies.push_back({first, {{v[0], v[1], v[2]}, {v[3], v[4], v[5]}, v[6]}});
        i += 7;
        if (first >= s.cold) {
            recordBirth(first, {v[7], v[8], v[9]});
            i += 3;
        }
        ++first;
    }
}

enum class Columns : std::uint8_t { particles, births, both };

// Each sorted stream can belong to a different locality. Keep one HPX
// request per owner and ID interval even for a joint checkpoint block.
Packet fetch(std::size_t first, std::size_t last, Columns columns) {
    auto const range = [&](auto const &entries, std::size_t lo, std::size_t fields,
                           d::ParticleIds::Size &count) {
        auto const less = [](auto const &row, std::size_t id) { return row.id < id; };
        auto const it = std::lower_bound(entries.begin(), entries.end(), lo, less);
        auto const end = std::lower_bound(it, entries.end(), last, less);
        for (auto p = it; p != end; ++p) count.add(p->id, fields);
        return std::span(it, end);
    };
    d::ParticleIds::Size bodySize, birthSize;
    std::span<d::Body const> bodies;
    std::span<Store::Record const> births;
    if (columns != Columns::births)
        bodies = range(state->bodies, first, d::bodySize - 1, bodySize);
    if (columns != Columns::particles)
        births = range(state->births, std::max(first, state->cold), 3, birthSize);
    Packet rows;
    if (bodies.empty() && births.empty()) return rows;
    rows.reserve(bodySize.words + birthSize.words + (columns == Columns::both));
    if (columns == Columns::both) rows.push_back(double(bodies.size()));
    d::ParticleIds ids;
    for (auto const &body : bodies) d::packBody(rows, body, ids);
    d::ParticleIds stellarIds;
    for (auto const &[id, birth] : births) {
        stellarIds.append(rows, id);
        rows.insert(rows.end(), {birth.time, birth.dynamicalTime, birth.metallicity});
    }
    return rows;
}

}    // namespace problems::mixed

HPX_PLAIN_ACTION(problems::mixed::open, openAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::close, closeAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::load, loadAmrParticles_action);
HPX_PLAIN_ACTION(problems::mixed::fetch, fetchAmrParticles_action);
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

}    // namespace mixed

ResidentSession::~ResidentSession() {
    cancelRead();
}

std::size_t ResidentSession::count() const {
    return cold_ ? mixed::state->count : 0;
}

void ResidentSession::cancelRead() noexcept {
    if (!cold_) return;
    for (auto const &target : amr::distributed::workerTargets()) {
        try {
            hpx::async<closeAmrParticles_action>(target).get();
        } catch (...) {
            std::fprintf(stderr, "Failed to release AMR particle owner\n");
        }
    }
    cold_ = peak_ = 0;
    stellarMass_ = 0;
}

void ResidentSession::initialize(int width, double length, double gravity, double internal) {
    auto const count = getOptions().initial.particleCount;
    if (!count || count >= (std::size_t{1} << 53))
        throw std::invalid_argument("Invalid distributed AMR lattice size");
    cold_ = count;
    mixed::Planes const layout{std::size_t(width), amr::distributed::sites()};
    std::size_t next = 0, local = 0, bytes = 0, packets = 0;
    mixed::all<openAmrParticles_action>([&](std::size_t site, mixed::Packet const &gas) {
        if (gas.size() != 4 || gas[0] != double(next))
            throw std::runtime_error("Invalid distributed 2LPT gas slab");
        next += amr::distributed::particleId(gas[1]);
        if (!site) local = next;
        bytes += std::size_t(gas[2]) + (site ? sizeof(double) * gas.size() : 0);
        packets += std::size_t(gas[3]) + (site != 0);
    }, count, cold_, width, length, gravity, internal);
    if (next != count) throw std::runtime_error("Incomplete distributed AMR lattice");
    std::printf("lpt_local_particles=%zu lpt_remote_particles=%zu lpt_remote_cells=%zu "
                "lpt_deposit_bytes=%zu lpt_deposit_packets=%zu\n",
        local, count - local, (layout.width - layout.first(1)) * width * width, bytes, packets);
}

void ResidentSession::beginRead(std::size_t count) {
    beginStarRead(count, 0);
}

void ResidentSession::beginStarRead(std::size_t count, std::size_t stars) {
    if (cold_ || mixed::state) throw std::logic_error("Nested distributed particle session");
    if (stars >= count || count >= (std::size_t{1} << 53))
        throw std::invalid_argument("Invalid AMR restart particle count");
    cold_ = count - stars;
    mixed::all<openAmrParticles_action>([](auto, auto const &) {}, count, cold_, 0, 0., 0., 0.);
}

void ResidentSession::load(std::size_t first, std::span<Particle const> block) {
    loadWithBirths(first, block, {});
}

void ResidentSession::loadWithBirths(std::size_t first, std::span<Particle const> block,
    std::span<Birth const> births) {
    if (first > count() || block.size() > count() - first ||
        births.size() != block.size() - mixed::prefix(first, block.size(), cold_))
        throw std::runtime_error("Mismatched AMR particle and stellar restart blocks");
    auto const &owners = amr::distributed::workerTargets();
    peak_ = std::max(peak_, block.size());
    while (!block.empty()) {
        auto const site = first / mixed::state->block();
        auto const part = block.first(std::min(block.size(), mixed::state->start(site + 1) - first));
        mixed::Packet rows;
        auto const cold = mixed::prefix(first, part.size(), cold_);
        rows.reserve(part.size() * 7 + (part.size() - cold) * 3);
        auto id = first;
        for (auto const &[x, p, mass] : part) {
            rows.insert(rows.end(), {x[0], x[1], x[2], p[0], p[1], p[2], mass});
            if (id++ >= cold_) {
                auto const &birth = births.front();
                rows.insert(rows.end(), {birth.time, birth.dynamicalTime, birth.metallicity});
                births = births.subspan(1);
            }
        }
        if (site) hpx::async<loadAmrParticles_action>(owners[site], first, std::move(rows)).get();
        else mixed::load(first, std::move(rows));
        first += part.size();
        block = block.subspan(part.size());
    }
}

void ResidentSession::fetch(std::size_t first, std::span<Particle> block) {
    fetchWithBirths(first, block, {});
}

void ResidentSession::fetchBirths(std::size_t first, std::span<Birth> births) {
    if (first < cold_ || first > count() || births.size() > count() - first)
        throw std::out_of_range("Invalid stellar snapshot interval");
    while (!births.empty()) {
        auto const part = births.first(std::min(blockSize(), births.size()));
        fetchWithBirths(first, {}, part);
        first += part.size();
        births = births.subspan(part.size());
    }
}

void ResidentSession::fetchWithBirths(std::size_t first, std::span<Particle> block,
    std::span<Birth> births) {
    using mixed::Columns;
    namespace d = amr::distributed;
    auto const n = block.empty() ? births.size() : block.size();
    if (first > count() || n > count() - first || (!births.empty() &&
            births.size() != n - mixed::prefix(first, n, cold_)))
        throw std::out_of_range("Invalid AMR particle snapshot interval");
    auto const start = first + n - births.size();
    auto const columns = births.empty() ? Columns::particles : block.empty() ? Columns::births : Columns::both;
    peak_ = std::max(peak_, n);
    std::fill(block.begin(), block.end(), Particle{});
    std::fill(births.begin(), births.end(), Birth{});
    std::size_t received = 0, records = 0;
    mixed::all<fetchAmrParticles_action>([&](std::size_t, mixed::Packet const &rows) {
        if (rows.empty()) return;
        std::span<double const> in(rows);
        auto const particle = [&](std::size_t id, auto row) {
            if (id - first >= block.size() || block[id - first].mass)
                throw std::runtime_error("Invalid AMR snapshot particle ID");
            block[id - first] = d::readBody(id, row).particle;
            ++received;
        };
        if (columns == Columns::both) {
            auto const size = d::particleId(in.front());
            in = in.subspan(1);
            d::ParticleIds::visit(in, d::bodySize - 1, particle, size);
        } else if (columns == Columns::particles) {
            d::ParticleIds::visit(in, d::bodySize - 1, particle);
        }
        if (!in.empty())
            d::ParticleIds::visit(in, 3, [&](std::size_t id, auto row) {
                if (id - start >= births.size() || births[id - start].dynamicalTime || !(row[1] > 0))
                    throw std::runtime_error("Invalid stellar birth ID or time");
                births[id - start] = {row[0], row[1], row[2]};
                ++records;
            });
    }, first, first + n, columns);
    if (received != block.size() || records != births.size())
        throw std::runtime_error("Incomplete AMR particle snapshot");
}

ParticleTotals ResidentSession::totals() const {
    ParticleTotals result;
    mixed::all<totalAmrParticles_action>([&](std::size_t site, mixed::Totals const &row) {
        if (!site) {
            result = row.value;
            result.kinetic = 0.5L * row.energy;
            stellarMass_ = row.stellar;
        }
    });
    return result;
}

ParticleTotals ResidentSession::snapshot(std::string const &base, dark_matter::Snapshot step,
    rockstar::Series &halos) {
    auto const n = count();
    halos.begin(cold_);
    ParticleCsv csv(base, step);
    std::vector<Particle> buffer(blockSize());
    ParticleTotals result;
    long double energy = 0, mass = 0;
    for (std::size_t first = 0; first < n; first += buffer.size()) {
        auto const block = std::span(buffer).first(std::min(buffer.size(), n - first));
        fetch(first, block);
        csv.append(block);
        auto const cold = mixed::prefix(first, block.size(), cold_);
        if (cold) halos.append(block.first(cold));
        for (auto const &body : block.subspan(cold)) mass += body.mass;
        result.append(block, energy);
    }
    csv.finish();
    halos.finish(base, step);
    result.kinetic = 0.5L * energy;
    stellarMass_ = mass;
    return result;
}

}    // namespace problems
