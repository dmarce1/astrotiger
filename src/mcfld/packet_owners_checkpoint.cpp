#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <exception>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <boost/crc.hpp>
#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_collectives.hpp"
#include "packet_owners_checkpoint.hpp"
#include "packet_owners_thermal.hpp"
#include "pending_output.hpp"

namespace mcfld {
namespace {

namespace d = amr::distributed;
using Buffer = std::vector<double>;
using Buffers = std::vector<Buffer>;
using Data = PacketPatch::Transfer;
using Traffic = CheckpointTraffic;
constexpr std::size_t block = PacketCheckpoint::rows, fields = 11, words = 12;
constexpr std::uint64_t magic = 0x01434d494949434dULL; // MCIIIMC, version 1
// Keep the original and split-only formats when there is no external input.
constexpr std::uint64_t splitMagic = 0x02434d494949434dULL;
constexpr std::uint64_t sourceMagic = 0x03434d494949434dULL; // Epoch and external input.
static_assert(std::endian::native == std::endian::little &&
    sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);

void require(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(std::string("MCFLD checkpoint: ") + what);
}

void together(auto const &work) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    if (d::maximum({double(bool(error)), 0., 0., 0.})[0]) {
        if (error) std::rethrow_exception(error);
        throw std::runtime_error("MCFLD peer rejected checkpoint");
    }
}

void console(auto const &work) {
    together([&] { if (!d::rank()) work(); });
}

// The file is a stream of fixed-width little-endian words. CRC covers
// header, ordered leaf keys, material, deposits and the entire census.
// Validate file dimensions before allocating a layout or particle storage.
struct Stream {
    std::ifstream in;
    std::ofstream out;
    boost::crc_32_type crc;

    void write(std::span<double const> values) {
        crc.process_bytes(values.data(), values.size_bytes());
        out.write(reinterpret_cast<char const *>(values.data()), values.size_bytes());
    }

    void read(std::span<double> values) {
        in.read(reinterpret_cast<char *>(values.data()), values.size_bytes());
        crc.process_bytes(values.data(), values.size_bytes());
    }
};

void account(Buffer const &data, std::size_t &bytes, std::size_t &buffers) {
    if (data.empty()) return;
    bytes += data.size() * sizeof(double);
    ++buffers;
}

// Only metadata is replicated. Keep HPX transfers and packet indices
// lossless on the project's double-valued AMR exchange channel.
Buffer share(Buffer data, Traffic &stats) {
    if (d::sites() == 1) return data;
    Buffers send(d::sites());
    if (!d::rank()) {
        for (std::size_t p = 1; p < send.size(); ++p) {
            send[p] = data;
            account(data, stats.metadataBytes, stats.metadataBuffers);
        }
    }
    auto incoming = d::exchange(std::move(send));
    return d::rank() ? std::move(incoming[0]) : std::move(data);
}

std::uint64_t integer(double x, std::uint64_t max = UINT32_MAX) {
    require(x >= 0. && x <= double(max) && std::trunc(x) == x, "invalid integer");
    return std::uint64_t(x);
}

double hi(std::uint64_t x) { return double(x >> 32); }
double lo(std::uint64_t x) { return double(std::uint32_t(x)); }

std::uint64_t wide(double high, double low) {
    return (integer(high) << 32) | integer(low);
}

void checkClock(PacketClock const &c) {
    require(c.steps && c.steps != UINT64_MAX && isfinite(c.time) && isfinite(c.last) &&
        c.last > Time{} && c.time >= c.last && (c.steps == 1) == (c.time == c.last) &&
        isfinite(c.next) && c.next > Time{} && isfinite(c.time + c.next) &&
        c.time + c.next > c.time, "invalid interval boundary");
}

// Match the physical setup, including the effective origin selected by
// the problem. Local storage limits are ceilings, not part of the physics.
Buffer controls(Config const &c) {
    validateConfig(c);
    require(c.amrLevels && c.mode == RadiationMode::imc &&
        packet_thermal::validModel(c) &&
        !c.cuda && !c.distribution && !c.subcellInterface, "unsupported model");
    std::array<std::string_view, 6> const problems{
        "interface", "sphere", "equilibrium", "diffusion", "streaming", "sod"};
    auto const problem = std::ranges::find(problems, c.problem);
    require(problem != problems.end(), "unknown problem");
    Buffer result{double(problem - problems.begin()), double(c.nx), double(c.ny), double(c.nz),
        c.length.value(), c.lightSpeed.value(), double(c.boundary), double(c.mode),
        double(c.amrLevels), c.amrThreshold, double(c.subcycle), double(c.hydro),
        hi(c.seed), lo(c.seed), double(c.packetsPerCell), double(c.materialOpacity.model),
        c.materialOpacity.kramersCoefficient.value(), c.materialOpacity.scattering.value(),
        c.gamma, c.cv.value(), c.radiationConstant.value(), c.sphereDensity.value(),
        c.sphereExteriorDensity.value(), c.sphereTemperature.value(), c.sphereLuminosity.value(),
        c.cfl, c.diffusionThreshold, c.linearTolerance, double(c.linearIterations),
        c.couplingTolerance, double(c.couplingIterations), c.interfaceTailFraction,
        c.subcellMinStreamingFraction};
    for (auto v : c.initialVelocity) result.push_back(v.value());
    return result;
}

struct Header {
    PacketClock clock{};
    std::size_t cells = 0, packets = 0;
    std::uint64_t crossings = 0;
    double escaped = 0.;
    std::uint64_t nextID = 0, thermalSteps = 0;
    PacketPatch::Injection injected{};
};

void appendInjection(Buffer &row, PacketPatch::Injection const &input) {
    row.push_back(input.energy.value());
    for (auto const &p : input.momentum) row.push_back(p.value());
}

PacketPatch::Injection injection(double const *row) {
    return {make<Energy>(row[0]),
        {make<Momentum>(row[1]), make<Momentum>(row[2]), make<Momentum>(row[3])}};
}

Header totals(Config const &config, PacketClock clock, std::size_t cells,
    PacketPatch::Result const &state, Traffic &stats,
    std::size_t residentLimit = std::numeric_limits<std::size_t>::max()) {
    Buffers send(d::sites());
    send[0] = {double(state.census.size()), hi(state.tally.crossings), lo(state.tally.crossings),
        state.tally.escaped.value()};
    // Piggyback nonzero owner totals on the existing acceptance vote.
    if (state.injected != PacketPatch::Injection{}) appendInjection(send[0], state.injected);
    auto parts = d::exchange(std::move(send));
    Header h{clock, cells};
    // Combine owner admission with the existing global ledger vote.
    together([&] {
        require(state.census.size() <= residentLimit, "resident packet limit");
        if (d::rank()) return;
        for (std::size_t p = 0; p < parts.size(); ++p) {
            auto const &row = parts[p];
            if (p) account(row, stats.metadataBytes, stats.metadataBuffers);
            auto const n = wide(row.at(1), row.at(2));
            require(n <= UINT64_MAX - h.crossings, "crossing counter overflow");
            h.crossings += n;
            h.packets += integer(row.at(0));
            h.escaped += row.at(3);
            require(std::isfinite(h.escaped), "escape total overflow");
            if (row.size() == 4) continue;
            require(row.size() == 8, "invalid source ledger");
            auto const input = injection(row.data() + 4);
            packet_thermal::checkInjection(config, input);
            h.injected.energy += input.energy;
            for (int a = 0; a < 3; ++a) h.injected.momentum[a] += input.momentum[a];
        }
        packet_thermal::checkInjection(config, h.injected);
        if (clock.steps && packet_thermal::illuminated(config))
            require(h.injected.energy > Energy{}, "missing external source");
    });
    return h;
}

void checkEpoch(Config const &c, std::uint64_t steps, std::uint64_t cursor, std::uint64_t epoch) {
    // Each substep reserves one ID block per global leaf, even for zero
    // emission. Bound the epoch before shifting the interval count.
    auto const roots = std::uint64_t(c.nx) * c.ny * c.nz;
    // Each octree split replaces one leaf with eight. Sum that identity
    // across all accepted source ranges, independently of escaped rays.
    require(cursor <= (1ULL << 32) && cursor % c.packetsPerCell == 0 && (epoch || !cursor),
        "invalid birth cursor");
    auto const blocks = cursor / c.packetsPerCell;
    require(steps <= epoch && epoch <= (1ULL << 32) &&
        epoch <= (steps << packet_thermal::subdivisionLimit) &&
        blocks >= epoch * roots && (blocks - epoch * roots) % 7 == 0,
        "invalid emission epoch");
}

template <bool saving>
void header(Stream &file, Config const &config, Header &h, Traffic &stats) {
    Buffer settings, record;
    bool const coupled = usesMaterialOpacity(config);
    bool const source = packet_thermal::illuminated(config);
    together([&] { settings = controls(config); });
    console([&] {
        if constexpr (saving) {
            record = settings;
            record.insert(record.end(), {hi(h.clock.steps), lo(h.clock.steps), h.clock.time.value(),
                h.clock.last.value(), h.clock.next.value(), double(h.cells), double(h.packets),
                hi(h.crossings), lo(h.crossings), h.escaped});
            if (coupled) record.push_back(double(h.nextID));
            bool const split = coupled && h.thermalSteps != h.clock.steps;
            if (split || source) record.push_back(double(h.thermalSteps));
            if (source) appendInjection(record, h.injected);
            auto const version = source ? sourceMagic : split ? splitMagic : magic;
            file.out.write(reinterpret_cast<char const *>(&version), sizeof(version));
            file.write(record);
        } else {
            std::uint64_t version{};
            file.in.read(reinterpret_cast<char *>(&version), sizeof(version));
            require(source ? version == sourceMagic :
                version == magic || (coupled && version == splitMagic), "unknown format");
            record.resize(settings.size() + 10 + coupled + (version == splitMagic) + 5 * source);
            file.read(record);
        }
    });
    record = share(std::move(record), stats);
    together([&] {
        bool const split = coupled && record.size() == settings.size() + 12;
        require(record.size() == settings.size() + 10 + coupled + split + 5 * source &&
            std::equal(settings.begin(), settings.end(), record.begin()), "incompatible controls");
        auto const *r = record.data() + settings.size();
        PacketClock const saved{wide(r[0], r[1]), make<Time>(r[2]), make<Time>(r[3]), make<Time>(r[4])};
        checkClock(saved);
        auto const cells = integer(r[5]), packets = integer(r[6]);
        require(cells >= std::size_t(config.nx) * config.ny * config.nz &&
            cells <= config.maxCells && packets <= config.maxPackets, "storage limits");
        require(std::isfinite(r[9]) && r[9] >= 0., "invalid escape ledger");
        if constexpr (saving)
            require(saved == h.clock && cells == h.cells, "disagreeing epoch");
        std::uint64_t const cursor = coupled ? integer(r[10], 1ULL << 32) : 0;
        std::uint64_t epoch = 0;
        if (coupled) {
            epoch = split || source ? integer(r[11], 1ULL << 32) : saved.steps;
            checkEpoch(config, saved.steps, cursor, epoch);
            require(!split || epoch > saved.steps, "redundant split header");
            if constexpr (saving)
                require(epoch == h.thermalSteps, "inconsistent emission epoch");
            require(cursor >= packets, "census exceeds issued birth range");
            if constexpr (saving) require(cursor == h.nextID, "inconsistent birth cursor");
        }
        h = {saved, cells, packets, wide(r[7], r[8]), r[9], cursor, epoch};
        if (source) {
            h.injected = injection(r + 12);
            packet_thermal::checkInjection(config, h.injected);
            require(h.injected.energy > Energy{}, "missing checkpoint source");
        }
        if constexpr (!saving) {
            if (!d::rank()) {
                auto const start = file.in.tellg();
                file.in.seekg(0, std::ios::end);
                auto const bytes = (cells * (fields + 1) + words * packets) * sizeof(double) +
                    sizeof(std::uint32_t);
                require(file.in.tellg() - start == std::streamoff(bytes), "inconsistent file length");
                file.in.seekg(start);
            }
        }
    });
}

// 13 bits per coordinate + three bits of level fit exactly in a double.
double key(Leaf const &leaf) {
    std::uint64_t value = leaf.level;
    for (int a = 2; a >= 0; --a) value = (value << 13) | unsigned(leaf.index[a]);
    return double(value);
}

Leaf leaf(double raw) {
    auto value = integer(raw, (1ULL << 42) - 1);
    Leaf result{};
    for (auto &x : result.index) {
        x = int(value & 8191);
        value >>= 13;
    }
    result.level = int(value);
    return result;
}

std::vector<unsigned> directory(LeafMesh const &mesh, PacketPlacement const &placement) {
    std::vector<unsigned> owners;
    owners.reserve(mesh.leaves.size());
    for (auto const &leaf : mesh.leaves) owners.push_back(placement(leaf));
    return owners;
}

void checkMap(std::uint64_t signature) {
    auto const a = hi(signature), b = lo(signature);
    auto const limits = d::maximum({a, -a, b, -b});
    require(limits[0] == -limits[1] && limits[2] == -limits[3], "inconsistent directory");
}

std::shared_ptr<LeafMesh const> readMesh(Stream &file, Header const &h,
    Config const &c, Traffic &stats) {
    std::vector<Leaf> leaves;
    together([&] { leaves.reserve(h.cells); });
    for (std::size_t start = 0; start < h.cells; start += block) {
        Buffer chunk;
        console([&] {
            chunk.resize(std::min(block, h.cells - start));
            file.read(chunk);
        });
        chunk = share(std::move(chunk), stats);
        together([&] {
            for (auto v : chunk) leaves.push_back(leaf(v));
        });
    }
    std::shared_ptr<LeafMesh const> mesh;
    together([&] {
        mesh = LeafMesh::build(c.nx, c.boundary == Boundary::periodic, std::move(leaves), c.maxCells);
        require(mesh->leaves.size() == h.cells && mesh->deepestLevel() <= c.amrLevels,
            "checkpoint topology requires balancing");
    });
    return mesh;
}

void packCell(Buffer &out, Data const &data, std::size_t i) {
    auto const &m = data.material.at(i);
    auto const &t = data.state.tally;
    auto const row = data.patch->coupled() ? packet_thermal::pack(data.patch->gas()[i]) :
        packet_thermal::pack(m);
    out.insert(out.end(), row.begin(), row.end());
    out.insert(out.end(), {t.materialEnergy[i].value(),
        t.materialMomentum[i][0].value(), t.materialMomentum[i][1].value(),
        t.materialMomentum[i][2].value()});
}

void unpackCell(double const *row, Data &data, std::size_t i, Config const &c,
    std::span<Conserved> gas) {
    auto &m = data.material.at(i);
    auto &t = data.state.tally;
    packet_thermal::Row saved;
    std::copy_n(row, saved.size(), saved.begin());
    if (data.patch->coupled()) {
        gas[i] = packet_thermal::unpack(saved);
        m = packet_thermal::medium(gas[i], c);
    } else {
        m = packet_thermal::prescribed(saved);
    }
    t.materialEnergy[i] = make<Energy>(row[7]);
    for (int a = 0; a < 3; ++a) {
        t.materialMomentum[i][a] = make<Momentum>(row[8 + a]);
    }
}

void note(Traffic &stats, std::size_t count) {
    ++stats.blocks;
    stats.peak = std::max(stats.peak, count);
}

// On disk the records are in global leaf order. The subsequence for each
// owner is contiguous in its patch, even if it owns disconnected leaves.
template <bool saving>
void cells(Stream &file, std::span<unsigned const> owners, auto &data, Traffic &stats,
    Config const &config, std::span<Conserved> gas = {}) {
    std::size_t local = 0;
    for (std::size_t start = 0; start < owners.size(); start += block) {
        auto const range = owners.subspan(start, std::min(block, owners.size() - start));
        bool const remote = std::ranges::any_of(range, [](auto p) { return p != 0; });
        Buffers buffers(d::sites());
        note(stats, range.size());
        if constexpr (saving) {
            for (auto p : range)
                if (p == d::rank()) packCell(buffers[0], data, local++);
            if (remote) buffers = d::exchange(std::move(buffers));
            console([&] {
                std::vector<std::size_t> offset(buffers.size());
                for (auto p : range) {
                    auto const &part = buffers[p];
                    require(offset[p] + fields <= part.size(), "missing material");
                    file.write(std::span(part).subspan(offset[p], fields));
                    offset[p] += fields;
                }
                for (std::size_t p = 1; p < buffers.size(); ++p)
                    account(buffers[p], stats.fieldBytes, stats.fieldBuffers);
            });
        } else {
            console([&] {
                for (auto p : range) {
                    auto &part = buffers[p];
                    part.resize(part.size() + fields);
                    file.read(std::span(part).last(fields));
                }
                for (std::size_t p = 1; p < buffers.size(); ++p)
                    account(buffers[p], stats.fieldBytes, stats.fieldBuffers);
            });
            if (remote) buffers = d::exchange(std::move(buffers));
            together([&] {
                auto const &part = buffers.front();
                require(part.size() == std::size_t(std::ranges::count(range, d::rank())) * fields,
                    "incomplete owner block");
                for (std::size_t i = 0; i < part.size(); i += fields)
                    unpackCell(part.data() + i, data, local++, config, gas);
            });
        }
    }
}

using Row = std::array<double, words>;

Row pack(flight::Ray const &r) {
    // The accepted census has exactly zero remaining flight time.
    return {double(r.index), double(r.cell), hi(r.random), lo(r.random), double(r.events),
        r.energy, r.position[0], r.position[1], r.position[2],
        r.direction[0], r.direction[1], r.direction[2]};
}

flight::Ray unpack(double const *r) {
    return {{r[6], r[7], r[8]}, {r[9], r[10], r[11]}, r[5], 0., wide(r[2], r[3]),
        std::uint32_t(integer(r[1])), std::uint32_t(integer(r[0])), std::uint32_t(integer(r[4]))};
}

// Merge only IDs, not histories. Keep one lookahead ID to catch a
// collision straddling the 32nd record before selecting a payload prefix.
// This associative reduction needs ceil(N/32) rounds even with >32 sites.
// Last word = number of valid IDs, so UINT32_MAX remains a valid ID.
using Window = std::array<std::uint32_t, block + 2>;

struct Merge {
    Window operator()(Window const &a, Window const &b) const {
        Window out{};
        std::size_t i = 0, j = 0;
        while (out.back() < block + 1 && (i < a.back() || j < b.back())) {
            bool const left = j == b.back() || (i < a.back() && a[i] <= b[j]);
            out[out.back()++] = left ? a[i++] : b[j++];
        }
        return out;
    }
    void serialize(auto &, unsigned) {}
};

void streamCensus(Stream *file, Data const &data, std::size_t count, Traffic &stats) {
    auto const &local = data.state.census;
    namespace c = hpx::collectives;
    static std::size_t epoch = 0;
    std::optional<c::communicator> comm;
    if (d::sites() > 1 && count) {
        auto const name = "/octoII/mcfld/checkpoint/" + std::to_string(++epoch) + "/";
        comm.emplace(c::create_communicator(name.c_str(),
            c::num_sites_arg{d::sites()}, c::this_site_arg{d::rank()}));
    }
    std::size_t at = 0;
    for (std::size_t start = 0; start < count; start += block) {
        Window prefix{};
        prefix.back() = std::min(block + 1, local.size() - at);
        for (std::size_t i = 0; i < prefix.back(); ++i) prefix[i] = local[at + i].index;
        if (comm) {
            prefix = c::all_reduce(*comm, std::move(prefix), Merge{},
                c::this_site_arg{d::rank()}, c::generation_arg{1 + start / block}).get();
            if (!d::rank()) {
                // Logical contributions and returned windows, not implementation-specific routes.
                stats.metadataBuffers += 2 * (d::sites() - 1);
                stats.metadataBytes += 2 * (d::sites() - 1) * sizeof(Window);
            }
        }
        auto const n = std::min(block, count - start);
        require(prefix.back() == std::min(block + 1, count - start), "incomplete prefix");
        for (std::size_t i = 1; i < prefix.back(); ++i)
            require(prefix[i - 1] < prefix[i], "duplicate packet ID");
        if (!file) {
            while (at < local.size() && local[at].index <= prefix[n - 1]) ++at;
            continue;
        }
        Buffers outgoing(d::sites());
        while (at < local.size() && local[at].index <= prefix[n - 1]) {
            auto const row = pack(local[at++]);
            outgoing[0].insert(outgoing[0].end(), row.begin(), row.end());
        }
        auto incoming = d::exchange(std::move(outgoing));
        console([&] {
            std::array<double const *, block> rows{};
            for (std::size_t p = 0; p < incoming.size(); ++p) {
                auto const &part = incoming[p];
                if (p) account(part, stats.packetBytes, stats.packetBuffers);
                require(part.size() % words == 0, "partial packet");
                std::size_t dst = 0;
                for (std::size_t j = 0; j < part.size(); j += words) {
                    while (dst < n && prefix[dst] < part[j]) ++dst;
                    require(dst < n && prefix[dst] == part[j] && !rows[dst], "packet order");
                    rows[dst++] = part.data() + j;
                }
            }
            for (std::size_t i = 0; i < n; ++i) {
                require(rows[i], "missing history");
                file->write({rows[i], words});
            }
            note(stats, n);
        });
    }
}

void readRays(Stream &file, PacketRestart &next, Header const &h) {
    auto &stats = next.traffic;
    double last = -1.;
    for (std::size_t start = 0; start < h.packets; start += block) {
        auto const count = std::min(block, h.packets - start);
        Buffers outgoing(d::sites());
        console([&] {
            for (std::size_t i = 0; i < count; ++i) {
                Row row;
                file.read(row);
                require(integer(row[0]) > last, "packet order");
                last = row[0];
                auto &part = outgoing.at(next.owners.at(integer(row[1])));
                part.insert(part.end(), row.begin(), row.end());
            }
            for (std::size_t p = 1; p < outgoing.size(); ++p)
                account(outgoing[p], stats.packetBytes, stats.packetBuffers);
            note(stats, count);
        });
        auto incoming = d::exchange(std::move(outgoing));
        together([&] {
            auto const &part = incoming[0];
            require(part.size() % words == 0, "truncated history");
            for (std::size_t i = 0; i < part.size(); i += words)
                next.data.state.census.push_back(unpack(part.data() + i));
        });
    }
}

} // namespace

CheckpointTraffic PacketCheckpoint::save(std::string const &path, PacketClock const &clock,
    LeafMesh const &mesh, std::span<unsigned const> owners, PacketPatch::Transfer const &accepted) {
    together([&] {
        require(bool(accepted.patch), "missing patch");
        accepted.patch->checkAccepted(mesh, owners, accepted.material, accepted.state);
        require(accepted.state.census.size() <= UINT32_MAX, "census count");
        if (accepted.patch->coupled() && !accepted.state.census.empty())
            require(accepted.state.census.back().index < accepted.nextID, "unissued packet ID");
    });
    checkMap(accepted.patch->signature_);
    Traffic stats;
    auto h = totals(accepted.patch->config_, clock, owners.size(), accepted.state, stats);
    output_detail::PendingOutput pending(path + ".tmp");
    Stream file;
    console([&] {
        file.out.exceptions(std::ios::badbit | std::ios::failbit);
        file.out.open(pending.path, std::ios::binary | std::ios::noreplace);
        pending.owned = true;
    });
    h.nextID = accepted.nextID;
    h.thermalSteps = accepted.thermalSteps;
    header<true>(file, accepted.patch->config_, h, stats);
    console([&] {
        for (auto const &l : mesh.leaves) {
            auto const v = key(l);
            file.write({&v, 1});
        }
    });
    cells<true>(file, owners, accepted, stats, accepted.patch->config_);
    streamCensus(&file, accepted, h.packets, stats);
    console([&] {
        auto const crc = file.crc.checksum();
        file.out.write(reinterpret_cast<char const *>(&crc), sizeof(crc));
        file.out.close();
        pending.publish(path);
    });
    return stats;
}

PacketRestart PacketCheckpoint::load(std::string const &path, Config const &expected,
    PacketPlacement const &placement) {
    Traffic stats;
    Stream file;
    console([&] {
        file.in.exceptions(std::ios::badbit | std::ios::failbit);
        file.in.open(path, std::ios::binary);
    });
    Header h;
    header<false>(file, expected, h, stats);
    auto mesh = readMesh(file, h, expected, stats);
    std::optional<PacketRestart> next;
    together([&] {
        auto owners = directory(*mesh, placement);
        Data data(std::make_unique<PacketPatch>(expected, *mesh, owners));
        // External input, escaped energy and crossings are global historical counters.
        // Carry them exactly once even if the console now owns no cells.
        if (!d::rank()) {
            data.state.injected = h.injected;
            data.state.tally.escaped = make<Energy>(h.escaped);
            data.state.tally.crossings = h.crossings;
        }
        next.emplace(PacketRestart{h.clock, mesh, std::move(owners), std::move(data), stats});
    });
    checkMap(next->data.patch->signature_);
    next->data.nextID = h.nextID;
    next->data.thermalSteps = h.thermalSteps;
    cells<false>(file, next->owners, next->data, next->traffic, expected,
        next->data.patch->grid_.gas);
    readRays(file, *next, h);
    together([&] {
        if (next->data.patch->coupled() && !next->data.state.census.empty())
            require(next->data.state.census.back().index < h.nextID, "unissued packet ID");
        next->data.patch->checkAccepted(*mesh, next->owners, next->data.material, next->data.state);
        if (!d::rank()) {
            std::uint32_t crc{};
            file.in.read(reinterpret_cast<char *>(&crc), sizeof(crc));
            require(file.crc.checksum() == crc, "corrupt stream");
            file.in.close();
        }
    });
    return std::move(*next);
}

namespace {

// Compare the loop bounds and accepted epoch before any owner can exit
// early. Repeating the same fixed time increment then keeps every proposal
// identical, including after a rejected interval.
void agreeClock(PacketClock const &clock, std::uint64_t target, unsigned mode,
    std::uint64_t epoch = 0) {
    Traffic ignored;
    Buffer bounds{hi(clock.steps), lo(clock.steps), clock.time.value(),
        clock.last.value(), clock.next.value(), hi(target), lo(target), double(mode),
        double(epoch)};
    if (!epoch || epoch == clock.steps) bounds.pop_back();
    auto const shared = share(std::move(bounds), ignored);
    together([&] {
        if (!clock.steps)
            require(clock.time == Time{} && clock.last == Time{} &&
                isfinite(clock.next) && clock.next > Time{}, "invalid initial clock");
        else
            checkClock(clock);
        require(clock == PacketClock{wide(shared[0], shared[1]), make<Time>(shared[2]),
            make<Time>(shared[3]), make<Time>(shared[4])}, "inconsistent accepted clock");
        require(epoch <= (1ULL << 32) && (shared.size() == 8 ?
            !epoch || epoch == clock.steps : shared[8] == double(epoch)),
            "inconsistent emission epoch");
        require(target == wide(shared[5], shared[6]) && shared[7] == double(mode) &&
            target >= clock.steps && target != UINT64_MAX, "invalid or inconsistent target");
    });
}

PacketClock proposal(PacketClock const &clock) {
    PacketClock next{clock.steps + 1, clock.time + clock.next, clock.next, clock.next};
    checkClock(next);
    return next;
}

void driver(Config const &config) {
    require(packet_thermal::supported(config) ||
        (!config.hydro && !config.subcycle && !usesMaterialOpacity(config)), "unsupported driver");
}

} // namespace

PacketRestart PacketRestart::start(Config const &config, std::shared_ptr<LeafMesh const> mesh,
    Time dt, PacketPlacement const &placement, PacketInitializer const &initialize) {
    return begin(config, std::move(mesh), dt, placement, initialize, {});
}

PacketRestart PacketRestart::startThermal(Config const &config, std::shared_ptr<LeafMesh const> mesh,
    Time dt, PacketPlacement const &placement, GasInitializer const &initialize) {
    return begin(config, std::move(mesh), dt, placement, {}, initialize);
}

PacketRestart PacketRestart::begin(Config const &config, std::shared_ptr<LeafMesh const> mesh,
    Time dt, PacketPlacement const &placement, PacketInitializer const &initialize,
    GasInitializer const &gas) {
    Traffic ignored;
    std::optional<PacketRestart> initial;
    Buffer settings;
    together([&] {
        require(bool(mesh) && isfinite(dt) && dt > Time{}, "invalid initial mesh or timestep");
        driver(config);
        require(usesMaterialOpacity(config) ? bool(gas) : bool(initialize), "wrong initializer");
        settings = controls(config);
        settings.push_back(dt.value());
        auto owners = directory(*mesh, placement);
        Data data(std::make_unique<PacketPatch>(config, *mesh, owners));
        if (gas) {
            for (std::size_t i = 0; i < data.material.size(); ++i) {
                auto &g = data.patch->grid_.gas[i];
                g = gas(data.patch->leaves()[i]);
                data.material[i] = packet_thermal::medium(g, config);
            }
        } else initialize(data.patch->leaves(), data.material, data.state.census);
        require(data.state.census.size() <= config.maxPackets, "local initial census limit");
        data.patch->checkAccepted(*mesh, owners, data.material, data.state);
        initial.emplace(PacketRestart{{0, {}, {}, dt}, mesh, std::move(owners), std::move(data), {}});
    });
    checkMap(initial->data.patch->signature_);
    auto &data = initial->data;
    auto const h = totals(config, initial->clock, mesh->leaves.size(), data.state, ignored);
    if (!d::rank()) settings.push_back(double(h.packets));
    auto const canonical = share(d::rank() ? Buffer{} : settings, ignored);
    std::size_t count = 0;
    together([&] {
        if (d::rank()) settings.push_back(canonical.back());
        require(settings == canonical, "inconsistent initialization");
        count = integer(canonical.back());
        require(count <= config.maxPackets, "global initial census limit");
    });
    // Prove uniqueness once at ingress. Later transport and migration
    // only move histories. No global census or ID table is needed.
    if (d::sites() > 1) streamCensus(nullptr, data, count, ignored);
    return std::move(*initial);
}

CheckpointTraffic PacketRestart::save(std::string const &path) const {
    return PacketCheckpoint::save(path, clock, *mesh, owners, data);
}

void PacketWork::account(PacketPatch::Result const &flight) {
    ++passes;
    sent += flight.sent;
    received += flight.received;
    resumed += flight.resumed;
    terminal += flight.terminal;
    flightBuffers += flight.batches;
    flightPeers = std::max(flightPeers, flight.peakPeers);
    handoffRounds += flight.handoffRounds;
    peakFlight = std::max(peakFlight, flight.largestBatch);
}

void PacketRestart::evolveTo(std::uint64_t target, PacketPlacement const &placement,
    PacketWork &work, std::size_t residentLimit) {
    evolve(target, placement, work, residentLimit, false);
}

void PacketRestart::evolveHydroTo(std::uint64_t target, PacketPlacement const &placement,
    PacketWork &work, std::size_t residentLimit) {
    evolve(target, placement, work, residentLimit, true);
}

void PacketRestart::evolve(std::uint64_t target, PacketPlacement const &placement,
    PacketWork &work, std::size_t residentLimit, bool hydro) {
    agreeClock(clock, target, hydro ? 2u : 1u, data.thermalSteps);
    together([&] {
        require(mesh && data.patch && placement, "incomplete packet driver");
        driver(data.patch->config_);
        if (hydro) {
            require(data.patch->coupled() && data.patch->config_.boundary == Boundary::periodic &&
                .5 * clock.next > Time{}, "expected periodic thermal IMC and a positive half step");
            data.patch->checkAccepted(*mesh, owners, data.material, data.state);
        }
        if (data.patch->coupled())
            checkEpoch(data.patch->config_, clock.steps, data.nextID, data.thermalSteps);
    });
    Traffic ignored;
    while (clock.steps < target) {
        auto const proposed = proposal(clock);
        auto const coupled = data.patch->coupled();
        std::vector<Conserved> trial;
        std::vector<PacketPatch::Medium> updated;
        auto nextID = data.nextID, epoch = data.thermalSteps;
        auto flight = coupled ? thermalStep(trial, updated, work, nextID, epoch, hydro) :
            data.patch->resume(data.material, data.state, clock.next);
        if (!coupled) work.account(flight);
        auto const &material = coupled ? updated : data.material;
        auto plan = data.patch->adapt(mesh, owners, material, flight);
        work.samples += plan.faceSamples;
        work.faceBytes += plan.faceBytes;
        work.faceBuffers += plan.faceBuffers;
        work.tagBytes += plan.tagBytes;
        work.tagBuffers += plan.tagBuffers;
        std::vector<PacketPatch::Mark>().swap(plan.local);

        std::optional<Data> moved;
        std::vector<unsigned> placementMap;
        if (plan.mesh != mesh) {
            together([&] { placementMap = directory(*plan.mesh, placement); });
            moved.emplace(data.patch->regrid(*plan.mesh, placementMap, material, flight, trial));
            ++work.regrids;
            work.fields += moved->fieldsSent;
            work.fieldsReceived += moved->fieldsReceived;
            work.rays += moved->raysSent;
            work.raysReceived += moved->raysReceived;
            work.migrationBytes += moved->bytes;
            work.migrationPeers = std::max(work.migrationPeers, moved->peers);
            work.migrationBuffers += moved->batches;
            work.peakMigration = std::max(work.peakMigration, moved->largestBatch);
        }

        // A receiver knows its actual retained census only after every
        // parcel has arrived. Drain and validate before replacing any part
        // of the last accepted mesh, material, packet ledger or clock.
        auto const &candidate = moved ? moved->state : flight;
        totals(data.patch->config_, proposed, plan.mesh->leaves.size(), candidate, ignored,
            residentLimit);
        if (moved) {
            data = std::move(*moved);
            mesh = std::move(plan.mesh);
            owners = std::move(placementMap);
        } else {
            if (coupled) {
                std::copy(trial.begin(), trial.end(), data.patch->grid_.gas.begin());
                data.material = std::move(updated);
            }
            data.state = std::move(flight);
        }
        data.nextID = nextID;
        data.thermalSteps = epoch;
        clock = proposed;
        ++work.accepted;
    }
}

void PacketRestart::advance() {
    agreeClock(clock, clock.steps + 1, 0u);
    if (data.patch->coupled()) throw std::invalid_argument("Use evolveTo for thermal IMC");
    auto const proposed = proposal(clock);
    Traffic ignored;
    auto candidate = data.patch->resume(data.material, data.state, clock.next);
    totals(data.patch->config_, proposed, mesh->leaves.size(), candidate, ignored);
    data.state = std::move(candidate);
    clock = proposed;
}

} // namespace mcfld
