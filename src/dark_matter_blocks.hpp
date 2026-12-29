// Bounded console I/O for the standalone particle-only solver. Each worker
// keeps a consecutive ID interval, independent of the moving CIC stencil.
#pragma once

#include <algorithm>
#include <cstddef>
#include <exception>
#include <memory>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "dark_matter_stream.hpp"
#include "lpt.hpp"
#include "options.hpp"
#include "rockstar.hpp"

namespace problems::particle_run {

namespace d = amr::distributed;
using dark_matter::Particle;
using dark_matter::Parameters;
using dark_matter::Snapshot;
using Buffers = std::vector<std::vector<double>>;

// Finish local work (including any file operations) before the next collective.
// Peers must also leave the timestep if a single site rejects its input.
void checked(auto const &work) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    if (d::maximum({double(bool(error)), 0, 0, 0})[0]) {
        if (error) {
            std::rethrow_exception(error);
        }
        throw std::runtime_error("Dark matter operation failed on another locality");
    }
}

struct Block {
    std::size_t first = 0;
    std::size_t total = 0;
    dark_matter::ParticleBlock particles;
    std::unique_ptr<rockstar::Series> halos;    // Console only, when enabled.
};

inline std::size_t boundary(std::size_t total, std::size_t site) {
    auto const n = d::sites();
    return total / n * site + std::min(site, total % n);
}

// One batch is at most 7 MiB of phase space across all destinations.
constexpr std::size_t batch = 131072;

inline void pack(std::span<Particle const> bodies, std::vector<double> &out) {
    out.reserve(7 * bodies.size());
    for (auto const &[x, p, mass] : bodies) {
        out.insert(out.end(), {x[0], x[1], x[2], p[0], p[1], p[2], mass});
    }
}

inline void unpack(std::span<double const> in, std::size_t count, auto const &put) {
    if (in.size() != 7 * count) {
        throw std::runtime_error("Invalid dark matter block");
    }
    for (std::size_t i = 0; i < count; ++i) {
        put(i, {{in[0], in[1], in[2]}, {in[3], in[4], in[5]}, in[6]});
        in = in.subspan(7);
    }
}

inline Block initial(Parameters const &config, Snapshot &step, double end) {
    auto const &options = getOptions();
    auto const &path = options.checkpoint.restart;
    auto const me = d::rank(), sites = d::sites();
    std::unique_ptr<dark_matter::CheckpointReader> reader;
    Block block;
    auto &total = block.total;
    total = options.initial.particleCount;
    if (!path.empty()) {
        // Only the console needs the checkpoint filesystem. No generator
        // or transform is entered on this path, even for a 2LPT restart.
        Buffers metadata(sites);
        checked([&] {
            if (me) {
                return;
            }
            reader = std::make_unique<dark_matter::CheckpointReader>(path, config, end);
            step = reader->state();
            total = reader->size();
            if (total > (std::size_t{1} << 53)) {
                throw std::overflow_error("Particle count exceeds packet precision");
            }
            for (std::size_t i = 1; i < sites; ++i) {
                metadata[i] = {double(total), double(step.cycle), step.time,
                    step.expansion.a, step.expansion.adot};
            }
        });
        auto const incoming = d::exchange(std::move(metadata));
        if (me) {
            auto const &v = incoming[0];
            total = std::size_t(v.at(0));
            step = {int(v.at(1)), v.at(2), {v.at(3), v.at(4)}};
        }
    }
    if (!total || total > (std::size_t{1} << 53)) {
        throw std::invalid_argument("Invalid distributed dark matter particle count");
    }
    if (path.empty() && options.run.mode == "2lpt") {
#ifdef OCTOII_DISTRIBUTED_2LPT
        auto slab = dark_matter::generate2LptSlabBlock(options.lpt, step.expansion.a, config.length,
            total, config.constant);
        block.first = slab.firstId;
        block.particles = std::move(slab.particles);
        return block;
#else
        throw std::invalid_argument("Distributed 2LPT requires OCTOII_DISTRIBUTED_2LPT=ON");
#endif
    }

    auto const wave = path.empty() ? initialWaveWidth(options) : 0;
    block.first = boundary(total, me);
    auto const last = boundary(total, me + 1);
    checked([&] { block.particles.resize(last - block.first); });
    if (wave) {
        initialParticleBlock(options, config.length, wave, block.first, block.particles);
        return block;
    }

    // Preserve the original rejection-sampled sphere's single random stream
    // across HPX suspensions. Never replicate a checkpoint on the workers.
    std::mt19937_64 engine(42);
    std::vector<Particle> scratch;
    for (std::size_t start = 0; start < total; start += batch) {
        auto const stop = std::min(start + batch, total);
        Buffers transfers(sites);
        checked([&] {
            if (me) {
                return;
            }
            for (std::size_t peer = 0; peer < sites; ++peer) {
                auto const lo = std::max(start, boundary(total, peer));
                auto const hi = std::min(stop, boundary(total, peer + 1));
                if (lo >= hi) {
                    continue;
                }
                scratch.resize(hi - lo);
                auto dest = std::span(scratch);
                if (reader) {
                    reader->read(lo, dest);
                } else {
                    initialParticleBlock(options, config.length, 0, lo, dest, &engine);
                }
                if (peer) {
                    pack(dest, transfers[peer]);
                } else {
                    for (std::size_t i = lo; i < hi; ++i)
                        block.particles.put(i, dest[i - lo]);
                }
            }
        });
        auto const received = d::exchange(std::move(transfers));
        auto const lo = std::max(start, block.first), hi = std::min(stop, last);
        checked([&] {
            if (me && lo < hi) {
                unpack(received[0], hi - lo, [&](std::size_t i, Particle const &body) {
                    block.particles.put(lo - block.first + i, body);
                });
            }
        });
    }
    return block;
}

inline void output(Block &block, Parameters const &config, Snapshot step, bool first, bool last) {
    auto const &options = getOptions();
    if (!options.output.enabled) {
        return;
    }
    auto const every = options.output.interval, save = options.checkpoint.interval;
    bool const csv = first || last || (every && step.cycle % every == 0);
    bool const checkpoint = !first && save && (last || step.cycle % save == 0);
    if (!csv && !checkpoint) {
        return;
    }

    std::unique_ptr<ParticleCsv> snapshot;
    std::unique_ptr<dark_matter::CheckpointWriter> writer;
    auto const me = d::rank();
    checked([&] {
        if (!me && csv) {
            if (first && options.rockstar.enabled)
                block.halos = std::make_unique<rockstar::Series>(options.rockstar,
                    rockstar::Frame{config.length, config.constant, config.scale});
            if (block.halos)
                block.halos->begin(block.total);
            snapshot = std::make_unique<ParticleCsv>("dark_matter", step);
        }
        if (!me && checkpoint) {
            auto const path = "dark_matter." + std::to_string(step.cycle) + ".chk.h5";
            writer = std::make_unique<dark_matter::CheckpointWriter>(path, config, step, block.total);
        }
    });

    std::vector<Particle> scratch;
    for (std::size_t start = 0; start < block.total; start += batch) {
        auto const stop = std::min(start + batch, block.total);
        auto const lo = std::max(start, block.first);
        auto const hi = std::min(stop, block.first + block.particles.size());
        Buffers transfers(d::sites());
        checked([&] {
            if (me && lo < hi) {
                auto &out = transfers[0];
                out.reserve(7 * (hi - lo));
                for (std::size_t i = lo; i < hi; ++i) {
                    auto const [x, p, mass] = block.particles[i - block.first];
                    out.insert(out.end(), {x[0], x[1], x[2], p[0], p[1], p[2], mass});
                }
            }
        });
        auto const incoming = d::exchange(std::move(transfers));
        checked([&] {
            if (me) {
                return;
            }
            auto next = start;
            auto const emit = [&](std::span<Particle const> rows) {
                if (!rows.empty()) {
                    if (writer) {
                        writer->append(rows);
                    }
                    if (snapshot) {
                        snapshot->append(rows);
                        if (block.halos)
                            block.halos->append(rows);
                    }
                    next += rows.size();
                }
            };
            if (lo < hi) {
                scratch.resize(hi - lo);
                block.particles.extract(lo - block.first, scratch);
                emit(scratch);
            }
            for (auto const &packet : incoming) {
                if (!packet.empty()) {
                    scratch.resize(packet.size() / 7);
                    unpack(packet, scratch.size(),
                        [&](std::size_t i, Particle const &body) { scratch[i] = body; });
                    emit(scratch);
                }
            }
            if (next != stop) {
                throw std::runtime_error("Missing dark matter output rows");
            }
            if (stop == block.total) {
                if (writer) {
                    writer->finish();
                }
                if (snapshot) {
                    snapshot->finish();
                    if (block.halos)
                        block.halos->finish("dark_matter", step);
                }
            }
        });
    }
}

}    // namespace problems::particle_run
