// Periodic particles share the leaf decomposition and the gravity exchanges.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <ranges>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_launch.hpp"
#include "dark_matter_detail.hpp"

namespace amr::distributed {

struct Body {
    size_t id;    // Index in the synchronized checkpoint, stable across ownership changes.
    dark_matter::Particle particle;
};

template <typename Mesh>
size_t particlePatch(Mesh const &mesh, double length, dark_matter::Vector const &position) {
    int const n = mesh.baseWidth() << mesh.maxLevel();
    PointD<3> cell;
    for (int d = 0; d < 3; ++d) {
        if (!(position[d] >= 0 && position[d] < length)) {
            throw std::invalid_argument("Particle outside the periodic AMR box");
        }
        cell[d] = std::min(n - 1, int((position[d] / length) * n));
    }
    return mesh.leafAt(cell);
}

// Packet IDs are integers carried in the double-valued AMR buffers.
inline size_t particleId(double value) {
    if (!(value >= 0 && value < 0x1p53 && value == std::floor(value))) {
        throw std::runtime_error("Invalid distributed AMR particle ID");
    }
    return size_t(value);
}

inline constexpr size_t bodySize = 8;

inline void packBody(std::vector<double> &out, Body const &body) {
    if (body.id >= (size_t{1} << 53)) {
        throw std::overflow_error("Distributed particle ID exceeds packet precision");
    }
    auto const &[x, p, mass] = body.particle;
    out.insert(out.end(), {double(body.id), x[0], x[1], x[2], p[0], p[1], p[2], mass});
}

inline Body unpackBody(std::span<double const> &in) {
    if (in.size() < bodySize) {
        throw std::runtime_error("Truncated distributed AMR particle");
    }
    Body const body{particleId(in[0]), {{in[1], in[2], in[3]}, {in[4], in[5], in[6]}, in[7]}};
    in = in.subspan(bodySize);
    return body;
}

class ParticleBatch {
    using Vector = dark_matter::Vector;
    using Buffers = std::vector<std::vector<double>>;

    struct Source {
        Vector position;
        // HPX locality IDs are 32 bits. The two assignments are distinct
        // while a drift transfers the record between its two half-kicks.
        std::uint32_t previous = 0, owner = 0;
    };

    std::vector<Body> &local_;    // The only live momenta on this worker.
    double length_;
    // Only the Poisson locality uses these. Masses are immutable. At the
    // initial solve all coordinates are already in the synchronized input.
    std::span<dark_matter::Particle const> initial_;
    std::vector<Source> sources_;
    std::vector<size_t> counts_;

    auto sources() const {
        struct MassPoint {
            Vector const &position;
            double mass;
        };
        return std::views::iota(size_t(0), sources_.size()) |
            std::views::transform([this](size_t id) {
                return MassPoint{sources_[id].position, initial_[id].mass};
            });
    }

    void mergeArrivals(size_t kept) {
        if (kept != local_.size()) {
            auto const first = local_.begin() + kept;
            auto const byId = [](Body const &a, Body const &b) { return a.id < b.id; };
            std::sort(first, local_.end(), byId);
            std::inplace_merge(local_.begin(), first, local_.end(), byId);
        }
    }

public:
    ParticleBatch(std::vector<Body> &local, double length,
        std::span<dark_matter::Particle const> initial)
      : local_(local), length_(length), initial_(initial) {}

    size_t size() const {
        return local_.size();
    }

    std::span<Body const> bodies() const {
        return local_;
    }

    // Stable ID order makes ordinary source requests just xyz. A negative
    // tag before xyz names a new destination. Only root-bound arrivals
    // append momentum. Other migrants travel directly to their new owner
    // in the same density exchange.
    void route(auto const &mesh, size_t me, double dt, std::span<double const> forces,
        Buffers &outgoing, Result &report) {
        if (!me) {
            counts_.assign(outgoing.size(), 0);
        }
        if (dt == 0) {
            for (size_t i = 0; i < local_.size(); ++i) {
                auto const &body = local_[i];
                if ((i && body.id <= local_[i - 1].id) ||
                    mesh.owner(particlePatch(mesh, length_, body.particle.position)) != me) {
                    throw std::runtime_error("Incorrect particle order or initial owner");
                }
            }
            if (!me) {
                sources_.resize(initial_.size());
                for (size_t id = 0; id < initial_.size(); ++id) {
                    auto &source = sources_[id];
                    source.position = initial_[id].position;
                    source.owner = mesh.owner(particlePatch(mesh, length_, source.position));
                }
            }
            return;
        }
        if (forces.size() != 3 * local_.size()) {
            throw std::runtime_error("Incorrect stored particle force count");
        }
        if (me) {
            report.remoteParticleSteps += local_.size();
        }
        size_t kept = 0;
        for (size_t i = 0; i < local_.size(); ++i) {
            auto &[id, particle] = local_[i];
            auto const &x = particle.position;
            Vector const g{forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]};
            dark_matter::detail::kickDrift(particle, g, 0.5 * dt, dt, length_);
            size_t const owner = mesh.owner(particlePatch(mesh, length_, x));
            if (!me) {
                auto &source = sources_.at(id);
                source.position = x;
                source.owner = owner;
            } else {
                auto &out = outgoing[0];
                if (owner != me) {
                    out.push_back(-1. - double(owner));
                }
                out.insert(out.end(), x.begin(), x.end());
                if (!owner) {
                    auto const &p = particle.momentum;
                    out.insert(out.end(), p.begin(), p.end());
                }
            }
            if (owner == me) {
                if (kept != i) {
                    local_[kept] = local_[i];
                }
                ++kept;
            } else {
                if (owner) {
                    packBody(outgoing[owner], local_[i]);
                }
                ++report.particleMigrations;
            }
        }
        local_.resize(kept);
    }

    void receive(Buffers const &incoming) {
        size_t const kept = local_.size();
        for (auto const &packet : incoming) {
            std::span<double const> in(packet);
            while (!in.empty()) {
                local_.push_back(unpackBody(in));
            }
        }
        mergeArrivals(kept);
    }

    void receiveRoot(Buffers const &incoming, std::span<size_t const> cells) {
        size_t const kept = local_.size();
        std::vector<std::span<double const>> requests(incoming.size());
        for (size_t site = 1; site < incoming.size(); ++site) {
            requests[site] = std::span<double const>(incoming[site]).subspan(cells[site]);
        }
        // Consume the old owners' streams in checkpoint order. The initial
        // solve and sources drifted on rank zero have no request to consume.
        for (size_t id = 0; id < sources_.size(); ++id) {
            auto &source = sources_[id];
            if (source.previous) {
                auto &in = requests[source.previous];
                if (!in.empty() && in.front() < 0) {
                    size_t const owner = particleId(-1. - in.front());
                    if (owner >= counts_.size()) {
                        throw std::runtime_error("Invalid particle destination");
                    }
                    source.owner = owner;
                    in = in.subspan(1);
                }
                if (in.size() < 3) {
                    throw std::runtime_error("Incomplete distributed particle source");
                }
                source.position = {in[0], in[1], in[2]};
                in = in.subspan(3);
                if (!source.owner) {
                    if (in.size() < 3) {
                        throw std::runtime_error("Missing migrated particle momentum");
                    }
                    local_.push_back({id, {source.position, {in[0], in[1], in[2]}, initial_[id].mass}});
                    in = in.subspan(3);
                }
            }
            source.previous = source.owner;
            ++counts_[source.owner];
        }
        for (auto const &in : requests) {
            if (!in.empty()) {
                throw std::runtime_error("Unexpected distributed particle sources");
            }
        }
        if (sources_.empty() || local_.size() != counts_[0]) {
            throw std::runtime_error("Missing distributed particle sources");
        }
        mergeArrivals(kept);
    }

    size_t forceSize(size_t site) const {
        return 3 * counts_[site];
    }

    double deposit(std::span<double> density, int width) const {
        return dark_matter::detail::deposit(sources(), density, width, length_);
    }

    // Both the source loop and each owner's compacted array are in ID
    // order. No IDs or extra messages are needed on the return path.
    void gather(gravity::Solver const &field, int width, std::vector<double> &local,
        Buffers &forces) const {
        dark_matter::detail::Cloud const cloud(width, length_, field);
        for (auto const &source : sources_) {
            auto &out = source.owner ? forces[source.owner] : local;
            auto const g = cloud.acceleration(field, source.position);
            out.insert(out.end(), g.begin(), g.end());
        }
    }

    gravity::KickCorrection balance(gravity::Solver const &field, int width,
        gravity::KickMoments moments) const {
        return dark_matter::detail::balance(sources(), {width, length_, field}, field, moments);
    }

    double potentialEnergy(gravity::Solver const &field, int width) const {
        return dark_matter::detail::potentialEnergy(sources(), {width, length_, field}, field);
    }

    // Retain corrected accelerations for the first kick of the next step.
    void finishKick(std::span<double> forces, gravity::KickCorrection const &correction,
        double kick, std::array<double, 4> &bounds) {
        if (forces.size() != 3 * local_.size()) {
            throw std::runtime_error("Incorrect distributed particle force count");
        }
        for (auto &body : local_) {
            auto &particle = body.particle;
            auto const g = correction.apply(particle.position, {forces[0], forces[1], forces[2]});
            dark_matter::detail::finishKick(particle, g, kick, bounds[0], bounds[1]);
            std::copy(g.begin(), g.end(), forces.begin());
            forces = forces.subspan(3);
        }
    }
};

}    // namespace amr::distributed
