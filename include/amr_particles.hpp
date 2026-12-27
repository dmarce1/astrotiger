// Periodic particles share the leaf decomposition and the gravity exchanges.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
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

using GravityBuffers = std::vector<std::vector<double>>;

inline GravityBuffers exchangeGravity(GravityBuffers &&outgoing, Result &report) {
    auto const me = rank();
    for (size_t peer = 0; peer < outgoing.size(); ++peer) {
        if (peer != me && !outgoing[peer].empty()) {
            report.gravityBytes += outgoing[peer].size() * sizeof(double);
            ++report.gravityPackets;
        }
    }
    return exchange(std::move(outgoing));
}

class ParticleBatch {
    using Vector = dark_matter::Vector;
    using Buffers = GravityBuffers;

    std::vector<Body> &local_;
    double length_;
    std::span<dark_matter::Particle const> initial_;    // Checkpoint masses on the console.
    std::vector<Vector> old_;

    struct Observation {
        Vector position, acceleration;
        double phi;
    };
    std::vector<Observation> rows_;    // Temporary ordered moment reduction, no mesh data.

public:
    ParticleBatch(std::vector<Body> &local, double length,
        std::span<dark_matter::Particle const> initial)
      : local_(local), length_(length), initial_(initial) {}

    size_t size() const { return local_.size(); }
    std::span<Body const> bodies() const { return local_; }
    std::span<Vector const> previous() const { return old_; }

    // Carry a migrant's starting position with it for the two-endpoint
    // field work. The momentum already includes the old-field half-kick.
    void route(auto const &mesh, size_t me, double dt, std::span<double const> forces,
        Buffers &outgoing, Result &report) {
        if (dt == 0) {
            for (size_t i = 0; i < local_.size(); ++i) {
                if ((i && local_[i].id <= local_[i - 1].id) ||
                    mesh.owner(particlePatch(mesh, length_, local_[i].particle.position)) != me) {
                    throw std::runtime_error("Incorrect particle order or initial owner");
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
        old_.clear();
        old_.reserve(local_.size());
        size_t kept = 0;
        for (size_t i = 0; i < local_.size(); ++i) {
            auto &body = local_[i];
            auto const before = body.particle.position;
            Vector const g{forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]};
            dark_matter::detail::kickDrift(body.particle, g, 0.5 * dt, dt, length_);
            auto const owner = mesh.owner(particlePatch(mesh, length_, body.particle.position));
            if (owner != me) {
                auto &out = outgoing[owner];
                packBody(out, body);
                out.insert(out.end(), before.begin(), before.end());
                ++report.particleMigrations;
            } else {
                if (kept != i) {
                    local_[kept] = body;
                }
                old_.push_back(before);
                ++kept;
            }
        }
        local_.resize(kept);
    }

    void receive(Buffers const &incoming) {
        struct Arrival {
            Body body;
            Vector before;
        };
        std::vector<Arrival> arrivals;
        for (auto const &packet : incoming) {
            std::span<double const> in(packet);
            while (!in.empty()) {
                auto const body = unpackBody(in);
                if (in.size() < 3) {
                    throw std::runtime_error("Missing particle drift origin");
                }
                arrivals.push_back({body, {in[0], in[1], in[2]}});
                in = in.subspan(3);
            }
        }
        if (arrivals.empty()) {
            return;
        }
        std::sort(arrivals.begin(), arrivals.end(),
            [](auto const &a, auto const &b) { return a.body.id < b.body.id; });
        size_t i = local_.size(), j = arrivals.size();
        local_.resize(i + j);
        old_.resize(i + j);
        while (j) {
            size_t const k = i + j - 1;
            if (i && local_[i - 1].id > arrivals[j - 1].body.id) {
                local_[k] = local_[--i];
                old_[k] = old_[i];
            } else {
                local_[k] = arrivals[--j].body;
                old_[k] = arrivals[j].before;
            }
        }
    }

    // The only ordered global particle operation combines the raw force,
    // torque and binding with the gas moments. The force for the next
    // kick stays with its owner. Return the old end of a crossing cloud's
    // work to the old patch owner in the same exchange.
    void reduce(auto const &mesh, std::span<double const> g, std::span<double const> phi,
        std::span<double const> drift, Result &traffic, auto const &add) {
        auto const me = rank();
        Buffers out(sites());
        bool const step = !drift.empty();
        if (!me) {
            rows_.resize(initial_.size());
        } else if (size()) {
            out[0].reserve(1 + 8 * size());
            out[0].push_back(double(size()));
        }
        for (size_t a = 0; a < size(); ++a) {
            auto const &[id, particle] = local_[a];
            auto const &x = particle.position;
            if (!me) {
                rows_.at(id) = {x, {g[3*a], g[3*a + 1], g[3*a + 2]}, phi[a]};
            } else {
                auto &v = out[0];
                v.insert(v.end(), {double(id), x[0], x[1], x[2], g[3*a], g[3*a + 1], g[3*a + 2], phi[a]});
            }
        }
        if (step) {
            for (size_t a = 0; a < size(); ++a) {
                auto const &x = old_[a];
                auto const owner = mesh.owner(particlePatch(mesh, length_, x));
                if (owner != me) {
                    auto &v = out[owner];
                    v.insert(v.end(), {double(local_[a].id), x[0], x[1], x[2], drift[a]});
                }
            }
        }
        auto const received = exchangeGravity(std::move(out), traffic);
        struct Work { size_t id; Vector x; double amount; };
        std::vector<Work> remote;
        for (auto const &packet : received) {
            std::span<double const> v(packet);
            if (!me && !v.empty()) {
                size_t const count = particleId(v[0]);
                v = v.subspan(1);
                if (count > v.size() / 8) {
                    throw std::runtime_error("Truncated particle moment row");
                }
                for (size_t a = 0; a < count; ++a) {
                    rows_.at(particleId(v[0])) = {{v[1], v[2], v[3]}, {v[4], v[5], v[6]}, v[7]};
                    v = v.subspan(8);
                }
            }
            if (v.size() % 5) {
                throw std::runtime_error("Truncated particle work");
            }
            while (!v.empty()) {
                remote.push_back({particleId(v[0]), {v[1], v[2], v[3]}, v[4]});
                v = v.subspan(5);
            }
        }
        std::sort(remote.begin(), remote.end(),
            [](Work const &a, Work const &b) { return a.id < b.id; });
        auto it = remote.begin();
        auto const flush = [&](size_t id) {
            while (it != remote.end() && it->id < id) {
                add(it->x, it->amount);
                ++it;
            }
        };
        for (size_t a = 0; a < drift.size(); ++a) {
            flush(local_[a].id);
            if (mesh.owner(particlePatch(mesh, length_, old_[a])) == me) {
                add(old_[a], drift[a]);
            }
            add(local_[a].particle.position, drift[a]);
        }
        flush(std::numeric_limits<size_t>::max());
    }

    gravity::KickCorrection balance(gravity::KickMoments moments, double &energy) const {
        bool const standalone = moments.mass == 0 && !rows_.empty();
        Vector const origin = standalone ? rows_.front().position : Vector{};
        double sum = 0;
        for (size_t a = 0; a < rows_.size(); ++a) {
            auto const &r = rows_[a];
            auto x = r.position;
            for (int d = 0; d < 3; ++d) {
                x[d] -= origin[d];
            }
            moments.add(x, initial_[a].mass, r.acceleration);
            sum += initial_[a].mass * r.phi;
        }
        energy = 0.5 * sum;
        auto result = moments.correction();
        if (standalone) {
            result.translation = result.apply({}, {});
            result.center = origin;
        }
        return result;
    }

    void bindings(std::vector<double> &out) const {
        out.resize(rows_.size());
        for (size_t i = 0; i < rows_.size(); ++i) {
            out[i] = 0.5 * initial_[i].mass * rows_[i].phi;
        }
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
