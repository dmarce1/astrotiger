// Periodic particles share the leaf decomposition and the gravity exchanges.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#ifdef OCTOII_CUDA
#include "cuda_slab_particles.hpp"
#endif
#include "dark_matter_detail.hpp"

namespace amr::distributed {

struct Body {
    size_t id;    // Index in the synchronized checkpoint, stable across ownership changes.
    dark_matter::Particle particle;
};

template <typename Mesh>
PointD<3> particleFinestCell(Mesh const &mesh, double length, dark_matter::Vector const &position) {
    int const n = mesh.baseWidth() * amr::refinementPower(mesh.maxLevel());
    PointD<3> cell;
    for (int d = 0; d < 3; ++d) {
        if (!(position[d] >= 0 && position[d] < length)) {
            throw std::invalid_argument("Particle outside the periodic AMR box");
        }
        cell[d] = std::min(n - 1, int((position[d] / length) * n));
    }
    return cell;
}

template <typename Mesh>
size_t particlePatch(Mesh const &mesh, double length, dark_matter::Vector const &position) {
    return mesh.leafAt(particleFinestCell(mesh, length, position));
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

// A coupled distributed start keeps the records at their current patch
// owners across worker invocations. The console drives one AMR job at a
// time, including restores. The session installs one store per locality.
struct ParticleStore {
    using Vector = dark_matter::Vector;
    struct Sample {
        Vector x, force;
        double mass, potential;
    };

    std::vector<Body> bodies;
    std::size_t count = 0;
    bool repartition = true;
    // Independent, contiguous ID intervals for the ordered force sum and
    // regrid binding. A moving particle never changes its reduction slot.
    std::vector<Sample> samples;
    std::vector<double> binding;
    gravity::KickMoments moments;
    double potential = 0;

    virtual ~ParticleStore() = default;
    virtual GravityBuffers transfer(GravityBuffers out) const = 0;
    virtual void fold(gravity::KickMoments gas, Result &traffic) = 0;
    using BindingVisitor = std::function<void(Vector const &, double)>;
    virtual void visitBinding(BindingVisitor const &add) const = 0;

    std::size_t block() const { return (count - 1) / sites() + 1; }
    std::size_t start(std::size_t site) const { return std::min(count, site * block()); }

    void sample(std::size_t id, Sample const &value) {
        auto &dest = samples.at(id - start(rank()));
        if (dest.mass != 0 || !(value.mass > 0)) {
            throw std::runtime_error("Invalid or duplicate AMR particle moment");
        }
        dest = value;
    }

    void pack(std::span<double const> forces, std::span<double const> phi, GravityBuffers &out) {
        auto const me = rank();
        samples.assign(start(me + 1) - start(me), {});
        auto const width = block();
        for (std::size_t i = 0; i < bodies.size(); ++i) {
            auto const &[id, body] = bodies[i];
            auto const peer = id / width;
            Vector const g{forces[3*i], forces[3*i+1], forces[3*i+2]};
            auto const &x = body.position;
            if (peer == me) {
                sample(id, {x, g, body.mass, phi[i]});
            } else {
                auto &v = out.at(peer);
                if (v.empty()) v.push_back(0);
                ++v.front();
                v.insert(v.end(), {double(id), x[0], x[1], x[2], g[0], g[1], g[2], body.mass, phi[i]});
            }
        }
    }

    void unpack(std::span<double const> &in) {
        auto const n = particleId(in.front());
        if (n > (in.size() - 1) / 9) throw std::runtime_error("Short AMR particle moment packet");
        in = in.subspan(1);
        for (std::size_t j = 0; j < n; ++j) {
            sample(particleId(in[0]), {{in[1], in[2], in[3]}, {in[4], in[5], in[6]}, in[7], in[8]});
            in = in.subspan(9);
        }
    }

    // Old and new potentials are indexed identically across repartition.
    // Keep only the requested endpoint or its binding difference.
    void endpoint(bool refresh) {
        if (refresh && binding.size() != samples.size())
            throw std::runtime_error("Missing particle binding before regrid");
        binding.resize(samples.size());
        for (std::size_t i = 0; i < samples.size(); ++i) {
            auto const &s = samples[i];
            double const value = 0.5 * s.mass * s.potential;
            binding[i] = refresh ? binding[i] - value : value;
        }
    }
    bool comparing = false;
};

inline ParticleStore *resident = nullptr;

inline GravityBuffers exchangeGravity(GravityBuffers &&outgoing, Result &report) {
    bool const direct = resident && outgoing.size() > 2;
    auto const me = rank();
    for (size_t peer = 0; peer < outgoing.size(); ++peer) {
        if (peer != me && !outgoing[peer].empty()) {
            report.gravityBytes += (outgoing[peer].size() + direct) * sizeof(double);
            report.gravityPackets += 1 + direct;    // Include the direct packet's presence flag.
        }
    }
    return direct ? resident->transfer(std::move(outgoing)) : exchange(std::move(outgoing));
}

class ParticleBatch {
    using Vector = dark_matter::Vector;
    using Buffers = GravityBuffers;

    std::vector<Body> &local_;
    ParticleStore *store_;
    double length_;
    std::span<dark_matter::Particle const> initial_;    // Checkpoint masses on the console.
    std::vector<Vector> old_;

    // The console borrows raw remote forces from the received packets
    // until the moment fold. Retain only phi for a possible regrid.
    Buffers observations_;
    std::vector<double> potential_;
    bool drifted_ = false;
#ifdef OCTOII_CUDA
    static_assert(sizeof(dark_matter::Particle) == 7 * sizeof(double));
    static_assert(offsetof(dark_matter::Particle, momentum) == 3 * sizeof(double));
    static_assert(offsetof(dark_matter::Particle, mass) == 6 * sizeof(double));
    std::unique_ptr<astro_cuda::slab::ParticleOwner> gpu_;
#endif

    size_t stride() const { return drifted_ ? 8 : 5; }

public:
    ParticleBatch(std::vector<Body> &local, double length,
        std::span<dark_matter::Particle const> initial)
      : local_(local), store_(resident && &resident->bodies == &local ? resident : nullptr)
      , length_(length), initial_(initial) {}

    void useDevice([[maybe_unused]] bool gpu) {
#ifdef OCTOII_CUDA
        if (!gpu) gpu_.reset();
        else if (!gpu_) gpu_ = std::make_unique<astro_cuda::slab::ParticleOwner>();
#endif
    }

    size_t size() const { return local_.size(); }
    std::span<Body const> bodies() const { return local_; }
    std::span<Vector const> previous() const { return old_; }

    // Carry a migrant's starting position with it for the two-endpoint
    // field work. The momentum already includes the old-field half-kick.
    void route(auto const &mesh, size_t me, double dt, std::span<double const> forces,
        Buffers &outgoing, Result &report) {
        drifted_ = dt > 0;
        if (!drifted_) {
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
        old_.resize(size());
        bool moved = false;
#ifdef OCTOII_CUDA
        if (gpu_ && size()) {
            for (size_t i = 0; i < size(); ++i)
                old_[i] = local_[i].particle.position;
            gpu_->kickDrift(local_.front().particle.position.data(), sizeof(Body), size(),
                forces.data(), dt, length_);
            moved = true;
        }
#endif
        size_t kept = 0;
        for (size_t i = 0; i < local_.size(); ++i) {
            auto &body = local_[i];
            auto const before = moved ? old_[i] : body.particle.position;
            if (!moved) {
                Vector const g{forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]};
                dark_matter::detail::kickDrift(body.particle, g, 0.5 * dt, dt, length_);
            }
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
                old_[kept] = before;
                ++kept;
            }
        }
        local_.resize(kept);
        old_.resize(kept);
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
        if (store_) {
            store_->pack(g, phi, out);
        } else if (!me) {
            potential_.resize(initial_.size());
            for (size_t a = 0; a < size(); ++a) {
                potential_.at(local_[a].id) = phi[a];
            }
        } else if (size()) {
            auto &v = out[0];
            v.reserve(1 + stride() * size());
            v.push_back(double(size()));
            for (size_t a = 0; a < size(); ++a) {
                auto const &[id, particle] = local_[a];
                v.insert(v.end(), {double(id), g[3 * a], g[3 * a + 1], g[3 * a + 2], phi[a]});
                // At initialization and refresh the synchronized checkpoint
                // already supplies the positions in the same ID order.
                if (drifted_) {
                    auto const &x = particle.position;
                    v.insert(v.end(), x.begin(), x.end());
                }
            }
        }
        if (drifted_) {
            for (size_t a = 0; a < size(); ++a) {
                auto const &x = old_[a];
                auto const owner = mesh.owner(particlePatch(mesh, length_, x));
                if (owner != me) {
                    auto &v = out[owner];
                    if (store_ && v.empty()) v.push_back(0);
                    v.insert(v.end(), {double(local_[a].id), x[0], x[1], x[2], drift[a]});
                }
            }
        }
        auto received = exchangeGravity(std::move(out), traffic);
        struct Work { size_t id; Vector x; double amount; };
        std::vector<Work> remote;
        for (auto const &packet : received) {
            std::span<double const> v(packet);
            if (store_ && !v.empty()) {
                store_->unpack(v);
            } else if (!me && !v.empty()) {
                size_t const count = particleId(v.front());
                if (count > (v.size() - 1) / stride()) {
                    throw std::runtime_error("Truncated particle moment row");
                }
                v = v.subspan(1 + count * stride());
            }
            if (v.size() % 5) {
                throw std::runtime_error("Truncated particle work");
            }
            while (!v.empty()) {
                remote.push_back({particleId(v[0]), {v[1], v[2], v[3]}, v[4]});
                v = v.subspan(5);
            }
        }
        if (!me && !store_) {
            observations_ = std::move(received);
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

    void fold(gravity::KickMoments const &gas, Result &traffic) {
        if (store_) store_->fold(gas, traffic);
    }

    void saveBinding() {
        if (store_) store_->endpoint(store_->comparing);
    }

    gravity::KickCorrection balance(gravity::KickMoments moments,
        std::span<double const> localForces, double &energy) {
        // Index the existing packets by stable ID. A null entry belongs
        // to this patch owner, whose local arrays are already ID ordered.
        if (localForces.size() != 3 * size()) {
            throw std::runtime_error("Incorrect particle moment force count");
        }
        if (store_) {
            energy = 0.5 * store_->potential;
            return store_->moments.correction();
        }
        std::vector<double const *> remote(initial_.size());
        for (auto const &packet : observations_) {
            if (packet.empty()) {
                continue;
            }
            size_t const count = particleId(packet.front());
            auto const *row = packet.data() + 1;
            for (size_t i = 0; i < count; ++i, row += stride()) {
                auto &entry = remote.at(particleId(row[0]));
                if (entry) {
                    throw std::runtime_error("Duplicate remote particle moment");
                }
                entry = row;
            }
        }
        bool const standalone = moments.mass == 0 && !initial_.empty();
        Vector origin{};
        size_t local = 0;
        double sum = 0;
        for (size_t id = 0; id < initial_.size(); ++id) {
            Vector x, g;
            if (auto const *row = remote[id]) {
                g = {row[1], row[2], row[3]};
                potential_[id] = row[4];
                x = drifted_ ? Vector{row[5], row[6], row[7]} : initial_[id].position;
            } else {
                if (local >= size() || local_[local].id != id) {
                    throw std::runtime_error("Missing particle moment");
                }
                x = local_[local].particle.position;
                std::copy_n(localForces.data() + 3 * local, 3, g.begin());
                ++local;
            }
            if (standalone && id == 0) {
                origin = x;
            }
            for (int d = 0; d < 3; ++d) {
                x[d] -= origin[d];
            }
            moments.add(x, initial_[id].mass, g);
            sum += initial_[id].mass * potential_[id];
        }
        if (local != size()) {
            throw std::runtime_error("Duplicate local particle moment");
        }
        observations_.clear();
        energy = 0.5 * sum;
        auto result = moments.correction();
        if (standalone) {
            result.translation = result.apply({}, {});
            result.center = origin;
        }
        return result;
    }

    void bindings(std::vector<double> &out) && {
        out = std::move(potential_);
#ifdef OCTOII_CUDA
        if (gpu_ && !out.empty()) {
            gpu_->bindings(&initial_.front().mass, sizeof(dark_matter::Particle), out.size(),
                out.data());
            return;
        }
#endif
        for (size_t i = 0; i < out.size(); ++i) {
            out[i] *= 0.5 * initial_[i].mass;
        }
    }

    // Both endpoints use the same signed kinetic debit. A negative half
    // reverses the last kick from the synchronized endpoint momentum.
    void kickEnergy(std::span<double const> g, double half, std::vector<double> &out) const {
        if (g.size() != 3 * size())
            throw std::runtime_error("Incorrect particle work force count");
        out.resize(size());
#ifdef OCTOII_CUDA
        if (gpu_ && size()) {
            gpu_->energy(local_.front().particle.momentum.data(), sizeof(Body), size(),
                g.data(), half, out.data());
            return;
        }
#endif
        for (size_t i = 0; i < size(); ++i) {
            auto const &body = local_[i].particle;
            double work = 0.;
            for (int d = 0; d < 3; ++d) {
                double const dv = half * g[3 * i + d];
                work += dv * (body.momentum[d] + .5 * dv);
            }
            out[i] = -std::copysign(1., half) * body.mass * work;
        }
    }

    void driftWork(std::span<double> before, std::span<double const> after) const {
        if (before.size() != size() || after.size() != size())
            throw std::runtime_error("Incorrect particle drift work count");
#ifdef OCTOII_CUDA
        if (gpu_ && size()) {
            gpu_->driftWork(&local_.front().particle.mass, sizeof(Body), size(),
                before.data(), after.data());
            return;
        }
#endif
        for (size_t i = 0; i < size(); ++i)
            before[i] = .5 * local_[i].particle.mass * (before[i] - after[i]);
    }

    // Retain corrected accelerations for the first kick of the next step.
    void finishKick(std::span<double> forces, gravity::KickCorrection const &correction,
        double kick, std::array<double, 4> &bounds) {
        if (forces.size() != 3 * local_.size()) {
            throw std::runtime_error("Incorrect distributed particle force count");
        }
#ifdef OCTOII_CUDA
        if (gpu_ && size()) {
            astro_cuda::slab::Affine fit;
            for (int d = 0; d < 3; ++d) {
                fit.center[d] = correction.center[d];
                fit.translation[d] = correction.translation[d];
                fit.rotation[d] = correction.rotation[d];
            }
            gpu_->finish(local_.front().particle.position.data(), sizeof(Body), size(),
                forces.data(), fit, kick, bounds.data());
            return;
        }
#endif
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
