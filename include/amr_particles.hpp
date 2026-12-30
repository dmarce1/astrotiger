// Periodic particles share the leaf decomposition and the gravity exchanges.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_particle_ids.hpp"
#ifdef OCTOII_CUDA
#include "cuda_slab_particles.hpp"
#endif
#include "dark_matter_detail.hpp"
#include "dark_matter_p3m.hpp"
#include "options.hpp"
#include "star_formation.hpp"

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

inline constexpr size_t bodySize = 8;

inline void packBody(std::vector<double> &out, Body const &body, ParticleIds &ids) {
    ids.append(out, body.id);
    auto const &[x, p, mass] = body.particle;
    out.insert(out.end(), {x[0], x[1], x[2], p[0], p[1], p[2], mass});
}

inline Body readBody(size_t id, std::span<double const> v) {
    return {id, {{v[0], v[1], v[2]}, {v[3], v[4], v[5]}, v[6]}};
}

inline void visitBodies(std::span<double const> in, auto const &apply) {
    ParticleIds::visit(in, bodySize - 1, [&](size_t id, auto row) { apply(readBody(id, row)); });
}

// Single-row callers do not share an ID encoder.
inline void packBody(std::vector<double> &out, Body const &body) {
    ParticleIds ids;
    packBody(out, body, ids);
}

inline Body unpackBody(std::span<double const> &in) {
    Body body;
    ParticleIds::visit(in, bodySize - 1, [&](size_t id, auto v) { body = readBody(id, v); }, 1);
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

    struct Record {
        std::size_t id;
        star_formation::Birth birth;
    };

    std::vector<Body> bodies;
    std::vector<Record> births;
    std::size_t count = 0, cold = 0;    // Global particle count and first stellar ID.

    // Only feedback collocates the two sorted arrays across migrations.
    std::span<Body> stellarBodies() {
        assert(getOptions().starFormation.feedback && births.size() <= bodies.size());
        return std::span(bodies).last(births.size());
    }

    std::span<Body const> stellarBodies() const {
        assert(getOptions().starFormation.feedback && births.size() <= bodies.size());
        return std::span(bodies).last(births.size());
    }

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
        std::vector<ParticleIds> ids(out.size());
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
                ids[peer].append(v, id);
                v.insert(v.end(), {x[0], x[1], x[2], g[0], g[1], g[2], body.mass, phi[i]});
            }
        }
    }

    void unpack(std::span<double const> &in) {
        auto const n = particleId(in.front());
        in = in.subspan(1);
        ParticleIds::visit(in, 8, [&](size_t id, auto v) {
            sample(id, {{v[0], v[1], v[2]}, {v[3], v[4], v[5]}, v[6], v[7]});
        }, n);
    }

    // Old and new potentials are indexed identically across repartition.
    // Keep only the requested endpoint or its binding difference.
    void endpoint(bool refresh) {
        if (refresh && binding.size() != samples.size())
            throw std::runtime_error("Missing particle binding before regrid");
        binding.resize(samples.size());
        for (std::size_t i = 0; i < samples.size(); ++i) {
            auto const &s = samples[i];
            double const value = dark_matter::detail::bindingEnergy(s.mass, s.potential);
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

inline void packBirth(std::vector<double> &out, star_formation::Birth const &birth) {
    out.insert(out.end(), {birth.time, birth.dynamicalTime, birth.metallicity});
}

// Borrow each packet until the merge completes. Sort only (ID, row pointer)
// pairs. The body, previous position and stellar record share one ordering.
inline void mergeMigrants(GravityBuffers const &packets, std::vector<Body> &bodies,
    std::vector<dark_matter::Vector> *previous, std::vector<ParticleStore::Record> *births,
    std::size_t cold) {
    struct Arrival {
        size_t id;
        double const *row;
    };
    std::vector<Arrival> arrivals;
    auto const base = previous ? 10u : 7u;
    size_t stars = 0;
    auto const fields = [&](size_t id) { return base + (births && id >= cold ? 3 : 0); };
    for (auto const &packet : packets) {
        std::span<double const> in(packet);
        ParticleIds::visitVariable(in, fields, [&](size_t id, auto row) {
            arrivals.push_back({id, row.data()});
            stars += row.size() != base;
        });
    }
    if (arrivals.empty()) return;
    std::sort(arrivals.begin(), arrivals.end(),
        [](auto const &a, auto const &b) { return a.id < b.id; });
    size_t i = bodies.size(), j = arrivals.size();
    size_t const oldFirst = i - (births ? births->size() : 0);
    size_t const newFirst = oldFirst + j - stars;
    bodies.resize(i + j);
    if (previous) previous->resize(i + j);
    if (stars) births->resize(births->size() + stars);
    while (j) {
        size_t const k = i + j - 1;
        if (i && bodies[i - 1].id > arrivals[j - 1].id) {
            bodies[k] = bodies[--i];
            if (previous) (*previous)[k] = (*previous)[i];
            if (k >= newFirst && k - newFirst != i - oldFirst)
                (*births)[k - newFirst] = (*births)[i - oldFirst];
        } else {
            auto const [id, v] = arrivals[--j];
            bodies[k] = readBody(id, {v, 7});
            if (previous) (*previous)[k] = {v[7], v[8], v[9]};
            if (k >= newFirst)
                (*births)[k - newFirst] = {id, {v[base], v[base + 1], v[base + 2]}};
        }
    }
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
    // until the moment fold. Compute each host binding once, retaining
    // the result for a possible regrid. The device path keeps raw phi.
    Buffers observations_;
    std::vector<double> endpoint_;
    bool drifted_ = false;
#ifdef OCTOII_CUDA
    static_assert(sizeof(dark_matter::Particle) == 7 * sizeof(double));
    static_assert(offsetof(dark_matter::Particle, momentum) == 3 * sizeof(double));
    static_assert(offsetof(dark_matter::Particle, mass) == 6 * sizeof(double));
    std::unique_ptr<astro_cuda::slab::ParticleOwner> gpu_;
#endif

    size_t fields() const { return drifted_ ? 7 : 4; }

    void savePotential(size_t id, double phi) {
        auto &value = endpoint_.at(id);
#ifdef OCTOII_CUDA
        if (gpu_) {
            value = phi;
            return;
        }
#endif
        value = dark_matter::detail::bindingEnergy(initial_[id].mass, phi);
    }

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
    void route(auto const &mesh, size_t me, double dt, double impulse, std::span<double const> forces,
        Buffers &outgoing, Result &report) {
        OCTOII_APEX_PHASE(routeTime, "particles.route");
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
        auto *births = store_ && getOptions().starFormation.feedback ? &store_->births : nullptr;
        size_t const first = size() - (births ? births->size() : 0);
        size_t kept = 0, keptStars = 0;
        std::vector<ParticleIds> ids;
        for (size_t i = 0; i < local_.size(); ++i) {
            auto &body = local_[i];
            auto const before = moved ? old_[i] : body.particle.position;
            if (!moved) {
                Vector const g{forces[3 * i], forces[3 * i + 1], forces[3 * i + 2]};
                dark_matter::detail::kickDrift(body.particle, g, impulse, dt, length_);
            }
            auto const owner = mesh.owner(particlePatch(mesh, length_, body.particle.position));
            if (owner != me) {
                auto &out = outgoing[owner];
                if (ids.empty()) ids.resize(outgoing.size());
                packBody(out, body, ids[owner]);
                out.insert(out.end(), before.begin(), before.end());
                if (i >= first) packBirth(out, (*births)[i - first].birth);
                ++report.particleMigrations;
            } else {
                if (kept != i) {
                    local_[kept] = body;
                }
                old_[kept] = before;
                if (i >= first) {
                    if (keptStars != i - first) (*births)[keptStars] = (*births)[i - first];
                    ++keptStars;
                }
                ++kept;
            }
        }
        local_.resize(kept);
        old_.resize(kept);
        if (births) births->resize(keptStars);
    }

    void receive(Buffers const &incoming) {
        OCTOII_APEX_PHASE(receiveTime, "particles.receive");
        auto *births = store_ && getOptions().starFormation.feedback ? &store_->births : nullptr;
        mergeMigrants(incoming, local_, &old_, births, births ? store_->cold : 0);
    }

    // The only ordered global particle operation combines the raw force,
    // torque and binding with the gas moments. The force for the next
    // kick stays with its owner. Return the old end of a crossing cloud's
    // work to the old patch owner in the same exchange.
    void reduce(auto const &mesh, std::span<double const> g, std::span<double const> phi,
        std::span<double const> drift, Result &traffic, auto const &add) {
        OCTOII_APEX_PHASE(reduceTime, "particles.reduce");
        auto const me = rank();
        Buffers out(sites());
        if (store_) {
            store_->pack(g, phi, out);
        } else if (!me) {
            endpoint_.resize(initial_.size());
            for (size_t a = 0; a < size(); ++a) {
                savePotential(local_[a].id, phi[a]);
            }
        } else if (size()) {
            auto &v = out[0];
            v.reserve(1 + (fields() + 1) * size());
            v.push_back(double(size()));
            ParticleIds ids;
            for (size_t a = 0; a < size(); ++a) {
                auto const &[id, particle] = local_[a];
                ids.append(v, id);
                v.insert(v.end(), {g[3 * a], g[3 * a + 1], g[3 * a + 2], phi[a]});
                // At initialization and refresh the synchronized checkpoint
                // already supplies the positions in the same ID order.
                if (drifted_) {
                    auto const &x = particle.position;
                    v.insert(v.end(), x.begin(), x.end());
                }
            }
        }
        if (drifted_) {
            std::vector<ParticleIds> ids;
            for (size_t a = 0; a < size(); ++a) {
                auto const &x = old_[a];
                auto const owner = mesh.owner(particlePatch(mesh, length_, x));
                if (owner != me) {
                    auto &v = out[owner];
                    if (store_ && v.empty()) v.push_back(0);
                    if (ids.empty()) ids.resize(out.size());
                    ids[owner].append(v, local_[a].id);
                    v.insert(v.end(), {x[0], x[1], x[2], drift[a]});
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
                v = v.subspan(1);
                ParticleIds::visit(v, fields(), [](size_t, auto) {}, count);
            }
            ParticleIds::visit(v, 4, [&](size_t id, auto row) {
                remote.push_back({id, {row[0], row[1], row[2]}, row[3]});
            });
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
        std::span<double const> localForces, double &energy, bool translationOnly = false) {
        // Index the existing packets by stable ID. A null entry belongs
        // to this patch owner, whose local arrays are already ID ordered.
        if (localForces.size() != 3 * size()) {
            throw std::runtime_error("Incorrect particle moment force count");
        }
        if (store_) {
            energy = store_->potential;
            if (translationOnly) return dark_matter::detail::pairBalance(store_->moments);
            return store_->moments.correction();
        }
        std::vector<double const *> remote(initial_.size());
        for (auto const &packet : observations_) {
            if (packet.empty()) {
                continue;
            }
            size_t const count = particleId(packet.front());
            auto in = std::span<double const>(packet).subspan(1);
            ParticleIds::visit(in, fields(), [&](size_t id, auto row) {
                auto &entry = remote.at(id);
                if (entry) {
                    throw std::runtime_error("Duplicate remote particle moment");
                }
                entry = row.data();
            }, count);
        }
        bool const standalone = moments.mass == 0 && !initial_.empty();
        Vector origin{};
        size_t local = 0;
        double sum = 0;
        for (size_t id = 0; id < initial_.size(); ++id) {
            Vector x, g;
            if (auto const *row = remote[id]) {
                g = {row[0], row[1], row[2]};
                savePotential(id, row[3]);
                x = drifted_ ? Vector{row[4], row[5], row[6]} : initial_[id].position;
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
#ifdef OCTOII_CUDA
            if (gpu_)
                sum += dark_matter::detail::bindingEnergy(initial_[id].mass, endpoint_[id]);
            else
#endif
                sum += endpoint_[id];
        }
        if (local != size()) {
            throw std::runtime_error("Duplicate local particle moment");
        }
        observations_.clear();
        energy = sum;
        if (translationOnly) return dark_matter::detail::pairBalance(moments);
        auto result = moments.correction();
        if (standalone) {
            result.translation = result.apply({}, {});
            result.center = origin;
        }
        return result;
    }

    void bindings(std::vector<double> &out) && {
        out = std::move(endpoint_);
#ifdef OCTOII_CUDA
        if (gpu_ && !out.empty()) {
            gpu_->bindings(&initial_.front().mass, sizeof(dark_matter::Particle), out.size(),
                out.data());
        }
#endif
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
        OCTOII_APEX_PHASE(kickTime, "particles.kick");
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
