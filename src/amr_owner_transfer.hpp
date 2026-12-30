// Repartition at a common time. The accepted fields remain available until
// all owners agree to replace the hierarchy.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iterator>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

#include "amr_binding_remap.hpp"
#include "amr_hydro.hpp"
#include "amr_ownership.hpp"
#include "amr_particles.hpp"
#include "options.hpp"

namespace problems::gas {

namespace d = amr::distributed;
using Packet = std::vector<double>;
using Buffers = d::GravityBuffers;

void checked(auto const &work) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    if (d::maximum({double(bool(error)), 0, 0, 0})[0]) {
        if (error) std::rethrow_exception(error);
        throw std::runtime_error("A peer rejected the owner-local AMR gas state");
    }
}

}    // namespace problems::gas

#include "amr_gas_remap.ipp"

namespace problems::gas {

// Modal projection reads its donors. WENO first reconstructs the old
// polynomials in place, so retain just the owned patches in that case.
template <class Mesh>
class ProjectionGuard {
    struct Saved {
        std::size_t patch;
        typename Mesh::Fields fields;
        species::Field mixture;
    };
    Mesh &old_;
    std::vector<Saved> saved_;

public:
    explicit ProjectionGuard(Mesh &old) : old_(old) {
        if (!getOptions().hydro.weno()) return;
        for (std::size_t p = 0; p < old.size(); ++p)
            if (old.owns(p))
                saved_.push_back({p, old.state(p), old.speciesField(p)});
    }

    void accept() { saved_.clear(); }

    ~ProjectionGuard() {
        for (auto &[p, fields, mixture] : saved_) {
            old_.state(p).swap(fields);
            old_.speciesField(p) = std::move(mixture);
        }
    }
};

// Reuse the live transport and ordered reductions, but keep the previous
// positions and ID-order samples until the new binding work is accepted.
class ParticleChange {
    d::ParticleStore *store_ = nullptr;
    std::vector<d::Body> original_;
    std::optional<std::vector<d::ParticleStore::Record>> births_;
    std::vector<d::ParticleStore::Sample> samples_;
    std::vector<double> binding_;
    gravity::KickMoments moments_;
    double potential_ = 0;
    bool repartition_ = false;

public:
    ParticleChange() = default;
    ParticleChange(ParticleChange const &) = delete;
    ParticleChange &operator=(ParticleChange const &) = delete;

    void stage(d::ParticleStore &store, std::vector<d::Body> &next,
        std::vector<d::ParticleStore::Record> *births) {
        binding_ = store.binding;
        moments_ = store.moments;
        potential_ = store.potential;
        repartition_ = store.repartition;
        samples_.swap(store.samples);
        original_.swap(store.bodies);
        store.bodies.swap(next);
        if (births) {
            births_.emplace().swap(store.births);
            store.births.swap(*births);
        }
        store.comparing = true;
        store_ = &store;
    }

    void accept() {
        if (store_) store_->comparing = false;
        store_ = nullptr;
    }

    ~ParticleChange() {
        if (!store_) return;
        store_->bodies.swap(original_);
        if (births_) store_->births.swap(*births_);
        store_->samples.swap(samples_);
        store_->binding.swap(binding_);
        store_->moments = moments_;
        store_->potential = potential_;
        store_->repartition = repartition_;
        store_->comparing = false;
    }
};

// Use the original ID order for local survivors and sort only on arrivals.
// Do not modify the current owner list until every packet has been checked.
void distributeBodies(auto const &mesh, double length, ParticleChange *change, d::Result &traffic) {
    auto &store = *d::resident;
    if (!store.repartition && !change) return;
    auto const me = d::rank();
    Buffers out(d::sites());
    std::vector<d::Body> next;
    std::vector<d::ParticleStore::Record> records;
    auto *births = getOptions().starFormation.feedback ? &records : nullptr;
    auto const first = store.bodies.size() - (births ? store.births.size() : 0);
    checked([&] {
        next.reserve(store.bodies.size());
        if (births) births->reserve(store.births.size());
        std::vector<d::ParticleIds> ids(out.size());
        for (std::size_t i = 0; i < store.bodies.size(); ++i) {
            auto const &body = store.bodies[i];
            auto const owner = mesh.owner(d::particlePatch(mesh, length, body.particle.position));
            if (owner == me) {
                next.push_back(body);
                if (i >= first) births->push_back(store.births[i - first]);
            } else {
                d::packBody(out[owner], body, ids[owner]);
                if (i >= first) d::packBirth(out[owner], store.births[i - first].birth);
            }
        }
    });
    auto const packets = d::exchangeGravity(std::move(out), traffic);
    checked([&] {
        d::mergeMigrants(packets, next, nullptr, births, store.cold);
        if (change) change->stage(store, next, births);
    });
    if (!change) {
        store.bodies.swap(next);
        if (births) store.births.swap(*births);
    }
    store.repartition = false;
}

}    // namespace problems::gas
