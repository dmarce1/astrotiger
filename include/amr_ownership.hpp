// One coordinated driver orders the phases of all resident meshes. A
// stamp describes the committed layout. A token also distinguishes retries.
#pragma once

#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>

#include "amr_collectives.hpp"

namespace amr::distributed {

struct MeshStamp {
    std::uint32_t id = 0;
    std::uint32_t revision = 0;
    bool operator==(MeshStamp const &) const = default;
};

// Issued on the console only. Never serialize these in a checkpoint. A
// reopened mesh has new owners and must not accept an old action or reply.
using MeshToken = std::uint32_t;

inline MeshToken nextMeshToken() {
    static MeshToken last = 0;
    if (last == std::numeric_limits<MeshToken>::max())
        throw std::overflow_error("AMR owner token exhausted");
    return ++last;
}

// The physics owns T. A change holds only the candidate until commit. Use
// one slot per mesh, even when two meshes have the same C++ field type.
template <class T>
class OwnerSlot {
    MeshStamp stamp_;
    MeshToken key_ = 0, last_ = 0;
    std::unique_ptr<T> current_;

public:
    MeshStamp stamp() const { return stamp_; }
    MeshToken key() const { return key_; }

    T &get(MeshToken key) const {
        if (!key || key != key_)
            throw std::logic_error("Stale or missing AMR mesh");
        return *current_;
    }

    void open(MeshToken id, std::unique_ptr<T> initial) {
        if (current_ || id <= last_ || !initial)
            throw std::logic_error("Invalid resident AMR mesh creation");
        current_ = std::move(initial);
        key_ = last_ = id;
        stamp_ = {id, 0};
    }

    void close(MeshToken key) {
        get(key);
        current_.reset();
        stamp_ = {};
        key_ = 0;
    }

    class Change {
        friend class OwnerSlot;
        OwnerSlot &slot_;
        MeshToken source_, next_;

        Change(OwnerSlot &slot, MeshToken next)
          : slot_(slot), source_(slot.key_), next_(next) {}

        template <class First, class... Rest>
        friend bool commitOwners(bool, First &, Rest &...);

        void reject() noexcept { next_ = 0; }

        void publish() noexcept {
            slot_.current_.swap(candidate);
            slot_.key_ = next_;
            ++slot_.stamp_.revision;
        }

    public:
        std::unique_ptr<T> candidate;

        MeshToken ready() const {
            return candidate && slot_.key_ == source_ && slot_.last_ == next_ ? next_ : 0;
        }
    };

    // Supersede even a rejected attempt. A late completion cannot commit
    // through a different retry against the same accepted layout.
    Change prepare(MeshToken source, MeshToken next) {
        get(source);
        if (next <= last_)
            throw std::logic_error("Replayed AMR mesh change");
        last_ = next;
        return Change(*this, next);
    }
};

// Each owner, including an empty one, votes in the same order. Carry the
// extrema of one or two globally unique tokens in one existing HPX reduction.
// All uint32_t values are exact in double. A zero is a veto. No site publishes
// either mesh if a peer rejected the change or named a different candidate.
template <class First, class... Rest>
bool commitOwners(bool accept, First &first, Rest &...rest) {
    static_assert(sizeof...(rest) <= 1);
    double const a = accept ? first.ready() : 0;
    double const b = sizeof...(rest) ? (rest.ready() + ... + 0u) : 0;
    auto const vote = maximum({a, -a, b, -b});
    if (!vote[0] || vote[0] != -vote[1] ||
        (sizeof...(rest) && (!vote[2] || vote[2] != -vote[3] || vote[0] == vote[2]))) {
        first.reject();
        (rest.reject(), ...);
        return false;
    }
    first.publish();
    (rest.publish(), ...);
    return true;
}

}    // namespace amr::distributed
