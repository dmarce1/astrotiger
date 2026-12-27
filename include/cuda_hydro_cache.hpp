// Cache ownership follows the mesh, never the host pointer or the calling
// thread. A copied solver starts cold even if its fields initially match.
#pragma once

#include <atomic>
#include <memory>
#include <utility>

namespace astro_cuda::hydro {

template <int D, bool sr>
class Batch;

template <int D, bool sr>
struct Cache {
    std::shared_ptr<Batch<D, sr>> batch;

    Cache() = default;
    Cache(Cache const &) noexcept {}
    Cache &operator=(Cache const &) noexcept {
        batch.reset();
        return *this;
    }
    Cache(Cache &&) noexcept = default;
    Cache &operator=(Cache &&) noexcept = default;
};

// An AMR mesh may hold its last accepted state exclusively on the GPU.
// A copy shares that immutable snapshot until either mesh wants to write.
// Each copy tracks its own host visibility. Empty caches remain cold.
template <int D, bool sr>
struct EndpointCache : Cache<D, sr> {
    std::atomic<bool> pending{false}, exposed{false};

    EndpointCache() = default;
    EndpointCache(EndpointCache const &other) noexcept : Cache<D, sr>() {
        *this = other;
    }
    EndpointCache &operator=(EndpointCache const &other) noexcept {
        if (this != &other) {
            bool const copy = other.pending.load();
            this->batch = copy ? other.batch : nullptr;
            pending = copy;
            exposed = false;
        }
        return *this;
    }
    EndpointCache(EndpointCache &&other) noexcept {
        *this = std::move(other);
    }
    EndpointCache &operator=(EndpointCache &&other) noexcept {
        if (this != &other) {
            this->batch = std::move(other.batch);
            pending = other.pending.exchange(false);
            exposed = other.exposed.exchange(false);
        }
        return *this;
    }
};

}    // namespace astro_cuda::hydro
