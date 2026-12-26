// Cache ownership follows the mesh, never the host pointer or the calling
// thread. A copied solver starts cold even if its fields initially match.
#pragma once

#include <memory>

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

}    // namespace astro_cuda::hydro
