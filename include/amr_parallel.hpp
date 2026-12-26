#pragma once

#include <cstddef>

#include "options.hpp"

namespace amr {

// A phase ends after every worker has stopped touching the caller's data.
// The serial path also supports tools and tests outside an HPX runtime.
size_t patchWorkers();
void runPatches(size_t count, size_t workers, void const *context,
    void (*visit)(void const *, size_t));

template <typename F>
void forPatches(size_t count, F const &visit) {
    size_t const workers = count > 1 && getOptions().amr.parallel ? patchWorkers() : 1;
    // Use the same compiled callback in both modes. Separate inlining
    // decisions can otherwise change floating-point contraction.
    runPatches(count, workers, &visit, [](void const *context, size_t p) {
        (*static_cast<F const *>(context))(p);
    });
}

}    // namespace amr
