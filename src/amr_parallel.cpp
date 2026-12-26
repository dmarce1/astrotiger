#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <vector>

#include <hpx/future.hpp>
#include <hpx/modules/async_local.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/modules/threading_base.hpp>

#include "amr_parallel.hpp"

namespace amr {

size_t patchWorkers() {
    return hpx::threads::get_self_ptr() ? hpx::get_num_worker_threads() : 1;
}

void runPatches(size_t count, size_t workers, void const *context,
    void (*visit)(void const *, size_t)) {
    // Unequal rectangles and inactive levels make fixed partitions costly.
    // Keep at most one outstanding HPX task per additional worker.
    std::atomic<size_t> next{0};
    auto const drain = [&] {
        for (;;) {
            size_t const p = next.fetch_add(1, std::memory_order_relaxed);
            if (p >= count) {
                return;
            }
            visit(context, p);
        }
    };
    std::vector<hpx::future<void>> tasks;
    size_t const n = std::min(workers, count);
    tasks.reserve(n - 1);
    std::exception_ptr failure;
    try {
        for (size_t i = 1; i < n; ++i) {
            tasks.push_back(hpx::async(hpx::launch::async, drain));
        }
        drain();
    } catch (...) {
        failure = std::current_exception();
    }
    // Keep InvalidMean and other solver exceptions intact for cycle retry.
    for (auto &task : tasks) {
        try {
            task.get();
        } catch (...) {
            if (!failure) {
                failure = std::current_exception();
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
}

}    // namespace amr
