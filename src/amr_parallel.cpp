#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <vector>

#include <hpx/future.hpp>
#include <hpx/modules/async_local.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/modules/threading_base.hpp>

#include "amr_faces.hpp"
#include "amr_parallel.hpp"

namespace amr {

size_t patchWorkers() {
    // get_num_worker_threads() queries AGAS for the sum across all sites.
    // Each patch phase uses only this pool and must not wait for the console.
    return hpx::threads::get_self_ptr() ? hpx::this_thread::get_pool()->get_os_thread_count() : 1;
}

void runPatches(size_t count, size_t workers, void const *context,
    void (*visit)(void const *, size_t)) {
    if (workers < 2 || count < 2) {
        for (size_t p = 0; p < count; ++p) {
            visit(context, p);
        }
        return;
    }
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

void FaceSchedule::dispatch(std::vector<Interface> const &interfaces, bool parallel,
    void const *context, Solve solve) const {
    // Share the actual flux/lift callback without changing the sequential
    // traversal or allocating a face schedule in serial mode.
    if (!parallel) {
        size_t mixed = 0;
        for (auto const &face : interfaces) {
            solve(context, face, mixed);
            mixed += face.half >= 0;
        }
        return;
    }
    for (auto const &wave : waves_) {
        forPatches(wave.size(), [&](size_t i) {
            auto const &work = wave[i];
            solve(context, interfaces[work.face], work.mixed);
        });
    }
}

}    // namespace amr
