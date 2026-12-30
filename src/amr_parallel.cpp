#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <vector>

#ifdef OCTOII_WITH_APEX
#include <hpx/functional.hpp>
#endif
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
#ifdef OCTOII_WITH_APEX
            tasks.push_back(hpx::async(hpx::launch::async,
                hpx::annotated_function(drain, "octoII.amr.patch_worker")));
#else
            tasks.push_back(hpx::async(hpx::launch::async, drain));
#endif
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

namespace {

// Claims within an independent wave can share one atomic increment.
// Keep irregular patch and pre-partitioned Poisson work individually claimable.
void runWave(size_t count, size_t workers, auto const &visit) {
    size_t const grain = std::min<size_t>(16, count / workers / 16);
    if (grain < 2) {
        forPatches(count, visit);
        return;
    }
    // Keep at least 16 claims per worker. The caller and HPX workers still
    // drain the same queue and join before the next wave.
    forPatches(1 + (count - 1) / grain, [&](size_t block) {
        size_t const begin = block * grain;
        size_t const end = begin + std::min(grain, count - begin);
        // No other worker can finish a claimed range if its callback throws.
        // Visit the rest before propagating the original exception for retry.
        std::exception_ptr failure;
        for (size_t i = begin; i < end; ++i) {
            try {
                visit(i);
            } catch (...) {
                if (!failure) {
                    failure = std::current_exception();
                }
            }
        }
        if (failure) {
            std::rethrow_exception(failure);
        }
    });
}

}    // namespace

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
    size_t const workers = patchWorkers();
    for (auto const &wave : waves_) {
        runWave(wave.size(), workers, [&](size_t i) {
            auto const &work = wave[i];
            solve(context, interfaces[work.face], work.mixed);
        });
    }
}

}    // namespace amr
