#include <algorithm>
#include <cstddef>
#include <exception>
#include <functional>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_magnetic_launch.hpp"
#include "amr_mhd.hpp"
#include "amr_ownership.hpp"
#include "amr_workers.hpp"

namespace amr::distributed {

// One console driver, one in-flight batch per worker. Only immutable
// indices survive a stage. A new active set supersedes the previous slot.
MagneticPlan const &magneticPlan(MagneticJob &job) {
    static OwnerSlot<MagneticPlan> slot;
    if (!job.faces.empty()) {
        if (job.token <= slot.key())
            throw std::logic_error("Replayed MHD mortar plan");
        auto plan = std::make_unique<MagneticPlan>(job.shape, std::move(job.faces));
        if (slot.key())
            slot.close(slot.key());
        slot.open(job.token, std::move(plan));
    }
    auto const &plan = slot.get(job.token);
    if (plan.shape != job.shape)
        throw std::logic_error("MHD mortar plan does not match active patches");
    return plan;
}

std::vector<double> magneticWorker(MagneticJob job) {
    if (job.dimensions == 2 && job.order == 2) {
        return MHD<2, 2>::remoteTerms(std::move(job));
    }
    if (job.dimensions == 2 && job.order == 3) {
        return MHD<2, 3>::remoteTerms(std::move(job));
    }
    if (job.dimensions == 3 && job.order == 3) {
        return MHD<3, 3>::remoteTerms(std::move(job));
    }
    throw std::invalid_argument("Unsupported distributed MHD order or dimension");
}

}    // namespace amr::distributed

HPX_PLAIN_ACTION(amr::distributed::magneticWorker, magneticWorker_action);

namespace amr::distributed {

std::vector<std::vector<double>> magneticBatches(std::vector<MagneticJob> jobs,
    MagneticTraffic &traffic, std::function<void()> const &local) {
    auto const count = jobs.size();
    std::vector<std::vector<double>> replies(count);
    if (std::none_of(jobs.begin(), jobs.end(), [](auto const &job) { return !job.shape.empty(); })) {
        local();
        return replies;
    }
    std::vector<hpx::future<std::vector<double>>> pending(count);
    std::exception_ptr failure;
    try {
        auto const &sites = workerTargets();
        for (size_t i = 1; i < count; ++i) {
            if (!jobs[i].shape.empty()) {
                traffic.bytes += jobs[i].bytes();
                ++traffic.buffers;
                pending[i] = hpx::async<magneticWorker_action>(sites.at(i), std::move(jobs[i]));
            }
        }
        local();
    } catch (...) {
        failure = std::current_exception();
    }
    // Even if a local predictor fails, finish the outstanding work before
    // the integrator can roll back or begin another stage.
    for (size_t i = 1; i < count; ++i) {
        if (pending[i].valid()) {
            try {
                replies[i] = pending[i].get();
                traffic.bytes += replies[i].size() * sizeof(double);
                ++traffic.buffers;
            } catch (...) {
                failure = std::current_exception();
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
    return replies;
}

}    // namespace amr::distributed
