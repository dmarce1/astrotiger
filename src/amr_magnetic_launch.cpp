#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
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
#include "amr_transfer.hpp"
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
        return MHD<2, 2>::remoteTerms(std::move(job), true);
    }
    if (job.dimensions == 2 && job.order == 3) {
        return MHD<2, 3>::remoteTerms(std::move(job), true);
    }
    if (job.dimensions == 3 && job.order == 3) {
        return MHD<3, 3>::remoteTerms(std::move(job), true);
    }
    throw std::invalid_argument("Unsupported distributed MHD order or dimension");
}

// Same summation order as MHD::synchronize. Reuse consumed input
// storage for the common edge coefficients. Empty means an owner veto.
std::vector<double> electricWorker(ElectricJob job) {
    auto &v = job.data;
    if (v.empty() || job.ratio != refinementRatio())
        throw std::invalid_argument("Invalid MHD electric batch");
    size_t out = 0;
    if (job.split.empty()) {
        if (v.size() % 4)
            throw std::invalid_argument("Incomplete MHD vertex");
        for (size_t i = 0; i < v.size(); i += 4) {
            double common = 0.;
            for (int q = 0; q < 4; ++q)
                common += 0.25 * v[i + q];
            if (!std::isfinite(common))
                return {};
            v[out++] = common;
        }
    } else {
        // 3D CT is instantiated only at order three.
        constexpr int n = 3;
        size_t at = 0;
        for (unsigned mask : job.split) {
            if (mask >= 15)
                throw std::invalid_argument("Invalid MHD edge quadrants");
            size_t const lines = 4 + size_t(job.ratio - 1) * std::popcount(mask);
            if (lines > (v.size() - at) / n)
                throw std::invalid_argument("Incomplete MHD edge");
            std::array<double, n> common{};
            for (int q = 0; q < 4; ++q) {
                bool const split = mask & (1u << q);
                for (int child = 0; child < (split ? job.ratio : 1); ++child) {
                    std::array<double, n> term;
                    std::copy_n(v.data() + at, n, term.begin());
                    at += n;
                    if (split)
                        term = restrictChild<1, n>(term, child);
                    for (int k = 0; k < n; ++k)
                        common[k] += 0.25 * term[k];
                }
            }
            for (double x : common) {
                if (!std::isfinite(x))
                    return {};
                v[out++] = x;
            }
        }
        if (at != v.size())
            throw std::invalid_argument("Unused MHD edge coefficients");
    }
    v.resize(out);
    return std::move(v);
}

}    // namespace amr::distributed

HPX_PLAIN_ACTION(amr::distributed::electricWorker, electricWorker_action);
HPX_PLAIN_ACTION(amr::distributed::magneticWorker, magneticWorker_action);

namespace amr::distributed {

template <typename Action, typename Job>
static std::vector<std::vector<double>> batches(std::vector<Job> jobs,
    MagneticTraffic &traffic, auto const &local, auto const &active) {
    auto const count = jobs.size();
    std::vector<std::vector<double>> replies(count);
    if (std::none_of(jobs.begin(), jobs.end(), active)) {
        local();
        return replies;
    }
    std::vector<hpx::future<std::vector<double>>> pending(count);
    std::exception_ptr failure;
    try {
        auto const &sites = workerTargets();
        for (size_t i = 1; i < count; ++i) {
            if (active(jobs[i])) {
                traffic.bytes += jobs[i].bytes();
                ++traffic.buffers;
                pending[i] = hpx::async<Action>(sites.at(i), std::move(jobs[i]));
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

std::vector<std::vector<double>> magneticBatches(std::vector<MagneticJob> jobs,
    MagneticTraffic &traffic, std::function<void()> const &local) {
    return batches<magneticWorker_action>(std::move(jobs), traffic, local,
        [](auto const &job) { return !job.shape.empty(); });
}

std::vector<std::vector<double>> electricBatches(
    std::vector<ElectricJob> jobs, MagneticTraffic &traffic) {
    size_t const bytes = traffic.bytes, buffers = traffic.buffers;
    auto result = batches<electricWorker_action>(std::move(jobs), traffic, [] {},
        [](auto const &job) { return !job.data.empty(); });
    traffic.edgeBytes += traffic.bytes - bytes;
    traffic.edgeBuffers += traffic.buffers - buffers;
    return result;
}

}    // namespace amr::distributed
