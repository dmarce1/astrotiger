// Common HPX dispatch for owner-local AMR intervals. Keep HPX action headers
// out of the numerical kernels.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_partition.hpp"
#include "amr_profile.hpp"
#ifdef ASTROTIGER_REACTIVE_HYDRO
#include "options.hpp"
#endif

namespace amr::distributed {

inline std::vector<hpx::id_type> const &workerTargets() {
    // One console driver issues batches. Drop locality handles before HPX
    // shuts down, including in programs that initialize HPX more than once.
    static std::vector<hpx::id_type> targets;
    if (targets.empty()) {
        std::vector<hpx::id_type> ids(sites());
        for (auto const &id : hpx::find_all_localities()) {
            size_t const site = hpx::naming::get_locality_id_from_id(id);
            if (site >= ids.size() || ids[site] != hpx::invalid_id) {
                throw std::runtime_error("Unexpected HPX locality in distributed AMR");
            }
            ids[site] = id;
        }
        if (std::find(ids.begin(), ids.end(), hpx::invalid_id) != ids.end()) {
            throw std::runtime_error("Missing HPX locality in distributed AMR");
        }
        hpx::register_pre_shutdown_function([] { targets.clear(); });
        targets = std::move(ids);
    }
    return targets;
}

struct WorkerReply {
    Result result;
    std::vector<double> values;
    static constexpr size_t headerBytes = sizeof(double) + sizeof(int) + 6 * sizeof(size_t);

    void serialize(auto &ar, unsigned) {
        ar & result.time & result.cycles & result.fineSteps & result.updates & result.bytes &
            result.packets & result.gravityBytes & result.gravityPackets & values;
#ifdef ASTROTIGER_REACTIVE_HYDRO
        // Run options are already identical on every locality. Piggyback one
        // scalar per reacting owner interval without another reduction.
        if (getOptions().burn.hydro)
            ar & result.nuclearHeat;
#endif
        if (result.gravityPackets) {
            ar & result.poissonCells & result.poissonBytes & result.poissonPackets;
        }
    }
};

// Levels are at most 14 and coordinates run from 0 through 32768. Derive
// owners from the same Morton cut on every site instead of sending a map.
template <int D>
std::vector<PatchBox<D>> unpackLayout(std::vector<std::uint16_t> topology, int levels) {
    constexpr size_t stride = 1 + 2 * D;
    if (topology.empty() || topology.size() % stride || levels < 0 || levels > 14) {
        throw std::runtime_error("Invalid distributed AMR topology");
    }
    std::vector<PatchBox<D>> layout;
    layout.reserve(topology.size() / stride);
    for (size_t i = 0; i < topology.size(); i += stride) {
        if (topology[i] > levels) {
            throw std::runtime_error("Invalid distributed AMR patch level");
        }
        PointD<D> lo, hi;
        for (int d = 0; d < D; ++d) {
            lo[d] = topology[i + 1 + 2 * d];
            hi[d] = topology[i + 2 + 2 * d];
        }
        layout.push_back({topology[i], Region<D>(lo, hi)});
    }
    return layout;
}

template <typename Action, typename Job>
std::vector<WorkerReply> execute(std::vector<Job> jobs, auto const &local) {
    size_t const count = jobs.size();
    auto const &targets = workerTargets();
    if (targets.size() != count) {
        throw std::runtime_error("AMR launch needs one job per locality");
    }
    std::vector<WorkerReply> replies(count);
    std::vector<hpx::future<WorkerReply>> pending(count);
    for (size_t i = 1; i < count; ++i) {
        pending[i] = hpx::async<Action>(targets[i], std::move(jobs[i]));
    }
    std::exception_ptr failure;
    for (size_t i = 0; i < count; ++i) {
        try {
            replies[i] = i ? pending[i].get() : local(std::move(jobs[0]));
        } catch (...) {
            if (!failure) {
                failure = std::current_exception();
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }
    return replies;
}

// An optional variable-length payload follows the fixed per-patch fields.
// Its size on return can change when ownership changes during the batch.
template <typename Action, int D, typename Job, typename Tail = std::nullptr_t>
Result distribute(std::vector<PatchBox<D>> const &layout, int levels, bool subcycle,
    size_t coefficients, Job common, auto const &local, auto const &pack, auto const &unpack,
    Tail const &tail = nullptr) {
    constexpr bool hasTail = !std::is_same_v<Tail, std::nullptr_t>;
    auto const start = profile::now();
    size_t const count = sites();
    auto const owners = partition<D>(layout, levels, count, subcycle);
    std::vector<size_t> sizes(count);
    common.topology.reserve(layout.size() * (1 + 2 * D));
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const &[level, box] = layout[p];
        common.topology.push_back(level);
        for (int d = 0; d < D; ++d) {
            common.topology.push_back(box.lowerBound(d));
            common.topology.push_back(box.upperBound(d));
        }
        auto &n = sizes[owners[p]];
        if (size_t(box.volume()) > (common.values.max_size() - n) / coefficients) {
            throw std::overflow_error("Distributed AMR payload exceeds vector capacity");
        }
        n += coefficients * size_t(box.volume());
    }
    // Finish packing before any peer can block on its first collective.
    size_t const metadata = Job::headerBytes + WorkerReply::headerBytes +
        common.topology.size() * sizeof(std::uint16_t);
    size_t const replyCoefficients = [&]() -> size_t {
        if constexpr (requires { common.replyCoefficients(coefficients); }) {
            return common.replyCoefficients(coefficients);
        }
        return coefficients;
    }();
    std::vector<Job> jobs(count);
    std::fill(jobs.begin() + 1, jobs.end(), common);
    jobs[0] = std::move(common);
    size_t extraBytes = 0;
    if constexpr (hasTail) {
        extraBytes = tail.reserve(jobs, owners, sizes);
    } else {
        for (size_t i = 0; i < count; ++i) {
            jobs[i].values.reserve(sizes[i]);
        }
    }
    for (size_t p = 0; p < layout.size(); ++p) {
        pack(jobs[owners[p]].values, p);
    }
    if constexpr (hasTail) {
        tail.pack(jobs, owners);
    }
    auto const packed = profile::now();
    auto replies = execute<Action>(std::move(jobs), local);
    auto const joined = profile::now();
    if (replyCoefficients != coefficients) {
        for (size_t i = 0; i < count; ++i) {
            size_t const reply = sizes[i] / coefficients * replyCoefficients;
            if (i) {
                extraBytes += (sizes[i] - reply) * sizeof(double);
            }
            sizes[i] = reply;
        }
    }
    Result result = replies[0].result;
    std::vector<std::span<double const>> input(count);
    for (size_t i = 0; i < count; ++i) {
        auto const &peer = replies[i].result;
        size_t const n = replies[i].values.size();
        if ((hasTail ? n < sizes[i] : n != sizes[i]) || peer.time != result.time ||
            peer.cycles != result.cycles || peer.fineSteps != result.fineSteps ||
            peer.updates != result.updates) {
            throw std::runtime_error("Inconsistent distributed AMR result");
        }
        input[i] = std::span<double const>(replies[i].values);
        if (i) {
#ifdef ASTROTIGER_REACTIVE_HYDRO
            if (getOptions().burn.hydro) {
                result.nuclearHeat += peer.nuclearHeat;
                result.transferBytes += sizeof(double);
            }
#endif
            result.bytes += peer.bytes;
            result.packets += peer.packets;
            result.gravityBytes += peer.gravityBytes;
            result.gravityPackets += peer.gravityPackets;
            result.poissonCells += peer.poissonCells;
            result.remotePoissonCells += peer.poissonCells;
            result.poissonBytes += peer.poissonBytes;
            result.poissonPackets += peer.poissonPackets;
            if (peer.gravityPackets) {
                result.transferBytes += 3 * sizeof(size_t);
            }
            result.transferBytes += metadata + sizeof(double) * (sizes[i] + n);
            result.transferPackets += 2;
        }
    }
    result.transferBytes += extraBytes;
    if constexpr (hasTail) {
        tail.validate(input, owners, sizes, result);
    }
    // Commit once every owner agrees on time, work counts and field sizes.
    for (size_t p = 0; p < layout.size(); ++p) {
        unpack(input[owners[p]], p);
    }
    if constexpr (hasTail) {
        tail.commit(input);
    }
    if (profile::enabled) {
        std::fprintf(stderr, "amr_dispatch total=%.9f pack=%.9f execute=%.9f unpack=%.9f\n",
            profile::seconds(start), std::chrono::duration<double>(packed - start).count(),
            std::chrono::duration<double>(joined - packed).count(), profile::seconds(joined));
    }
    return result;
}

}    // namespace amr::distributed
