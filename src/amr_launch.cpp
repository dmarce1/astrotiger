#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iterator>
#include <memory>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_hydro.hpp"
#include "amr_launch.hpp"

namespace amr::distributed {

// Each destination gets the same level, owner, and bounds per patch, then
// only its own modal coefficients. Both sides iterate in layout order.
struct Job {
    int width, levels, dimensions, maxCycles;
    bool ader, subcycle;
    double time, end;
    std::vector<int> topology;
    std::vector<double> values;

    void serialize(auto &ar, unsigned) {
        ar & width & levels & dimensions & maxCycles & ader & subcycle & time & end & topology & values;
    }
};

struct Reply {
    Result result;
    std::vector<double> values;

    void serialize(auto &ar, unsigned) {
        ar & result.time & result.cycles & result.fineSteps & result.updates & result.bytes &
            result.packets & values;
    }
};

namespace {

template <typename Mesh>
std::vector<size_t> partition(Mesh const &mesh, size_t count, bool subcycle) {
    // Weighted Morton order, using the patch centre in finest-level half cells.
    // Width <= 32768, so even a 3D key fits in 48 bits.
    struct Item {
        std::uint64_t key, weight;
        size_t patch;
    };
    constexpr int D = Mesh::dimensions;
    std::vector<Item> order;
    order.reserve(mesh.size());
    std::uint64_t remaining = 0;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        std::uint64_t key = 0;
        for (int d = 0; d < D; ++d) {
            unsigned const x = (box.lowerBound(d) + box.upperBound(d)) << (mesh.maxLevel() - level);
            for (int b = 0; b < 16; ++b) {
                key |= std::uint64_t((x >> b) & 1u) << (D * b + d);
            }
        }
        auto const weight = std::uint64_t(box.volume()) << (subcycle ? level : 0);
        order.push_back({key, weight, p});
        remaining += weight;
    }
    std::sort(order.begin(), order.end(), [](Item const &a, Item const &b) {
        return a.key != b.key ? a.key < b.key : a.patch < b.patch;
    });
    std::vector<size_t> owners(order.size());
    size_t at = 0;
    size_t const used = std::min(count, order.size());
    for (size_t site = 0; site < used; ++site) {
        auto const target = remaining / (used - site);
        std::uint64_t load = 0;
        // Cut at the closer side of the boundary patch. Keep at least one
        // patch available for each remaining active site.
        do {
            owners[order[at].patch] = site;
            load += order[at++].weight;
        } while (at < order.size() - (used - site - 1) &&
            (site + 1 == used || (load < target && order[at].weight <= 2 * (target - load))));
        remaining -= load;
    }
    return owners;
}

void pack(std::vector<double> &out, auto const &fields, size_t cells) {
    for (auto const &field : fields) {
        for (auto const &mode : field) {
            if (mode.size() != cells) {
                throw std::runtime_error("Incorrect distributed AMR field size");
            }
            out.insert(out.end(), std::begin(mode), std::end(mode));
        }
    }
}

void unpack(std::span<double const> &in, auto &fields, size_t cells) {
    for (auto &field : fields) {
        for (auto &mode : field) {
            if (mode.size() != cells || cells > in.size()) {
                throw std::runtime_error("Incorrect distributed AMR field size");
            }
            std::copy_n(in.data(), cells, std::begin(mode));
            in = in.subspan(cells);
        }
    }
}

template <typename Mesh>
Result evolve(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping) {
    Result result{time};
    while (result.time < end && result.cycles < maxCycles) {
        double const dt = grid.advance(result.time, end, stepping);
        if (!(dt > 0 && std::isfinite(dt) && dt <= end - result.time)) {
            throw std::runtime_error("Invalid distributed AMR CFL step");
        }
        double const next = Mesh::Grid::stepEndTime(result.time, dt, end);
        if (next <= result.time) {
            throw std::runtime_error("Distributed AMR time step stalled");
        }
        result.time = next;
        ++result.cycles;
        result.fineSteps += grid.lastFineSteps();
        result.updates += grid.lastCellUpdates();
    }
    result.bytes = grid.payloadBytes();
    result.packets = grid.packets();
    return result;
}

template <typename Mesh>
Reply run(Job job) {
    constexpr int D = Mesh::dimensions;
    constexpr size_t stride = 2 + 2 * D;
    size_t const me = rank();
    size_t const count = sites();
    size_t const values = job.values.size();
    size_t owned = 0;
    std::unique_ptr<Mesh> grid;
    std::exception_ptr failure;
    try {
        if (job.dimensions != D || job.topology.empty() || job.topology.size() % stride) {
            throw std::runtime_error("Invalid distributed AMR topology");
        }
        typename Mesh::Layout layout;
        std::vector<size_t> owners;
        layout.reserve(job.topology.size() / stride);
        owners.reserve(job.topology.size() / stride);
        for (size_t i = 0; i < job.topology.size(); i += stride) {
            if (size_t(job.topology[i + 1]) >= count) {
                throw std::runtime_error("Invalid distributed AMR patch owner");
            }
            owners.push_back(job.topology[i + 1]);
            owned += owners.back() == me;
            PointD<D> lo, hi;
            for (int d = 0; d < D; ++d) {
                lo[d] = job.topology[i + 2 + 2 * d];
                hi[d] = job.topology[i + 3 + 2 * d];
            }
            layout.push_back({job.topology[i], Region<D>(lo, hi)});
        }
        std::vector<int>().swap(job.topology);
        grid = std::make_unique<Mesh>(job.width, job.levels, layout, std::move(owners));
        auto input = std::span<double const>(job.values);
        for (size_t p = 0; p < grid->size(); ++p) {
            if (grid->owns(p)) {
                unpack(input, grid->state(p), grid->region(p).box.volume());
            }
        }
        if (!input.empty()) {
            throw std::runtime_error("Unexpected distributed AMR payload size");
        }
        std::vector<double>().swap(job.values);
    } catch (...) {
        failure = std::current_exception();
    }
    // A malformed partition must not leave other ranks entering the CFL solve.
    if (maximum({failure ? 1.0 : 0.0, 0, 0, 0})[0]) {
        if (failure) {
            std::rethrow_exception(failure);
        }
        throw std::runtime_error("A peer failed to initialize distributed AMR");
    }
    auto const stepping = job.subcycle ? TimeStepping::subcycle : TimeStepping::synchronized;
    auto const result = evolve(*grid, job.time, job.end, job.maxCycles, stepping);
    // Detach completed arrays by moving their handles. Release RK/ADER scratch,
    // rollback states and halos before allocating the contiguous reply.
    std::vector<typename Mesh::Fields> completed;
    completed.reserve(owned);
    for (size_t p = 0; p < grid->size(); ++p) {
        if (grid->owns(p)) {
            completed.push_back(std::move(grid->state(p)));
        }
    }
    grid.reset();
    Reply reply{result, {}};
    reply.values.reserve(values);
    for (auto &fields : completed) {
        pack(reply.values, fields, fields[0][0].size());
        fields = typename Mesh::Fields{};
    }
    return reply;
}

}    // namespace

Reply runWorker(Job job) {
    if (job.dimensions == 2) {
        return job.ader ? run<AderHydro>(std::move(job)) : run<Hydro>(std::move(job));
    }
    return job.ader ? run<AderHydro3D>(std::move(job)) : run<Hydro3D>(std::move(job));
}

}    // namespace amr::distributed

HPX_PLAIN_ACTION(amr::distributed::runWorker, runAmrWorker_action);

namespace amr::distributed {

template <typename Mesh>
Result advance(Mesh &grid, double time, double end, int maxCycles, TimeStepping stepping) {
    if (rank() || grid.size() == 0 || maxCycles <= 0 || !std::isfinite(time) ||
        !std::isfinite(end) || end < time || grid.omega().rotating() || grid.scale().enabled()) {
        throw std::invalid_argument("Invalid distributed AMR launch or moving grid");
    }
    size_t const count = sites();
    if (count == 1 || time == end) {
        return evolve(grid, time, end, maxCycles, stepping);
    }
    std::vector<hpx::id_type> targets(count);
    for (auto const &id : hpx::find_all_localities()) {
        size_t const site = hpx::naming::get_locality_id_from_id(id);
        if (site >= count || targets[site] != hpx::invalid_id) {
            throw std::runtime_error("Unexpected HPX locality in distributed AMR");
        }
        targets[site] = id;
    }
    if (std::find(targets.begin(), targets.end(), hpx::invalid_id) != targets.end()) {
        throw std::runtime_error("Missing HPX locality in distributed AMR");
    }

    constexpr int D = Mesh::dimensions;
    size_t const coefficients = Mesh::State::fieldCount() * grid.state(0)[0].size();
    constexpr bool ader = std::is_same_v<typename Mesh::Grid::RungeKutta, Ader>;
    Job common{grid.baseWidth(), grid.maxLevel(), D, maxCycles, ader,
        stepping == TimeStepping::subcycle, time, end, {}, {}};
    auto const owners = partition(grid, count, common.subcycle);
    std::vector<size_t> sizes(count);
    common.topology.reserve(grid.size() * (2 + 2 * D));
    for (size_t p = 0; p < grid.size(); ++p) {
        auto const &[level, box] = grid.region(p);
        common.topology.push_back(level);
        common.topology.push_back(int(owners[p]));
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
    // Complete packing and validation before any remote worker can block on
    // its first collective. One action and one reply per peer per interval.
    size_t const topologySize = common.topology.size();
    std::vector<Job> jobs(count);
    std::fill(jobs.begin() + 1, jobs.end(), common);
    jobs.front() = std::move(common);
    for (size_t i = 0; i < count; ++i) {
        jobs[i].values.reserve(sizes[i]);
    }
    for (size_t p = 0; p < grid.size(); ++p) {
        pack(jobs[owners[p]].values, grid.state(p), grid.region(p).box.volume());
    }
    std::vector<Reply> replies(count);
    std::vector<hpx::future<Reply>> pending(count);
    for (size_t i = 1; i < count; ++i) {
        pending[i] = hpx::async<runAmrWorker_action>(targets[i], std::move(jobs[i]));
    }
    std::exception_ptr failure;
    for (size_t i = 0; i < count; ++i) {
        try {
            replies[i] = i == 0 ? run<Mesh>(std::move(jobs[0])) : pending[i].get();
        } catch (...) {
            if (!failure) {
                failure = std::current_exception();
            }
        }
    }
    if (failure) {
        std::rethrow_exception(failure);
    }

    Result result = replies[0].result;
    std::vector<std::span<double const>> incoming(count);
    for (size_t i = 0; i < count; ++i) {
        incoming[i] = std::span<double const>(replies[i].values);
        auto const &peer = replies[i].result;
        if (replies[i].values.size() != sizes[i] || peer.time != result.time ||
            peer.cycles != result.cycles || peer.fineSteps != result.fineSteps ||
            peer.updates != result.updates) {
            throw std::runtime_error("Inconsistent distributed AMR result");
        }
        if (i) {
            result.bytes += peer.bytes;
            result.packets += peer.packets;
            result.transferBytes += 2 * sizeof(double) * sizes[i] +
                (4 + topologySize) * sizeof(int) + 2 * sizeof(bool) + 2 * sizeof(double) +
                sizeof(double) + sizeof(int) + 4 * sizeof(size_t);
            result.transferPackets += 2;
        }
    }
    // Keep the original synchronized solution intact until every site has
    // returned successfully and agreed on time, work counts and field sizes.
    for (size_t p = 0; p < grid.size(); ++p) {
        unpack(incoming[owners[p]], grid.state(p), grid.region(p).box.volume());
    }
    return result;
}

template Result advance(Hydro &, double, double, int, TimeStepping);
template Result advance(AderHydro &, double, double, int, TimeStepping);
template Result advance(Hydro3D &, double, double, int, TimeStepping);
template Result advance(AderHydro3D &, double, double, int, TimeStepping);

}    // namespace amr::distributed
