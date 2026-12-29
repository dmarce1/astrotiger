// A locality owns only its assigned Q3 patches until the next driver event.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <exception>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_workers.hpp"
#include "nodal_amr_comm.hpp"
#include "nodal_amr_step.hpp"
#include "nodal_amr_transfer.hpp"
#include "nodal_amr_workers.hpp"
#include "options.hpp"

namespace nodal::adaptive::workers {

namespace dist = amr::distributed;

constexpr std::size_t coefficients = order * order * Gas::kFields;
static_assert(std::is_trivially_copyable_v<Cell> && std::is_standard_layout_v<Cell>);
static_assert(sizeof(Cell) == coefficients * sizeof(double));

struct Job {
    int width, cycle, limit;
    double time, end;
    std::uint8_t flags;    // low bit selects ADER, remaining bits select the subcell scheme
    bool ader() const { return flags & 1; }
    Subcells policy() const { return Subcells(flags >> 1); }
    std::vector<std::uint16_t> topology;
    std::vector<double> values;
    static constexpr std::size_t headerBytes = 3 * sizeof(int) + 2 * sizeof(double) + sizeof(flags);

    void serialize(auto &ar, unsigned) {
        ar & width & cycle & limit & time & end & flags & topology & values;
    }
};

std::size_t product(std::size_t a, std::size_t b) {
    if (b && a > std::numeric_limits<std::size_t>::max() / b)
        throw std::overflow_error("Nodal AMR interval count overflow");
    return a * b;
}

struct Solver {
    Transfer transfer{getOptions().amr.levels > 0};
    Stepper stepper;
    Communication communication;

    Interval run(Mesh &mesh, Job const &job) {
        stepper.setSubcells(job.policy());
        auto const subcycle = getOptions().amr.subcycle;
        Interval interval;
        auto &result = interval.result;
        result.time = job.time;
        while (result.time < job.end && result.cycles < job.limit) {
            double const remaining = job.end - result.time;
            double clip = remaining;
            // Match the uniform driver's SSPRK startup only on physical cycle zero.
            double cfl = !job.ader() && !job.cycle && !result.cycles ? 0.5 / 7 : 1. / 7;
            double dt;
            for (int attempt = 0;; ++attempt) {
                try {
                    dt = stepper.step(mesh, transfer, job.width, job.ader(), clip, cfl, subcycle, communication);
                    break;
                } catch (std::domain_error const &) {
                    // All participants have already voted to reject this coarse step.
                    if (attempt == 12) throw;
                    ++interval.retries;
                    cfl *= 0.5;
                    clip *= 0.5;
                }
            }
            double const next = dt == remaining ? job.end : result.time + dt;
            if (!(dt > 0 && dt <= clip && next > result.time && next <= job.end))
                throw std::runtime_error("Invalid nodal AMR time step");
            result.time = next;
            ++result.cycles;
        }
        result.fineSteps = product(mesh.fineSteps(subcycle), result.cycles);
        result.updates = product(mesh.updates(subcycle), result.cycles);
        result.bytes = communication.bytes;
        result.packets = communication.packets;
        interval.stats = stepper.statistics();
        return interval;
    }
};

void pack(std::vector<double> &out, std::span<Cell const> cells) {
    if (cells.empty()) return;
    auto const start = out.size();
    out.resize(start + cells.size() * coefficients);
    std::memcpy(out.data() + start, cells.data(), cells.size_bytes());
}

void unpack(std::span<double const> &input, std::span<Cell> cells) {
    if (cells.empty()) return;
    std::memcpy(static_cast<void *>(cells.data()), input.data(), cells.size_bytes());
    input = input.subspan(cells.size() * coefficients);
}

// Keep integer counters exact. Return diagnostics alongside the field reply,
// without a separate collective. The cubic policy never uses the extra bound
// counters, so send that extension only if it carries information.
double word(std::size_t value) {
    return std::bit_cast<double>(std::uint64_t(value));
}

std::size_t counter(double value) {
    auto const n = std::bit_cast<std::uint64_t>(value);
    if constexpr (sizeof(std::size_t) < sizeof(n))
        if (n > std::numeric_limits<std::size_t>::max())
            throw std::runtime_error("Nodal AMR counter exceeds local capacity");
    return std::size_t(n);
}

constexpr std::size_t fixedWords = 10, boundWords = 4;

dist::WorkerReply worker(Job job) {
    auto const &a = getOptions().amr;
    std::optional<Mesh> mesh;
    std::optional<Solver> solver;
    std::exception_ptr failure;
    try {
        auto layout = dist::unpackLayout<2>(std::move(job.topology), a.levels);
        auto owners = dist::partition<2>(layout, a.levels, dist::sites(), a.subcycle);
        mesh.emplace(job.width, std::move(layout), std::move(owners), dist::rank());
        if (job.values.size() != mesh->state.size() * coefficients)
            throw std::runtime_error("Incorrect nodal AMR owner payload");
        std::span<double const> input(job.values);
        unpack(input, mesh->state);
        std::vector<double>().swap(job.values);
        solver.emplace();
    } catch (...) {
        failure = std::current_exception();
    }
    // Include empty owners. Never suspend in a catch block, or leave peers
    // entering the first CFL reduction if construction failed on another site.
    if (dist::maximum({0., 0., 0., double(bool(failure))})[3]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Another nodal AMR locality failed to initialize");
    }

    auto const interval = solver->run(*mesh, job);
    solver.reset();
    dist::WorkerReply reply{interval.result, {}};
    auto &out = reply.values;
    auto const &s = interval.stats;
    bool const extra = s.boundCuts || s.boundRepairs || s.boundFailures || s.maxBoundShortfall != 0;
    out.reserve(mesh->state.size() * coefficients + fixedWords + (extra ? boundWords : 0));
    pack(out, mesh->state);
    out.insert(out.end(), {word(interval.retries), word(s.interfaces), word(s.limited), word(s.rescales),
        word(s.predictorFallbacks), s.fvWeight, s.minPredictorPressure, s.minDensity, s.minPressure, s.minTau});
    if (extra)
        out.insert(out.end(), {word(s.boundCuts), word(s.boundRepairs), word(s.boundFailures),
            s.maxBoundShortfall});
    return reply;
}

// distribute checks peer times, cycles and global work counts. Validate and
// strip every diagnostic suffix before it commits any of the console patches.
struct Diagnostics {
    Interval &interval;
    Mesh const &mesh;
    Job const &request;

    std::size_t reserve(std::span<Job> jobs, std::span<std::size_t const> owners,
        std::span<std::size_t const> sizes) const {
        for (auto const &f : mesh.plan.interfaces) {
            if (f.half < 0 || owners[f.left.patch] == owners[f.right.patch]) continue;
            int const level = std::max(mesh.layout[f.left.patch].level, mesh.layout[f.right.patch].level);
            interval.remoteMixed += mesh.steps(level, getOptions().amr.subcycle);
        }
        for (std::size_t i = 0; i < jobs.size(); ++i)
            jobs[i].values.reserve(sizes[i]);
        return 0;
    }

    void pack(auto const &, auto const &) const {}
    void commit(auto const &) const {}

    void validate(std::span<std::span<double const>> buffers, std::span<std::size_t const>,
        std::span<std::size_t const> sizes, dist::Result const &result) const {
        bool const subcycle = getOptions().amr.subcycle;
        if (!(result.time > request.time && result.time <= request.end && result.cycles > 0 &&
                result.cycles <= request.limit && (result.time == request.end || result.cycles == request.limit)) ||
            result.fineSteps != product(mesh.fineSteps(subcycle), result.cycles) ||
            result.updates != product(mesh.updates(subcycle), result.cycles))
            throw std::runtime_error("Incorrect nodal AMR interval endpoint or work count");
        constexpr int faces = 2 * order * (order - 1);
        auto const expected = product(result.updates, faces * (request.ader() ? 1 : 10));
        for (std::size_t rank = 0; rank < buffers.size(); ++rank) {
            auto const tail = buffers[rank].subspan(sizes[rank]);
            if (tail.size() != fixedWords && tail.size() != fixedWords + boundWords)
                throw std::runtime_error("Incorrect nodal AMR statistics size");
            buffers[rank] = buffers[rank].first(sizes[rank]);
            auto const retries = counter(tail[0]);
            if (retries > 12 * std::size_t(result.cycles) || (rank && retries != interval.retries))
                throw std::runtime_error("Inconsistent nodal AMR retries");
            interval.retries = retries;
            Statistics s;
            s.interfaces = counter(tail[1]);
            s.limited = counter(tail[2]);
            s.rescales = counter(tail[3]);
            s.predictorFallbacks = counter(tail[4]);
            s.fvWeight = tail[5];
            s.minPredictorPressure = tail[6];
            s.minDensity = tail[7];
            s.minPressure = tail[8];
            s.minTau = tail[9];
            if (tail.size() > fixedWords) {
                s.boundCuts = counter(tail[10]);
                s.boundRepairs = counter(tail[11]);
                s.boundFailures = counter(tail[12]);
                s.maxBoundShortfall = tail[13];
            }
            if (s.interfaces > expected - interval.stats.interfaces || s.limited > s.interfaces ||
                bool(s.interfaces) != bool(sizes[rank]) || !(s.fvWeight >= 0 && s.fvWeight <= double(s.interfaces)) ||
                !std::isfinite(s.maxBoundShortfall) || s.maxBoundShortfall < 0)
                throw std::runtime_error("Invalid nodal AMR statistics");
            for (auto value : {s.minPredictorPressure, s.minDensity, s.minPressure, s.minTau})
                if (!(value > 0 && (std::isfinite(value) || !s.interfaces)))
                    throw std::runtime_error("Invalid nodal AMR minimum");
            interval.stats.accept(s);
        }
        if (interval.stats.interfaces != expected)
            throw std::runtime_error("Wrong number of nodal AMR corrections");
    }
};

}    // namespace nodal::adaptive::workers

HPX_PLAIN_ACTION(nodal::adaptive::workers::worker, nodalAmrWorker_action);

namespace nodal::adaptive {

Interval advanceOwners(Mesh &mesh, int width, bool ader, int cycle, double time, double end, int maxCycles,
    Subcells policy) {
    namespace dist = amr::distributed;
    if (dist::rank() || width <= 0 || cycle < 0 || mesh.layout.empty() || maxCycles <= 0 ||
        !(time >= 0 && time <= end && std::isfinite(end)))
        throw std::invalid_argument("Invalid nodal AMR interval");
    if (time == end) return Interval{dist::Result{time}, {}};
    maxCycles = std::min(maxCycles, std::numeric_limits<int>::max() - cycle);
    if (!maxCycles) throw std::overflow_error("Nodal AMR cycle limit reached");
    auto const flags = std::uint8_t((unsigned(policy) << 1) | unsigned(ader));
    workers::Job const job{width, cycle, maxCycles, time, end, flags, {}, {}};
    if (dist::sites() == 1) return workers::Solver{}.run(mesh, job);

    auto const &a = getOptions().amr;
    Interval interval;
    auto const patch = [&](std::size_t p) {
        return std::span(mesh.state).subspan(mesh.offset[p], mesh.offset[p + 1] - mesh.offset[p]);
    };
    interval.result = dist::distribute<nodalAmrWorker_action, 2>(mesh.layout, a.levels, a.subcycle,
        workers::coefficients, job, workers::worker,
        [&](auto &out, std::size_t p) { workers::pack(out, patch(p)); },
        [&](auto &in, std::size_t p) { workers::unpack(in, patch(p)); },
        workers::Diagnostics{interval, mesh, job});
    return interval;
}

}    // namespace nodal::adaptive
