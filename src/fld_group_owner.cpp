// Reuse the same composite solve and stationary multigroup exchange as
// fld_amr_run. Synchronize acceptance across bands, matter and owners.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/all_reduce.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/modules/runtime_local.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_partition.hpp"
#include "amr_ratio.hpp"
#include "amr_regrid.hpp"
#include "constants.hpp"
#include "fld_group_owner.hpp"
#include "fld_owner_geometry.hpp"
#include "options.hpp"

namespace fld {
namespace {

namespace d = amr::distributed;
namespace c = hpx::collectives;
using Description = std::vector<std::uint16_t>;
using Interval = std::array<std::uint64_t, 4>;

// A mismatch reduces to the invalid, empty (or all zero) request.
struct Match {
    template <class T>
    T operator()(T a, T const &b) const {
        if (a == b) return a;
        return {};
    }

    void serialize(auto &, unsigned) {}
};

struct Agreement {
    c::communicator comm = c::create_communicator("/octoII/fld/group_owner/",
        c::num_sites_arg{d::sites()}, c::this_site_arg{d::rank()});
    std::size_t generation = 0;
};

Agreement &sequence() {
    static Agreement *active = nullptr;
    if (!active) {
        auto value = std::make_unique<Agreement>();
        auto *ptr = value.get();
        hpx::register_pre_shutdown_function([owner = std::move(value)]() mutable {
            active = nullptr;
            owner.reset();
        });
        active = ptr;
    }
    return *active;
}

bool agree(auto request) {
    if (d::sites() > 1) {
        auto &s = sequence();
        request = c::all_reduce(s.comm, std::move(request), Match{}, c::this_site_arg{d::rank()},
            c::generation_arg{++s.generation}).get();
    }
    return !request.empty() && request.front() != 0;
}

bool positive(double x) { return x > 0 && std::isfinite(x); }
bool energy(double x) { return x >= 0 && std::isfinite(x); }

// These controls are invariant across all layouts of the same run.
struct Grid {
    int levels, ratio, block, interval;
    bool octree, distributed, fineStep;
    double threshold, code2cm;
    bool operator==(Grid const &) const = default;
};

Grid grid() {
    auto const &a = getOptions().amr;
    return {a.levels, a.ratio, a.blockSize, a.regridInterval, a.layout == "octree",
        a.distributed, a.regridByFineStep, a.threshold, getUnits().code2cm()};
}

// Compare the exact mesh and physics once, before any halo requests. Use
// the existing 16-bit patch coordinates. Equal extinction alone would miss
// a difference in absorption, and thus a different material source.
Description describe(Layout const &layout, int width, double length, GroupMedium const &m,
    Options const &opts, GroupAccuracy accuracy) {
    auto const &a = getOptions().amr;
    if (width < 4 || !std::has_single_bit(unsigned(width)) || a.levels < 0 || a.levels > detail::maxDepth ||
        !amr::fitsHierarchy<3>(width, a.levels) || layout.empty() || a.subcycle ||
        opts.cuda || (opts.boundary != Boundary::periodic && opts.boundary != Boundary::reflecting) ||
        !positive(length) ||
        !positive(m.density) || !positive(m.molecularWeight) || !positive(m.gamma - 1.) ||
        !positive(m.lightRatio) || m.lightRatio < 1. || m.bands.size() < 2)
        throw std::invalid_argument("Invalid multigroup FLD setup");

    Description data;
    auto const put = [&](auto x) {
        auto const words = std::bit_cast<std::array<std::uint16_t, sizeof(x) / 2>>(x);
        data.insert(data.end(), words.begin(), words.end());
    };
    auto const cgs = getCodeConstants();
    data.reserve(64 + 12 * m.bands.size() + 7 * layout.size());
    data.push_back(width);
    // All owners must agree on the physical faces before planning any
    // transfers. The hierarchy depth occupies only the low bits.
    data.push_back(a.levels | ((opts.boundary == Boundary::reflecting) << 15));
    put(a.ratio);
    if (a.regridInterval < 0) throw std::invalid_argument("Invalid FLD regrid interval");
    put(a.regridInterval);
    if (a.levels) {
        if (a.blockSize < 2 || a.blockSize % 2 || width % a.blockSize ||
            (a.layout != "octree" && a.layout != "patch") || !positive(a.threshold))
            throw std::invalid_argument("Invalid multigroup FLD adaptation settings");
        put(a.threshold);
        put(a.blockSize);
        data.push_back((a.layout == "octree") + 2 * a.distributed + 4 * a.regridByFineStep);
    }
    put(opts.maxCycles);
    put(m.bands.size());
    for (auto v : {length, m.density, m.molecularWeight, m.gamma, m.lightRatio,
             opts.tolerance, opts.maxDiffusionLength, getUnits().code2cm(), cgs.c, cgs.aR, cgs.kB, cgs.amu}) put(v);
    if (accuracy.relative) {
        put(accuracy.relative);
        put(accuracy.contrast);
    }
    double lower = 0;
    for (auto const &g : m.bands) {
        if (!(g.upper > lower && energy(g.absorption) && energy(g.scattering) &&
                g.absorption <= std::numeric_limits<double>::max() - g.scattering))
            throw std::invalid_argument("Invalid FLD band");
        lower = g.upper;
        put(g.upper);
        put(g.absorption);
        put(g.scattering);
    }
    if (!std::isinf(lower)) throw std::invalid_argument("Missing last FLD band");
    for (auto const &[level, box] : layout) {
        data.push_back(level);
        for (int axis = 0; axis < 3; ++axis) {
            data.push_back(box.lowerBound(axis));
            data.push_back(box.upperBound(axis));
        }
    }
    return data;
}

// A = V + L, with cell volume V and nonnegative face conductances in
// the graph Laplacian L. At an extremum |error| <= max_i |r_i|/V_i.
// The discrete minimum principle bounds the solution below by min(input).
// The solver reports ||r||_(1/V) / ||input||_V, so multiply by
// sqrt(sum V / min V) * max(input)/min(input) for a relative estimate.
// See Barrett et al., Templates §4.2 and Droniou, arXiv:1407.1567.
// The estimate excludes roundoff in residual evaluation and output scaling.
struct AccuracyPlan {
    double factor = 0., tolerance;
    GroupAccuracy request;

    AccuracyPlan(Layout const &mesh, int width, Options opts, GroupAccuracy control)
      : tolerance(opts.tolerance), request(control) {
        if (!control.relative && control.contrast == 1.) return;
        if (!(positive(control.relative) && control.relative < 1 &&
                std::isfinite(control.contrast) && (control.contrast == 0. || control.contrast >= 1.) &&
                tolerance > 0 && tolerance < 1))
            throw std::invalid_argument("Invalid FLD pointwise controls");
        int finest = 0;
        for (auto const &patch : mesh) finest = std::max(finest, patch.level);
        double const n = double(width) * amr::refinementPower(finest);
        factor = n * std::sqrt(n);
        tolerance = std::min(tolerance, control.relative / factor / std::max(1., control.contrast));
        if (tolerance < std::numeric_limits<double>::epsilon())
            throw std::invalid_argument("FLD pointwise budget below working precision");
    }

    Options solver(Options opts) const {
        opts.tolerance = tolerance;
        return opts;
    }
};

}    // namespace

struct GroupOwner::Impl {
    using Exchange = radiation::MultigroupExchange<1>;

    Layout const layout;
    int const width;
    double const length;
    Options const options;
    Grid const config = grid();
    amr::RegridSchedule const schedule{getOptions().amr, 0};
    bool pending = false;
    std::size_t oldBytes = 0, oldPackets = 0;
    AccuracyPlan const accuracy;
    Composite rows;
    std::size_t const stride;
    double const density, mu, gamma, ratio, speed;
    std::size_t steps = 0, setupBytes = 0;
    double time = 0, maxDt = 0;
    // Initial construction agrees on the entire spectrum and layout.
    // Retain the generation to detect later mismatched slot selections.
    // Collectively published checkpoints and remaps instead have their
    // unique, agreed mesh token and use generation zero.
    std::size_t generation = 0;
    std::vector<double> extinction, values, trial;
    std::vector<detail::OwnerPatch> patches;
    std::optional<Exchange> exchange;
    std::vector<Exchange::Moments> moments;
    std::vector<radiation::FrequencyGroup> scattering;

    Impl(Layout mesh, int width, double length, GroupMedium const &m,
        Initial const *initial, Options opts, GroupAccuracy control, std::vector<double> data = {})
      : layout(std::move(mesh)), width(width), length(length), options(opts),
        accuracy(layout, width, opts, control), rows(layout, width, length, true, accuracy.solver(opts)),
        stride(m.bands.size() + 1),
        density(m.density), mu(m.molecularWeight), gamma(m.gamma),
        ratio(m.lightRatio), speed(getCodeConstants().c), values(std::move(data)) {
        extinction.reserve(m.bands.size());
        bool absorbs = false;
        for (auto const &g : m.bands) {
            extinction.push_back(g.extinction());
            absorbs |= g.absorption > 0;
        }
        if (absorbs) {
            exchange.emplace(m.bands, radiation::Redistribution::none);
            moments.resize(m.bands.size());
        } else scattering.assign(m.bands.begin(), m.bands.end());

        auto const owners = d::partition<3>(layout, getOptions().amr.levels, d::sites(), false);
        auto const me = d::rank();
        std::size_t cells = 0;
        int finest = 0;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            finest = std::max(finest, layout[p].level);
            if (owners[p] == me) cells += layout[p].box.volume();
        }
        // Match fld_amr_run on every site, including empty owners.
        double const dx = length / (width * amr::refinementPower(finest));
        maxDt = double(.5L * dx * ratio / speed);
        if (cells > values.max_size() / stride) throw std::length_error("Too many local FLD groups");
        if (initial) values.resize(cells * stride);
        else if (values.size() != cells * stride)
            throw std::invalid_argument("Wrong remapped multigroup row count");
        trial.resize(values.size());
        std::size_t start = 0;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (owners[p] != me) continue;
            auto const &[level, box] = layout[p];
            forEach(box, [&](auto const &x) {
                auto row = std::span(values).subspan(stride * (start + box.flatten(x)), stride);
                if (initial) (*initial)(level, x, row);
                if (!positive(row.back()) || !std::all_of(row.begin(), row.end() - 1, energy))
                    throw std::invalid_argument("Invalid multigroup FLD cell");
            });
            start += box.volume();
            patches.push_back({std::uint32_t(start), std::uint16_t(width * amr::refinementPower(level))});
        }
    }

    void couple(double dt) {
        radiation::MultigroupStep const step(density, mu, gamma, dt, ratio);
        for (std::size_t i = 0; i < trial.size(); i += stride) {
            for (std::size_t g = 0; g < moments.size(); ++g)
                moments[g] = {trial[i + g], 0., 0., 0.};
            auto &heat = trial[i + moments.size()];
            Exchange::Gas gas{0., 0., 0., heat};
            exchange->solve(moments, gas, step);
            if (!positive(gas[3])) throw std::runtime_error("Invalid FLD material energy");
            heat = gas[3];
            for (std::size_t g = 0; g < moments.size(); ++g) {
                if (!energy(moments[g][0])) throw std::runtime_error("Invalid FLD band energy");
                trial[i + g] = moments[g][0];
            }
        }
    }
};

GroupOwner::GroupOwner(Layout const &layout, int width, double length, GroupMedium medium,
    Initial const &initial, Options options, GroupAccuracy control) {
    Description description;
    std::exception_ptr failure;
    try {
        description = describe(layout, width, length, medium, options, control);
        state_ = std::make_unique<Impl>(layout, width, length, medium, &initial, options, control);
        if (d::sites() > 1) state_->setupBytes = description.size() * sizeof(description.front());
    } catch (...) {
        failure = std::current_exception();
        description.clear();
    }
    if (!agree(std::move(description))) {
        if (failure) std::rethrow_exception(failure);
        throw std::invalid_argument("Inconsistent multigroup FLD setup");
    }
    if (d::sites() > 1) state_->generation = sequence().generation;
}

GroupOwner::GroupOwner(std::unique_ptr<Impl> state) : state_(std::move(state)) {}
GroupOwner::GroupOwner(GroupOwner &&) noexcept = default;
GroupOwner::~GroupOwner() = default;

Layout const &GroupOwner::layout() const { return state_->layout; }
int GroupOwner::width() const { return state_->width; }
std::size_t GroupOwner::fields() const { return state_->stride; }

bool GroupOwner::currentGrid() const {
    auto const &a = getOptions().amr;
    return state_->config == grid() && !a.subcycle &&
        (a.layout == "patch" || a.layout == "octree");
}

bool GroupOwner::due() const { return state_->pending && currentGrid(); }

int GroupOwner::untilRegrid() const {
    if (!state_->config.levels) return std::numeric_limits<int>::max();
    return state_->pending ? 0 : state_->schedule.until(steps());
}

void GroupOwner::finishRegrid() { state_->pending = false; }

double GroupOwner::solverTolerance() const { return state_->accuracy.tolerance; }

GroupSetup GroupOwner::setup() const {
    auto const &s = *state_;
    GroupMedium const medium{s.exchange ? s.exchange->groups() :
        std::span<radiation::FrequencyGroup const>(s.scattering), s.density, s.mu, s.gamma, s.ratio};
    return {s.width, s.length, medium, s.options, s.accuracy.request};
}

// Local construction only. Both loading and regridding retain a fully
// operational old mesh until all owners vote to publish the new one.
std::unique_ptr<GroupOwner> GroupOwner::restored(GroupSetup const &s, Layout layout,
    std::vector<double> data, double time, std::size_t steps, bool pending) {
    auto candidate = std::make_unique<Impl>(std::move(layout), s.width, s.length, s.medium,
        nullptr, s.options, s.accuracy, std::move(data));
    candidate->steps = steps;
    candidate->time = time;
    candidate->pending = pending;
    return std::unique_ptr<GroupOwner>(new GroupOwner(std::move(candidate)));
}

std::unique_ptr<GroupOwner> GroupOwner::remap(Layout layout, std::vector<double> data,
    GroupInitial const &initial) const {
    auto const s = setup();
    std::unique_ptr<GroupOwner> candidate;
    if (initial) {
        // Local only. A failed sample joins the existing regrid commit vote.
        auto sampled = std::make_unique<Impl>(std::move(layout), s.width, s.length, s.medium,
            &initial, s.options, s.accuracy);
        candidate.reset(new GroupOwner(std::move(sampled)));
    } else candidate = restored(s, std::move(layout), std::move(data), time(), steps(), false);
    candidate->state_->setupBytes = setupBytes();
    candidate->state_->oldBytes = haloBytes();
    candidate->state_->oldPackets = haloPackets();
    return candidate;
}

std::size_t GroupOwner::steps() const { return state_->steps; }
double GroupOwner::time() const { return state_->time; }
std::size_t GroupOwner::cells() const { return state_->values.size() / state_->stride; }
std::span<double const> GroupOwner::values() const { return state_->values; }
std::size_t GroupOwner::setupBytes() const { return state_->setupBytes; }
std::size_t GroupOwner::haloBytes() const { return state_->oldBytes + state_->rows.bytes(); }
std::size_t GroupOwner::haloPackets() const { return state_->oldPackets + state_->rows.packets(); }

long double GroupOwner::localEnergy() const {
    auto const &s = *state_;
    long double total = 0;
    std::size_t i = 0;
    for (auto const &geometry : s.patches) {
        auto const end = s.stride * geometry.endCell;
        long double patch = 0;
        while (i < end) {
            long double radiation = 0;
            for (std::size_t g = 0; g < s.extinction.size(); ++g) radiation += s.values[i++];
            patch += s.values[i++] + s.ratio * radiation;
        }
        total += patch * geometry.volume(s.length);
    }
    return total;
}

GroupBatch GroupOwner::advance(double dt, int count, Review const &review) {
    auto &s = *state_;
    Interval request{};
    // The checkpoint format reserves SIZE_MAX. Even the last accepted
    // step must remain writable, including a direct fixed-step batch.
    if (currentGrid() && positive(dt) && count > 0 && count <= untilRegrid() &&
        std::size_t(count) < std::numeric_limits<std::size_t>::max() - s.steps)
        // Never mix boundary plans or optional scatter-only votes in
        // the same direct call. count uses at most 31 bits.
        request = {std::bit_cast<std::uint64_t>(dt),
            (std::uint64_t(s.options.boundary == Boundary::reflecting) << 33) |
                (std::uint64_t(s.accuracy.request.relative > 0) << 32) | (2u * unsigned(count) + bool(review)),
            s.steps, std::bit_cast<std::uint64_t>(s.time)};
    if (!agree(request)) throw std::invalid_argument("Invalid multigroup FLD interval");

    GroupBatch batch;
    double lastDt = 0;
    interval(dt, count, std::numeric_limits<double>::infinity(), review, batch, lastDt);
    return batch;
}

// Both entry points have already agreed on their bounds. Do not repeat
// the agreement or ship a field at an internal batch boundary.
void GroupOwner::interval(double maxDt, int limit, double end, GroupStepReview const &review,
    GroupBatch &batch, double &lastDt) {
    auto &s = *state_;
    auto const bytes = haloBytes(), packets = haloPackets();
    bool const check = s.accuracy.request.relative > 0;
    double const target = s.accuracy.request.contrast == 0. ?
        s.accuracy.request.relative / s.accuracy.factor : 0.;
    for (int i = 0; i < limit && s.time < end; ++i) {
        double const remaining = end - s.time;
        double const dt = std::min(remaining, maxDt);
        double const next = dt == remaining ? end : s.time + dt;
        double const travel = s.speed * dt / s.ratio;
        if (!(std::isfinite(next) && next > s.time)) throw std::runtime_error("FLD clock stalled");
        // Composite may finish one group before a later group fails.
        // Retain the old state even in the pure scattering case.
        Composite::StepRange range{std::numeric_limits<double>::infinity(), 0., target, 0.};
        if (check) {
            for (std::size_t j = 0; j < s.values.size(); j += s.stride) {
                for (std::size_t g = j; g < j + s.stride - 1; ++g) {
                    double const x = s.values[g];
                    range.high = std::max(range.high, x);
                    range.low = std::min(range.low, x);
                    s.trial[g] = x;
                }
                s.trial[j + s.stride - 1] = s.values[j + s.stride - 1];
            }
        } else std::copy(s.values.begin(), s.values.end(), s.trial.begin());
        auto const result = s.rows.advanceImpl(s.trial, s.extinction, travel, check ? &range : nullptr);
        if (s.exchange || review) {
            std::exception_ptr failure;
            bool accepted = true;
            try {
                if (s.exchange) s.couple(dt);
                if (review) accepted = review(s.steps + 1, next, s.trial);
            } catch (...) {
                failure = std::current_exception();
            }
            auto const vote = d::maximum({double(failure || !accepted), 0., 0., 0.});
            if (vote[0]) {
                if (failure) std::rethrow_exception(failure);
                throw std::runtime_error("Multigroup FLD step rejected");
            }
        }
        if (check) {
            if (!(range.low > 0.))
                throw std::runtime_error("FLD pointwise check requires positive input");
            long double const estimate = static_cast<long double>(result.relativeResidual) *
                s.accuracy.factor * range.high / range.low;
            if (!(estimate <= s.accuracy.request.relative))
                throw std::runtime_error("FLD pointwise budget exceeded");
            batch.pointwiseEstimate = std::max(batch.pointwiseEstimate, double(estimate));
            if (target > 0.) {
                batch.peakContrast = std::max(batch.peakContrast, range.high / range.low);
                batch.tightestTolerance = std::min(batch.tightestTolerance, range.tolerance);
            }
        }
        s.trial.swap(s.values);
        ++s.steps;
        s.pending = s.config.levels && s.schedule.due(s.steps);
        s.time = next;
        lastDt = dt;
        batch.updates += cells();
        if (s.exchange) batch.materialSolves += cells();
        batch.diffusion.cycles += result.cycles;
        batch.diffusion.relativeResidual = std::max(batch.diffusion.relativeResidual, result.relativeResidual);
    }
    batch.haloBytes += haloBytes() - bytes;
    batch.haloPackets += haloPackets() - packets;
}

namespace {

GroupToken nextGroupToken() {
    GroupToken next = 0;
    if (!d::rank()) {
        try {
            next = d::nextMeshToken();
        } catch (std::overflow_error const &) {
            // Publish exhaustion so no peer enters an unpaired regrid.
        }
    }
    next = GroupToken(d::maximum({double(next), 0., 0., 0.})[0]);
    if (!next) throw std::overflow_error("Multigroup FLD token exhausted");
    return next;
}

void accumulate(GroupAdapt &total, GroupAdapt const &part) {
    auto const add = [](GroupPulls &a, GroupPulls const &b) {
        a.bytes += b.bytes;
        a.packets += b.packets;
        a.donors += b.donors;
    };
    add(total.faces, part.faces);
    add(total.migration, part.migration);
    total.tileBytes += part.tileBytes;
    total.tileDeliveries += part.tileDeliveries;
    total.peakRows = std::max(total.peakRows, part.peakRows);
    total.peakDoubles = std::max(total.peakDoubles, part.peakDoubles);
    total.peakCapacity = std::max(total.peakCapacity, part.peakCapacity);
    total.changed |= part.changed;
}

}    // namespace

GroupProgress evolveGroups(GroupToken key, GroupGoal goal, GroupReview const &regrid,
    GroupStepReview const &step) {
    auto &slot = groupOwners();
    int const cap = getOptions().amr.batchCycles;
    // Reuse the owner communicator. Preserve full-width counters and
    // distinguish a pending regrid from a completed one at the same step.
    std::array<std::uint64_t, 7> request{};
    if (key && key == slot.key() && cap >= 0 && std::isfinite(goal.finalTime)) {
        auto const &s = slot.get(key);
        if (s.currentGrid() && s.time() <= goal.finalTime && s.steps() <= goal.stopStep) {
            auto const bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
            auto const flags = unsigned(goal.deferRegrid) + 2u * bool(regrid) + 4u * bool(step);
            request = {(std::uint64_t(key) << 32) | unsigned(cap), s.state_->generation,
                s.steps(), bits(s.time()), (std::uint64_t(s.untilRegrid()) << 3) | flags,
                goal.stopStep, bits(goal.finalTime)};
        }
    }
    if (!agree(request)) throw std::invalid_argument("Invalid or inconsistent multigroup FLD goal");

    auto const capacity = [](GroupOwner const &s) {
        return s.state_->values.capacity() + s.state_->trial.capacity();
    };
    GroupProgress result;
    result.peakFieldCapacity = capacity(slot.get(key));
    for (;;) {
        auto &owner = slot.get(key);
        int const remaining = owner.untilRegrid();
        bool const stop = owner.time() == goal.finalTime || owner.steps() == goal.stopStep;
        if (!remaining && !(stop && goal.deferRegrid)) {
            auto const previous = capacity(owner);
            auto const next = nextGroupToken();
            auto const transfer = adaptGroups(key, next, regrid);
            accumulate(result.transfers, transfer);
            ++result.regrids;
            if (transfer.changed) {
                key = next;
                ++result.changes;
                result.peakFieldCapacity = std::max(result.peakFieldCapacity,
                    previous + capacity(slot.get(key)));
            }
            continue;
        }
        if (stop) {
            result.key = key;
            result.time = owner.time();
            result.steps = owner.steps();
            result.remaining = remaining;
            return result;
        }

        auto const before = owner.steps();
        auto const room = std::numeric_limits<std::size_t>::max() - 1 - before;
        auto const limit = std::min<std::size_t>(cap ? std::min(cap, remaining) : remaining,
            std::min(room, goal.stopStep - before));
        auto const maxDt = owner.state_->maxDt;
        if (!limit || !(maxDt > 0.)) throw std::overflow_error("Multigroup FLD step exhausted");
        owner.interval(maxDt, int(limit), goal.finalTime, step, result.work, result.lastDt);
        ++result.batches;
        result.largestBatch = std::max(result.largestBatch, int(owner.steps() - before));
        result.clipped = result.lastDt < maxDt;
    }
}

}    // namespace fld
