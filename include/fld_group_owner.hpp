// Synchronized multigroup composite layouts. The public gray and grouped drivers are separate.
#pragma once

#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <span>
#include <vector>

#include "amr_ownership.hpp"
#include "fld_amr.hpp"
#include "multigroup.hpp"

namespace fld {

struct GroupMedium {
    std::span<radiation::FrequencyGroup const> bands;
    double density, molecularWeight, gamma, lightRatio;
};

// Opt in to a relative error estimate per cell of the frozen diffusion
// solve, before material exchange. Requires strictly positive band inputs.
// A fixed contrast >= 1 predicts the input range. measured() uses the
// actual global band extrema at each step. Both verify the achieved residual.
// A relative target of zero preserves the original global L2 criterion.
struct GroupAccuracy {
    double relative = 0., contrast = 1.;

    // Zero distinguishes the measured policy in the existing checkpoint
    // settings. Never persist a previous step's range.
    static constexpr GroupAccuracy measured(double target) { return {target, 0.}; }
};

// As with GroupMedium, the bands span is borrowed. The owner always
// copies the physical data needed to evolve a restored mesh.
struct GroupSetup {
    int width;
    double length;
    GroupMedium medium;
    Options options;
    GroupAccuracy accuracy{};
};

struct GroupBatch {
    Result diffusion;
    double pointwiseEstimate = 0.;    // Worst accepted estimate, zero when disabled.
    std::size_t updates = 0, materialSolves = 0;
    // Outbound logical halo payload only, excluding control reductions.
    std::size_t haloBytes = 0, haloPackets = 0;
    // Extreme values across accepted steps in measured mode only.
    double peakContrast = 0., tightestTolerance = 1.;
};

// Logical sparse run requests + replies, excluding HPX envelopes,
// mesh token, field selector and reductions. Count pulls at the requester.
struct GroupPulls {
    std::size_t bytes = 0, packets = 0, donors = 0;
};

struct GroupAdapt {
    GroupPulls faces, migration;
    std::size_t tileBytes = 0, tileDeliveries = 0, peakRows = 0, peakDoubles = 0;
    // peakDoubles counts unique response values in one batch. peakCapacity
    // counts simultaneously reserved double slots in requester accumulation
    // and live reply buffers, excluding HPX and serving other requests.
    std::size_t peakCapacity = 0;
    bool changed = false;
};

using GroupInitial = std::function<void(int, amr::PointD<3> const &, std::span<double>)>;
class GroupOwner;
using GroupReview = std::function<bool(GroupOwner const &, GroupAdapt const &)>;
using GroupTagReview = std::function<bool(std::size_t)>;
using GroupToken = amr::distributed::MeshToken;

amr::distributed::OwnerSlot<GroupOwner> &groupOwners();
// Use a fresh next token even after a rejected or unchanged regrid.
// A review sees the complete local candidate before the collective vote.
// The optional tag review runs locally before the shared tile exchange.
// Only at step zero, an initializer can sample the new mesh analytically
// instead of transferring a field or waiting for the first scheduled tag.
GroupAdapt adaptGroups(GroupToken key, GroupToken next, GroupReview const &review = {},
    GroupTagReview const &ready = {}, GroupInitial const &initial = {});

struct GroupGoal {
    double finalTime;
    // Absolute accepted step. SIZE_MAX means no requested stop and is
    // reserved by checkpoints. Reaching this limit never shortens dt.
    std::size_t stopStep = std::numeric_limits<std::size_t>::max();
    bool deferRegrid = false;
};

struct GroupProgress {
    GroupToken key = 0;
    double time = 0, lastDt = 0;
    std::size_t steps = 0, batches = 0, regrids = 0, changes = 0;
    int remaining = 0, largestBatch = 0;
    bool clipped = false;
    // Simultaneous accepted and trial field capacities in doubles,
    // including both layouts during a change. Excludes solver internals,
    // geometry and the separately reported migration staging buffers.
    std::size_t peakFieldCapacity = 0;
    GroupBatch work;
    GroupAdapt transfers;
};

using GroupStepReview = std::function<bool(std::size_t, double, std::span<double const>)>;

// All owners enter together. The batch cap is amr.batchCycles (zero
// means no cap). Keep units and options fixed throughout an operation,
// including local reviews. On rejection the slot's key
// identifies the last accepted layout, even after earlier migrations.
GroupProgress evolveGroups(GroupToken key, GroupGoal goal, GroupReview const &regrid = {},
    GroupStepReview const &step = {});

// One instance per HPX locality. Construct and advance in the same order,
// including empty owners. The initializer fills G energies and one heat.
// Setup takes a copy of the mesh. Stop batches at untilRegrid() and
// collectively call adaptGroups on registered owners before continuing.
class GroupOwner {
    struct Impl;
    std::unique_ptr<Impl> state_;

    friend GroupAdapt adaptGroups(GroupToken, GroupToken, GroupReview const &, GroupTagReview const &,
        GroupInitial const &);
    friend class GroupCheckpoint;
    friend GroupProgress evolveGroups(GroupToken, GroupGoal, GroupReview const &, GroupStepReview const &);
    void interval(double maxDt, int limit, double end, GroupStepReview const &, GroupBatch &, double &lastDt);
    explicit GroupOwner(std::unique_ptr<Impl>);
    static std::unique_ptr<GroupOwner> restored(GroupSetup const &, Layout, std::vector<double>,
        double time, std::size_t steps, bool pending);
    bool currentGrid() const;
    std::unique_ptr<GroupOwner> remap(Layout, std::vector<double>, GroupInitial const &) const;
    bool due() const;
    void finishRegrid();

public:
    using Initial = GroupInitial;
    using Review = GroupStepReview;

    GroupOwner(Layout const &layout, int width, double length, GroupMedium medium,
        Initial const &initial, Options options = {}, GroupAccuracy accuracy = {});
    GroupOwner(GroupOwner &&) noexcept;
    ~GroupOwner();

    // Stop at the last fully accepted step on failure. A review is local
    // only and runs after diffusion and material exchange on the trial state.
    GroupBatch advance(double dt, int count, Review const &review = {});

    GroupSetup setup() const;
    // Layout ceiling. Measured mode can tighten it per diffusion step.
    double solverTolerance() const;
    Layout const &layout() const;
    int width() const;
    std::size_t fields() const;
    int untilRegrid() const;
    std::size_t steps() const;
    double time() const;
    std::size_t cells() const;
    std::span<double const> values() const;
    long double localEnergy() const;
    // Size of one participant's exact setup description before reduction.
    std::size_t setupBytes() const;
    // Lifetime counters include traffic from rejected steps.
    std::size_t haloBytes() const;
    std::size_t haloPackets() const;
};

}    // namespace fld
