// Synchronized multigroup composite layouts. The public gray and grouped drivers are separate.
#pragma once

#include <cstddef>
#include <functional>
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

// As with GroupMedium, the bands span is borrowed. The owner always
// copies the physical data needed to evolve a restored mesh.
struct GroupSetup {
    int width;
    double length;
    GroupMedium medium;
    Options options;
};

struct GroupBatch {
    Result diffusion;
    std::size_t updates = 0, materialSolves = 0;
    // Outbound logical halo payload only, excluding control reductions.
    std::size_t haloBytes = 0, haloPackets = 0;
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

class GroupOwner;
using GroupReview = std::function<bool(GroupOwner const &, GroupAdapt const &)>;
using GroupTagReview = std::function<bool(std::size_t)>;
using GroupToken = amr::distributed::MeshToken;

amr::distributed::OwnerSlot<GroupOwner> &groupOwners();
// Use a fresh next token even after a rejected or unchanged regrid.
// A review sees the complete local candidate before the collective vote.
// The optional tag review runs locally before the shared tile exchange.
GroupAdapt adaptGroups(GroupToken key, GroupToken next, GroupReview const &review = {},
    GroupTagReview const &ready = {});

// One instance per HPX locality. Construct and advance in the same order,
// including empty owners. The initializer fills G energies and one heat.
// Setup takes a copy of the mesh. Stop batches at untilRegrid() and
// collectively call adaptGroups on registered owners before continuing.
class GroupOwner {
    struct Impl;
    std::unique_ptr<Impl> state_;

    friend GroupAdapt adaptGroups(GroupToken, GroupToken, GroupReview const &, GroupTagReview const &);
    friend class GroupCheckpoint;
    explicit GroupOwner(std::unique_ptr<Impl>);
    static std::unique_ptr<GroupOwner> restored(GroupSetup const &, Layout, std::vector<double>,
        double time, std::size_t steps, bool pending);
    bool currentGrid() const;
    std::unique_ptr<GroupOwner> remap(Layout, std::vector<double>) const;
    bool due() const;
    void finishRegrid();

public:
    using Initial = std::function<void(int, amr::PointD<3> const &, std::span<double>)>;
    using Review = std::function<bool(std::size_t, double, std::span<double const>)>;

    GroupOwner(Layout const &layout, int width, double length, GroupMedium medium,
        Initial const &initial, Options options = {});
    ~GroupOwner();

    // Stop at the last fully accepted step on failure. A review is local
    // only and runs after diffusion and material exchange on the trial state.
    GroupBatch advance(double dt, int count, Review const &review = {});

    GroupSetup setup() const;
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
