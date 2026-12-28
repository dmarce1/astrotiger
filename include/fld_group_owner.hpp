// Fixed composite layout. The public gray and grouped drivers are separate.
#pragma once

#include <cstddef>
#include <functional>
#include <memory>
#include <span>

#include "fld_amr.hpp"
#include "multigroup.hpp"

namespace fld {

struct GroupMedium {
    std::span<radiation::FrequencyGroup const> bands;
    double density, molecularWeight, gamma, lightRatio;
};

struct GroupBatch {
    Result diffusion;
    std::size_t updates = 0, materialSolves = 0;
    // Outbound logical halo payload only, excluding control reductions.
    std::size_t haloBytes = 0, haloPackets = 0;
};

// One instance per HPX locality. Construct and advance in the same order,
// including empty owners. The initializer fills G energies and one heat.
// No caller-owned span, layout or callback survives the call.
class GroupOwner {
    struct Impl;
    std::unique_ptr<Impl> state_;

public:
    using Initial = std::function<void(int, amr::PointD<3> const &, std::span<double>)>;
    using Review = std::function<bool(std::size_t, double, std::span<double const>)>;

    GroupOwner(Layout const &layout, int width, double length, GroupMedium medium,
        Initial const &initial, Options options = {});
    ~GroupOwner();

    // Stop at the last fully accepted step on failure. A review is local
    // only and runs after diffusion and material exchange on the trial state.
    GroupBatch advance(double dt, int count, Review const &review = {});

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
