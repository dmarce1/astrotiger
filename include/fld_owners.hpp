// Synchronized CPU gray diffusion on a composite layout. One
// instance per HPX owner, retained across multiple driver intervals.
#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <span>
#include <vector>

#include "amr_ownership.hpp"
#include "fld_amr.hpp"

namespace fld {

struct GrayMedium {
    double absorption, scattering;
    double density, molecularWeight, gamma, lightRatio;
};

struct GraySetup {
    int width;
    double length;
    GrayMedium medium;
    Options options;
};

struct GrayBatch {
    Result diffusion;
    std::size_t updates = 0, materialSolves = 0;
    std::size_t haloBytes = 0, haloPackets = 0;
};

// Outgoing logical request + reply payloads, excluding HPX envelopes,
// collective votes and layout construction. Count a request and reply as
// two packets. Each locality reports only the pulls it initiated.
struct GrayPulls {
    std::size_t bytes = 0, packets = 0, donors = 0;
};

struct GrayAdapt {
    GrayPulls faces, migration;
    // Logical nonempty tag deliveries, independent of the collective tree.
    std::size_t tileBytes = 0, tileDeliveries = 0, peakRows = 0;
    bool changed = false;
};

class GrayOwner {
    struct Impl;
    std::unique_ptr<Impl> impl_;
    explicit GrayOwner(std::unique_ptr<Impl> state);
    bool periodic() const;
    void finishRegrid();
    friend class GrayCheckpoint;
    static std::unique_ptr<GrayOwner> restored(GraySetup const &setup, Layout layout,
        std::vector<double> values, double time, std::size_t steps, bool pending);
    friend GrayAdapt adaptGray(amr::distributed::MeshToken, amr::distributed::MeshToken, bool);
    std::unique_ptr<GrayOwner> remap(Layout layout, std::vector<double> values) const;

public:
    // Called only for owned cells, with level coordinates. The two
    // entries are radiation energy density and material internal energy.
    using Initial = std::function<std::array<double, 2>(int, amr::PointD<3> const &)>;
    GrayOwner(Layout const &layout, int width, double length, GrayMedium medium,
        Initial const &initial, Options options = {});
    ~GrayOwner();

    // Invoke on all sites with identical coefficients and interval.
    // Commit one full diffusion + material step at a time. Rejection
    // leaves all sites at the previous common accepted time.
    GrayBatch advance(double dt, int steps);
    Layout const &layout() const;
    int width() const;
    GraySetup setup() const;
    // The synchronized driver limits each batch to this many accepted
    // steps. Zero means that the current step still needs a regrid vote.
    int untilRegrid() const;
    double time() const;
    std::size_t steps() const;
    std::size_t cells() const;
    long double localEnergy() const;
    // Owned patches in layout order, box.flatten order within each patch.
    std::span<double const> values() const;
};

// Periodic geometry, stationary medium, identical grid settings on all
// sites. One slot per locality. Call between accepted batches with
// a fresh candidate token, even for retries. Only a changed layout consumes
// the current key. A failed vote throws and leaves the old state accessible.
// This assumes working HPX collectives. The veto exercises application
// rejection, not asymmetric allocation failures or transport failures.
amr::distributed::OwnerSlot<GrayOwner> &grayOwners();
GrayAdapt adaptGray(amr::distributed::MeshToken key, amr::distributed::MeshToken next,
    bool accept = true);

}    // namespace fld
