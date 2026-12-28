// Private synchronized pilot. The fixed gas octree and the adaptive dust
// octree share one accepted clock. No transport may skip a due dust regrid.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_dust_step.hpp"

namespace dust {

struct Octree {
    int width, levels, block;

    void check() const {
        if (width < 2 || levels < 0 || levels > 14 || block < 2 || block % 2 ||
            width % block || !amr::fitsHierarchy<3>(width, levels, 32768))
            throw std::invalid_argument("Invalid coupled octree dimensions");
        amr::layout_detail::checkPatchSize(amr::Region<3>(block));
    }
};

struct DustParameters {
    Octree gas, dust;
    Grain grain;
    double threshold;
    int interval;

    // The pilot always uses periodic, stationary, synchronized RK DG gas
    // and pressureless FV dust with one Epstein grain size.
    auto signature() const {
        gas.check();
        dust.check();
        grain.coefficient(0);
        auto const &hydro = getOptions().hydro;
        if (!(threshold > 0 && std::isfinite(threshold) && interval > 0) ||
            hydro.weno() || hydro.eos != "ideal" || hydro.integrator != "rk")
            throw std::invalid_argument("Incompatible gas-dust physics or regrid policy");
        using Gas = amr::Hydro3D;
        return std::array{double(gas.width), double(gas.levels), double(gas.block),
            double(dust.width), double(dust.levels), double(dust.block),
            double(amr::refinementRatio()), double(Gas::order), double(Gas::State::kGamma),
            double(hydro.dualEnergy.pressureSwitch), double(hydro.dualEnergy.updateSwitch),
            grain.radius, grain.materialDensity, threshold, double(interval)};
    }
};

class AdaptiveRun {
    using Stamp = amr::distributed::MeshStamp;
    using Layout = remap_detail::Layout;
    using Gas = amr::Hydro3D;
    friend class DustCheckpoint;

    DustParameters const parameters_;
    decltype(parameters_.signature()) const signature_;
    Stamp gasStamp_, dustStamp_;
    Gas gas_;
    LeafMesh leaves_;
    CoupledStep step_;
    bool pending_;
    std::size_t changes_;

    static auto gasOwners(Layout const &layout, int levels, bool reversed) {
        auto const sites = amr::distributed::sites();
        auto owners = amr::distributed::partition(layout, levels, sites, true);
        if (reversed)
            for (auto &p : owners) p = sites - 1 - p;
        return owners;
    }

    AdaptiveRun(DustParameters parameters, Layout const &gas, Layout dust, bool reversed,
        Stamp g, Stamp d, double time, std::size_t steps, bool pending, std::size_t changes)
      : parameters_(parameters), signature_(parameters.signature()), gasStamp_(g), dustStamp_(d),
        gas_(parameters.gas.width, parameters.gas.levels, gas,
            gasOwners(gas, parameters.gas.levels, reversed), {}, {}, true),
        leaves_(parameters.dust.width, parameters.dust.levels, std::move(dust), reversed),
        step_(gas_, g, leaves_, d, parameters.grain, time, steps),
        pending_(pending), changes_(changes) {}

    // Never revive an old mesh token. The historical regrid count is
    // independent of these new, process-local plan revisions.
    static std::unique_ptr<AdaptiveRun> open(DustParameters parameters, Layout const &gas,
        Layout dust, bool reversed, double time, std::size_t steps, bool pending,
        std::size_t changes) {
        namespace d = amr::distributed;
        std::array<double, 4> ids{0., 0., double(reversed), double(getOptions().amr.partition)};
        Links::checked([&] {
            if (!d::rank()) {
                ids[0] = d::nextMeshToken();
                ids[1] = d::nextMeshToken();
            }
        });
        auto const all = d::maximum(ids);
        std::unique_ptr<AdaptiveRun> run;
        Links::checked([&] {
            if (ids[2] != all[2] || ids[3] != all[3])
                throw std::invalid_argument("Inconsistent gas-dust placement");
            run.reset(new AdaptiveRun(parameters, gas, std::move(dust), reversed,
                {std::uint32_t(all[0]), 0}, {std::uint32_t(all[1]), 0},
                time, steps, pending, changes));
        });
        return run;
    }

public:
    static constexpr std::size_t lastStep = std::numeric_limits<int>::max() - 1;

    // References inside step_ must remain stable. Only the owning pointer moves.
    AdaptiveRun(AdaptiveRun const &) = delete;
    AdaptiveRun &operator=(AdaptiveRun const &) = delete;

    // As in CoupledStep, supply identical parameters and layouts on every site.
    static auto start(DustParameters parameters, Layout const &gas, Layout dust) {
        return open(parameters, gas, std::move(dust), false, 0., 0, false, 0);
    }

    Gas &gas() { return gas_; }
    Gas const &gas() const { return gas_; }
    LeafMesh &leaves() { return leaves_; }
    LeafMesh const &leaves() const { return leaves_; }
    DustParameters const &parameters() const { return parameters_; }
    double time() const { return step_.time(); }
    std::size_t steps() const { return step_.steps(); }
    std::size_t changes() const { return changes_; }
    bool pending() const { return pending_; }
    Stamp gasStamp() const { return gasStamp_; }
    Stamp dustStamp() const { return dustStamp_; }

    StepReport advance(Links const &links, double finalTime) {
        Links::checked([&] {
            if (steps() >= lastStep) throw std::overflow_error("Gas-dust step count exhausted");
            if (pending_ || signature_ != parameters_.signature())
                throw std::logic_error("Pending dust regrid or changed gas-dust parameters");
        });
        auto result = step_.advance(links, gasStamp_, dustStamp_, finalTime);
        pending_ = steps() % parameters_.interval == 0;
        return result;
    }

    RegridReport regrid(Links const &links, auto const &check) {
        Links::checked([&] {
            if (!pending_ || signature_ != parameters_.signature())
                throw std::logic_error("No due regrid or changed gas-dust parameters");
        });
        auto result = step_.adapt(links, gasStamp_, dustStamp_, parameters_.threshold, check);
        changes_ += result.changed;
        pending_ = false;
        return result;
    }

    RegridReport regrid(Links const &links) {
        return regrid(links, [](LeafMesh const &, RegridReport const &) {});
    }
};

}    // namespace dust
