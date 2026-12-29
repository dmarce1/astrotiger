// Private synchronized pilot. Independently tagged gas and dust
// octrees share one accepted clock. No transport may skip a due regrid.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_dust_gas.hpp"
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
    double gasThreshold = 0;
    int gasInterval = 0;    // Zero retains the fixed gas layout of v1.

    // Keep the original aggregate initializer and a nonempty first bin.
    std::vector<Grain> additionalGrains{};

    std::size_t bins() const { return 1 + additionalGrains.size(); }

    std::vector<Grain> grains() const {
        std::vector<Grain> result;
        result.reserve(bins());
        result.push_back(grain);
        result.insert(result.end(), additionalGrains.begin(), additionalGrains.end());
        return result;
    }

    bool gasDue(std::size_t n) const { return gasInterval && n % gasInterval == 0; }
    bool dustDue(std::size_t n) const { return n % interval == 0; }

    // The pilot always uses periodic, stationary, synchronized RK DG gas
    // and pressureless FV dust. Retain the legacy single-bin prefix.
    auto fixedSignature() const {
        gas.check();
        dust.check();
        grain.coefficient(0);
        auto const &hydro = getOptions().hydro;
        if (gasInterval < 0 || !std::isfinite(gasThreshold) ||
            (gasInterval ? gasThreshold <= 0 : gasThreshold != 0))
            throw std::invalid_argument("Invalid gas adaptation schedule");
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

    std::vector<double> signature() const {
        auto const fixed = fixedSignature();
        std::vector<double> values;
        values.reserve(fixed.size() + 2 * additionalGrains.size());
        values.insert(values.end(), fixed.begin(), fixed.end());
        for (auto const &bin : additionalGrains) {
            bin.coefficient(0);
            values.push_back(bin.radius);
            values.push_back(bin.materialDensity);
        }
        return values;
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
    std::unique_ptr<Gas> gas_;
    std::unique_ptr<LeafMesh> leaves_;
    std::unique_ptr<CoupledStep> step_;
    bool pending_;
    std::size_t changes_, gasChanges_;

    // The bin table belongs to this run and is immutable. Only the
    // fixed prefix depends on mutable global options during stepping.
    bool compatible() const {
        auto const fixed = parameters_.fixedSignature();
        return std::equal(fixed.begin(), fixed.end(), signature_.begin());
    }

    static auto gasOwners(Layout const &layout, int levels, bool reversed) {
        auto const sites = amr::distributed::sites();
        auto owners = amr::distributed::partition(layout, levels, sites, true);
        if (reversed)
            for (auto &p : owners) p = sites - 1 - p;
        return owners;
    }

    static auto makeGas(Octree grid, Layout const &layout, bool reversed) {
        return std::make_unique<Gas>(grid.width, grid.levels, layout,
            gasOwners(layout, grid.levels, reversed), Options::Grid::Omega{},
            cosmology::ScaleFactor{}, true);
    }

    AdaptiveRun(DustParameters const &parameters, Layout const &gas, Layout dust, bool reversed,
        Stamp g, Stamp d, double time, std::size_t steps, bool pending, std::size_t changes,
        std::size_t gasChanges)
      : parameters_(parameters), signature_(parameters.signature()), gasStamp_(g), dustStamp_(d),
        gas_(makeGas(parameters.gas, gas, reversed)),
        leaves_(std::make_unique<LeafMesh>(parameters.dust.width, parameters.dust.levels,
            std::move(dust), reversed, parameters.bins())),
        step_(std::make_unique<CoupledStep>(*gas_, g, *leaves_, d, parameters.grains(), time, steps)),
        pending_(pending), changes_(changes), gasChanges_(gasChanges) {
        // The run header already established the same grain multiset.
        step_->source_.verified_ = true;
    }

    // Never revive an old mesh token. The historical regrid count is
    // independent of these new, process-local plan revisions.
    static std::unique_ptr<AdaptiveRun> open(DustParameters const &parameters, Layout const &gas,
        Layout dust, bool reversed, double time, std::size_t steps, bool pending,
        std::size_t changes, std::size_t gasChanges) {
        namespace d = amr::distributed;
        std::array<double, 4> ids{0., 0., double(reversed), double(getOptions().amr.partition)};
        // A restart already checked each local table against the file.
        // On a fresh run reuse the mesh-token vote and send the sorted
        // physical pairs once, before building packet lengths.
        bool const agree = steps || agreeGrains(parameters.grains());
        Links::checked([&] {
            if (!agree) throw std::invalid_argument("Inconsistent dust grain sizes");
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
                time, steps, pending, changes, gasChanges));
        });
        return run;
    }

public:
    static constexpr std::size_t lastStep = std::numeric_limits<int>::max() - 1;

    // References inside step_ must remain stable. Only the owning pointer moves.
    AdaptiveRun(AdaptiveRun const &) = delete;
    AdaptiveRun &operator=(AdaptiveRun const &) = delete;

    // All sites use the same physics and layouts. The grain table and
    // corresponding per-cell slots may be permuted together on each site.
    static auto start(DustParameters const &parameters, Layout const &gas, Layout dust) {
        return open(parameters, gas, std::move(dust), false, 0., 0, false, 0, 0);
    }

    Gas &gas() { return *gas_; }
    Gas const &gas() const { return *gas_; }
    LeafMesh &leaves() { return *leaves_; }
    LeafMesh const &leaves() const { return *leaves_; }
    DustParameters const &parameters() const { return parameters_; }
    double time() const { return step_->time(); }
    std::size_t steps() const { return step_->steps(); }
    std::size_t changes() const { return changes_; }
    std::size_t gasChanges() const { return gasChanges_; }
    bool pending() const { return pending_; }
    Stamp gasStamp() const { return gasStamp_; }
    Stamp dustStamp() const { return dustStamp_; }

    // As in CoupledStep, the local observer sees transported states before
    // publishing drag. It must not mutate the fields or enter a collective.
    // Sampling belongs to this interval. A driver selecting gasVolume
    // must supply it again after restart, as for a fresh step.
    StepReport advance(Links const &links, double finalTime, auto const &check,
        DragSampling sampling = DragSampling::leaf) {
        Links::checked([&] {
            if (steps() >= lastStep) throw std::overflow_error("Gas-dust step count exhausted");
            if (pending_ || !compatible())
                throw std::logic_error("Pending dust regrid or changed gas-dust parameters");
        });
        auto result = step_->advance(links, gasStamp_, dustStamp_, finalTime, check, sampling);
        pending_ = parameters_.gasDue(steps()) || parameters_.dustDue(steps());
        return result;
    }

    StepReport advance(Links const &links, double finalTime) {
        return advance(links, finalTime, [](StepReport const &) {});
    }

    // Leave the accepted meshes and old plans live throughout projection.
    // The final owner callback sees both candidates and may veto locally.
    JointRegrid regrid(Links const &links, auto const &check) {
        auto const &cfg = parameters_;
        bool const gasDue = cfg.gasDue(steps()), dustDue = cfg.dustDue(steps());
        auto const phase = amr::distributed::maximum({time(), double(steps()),
            double(gasDue) + 2 * double(dustDue), cfg.gasThreshold});
        Links::checked([&] {
            if (!pending_ || !compatible() || time() != phase[0] ||
                steps() != phase[1] || double(gasDue) + 2 * double(dustDue) != phase[2] ||
                cfg.gasThreshold != phase[3])
                throw std::logic_error("Missing or inconsistent gas-dust regrid phase");
        });
        JointRegrid report;
        Stamp g = gasStamp_, d = dustStamp_;
        std::unique_ptr<Gas> gas;
        std::unique_ptr<LeafMesh> dust;
        if (gasDue) {
            auto layout = remap_detail::gasLayout(links, *gas_, cfg.gas.block,
                cfg.gasThreshold, report.gas);
            Links::checked([&] {
                auto const &old = gas_->layout();
                if (layout.empty() || std::equal(layout.begin(), layout.end(), old.begin(), old.end(),
                        [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
                    return;
                if (!++g.revision) throw std::overflow_error("Gas revision exhausted");
                step_->releaseScratch();
                gas = makeGas(cfg.gas, layout, leaves_->reversed());
            });
            if (gas) {
                remap_detail::projectGas(links, *gas_, *gas, report.gas);
                report.gas.changed = true;
            }
        }
        if (dustDue)
            dust = step_->stageDust(links, gasStamp_, d, cfg.threshold, report.dust);

        if (report.changed()) {
            std::unique_ptr<CoupledStep> next;
            Links::checked([&] {
                auto &a = gas ? *gas : *gas_;
                auto &b = dust ? *dust : *leaves_;
                next = std::make_unique<CoupledStep>(a, g, b, d, cfg.grains(), time(), steps());
                next->source_.verified_ = true;
                check(std::as_const(a), std::as_const(b), std::as_const(report));
            });
            // Only no-throw operations after the joint vote. Reuse the
            // unchanged endpoint when a single layout changes.
            if (gas) gas_.swap(gas);
            if (dust) leaves_.swap(dust);
            step_.swap(next);
            gasStamp_ = g;
            dustStamp_ = d;
            gasChanges_ += report.gas.changed;
            changes_ += report.dust.changed;
        }
        pending_ = false;
        return report;
    }

    JointRegrid regrid(Links const &links) {
        return regrid(links, [](Gas const &, LeafMesh const &, JointRegrid const &) {});
    }
};

}    // namespace dust
