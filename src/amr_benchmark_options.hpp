#pragma once

#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

#include "amr_problem_options.hpp"
#ifdef OCTOII_NUCLEAR
#include "nuclear.hpp"
#endif
#include "options.hpp"
#include "problem_catalog.hpp"
#include "problems.hpp"

namespace problems::catalog_detail {

#ifdef OCTOII_DISTRIBUTED_GRAVITY
inline constexpr bool staticGravityEnabled = true;
#else
inline constexpr bool staticGravityEnabled = false;
#endif

#ifdef OCTOII_NUCLEAR
inline constexpr bool parcelEnabled = nuclear::name == "aprox13";
#else
inline constexpr bool parcelEnabled = false;
#endif

inline constexpr std::string_view particleModes[]{"sphere", "wave", "2lpt", "boosted_wave"};

inline bool supportsSmoothGravity(std::string_view name) {
    return name == "binary_potential" || name == "maclaurin_spheroid";
}

inline bool staticGravityCase(std::string_view name) {
    return name == "gravity" || name == "gravity_prism" || supportsSmoothGravity(name);
}

inline void checkBenchmarkBuild(std::string const &name) {
    if (!staticGravityEnabled && staticGravityCase(name))
        throw std::invalid_argument(name + " AMR requires OCTOII_DISTRIBUTED_GRAVITY=ON");
    if (!parcelEnabled && name == "nuclear_burn")
        throw std::invalid_argument("nuclear_burn AMR requires OCTOII_NUCLEAR_NETWORK=aprox13");
#ifndef OCTOII_BUILD_MMS
    if (name == "mms_hydro" || name == "mms_radiation" || name == "mms_coupled")
        throw std::invalid_argument("MMS support is disabled. Configure with OCTOII_BUILD_MMS=ON");
#endif
}

// The uniform drivers retain their original widths, orders and mode defaults.
inline Mesh benchmarkMesh(std::string_view name) {
    if (name == "nuclear_burn") return {24, 1};
    if (name.starts_with("mms_")) return {16, 1};
    return {32, 2};
}

inline void checkBenchmark(std::string const &name, Options const &options) {
    requireCpu(name);
    auto const &a = options.amr;
    auto const &g = options.grid;
    auto const &h = options.hydro;
    auto const &gravityOptions = options.gravity;
    auto const &mode = options.run.mode;
    bool const particles = name == "dark_matter";
    bool const burn = name == "nuclear_burn";
    bool const mms = name.starts_with("mms_");
    bool const isolated = staticGravityCase(name);
    if (a.distributed && amr::distributed::sites() < 2)
        throw std::invalid_argument(name + " requires at least two HPX localities for amr.distributed");
    if (!a.distributed && amr::distributed::sites() > 1)
        throw std::invalid_argument(name + " requires amr.distributed on multiple localities");
    if (a.levels != 1 || a.ratio != 2 || a.partition != AmrPartition::level)
        throw std::invalid_argument(name + " AMR requires amr.levels=1, amr.ratio=2 and amr.partition=level");
    if (a.subcycle || a.regridInterval || a.regridByFineStep || a.batchCycles || a.patchTime || a.shadow)
        throw std::invalid_argument(name + " AMR requires synchronized steps without regridding or batching");
    if (!options.checkpoint.restart.empty() || options.checkpoint.interval)
        throw std::invalid_argument(name + " AMR does not support checkpoints");
    if (!particles && options.output.interval)
        throw std::invalid_argument(name + " AMR does not support output.interval");
    if (!(g.boxLength > 0 && std::isfinite(g.boxLength)))
        throw std::invalid_argument(name + " AMR requires a positive finite grid.boxLength");
    if (g.scale.enabled() || g.omega.rotating() || (!isolated && g.boxLength != 1))
        throw std::invalid_argument(name + " AMR requires a stationary unit domain");
    if (h.eos != "ideal" || h.integrator != "rk" || h.reconstruction != "modal" || h.species ||
        h.gamma != 5.0 / 3.0 || h.fuShuThreshold || h.magneticDiffusivity || options.reacting())
        throw std::invalid_argument(name + " AMR requires default ideal gas, modal RK and no reactions or species");
    if (gravityOptions.selfGravity || gravityOptions.darkMatter || gravityOptions.isolated ||
        gravityOptions.dimensions != 3 || gravityOptions.solver != gravity::Method::multigrid ||
        (!isolated && gravityOptions.multipoleDegree != Options::Gravity{}.multipoleDegree))
        throw std::invalid_argument(name + " AMR requires 3D multigrid without gas self-gravity");
    if (options.radiation.grouped() || ((!mms || name == "mms_hydro") && options.radiation.clightRsla != 1))
        throw std::invalid_argument(name + " AMR requires default radiation settings");
    Mesh const mesh = benchmarkMesh(name);
    int const width = g.cellsPerAxis ? g.cellsPerAxis : mesh.width;
    if (mms && (g.order < 0 || g.order > 4))
        throw std::invalid_argument(name + " AMR requires grid.order 1-4");
    if (!mms && g.order && g.order != mesh.order)
        throw std::invalid_argument(name + " AMR requires grid.order=" + std::to_string(mesh.order));
    int const block = a.blockSize;
    if (block < 2 || block % 2 || width % block || (!burn && block > 4))
        throw std::invalid_argument(name + " AMR requires a compatible even block size dividing the base width");
    if (burn) {
        if (width < 8 || !amr::fitsHierarchy<1>(width, a.levels))
            throw std::invalid_argument("nuclear_burn AMR requires grid.cellsPerAxis in [8,16384]");
#ifdef OCTOII_NUCLEAR
        auto const &initial = options.burn;
        if (!(initial.density > 0 && std::isfinite(initial.density) &&
              initial.temperature > 0 && initial.temperature < 1.e11))
            throw std::invalid_argument("Invalid nuclear AMR initial state");
#endif
    } else if (mms) {
        if (width != 8 && width != 16 && width != 32)
            throw std::invalid_argument("MMS AMR requires grid.cellsPerAxis 8, 16 or 32");
        if (name != "mms_radiation" &&
            (h.dualEnergy.pressureSwitch > 0.001 || h.dualEnergy.updateSwitch > 0.1))
            throw std::invalid_argument(name + " AMR requires dualEnergy pressureSwitch<=0.001 and updateSwitch<=0.1");
    } else if (particles) {
        if (!mode.empty() && mode != "sphere" && mode != "wave" && mode != "boosted_wave")
            throw std::invalid_argument("dark_matter AMR requires sphere, wave or boosted_wave mode");
        if (!std::has_single_bit(unsigned(width)) || width < 8 || width > 128)
            throw std::invalid_argument("dark_matter AMR requires a power-of-two width in [8,128]");
        if (options.lightcone.enabled || options.rockstar.enabled)
            throw std::invalid_argument("dark_matter AMR does not support lightcone or ROCKSTAR output");
        if (!options.initial.particleCount || options.initial.particleCount > std::numeric_limits<int>::max() ||
            !(options.initial.totalMass > 0 && std::isfinite(options.initial.totalMass)))
            throw std::invalid_argument("dark_matter AMR requires positive bounded particleCount and totalMass");
    } else if (isolated) {
        bool const smooth = mode == "smooth" && supportsSmoothGravity(name);
        if ((!mode.empty() && !smooth && mode != "multipole" && mode != "composite") || options.run.finalTime != 0)
            throw std::invalid_argument(name + " AMR requires multipole mode (or composite) and no final time");
        if (!std::has_single_bit(unsigned(width)) || width < 16 || width > 128)
            throw std::invalid_argument(name + " AMR requires a power-of-two width in [16,128]");
        if (name == "gravity" && !(options.initial.totalMass > 0 && std::isfinite(options.initial.totalMass)))
            throw std::invalid_argument("gravity AMR requires positive initial.totalMass");
        if (gravityOptions.multipoleDegree < 0 || gravityOptions.multipoleDegree > 16)
            throw std::invalid_argument(name + " AMR requires gravity.multipoleDegree in [0,16]");
    }
}

} // namespace problems::catalog_detail
