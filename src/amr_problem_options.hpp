#pragma once

#include <cstdlib>
#include <stdexcept>
#include <string>
#include <string_view>

#include "amr_collectives.hpp"
#include "amr_ratio.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::catalog_detail {

inline bool planarHydro(std::string_view name) {
    return name == "sod" || name == "sedov" || name == "kelvin_helmholtz" || name == "gresho";
}

inline bool gravityPatches(std::string_view name) {
    return name == "jeans_stable" || name == "jeans_unstable" || name == "gravitating_slab";
}

inline bool fixedMHD(std::string_view name) {
    return name == "brio_wu" || name == "ryu_jones_2a" ||
        name == "brio_wu_3d" || name == "ryu_jones_2a_3d" ||
        name == "mhd_blast_3d" || name == "mhd_blast_axis_3d" || name == "current_sheet_3d" ||
        name == "orszag_tang_3d";
}

inline bool finiteVolumeMHD(std::string_view name) {
    return name == "mhd_rotor_3d" || (name.ends_with("_3d") && fixedMHD(name));
}

inline bool airTube(std::string_view name) {
    return name == "double_rarefaction" || name == "interacting_blasts" || name == "shu_osher";
}

inline bool acoustic(std::string_view name) {
    return name == "acoustic_left" || name == "acoustic_right" || name == "acoustic_standing";
}

inline bool stationaryCube(std::string_view name) {
    return name == "gaussian_pulse_3d_p0" || name == "gaussian_pulse_3d_m0" ||
        name == "radiation_3d_p0" || name == "radiation_3d_m0";
}

inline bool fixedPn(std::string_view name, std::string_view requested) {
    // The catalog describes a pattern. Dispatch must match the concrete degree.
    if (name == "gaussian_pulse_3d_pN")
        return requested.empty() || requested == "gaussian_pulse_3d_p1";
    if (name == "gaussian_pulse_pN")
        return requested.empty() || requested == "gaussian_pulse_p1";
    if (name == "radiation_pN")
        return requested.empty() || requested == "radiation_p1";
    return name == "gaussian_pulse_p0" || name == "gaussian_pulse_m0" ||
        name == "radiation_p0" || name == "radiation_m0" || stationaryCube(name);
}

inline void requireCpu(std::string const &name) {
    auto const *cuda = std::getenv("OCTOII_CUDA");
    if (cuda && *cuda && std::string_view(cuda) != "0" && std::string_view(cuda) != "auto")
        throw std::invalid_argument(name + " AMR requires OCTOII_CUDA=0");
}

inline bool axialGaussian(std::string_view name) {
    return name == "gaussian_pulse_m2" || name == "gaussian_pulse_m3" || name == "gaussian_pulse_m4";
}

inline bool exchangeSlab(std::string_view name) {
    return name == "radiation_m1" || name == "radiation_m2" ||
        name == "radiation_m3" || name == "radiation_m4";
}

inline bool marshakSlab(std::string_view name) {
    return name == "marshak" || name == "marshak_m2" || name == "marshak_m3" || name == "marshak_m4";
}

inline bool ensmanFV(std::string_view name) {
    if (name == "radiating_blast_m1" || name == "radiating_blast_m2" || name == "radiating_blast_m3")
        return true;
    if (name == "subcritical_shock_m1" || name == "subcritical_shock_m2" || name == "subcritical_shock_m3" ||
        name == "supercritical_shock_m1" || name == "supercritical_shock_m2" || name == "supercritical_shock_m3")
        return true;
    if (name == "ensman_heating_m1" || name == "ensman_heating_m2" || name == "ensman_heating_m3" ||
        name == "ensman_cooling_m1" || name == "ensman_cooling_m2" || name == "ensman_cooling_m3")
        return true;
    return name == "equilibrium_sphere_m1" || name == "equilibrium_sphere_m2" || name == "equilibrium_sphere_m3";
}

inline bool advectedPulseFV(std::string_view name) {
    return name == "advected_pulse_m1" || name == "advected_pulse_m2" || name == "advected_pulse_m3";
}

inline bool radiativeAcousticFV(std::string_view name) {
    return name == "radiative_acoustic_m1" || name == "radiative_acoustic_m2" || name == "radiative_acoustic_m3";
}

inline std::string_view momentProfile(std::string_view name) {
    if (name.ends_with("_m1") || name.ends_with("_m2") || name.ends_with("_m3") || name.ends_with("_m4"))
        return name.substr(0, name.size() - 3);
    return {};
}

inline bool planarOpticsFV(std::string_view name) {
    auto const profile = momentProfile(name);
    return profile == "line_source" || profile == "crossing_beams" ||
        profile == "single_shadow" || profile == "double_shadow";
}

inline bool dustyShellFV(std::string_view name) {
    return name == "dusty_shell_m1" || name == "dusty_shell_m2" || name == "dusty_shell_m3";
}

inline bool literatureFV(std::string_view name) {
    if (dustyShellFV(name))
        return true;
    if (planarOpticsFV(name) || ensmanFV(name) || advectedPulseFV(name) || radiativeAcousticFV(name))
        return true;
    if (name == "pressure_tube_m1" || name == "pressure_tube_m2" || name == "pressure_tube_m3")
        return true;
    if (name == "emitting_sphere_m1" || name == "emitting_sphere_m2" || name == "emitting_sphere_m3")
        return true;
    return name == "su_olson_m1" || name == "su_olson_m2" || name == "su_olson_m3";
}

inline bool volumeScreenFV(std::string_view name) {
    auto const profile = momentProfile(name);
    return profile == "double_shadow_3d" || (profile == "single_shadow_3d" && !name.ends_with("_m4"));
}

inline bool volumeMomentFV(std::string_view name) {
    auto const profile = momentProfile(name);
    if (profile == "dusty_shell_3d" || profile == "radiating_blast_3d")
        return !name.ends_with("_m4");
    if (profile == "crossing_beams_3d" || volumeScreenFV(name))
        return true;
    if (name == "ensman_heating_3d_m1" || name == "ensman_heating_3d_m2" || name == "ensman_heating_3d_m3" ||
        name == "ensman_cooling_3d_m1" || name == "ensman_cooling_3d_m2" || name == "ensman_cooling_3d_m3")
        return true;
    if (name == "pressure_tube_3d_m1" || name == "pressure_tube_3d_m2" || name == "pressure_tube_3d_m3" ||
        name == "subcritical_shock_3d_m1" || name == "subcritical_shock_3d_m2" || name == "subcritical_shock_3d_m3" ||
        name == "supercritical_shock_3d_m1" || name == "supercritical_shock_3d_m2" || name == "supercritical_shock_3d_m3")
        return true;
    return name == "advected_pulse_3d_m1" || name == "advected_pulse_3d_m2" || name == "advected_pulse_3d_m3" ||
        name == "radiative_acoustic_3d_m1" || name == "radiative_acoustic_3d_m2" || name == "radiative_acoustic_3d_m3" ||
        name == "radiation_front_3d_m1" || name == "gaussian_pulse_3d_m1" ||
        name == "radiation_front_3d_m2" || name == "gaussian_pulse_3d_m2" ||
        name == "radiation_front_3d_m3" || name == "gaussian_pulse_3d_m3" ||
        name == "radiation_3d_m1" || name == "radiation_3d_m2" || name == "radiation_3d_m3" ||
        name == "marshak_3d_m1" || name == "marshak_3d_m2" || name == "marshak_3d_m3" ||
        name == "su_olson_3d_m1" || name == "su_olson_3d_m2" || name == "su_olson_3d_m3" ||
        name == "emitting_sphere_3d_m1" || name == "emitting_sphere_3d_m2" || name == "emitting_sphere_3d_m3" ||
        name == "emitting_sphere_3d_m4" ||
        name == "equilibrium_sphere_3d_m1" || name == "equilibrium_sphere_3d_m2" ||
        name == "equilibrium_sphere_3d_m3" ||
        name == "point_source_3d_m1" || name == "point_source_3d_m2" ||
        name == "point_source_3d_m3" || name == "point_source_3d_m4" ||
        name == "line_source_3d_m1" || name == "line_source_3d_m2" || name == "line_source_3d_m3";
}

inline void checkFVMesh(std::string const &name, Options const &options, int width, bool corner) {
    auto const &a = options.amr;
    bool const cube = stationaryCube(name) || volumeMomentFV(name) || name == "gaussian_pulse_3d_p1";
    bool const plane = planarOpticsFV(name);
    // Bound W before forming the 4W crossing axis. At most 512 x 2048 fine cells.
    if (plane && width > 256)
        throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis <= 256");
    bool const fits = cube ? amr::fitsHierarchy<3>(width, a.levels, 128) :
        (corner || plane) ? amr::fitsHierarchy<2>(width, a.levels) : amr::fitsHierarchy<1>(width, a.levels);
    // The moving slab uses the thin face flux. At opacity 40, every
    // cell, including an unrefined cell, must have optical depth <= 1.
    if (exchangeSlab(name) && width < 40)
        throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis >= 40");
    if ((marshakSlab(name) || literatureFV(name)) && width < 4)
        throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis >= 4");
    if (axialGaussian(name) && width < 8)
        throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis >= 8");
    if (!fits || a.blockSize < 2 || a.blockSize % 2 || width % a.blockSize) {
        throw std::invalid_argument(
            name + " AMR requires a valid hierarchy and an even block size dividing the width");
    }
    // The one-level 2:1 volume limit above bounds W by 64 before any
    // products. Crossings tile 4W automatically. Screens tile the rounded
    // transverse extent on the base grid, then double it on the fine grid.
    if (volumeScreenFV(name) && ((3 * width + 2) / 5) % a.blockSize)
        throw std::invalid_argument(name + " AMR requires amr.blockSize to divide the transverse screen width");
}

inline constexpr std::string_view fldModes[]{"periodic", "reflecting"};

inline bool residentFld(Options const &options) {
    bool const groups = !options.radiation.groupEdges.empty();
    if (options.run.mode == "reflecting" && (!options.amr.levels || !groups))
        throw std::invalid_argument("Reflecting FLD requires amr.levels > 0 and radiation.groupEdges");
    return options.amr.levels > 0 && (options.amr.distributed || groups);
}

inline void checkRadiationMode(Options const &options, bool residentFld, std::string_view name) {
    bool const opaque = name.starts_with("emitting_sphere_") && options.run.mode == "opaque";
    bool const fld = name == "radiation_fld";
    bool const groups = fld && !options.radiation.groupEdges.empty();
    if (groups && !options.amr.distributed && amr::distributed::sites() > 1)
        throw std::invalid_argument("Multigroup FLD requires amr.distributed on multiple localities");
    bool const boundary = fld && (options.run.mode == "periodic" || options.run.mode == "reflecting");
    // checkMode validates pulse and wave modes against the native catalog.
    bool const slabMode = advectedPulseFV(name) || radiativeAcousticFV(name);
    bool const beam = name.starts_with("crossing_beams_") && options.run.mode == "one_beam";
    bool const invalidMode = !options.run.mode.empty() && !opaque && !boundary && !slabMode && !beam;
    if (options.hydro.integrator == "ader" || invalidMode ||
        (!residentFld && !options.checkpoint.restart.empty())) {
        if (groups) throw std::invalid_argument("Multigroup FLD AMR requires FV and a supported boundary");
        throw std::invalid_argument(residentFld ? "Gray FLD AMR requires FV and periodic boundaries" :
            "Adaptive periodic radiation requires FV without checkpoints");
    }
}

// The diffusion cube uses the full modal state on fixed Morton patches.
inline void checkDiffusionDG(std::string const &name, Options const &options) {
    auto const &a = options.amr;
    auto const &g = options.grid;
    auto const &h = options.hydro;
    requireCpu(name);
    if (!a.distributed && amr::distributed::sites() > 1)
        throw std::invalid_argument(name + " requires amr.distributed on multiple localities");
    if (a.layout != "patch" || a.blockSize != 4)
        throw std::invalid_argument(name + " AMR requires patch layout");
    if (a.partition != AmrPartition::morton)
        throw std::invalid_argument(name + " AMR requires amr.partition=morton");
    if (a.levels != 1 || a.ratio != 2)
        throw std::invalid_argument(name + " AMR requires amr.levels=1 and amr.ratio=2");
    if (a.subcycle || a.regridByFineStep || a.regridInterval || a.batchCycles)
        throw std::invalid_argument(name + " AMR requires synchronized steps without regridding or batching");
    if ((g.cellsPerAxis && g.cellsPerAxis != kDiffusion.width) || (g.order && g.order != kDiffusion.order))
        throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis=16 and grid.order=3");
    if (g.boxLength != 1 || options.radiation.clightRsla != 1 || options.radiation.grouped())
        throw std::invalid_argument(name + " AMR requires grid.boxLength=1 and gray radiation.clightRsla=1");
    if (!options.run.mode.empty() || h.integrator != "rk" || h.reconstruction != "modal" ||
        h.eos != "ideal" || h.gamma != 5.0 / 3.0 || options.reacting())
        throw std::invalid_argument(name + " AMR requires the default mode, modal RK and default ideal gas");
    auto const &checkpoint = options.checkpoint;
    if (!checkpoint.restart.empty() || (checkpoint.interval && checkpoint.interval != Options::Checkpoint{}.interval))
        throw std::invalid_argument(name + " AMR does not support checkpoints");
}

inline void checkRadiationFV(std::string const &name, Options const &options, bool pn) {
    auto const &a = options.amr;
    if (a.partition != AmrPartition::level) {
        throw std::invalid_argument(name + " AMR requires amr.partition=level");
    }
    if (!a.distributed && amr::distributed::sites() > 1) {
        throw std::invalid_argument(name + " requires amr.distributed on multiple localities");
    }
    if (name == "gaussian_pulse_3d_p1") {
        if (a.levels > 1 || a.ratio != 2)
            throw std::invalid_argument(name + " AMR requires amr.levels<=1 and amr.ratio=2");
    } else if (name == "radiation_p1" || volumeMomentFV(name) || exchangeSlab(name) ||
               marshakSlab(name) || literatureFV(name)) {
#ifdef OCTOII_CUDA
        if (name != "radiation_m1") requireCpu(name);
#else
        requireCpu(name);
#endif
        if (options.checkpoint.interval != 0 && options.checkpoint.interval != Options::Checkpoint{}.interval)
            throw std::invalid_argument(name + " AMR does not support periodic checkpoints");
        if (exchangeSlab(name) && options.radiation.grouped())
            throw std::invalid_argument(name + " AMR requires gray exchange with default opacities");
        if (name == "radiation_p1" && (a.levels > 1 || a.ratio != 2))
            throw std::invalid_argument(name + " AMR requires amr.levels<=1 and amr.ratio=2");
        if ((volumeMomentFV(name) || planarOpticsFV(name) || dustyShellFV(name)) && (a.levels != 1 || a.ratio != 2))
            throw std::invalid_argument(name + " AMR requires amr.levels=1 and amr.ratio=2");
        if (options.hydro.eos != "ideal" || options.hydro.gamma != 5.0 / 3.0 || options.reacting())
            throw std::invalid_argument(name + " AMR requires default ideal gas settings");
    } else if (axialGaussian(name)) {
        requireCpu(name);
    } else if (!pn) {
        return;
    }
    if (a.subcycle || a.regridByFineStep)
        throw std::invalid_argument(name + " AMR requires --amr.subcycle=false");
    if (a.regridInterval || a.batchCycles)
        throw std::invalid_argument(name + " AMR requires --amr.regridInterval=0 and --amr.batchCycles=0");
    if (pn && name.starts_with("radiation_") && (options.hydro.eos != "ideal" || options.hydro.gamma != 5.0 / 3.0))
        throw std::invalid_argument(name + " AMR requires an ideal gas with gamma=5/3");
}

inline bool advectedAir(std::string_view name) {
    if (name.ends_with("_3d"))
        name.remove_suffix(3);
    return name == "isentropic_vortex" || name == "advected_square" || name == "advected_square_slow";
}

// Check only explicit requests. Each Newtonian benchmark fixes its gas.
inline void checkNewtonianGamma(std::string const &name, Options const &options) {
    if (options.run.mode == "srhd" || options.hydro.eos != "ideal" ||
        ((options.amr.levels || options.amr.layout == "octree") &&
            !planarHydro(name) && name != "sod_3d" && name != "sedov_3d" &&
            name != "cosmology_3d" && !gravityPatches(name)))
        return;
    std::string_view profile(name);
    if (profile.ends_with("_3d"))
        profile.remove_suffix(3);
    bool const air = advectedAir(name) || airTube(profile) || profile == "implosion" ||
        profile == "double_mach";
    bool const monatomic = planarHydro(profile) || acoustic(profile) || profile == "noh" ||
        profile == "noh_corner" || profile == "noh_wall" || profile == "keplerian_disk" ||
        profile == "leblanc" || profile == "rayleigh_taylor" || name == "cosmology_3d" ||
        name == "radiation_hydro_3d" || gravityPatches(name);
    if ((air || monatomic) && options.hydro.gamma != (air ? 1.4 : 5.0 / 3.0))
        throw std::invalid_argument(name + " requires --hydro.gamma=" + (air ? "1.4" : "5/3"));
}

inline void checkInterval(std::string const &name, int interval) {
    if (interval && interval != Options::Checkpoint{}.interval)
        throw std::invalid_argument(name + " does not support --checkpoint.interval");
}

inline bool volumeEuler(std::string_view name) {
    return name == "kelvin_helmholtz_3d" || name == "gresho_3d" || advectedAir(name) ||
        (name.ends_with("_3d") && acoustic(name.substr(0, name.size() - 3)));
}

inline bool fixedVolume(std::string_view name) {
    if (!name.ends_with("_3d"))
        return false;
    name.remove_suffix(3);
    return airTube(name) || name == "leblanc" || name == "noh_wall" ||
        name == "implosion" || name == "noh" || name == "rayleigh_taylor" || name == "double_mach" ||
        name == "keplerian_disk";
}

inline void checkFixedMHD(std::string const &name, Options const &options, Run const &run, double end) {
    auto const &a = options.amr;
    auto const &h = options.hydro;
    if (!a.distributed && amr::distributed::sites() > 1)
        throw std::invalid_argument(name + " requires amr.distributed on multiple localities");
    if (run.order != 1)
        throw std::invalid_argument(name + " AMR requires grid.order=1");
    if (a.layout != "octree" || a.levels != 1 || a.ratio != 2)
        throw std::invalid_argument(name + " AMR requires amr.layout=octree, amr.levels=1 and amr.ratio=2");
    if (a.subcycle || a.regridByFineStep)
        throw std::invalid_argument(name + " AMR requires --amr.subcycle=false");
    if (a.regridInterval || a.batchCycles || a.partition != AmrPartition::level)
        throw std::invalid_argument(name + " AMR requires amr.regridInterval=0, amr.batchCycles=0 and amr.partition=level");
    if (name == "current_sheet_3d" && run.width % 4)
        throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis divisible by four");
    int const limit = name.ends_with("_3d") ? 32 : 4096;
    if (run.width < 4 || run.width > limit || a.blockSize < 2 || a.blockSize % 2 || run.width % a.blockSize)
        throw std::invalid_argument(name + " AMR requires width 4-" + std::to_string(limit) +
            " and an even block size dividing the width");
    if (h.integrator != "rk" || h.reconstruction != "modal" || h.eos != "ideal" || options.reacting())
        throw std::invalid_argument(name + " AMR requires RK, modal reconstruction and an ideal gas");
    if (h.mhdCleaning != MhdCleaning::ct || h.mhdSolver != RiemannSolver::hlld)
        throw std::invalid_argument(name + " AMR requires --hydro.mhdCleaning=ct and --hydro.mhdSolver=hlld");
    if (h.gamma != (name.starts_with("brio_wu") ? 2.0 : 5.0 / 3.0))
        throw std::invalid_argument(name + " AMR requires the benchmark hydro.gamma");
    if (run.finalTime > end)
        throw std::invalid_argument(name + " AMR exceeds the benchmark final time");
    if (run.checkpointInterval != 0 && run.checkpointInterval != Options::Checkpoint{}.interval)
        throw std::invalid_argument(name + " AMR does not support --checkpoint.interval");
    requireCpu(name);
}

inline void checkFixedHydro(std::string const &name, Options const &options, Run const &run, double end) {
    auto const &a = options.amr;
    if (run.order != 1)
        throw std::invalid_argument(name + " AMR requires grid.order=1");
    if (a.layout != "octree" || a.levels != 1 || a.ratio != 2)
        throw std::invalid_argument(name + " AMR requires amr.layout=octree, amr.levels=1 and amr.ratio=2");
    if (a.regridInterval)
        throw std::invalid_argument(name + " AMR requires --amr.regridInterval=0");
    if ((name == "double_mach_3d" || name == "keplerian_disk_3d") && run.width > 32)
        throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis <= 32");
    if (run.width < 4 || !amr::fitsHierarchy<3>(run.width, a.levels, 128) ||
        a.blockSize < 2 || a.blockSize % 2 || run.width % a.blockSize)
        throw std::invalid_argument(name + " AMR requires width 4-64 and an even block size dividing the width");
    if (run.finalTime > end)
        throw std::invalid_argument(name + " AMR exceeds the benchmark final time");
    if (run.outputEvery)
        throw std::invalid_argument(name + " AMR does not support --output.interval");
    requireCpu(name);
}

inline void checkBoundaryFV(std::string const &name, Options const &options) {
    std::string_view profile(name);
    if (profile.ends_with("_3d"))
        profile.remove_suffix(3);
    bool const air = airTube(profile) || profile == "implosion" || profile == "double_mach";
    auto const &a = options.amr;
    if (a.subcycle || a.regridByFineStep) {
        throw std::invalid_argument(name + " AMR requires --amr.subcycle=false");
    }
    auto const &h = options.hydro;
    // Hydrostatic reconstruction shifts face energy only. Early tracer
    // fallback would bypass the face pressure correction.
    if (profile == "rayleigh_taylor" &&
        h.dualEnergy.pressureSwitch > Options::Hydro::DualEnergy{}.pressureSwitch)
        throw std::invalid_argument(name + " AMR requires hydro.dualEnergy.pressureSwitch <= 0.001");
    if (h.integrator != "rk" || h.eos != "ideal" || h.gamma != (air ? 1.4 : 5.0 / 3.0)) {
        throw std::invalid_argument(name + " AMR requires RK and an ideal gas with gamma=" +
            (air ? "1.4" : "5/3"));
    }
    if (options.grid.boxLength != 1) {
        if (profile == "leblanc" || profile == "shu_osher") {
            throw std::invalid_argument(name + " AMR has fixed length " + (profile == "leblanc" ? "9" : "10") +
                ". Leave --grid.boxLength at its default");
        }
        throw std::invalid_argument(name + " requires --grid.boxLength=1");
    }
    if (a.batchCycles || a.partition != AmrPartition::level) {
        throw std::invalid_argument(name + " AMR does not support batching or 3D partitioning");
    }
    if (!a.distributed && amr::distributed::sites() > 1) {
        if (air || profile == "noh" || profile == "rayleigh_taylor" || profile == "keplerian_disk" ||
            acoustic(name) || name.ends_with("_3d"))
            throw std::invalid_argument(name + " requires amr.distributed on multiple localities");
        throw std::invalid_argument(name == "leblanc" ? "Multiple LeBlanc localities require amr.distributed" :
            name == "noh_corner" ? "Multiple Noh corner localities require amr.distributed" :
            "Multiple Noh wall localities require amr.distributed");
    }
}

inline void checkPeriodicDG(std::string const &name, Options const &options, Run const &run, bool rotor) {
    if (options.grid.boxLength != 1) {
        if (name.starts_with("isentropic_vortex"))
            throw std::invalid_argument(name + " AMR has fixed length 10. Leave --grid.boxLength at its default");
        if (name.starts_with("acoustic_"))
            throw std::invalid_argument(name + " AMR has fixed length sqrt(3). Leave --grid.boxLength at its default");
        throw std::invalid_argument(name + " requires --grid.boxLength=1");
    }
    if (run.order != 3) {
        throw std::invalid_argument(name + " AMR requires grid.order=3");
    }
    auto const &h = options.hydro;
    if (h.integrator != "rk" || h.eos != "ideal" || h.weno()) {
        throw std::invalid_argument(name + " AMR requires RK and modal DG with an ideal gas");
    }
    if (rotor) {
        if (h.mhdSolver != RiemannSolver::hll)
            throw std::invalid_argument(name + " AMR requires --hydro.mhdSolver=hll");
        if (options.amr.subcycle || options.amr.regridByFineStep)
            throw std::invalid_argument(name + " AMR requires --amr.subcycle=false");
        if (h.mhdCleaning != MhdCleaning::ct)
            throw std::invalid_argument(name + " AMR requires --hydro.mhdCleaning=ct");
    }
    bool const air = advectedAir(name);
    if (air) {
        // Initial DG quadrature assumes both contact faces fall on base cell boundaries.
        if (name.starts_with("advected_square") && run.width % 4)
            throw std::invalid_argument(name + " AMR requires grid.cellsPerAxis divisible by four");
        requireCpu(name);
    }
    if (rotor || air) {
        if (h.gamma != 1.4)
            throw std::invalid_argument(name + " AMR requires --hydro.gamma=1.4");
    } else if (h.gamma != 5.0 / 3.0) {
        throw std::invalid_argument(name + " AMR requires its published hydro.gamma");
    }
    auto const &a = options.amr;
    int const block = rotor && a.layout == "patch" && run.width < 16 ? 2 : a.blockSize;
    bool const planar = !name.ends_with("_3d");
    if (planar && a.partition != AmrPartition::level)
        throw std::invalid_argument(name + " AMR requires amr.partition=level");
    bool const fits = planar ? amr::fitsHierarchy<2>(run.width, a.levels) :
        amr::fitsHierarchy<3>(run.width, a.levels);
    if (run.width < 4 || !fits || block < 2 || block % 2 || run.width % block) {
        throw std::invalid_argument(name + " AMR requires a valid hierarchy and an even block size dividing the width");
    }
}

}    // namespace problems::catalog_detail
