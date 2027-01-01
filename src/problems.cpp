#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

#include "abel_frame.hpp"
#include "amr_benchmark_options.hpp"
#include "amr_collectives.hpp"
#include "amr_corner_fv.hpp"
#include "amr_gravity.hpp"
#include "amr_noh_fv.hpp"
#include "amr_planar_fv.hpp"
#include "amr_problem_options.hpp"
#include "amr_ratio.hpp"
#include "amr_volume_physical_run.hpp"
#include "amr_volume_tube_run.hpp"
#include "dwd.hpp"
#include "fld_euler_run.hpp"
#include "fo_ccz4_wave.hpp"
#include "grrad_case.hpp"
#include "grrad_run.hpp"
#include "kerr_schild.hpp"
#include "linear_gr.hpp"
#include "nodal_run.hpp"
#include "optional_problem_drivers.hpp"
#include "options.hpp"
#include "problem_catalog.hpp"
#include "problems.hpp"
#include "schwarzschild_puncture.hpp"
#include "tov_run.hpp"
#include "valencia.hpp"

namespace problems {
namespace {

    struct Problem {
        char const* name;
        double finalTime;
        Mesh mesh;
        void (*solve)(Run const&);
        char const* description;
        bool supportsSRHD = false;
    };

#ifdef OCTOII_DWD
    void runDwd(Run const &run) { dwd::evolve(dwd::input, run.finalTime); }
#endif

    constexpr Problem catalog[] = {
#ifdef OCTOII_DWD
        {"dwd_merger", 120., kHydro, runDwd, "Mehta Double_Det, 3D reacting binary (dwd.* inputs, seconds)"},
#endif
#ifdef OCTOII_NUCLEAR
        {"nuclear_burn", 1.e-8, {1, 1}, runNuclearBurn, "constant-density, self-heating nuclear burn"},
#endif
#include "linear_gr_catalog.inc"
#include "ensman_catalog.inc"
        {"sod", 0.125, kHydro, runHydro, "periodic Sod shock tube", true},
        {"sedov", 0.1, kHydro, runHydro, "cylindrical Sedov blast", true},
        {"cosmology_3d", 0.01, {16, kHydro.order}, runAmrGravity,
            "2LPT gas and dark matter, fixed or expanding"},
        {"sod_3d", 0.125, {16, kHydro.order}, runHydro, "periodic 3D Sod shock tube", true},
        {"sedov_3d", 0.01, {16, kHydro.order}, runHydro, "spherical Sedov blast", true},
        {"noh", 0.6, kHydro, runHydro, "cylindrical Noh implosion"},
        {"noh_corner", 0.6, {64, 2}, runLiteratureHydro, "2D Noh shock at two reflecting walls"},
        {"noh_wall", 0.6, {200, 2}, runLiteratureHydro, "1D planar Noh wall shock"},
        {"rayleigh_taylor", 5, kHydro, runHydro, "Rayleigh-Taylor instability in uniform gravity"},
        {"kelvin_helmholtz", 1.5, kHydro, runHydro, "Kelvin-Helmholtz shear layers", true},
        {"gresho", 3, kHydro, runHydro, "stationary Gresho vortex", true},
        {"isentropic_vortex", 10, {64, 2}, runLiteratureHydro, "advected isentropic vortex"},
        {"schwarzschild", 0.25, {6, 3}, runKerrSchild, "stationary Schwarzschild in Kerr-Schild coordinates"},
        {"kerr", 0.25, {6, 3}, runKerrSchild, "stationary Kerr (spin 0.9) in Kerr-Schild coordinates"},
        {"schwarzschild_puncture", 0.25, {4, 4}, runSchwarzschildPuncture,
            "FO-CCZ4 moving puncture with WENO3 subcells"},
        {"gauge_wave", 1, {32, 3}, runFoCcz4, "vacuum FO-CCZ4 harmonic gauge wave"},
        {"grhd_flrw", 0.5, {8, 3}, runValencia, "Valencia + FO-CCZ4 homogeneous expanding gas"},
        {"grhd_wave", 0.25, {32, 3}, runValencia, "Valencia + FO-CCZ4 perturbed expanding gas"},
        {"grmhd_wave", 0.25, {32, 3}, runValencia, "Valencia + FO-CCZ4 magnetized expanding gas"},
        {"grmhd_alfven", 0.5, {32, 3}, runValencia, "circular GRMHD Alfven wave on Minkowski space"},
        {"grrad", 0.05, {32, 1}, runGrRad, "GR radiation on a prescribed ADM slice (m0-m4, pN, groups, fld, packet, mcfld)"},
        {"grhd_shock", 0.1, {64, 3}, runValencia, "periodic relativistic Sod tube on Minkowski space"},
        {"grmhd_shock", 0.1, {64, 3}, runValencia, "periodic Balsara 1 tube on Minkowski space"},
        {"grhd_rotating_star", 0.25, {12, 3}, runTov, "Uniformly rotating GRHD star with FO-CCZ4"},
        {"grhd_tov", 0.25, {12, 3}, runTov, "3D TOV star with Valencia GRHD and FO-CCZ4"},
        {"grmhd_tov", 0.25, {12, 3}, runTov, "3D magnetized TOV star with GRMHD and FO-CCZ4"},
        {"acoustic_right", 1, {128, 2}, runLiteratureHydro, "right-going sound wave"},
        {"acoustic_left", 1, {128, 2}, runLiteratureHydro, "left-going sound wave"},
        {"acoustic_standing", 1, {128, 2}, runLiteratureHydro, "stationary acoustic mode"},
        {"advected_square", 10, {32, 2}, runLiteratureHydro, "fast advected density square"},
        {"advected_square_slow", 1, {64, 2}, runLiteratureHydro, "slow advected density square"},
        {"leblanc", 6, {360, 2}, runLiteratureHydro, "LeBlanc shock tube"},
        {"double_rarefaction", 0.15, {200, 2}, runLiteratureHydro, "Einfeldt rarefactions"},
        {"shu_osher", 1.8, {400, 2}, runLiteratureHydro, "shock-entropy wave interaction"},
        {"interacting_blasts", 0.038, {400, 2}, runLiteratureHydro, "Woodward-Colella blasts"},
        {"implosion", 2.5, {64, 2}, runLiteratureHydro, "reflecting quadrant implosion"},
        {"double_mach", 0.2, {48, 2}, runLiteratureHydro, "double Mach reflection"},
        {"keplerian_disk", 6.3302505361864325, {64, 2}, runLiteratureHydro, "cold Keplerian disk"},
        {"binary_potential", 0, {32, 2}, runLiteratureGravity, "unequal uniform spheres"},
        {"maclaurin_spheroid", 0, {32, 2}, runLiteratureGravity, "uniform oblate spheroid"},
        {"gravity_prism", 0, {32, 2}, runLiteratureGravity, "uniform rectangular prism"},
        {"jeans_stable", 2 / std::numbers::sqrt3, {16, 2}, runLiteratureGravity, "Jeans oscillation"},
        {"jeans_unstable", 0.4, {16, 2}, runLiteratureGravity, "Jeans instability"},
        {"gravitating_slab", 3 * std::numbers::pi, {16, 2}, runLiteratureGravity,
            "translating self-gravitating slab"},
        {"evrard", 0.8, {32, 2}, runLiteratureGravity, "Evrard collapse"},
        {"cloud_freefall", 0.7, {32, 2}, runLiteratureGravity, "cold uniform collapse"},
        {"synchronized_binary", 0.01, {32, 2}, runLiteratureGravity, "polytropic binary (orbits)"},
        {"mhd_vortex", 20, kAlfven, runMHD, "magnetic vortex"},
        {"fast_magnetosonic", 0.5 / std::numbers::sqrt2, kAlfven, runMHD, "fast magnetosonic wave"},
        {"slow_magnetosonic", 2 / std::numbers::sqrt2, kAlfven, runMHD, "slow magnetosonic wave"},
        {"mhd_rotor", 0.15, kOrszagTang, runMHD, "magnetic rotor"},
        {"field_loop", 2, kOrszagTang, runMHD, "weak magnetic loop"},
        {"ryu_jones_2a", 0.2, kBrioWu, runMHD, "seven-wave Riemann problem"},
        {"mhd_blast", 0.2, kOrszagTang, runMHD, "oblique magnetized blast"},
        {"mhd_blast_axis", 0.2, kOrszagTang, runMHD, "axis-aligned magnetized blast"},
        {"current_sheet", 10, kOrszagTang, runMHD, "double current sheet"},
        {"brio_wu", 0.08, kBrioWu, runMHD, "ideal MHD shock tube with outflow boundaries"},
        {"alfven_wave", 1 / std::numbers::sqrt2, kAlfven, runMHD, "oblique circular Alfven wave"},
        {"alfven_wave_3d", 1 / std::numbers::sqrt3, kAlfven3D, runMHD,
            "3D oblique circular Alfven wave"},
        {"orszag_tang", 0.5, kOrszagTang, runMHD, "periodic Orszag-Tang MHD vortex"},
        {"noh_3d", 0.6, {16, 2}, runVolumeHydro, "3D spherical Noh implosion"},
        {"noh_wall_3d", 0.6, {24, 2}, runVolumeHydro, "3D planar Noh wall shock"},
        {"rayleigh_taylor_3d", 5, {16, 2}, runVolumeHydro, "3D Rayleigh-Taylor instability"},
        {"kelvin_helmholtz_3d", 1.5, {16, 2}, runVolumeHydro, "3D Kelvin-Helmholtz shear layers"},
        {"gresho_3d", 3, {16, 2}, runVolumeHydro, "3D tilted Gresho vortex"},
        {"isentropic_vortex_3d", 10, {16, 2}, runVolumeHydro, "3D tilted isentropic vortex"},
        {"acoustic_left_3d", 1, {24, 2}, runVolumeHydro, "3D left diagonal acoustic mode"},
        {"acoustic_right_3d", 1, {24, 2}, runVolumeHydro, "3D right diagonal acoustic mode"},
        {"acoustic_standing_3d", 1, {24, 2}, runVolumeHydro, "3D standing diagonal acoustic mode"},
        {"advected_square_3d", 10, {8, 2}, runVolumeHydro, "3D fast advected cube"},
        {"advected_square_slow_3d", 1, {16, 2}, runVolumeHydro, "3D slow advected cube"},
        {"leblanc_3d", 6, {24, 2}, runVolumeHydro, "3D LeBlanc shock tube"},
        {"double_rarefaction_3d", 0.15, {24, 2}, runVolumeHydro, "3D Einfeldt rarefactions"},
        {"shu_osher_3d", 1.8, {24, 2}, runVolumeHydro, "3D shock-entropy interaction"},
        {"interacting_blasts_3d", 0.038, {24, 2}, runVolumeHydro, "3D Woodward-Colella blasts"},
        {"implosion_3d", 2.5, {16, 2}, runVolumeHydro, "3D reflecting octant implosion"},
        {"double_mach_3d", 0.2, {12, 2}, runVolumeHydro, "3D double Mach reflection"},
        {"keplerian_disk_3d", 6.3302505361864325, {16, 2}, runVolumeHydro, "3D cold Keplerian disk"},
        {"brio_wu_3d", 0.08, {32, 1}, runMHD, "3D Brio-Wu shock tube"},
        {"ryu_jones_2a_3d", 0.2, {32, 1}, runMHD, "3D seven-wave shock tube"},
        {"mhd_rotor_3d", 0.15, {16, 1}, runMHD, "3D magnetic rotor"},
        {"mhd_blast_3d", 0.2, {16, 1}, runMHD, "3D oblique magnetic blast"},
        {"mhd_blast_axis_3d", 0.2, {16, 1}, runMHD, "3D axial magnetic blast"},
        {"current_sheet_3d", 10, {16, 1}, runMHD, "3D double current sheet"},
        {"orszag_tang_3d", 0.5, {16, 1}, runMHD, "3D Orszag-Tang vortex"},
        {"mhd_vortex_3d", 20, {8, 3}, runMHD, "3D magnetic vortex"},
        {"fast_magnetosonic_3d", 0.5 / std::numbers::sqrt3, {8, 3}, runMHD, "3D fast magnetosonic wave"},
        {"slow_magnetosonic_3d", 2 / std::numbers::sqrt3, {8, 3}, runMHD, "3D slow magnetosonic wave"},
        {"field_loop_3d", 2, {16, 3}, runMHD, "3D advected field loop"},
#define VOLUME_TRIPLET(key, time, width, description) \
        {key "_3d_m1", time, {width, 1}, runVolumeRadiation, "3D M1 " description}, \
        {key "_3d_m2", time, {width, 1}, runVolumeRadiation, "3D M2 " description}, \
        {key "_3d_m3", time, {width, 1}, runVolumeRadiation, "3D M3 " description}
#define VOLUME_QUARTET(key, time, width, description) \
        VOLUME_TRIPLET(key, time, width, description), \
        {key "_3d_m4", time, {width, 1}, runVolumeRadiation, "3D M4 " description}
        VOLUME_QUARTET("crossing_beams", 6, 16, "crossing beams"),
        VOLUME_TRIPLET("single_shadow", 1.2, 16, "one beam and a cloud"),
        VOLUME_QUARTET("double_shadow", 1.2, 16, "two beams and a cloud"),
        VOLUME_TRIPLET("line_source", 1, 8, "scattering line source"),
        VOLUME_QUARTET("point_source", 1, 8, "scattering point source"),
        VOLUME_QUARTET("emitting_sphere", 5, 8, "homogeneous emitter"),
#undef VOLUME_QUARTET
        VOLUME_TRIPLET("su_olson", 10, 16, "Su-Olson source"),
        VOLUME_TRIPLET("advected_pulse", 4.8e-05, 8, "advected pulse (s)"),
        VOLUME_TRIPLET("pressure_tube", 3.177e-06, 8, "radiation pressure tube (s)"),
        VOLUME_TRIPLET("radiative_acoustic", 7.5, 8, "radiative wave"),
        VOLUME_TRIPLET("dusty_shell", 0.125, 8, "radiation-driven shell"),
        VOLUME_TRIPLET("ensman_heating", 160000.0, 8, "heating sphere (s)"),
        VOLUME_TRIPLET("ensman_cooling", 980000.0, 8, "cooling sphere (s)"),
        VOLUME_TRIPLET("equilibrium_sphere", 0.2, 8, "equilibrium sphere"),
        VOLUME_TRIPLET("subcritical_shock", 38300, 8, "subcritical shock (s)"),
        VOLUME_TRIPLET("supercritical_shock", 7500, 8, "supercritical shock (s)"),
        VOLUME_TRIPLET("radiating_blast", 22000, 8, "radiating blast (s)"),
        VOLUME_TRIPLET("marshak", 1, 12, "Marshak wave"),
        VOLUME_TRIPLET("gaussian_pulse", 0.2, 16, "Gaussian pulse"),
        VOLUME_TRIPLET("radiation_front", 0.15, 16, "streaming front"),
        VOLUME_TRIPLET("radiation", 0.05, 8, "moving material exchange"),
#undef VOLUME_TRIPLET
#define RADIATION_TRIPLET(key, time, width, description) \
        {key "_m1", time, {width, 1}, runLiteratureRadiation, "M1 " description}, \
        {key "_m2", time, {width, 1}, runLiteratureRadiation, "M2 " description}, \
        {key "_m3", time, {width, 1}, runLiteratureRadiation, "M3 " description}
        RADIATION_TRIPLET("emitting_sphere", 4, 64, "homogeneous emitter in vacuum"),
        RADIATION_TRIPLET("su_olson", 10, 240, "Su-Olson source slab"),
#define PLANAR_RADIATION(key, time, width, description) \
        RADIATION_TRIPLET(key, time, width, description), \
        {key "_m4", time, {width, 1}, runLiteratureRadiation, "M4 " description}
        PLANAR_RADIATION("crossing_beams", 6, 32, "crossing beams in vacuum"),
        PLANAR_RADIATION("single_shadow", 1.2, 48, "single beam shadow"),
        PLANAR_RADIATION("double_shadow", 1.2, 48, "two beam shadow"),
        PLANAR_RADIATION("line_source", 1, 16, "scattering line source"),
#undef PLANAR_RADIATION
        RADIATION_TRIPLET("advected_pulse", 4.8e-5, 128, "advected radiation pulse (s)"),
        RADIATION_TRIPLET("pressure_tube", 3.177e-6, 128, "radiation pressure tube (s)"),
        RADIATION_TRIPLET("radiative_acoustic", 7.5, 64, "radiation-modified sound wave"),
        RADIATION_TRIPLET("dusty_shell", 0.125, 96, "radiation-driven shell (sound crossings)"),
#undef RADIATION_TRIPLET
        {"radiation_hydro_3d", 0.025, {8, kHydro.order}, runRadiationHydro,
            "periodic Euler and M1 on independent AMR meshes"},
        {"radiation_front", 0.15, kSlab, runFront, "periodic M1 streaming front"},
        {"marshak", 1, kSlab, runMarshak, "boundary-driven M1 radiation and stationary material"},
        {"marshak_m2", 1, kSlab, runMarshakM2, "boundary-driven M2 radiation and stationary material"},
        {"marshak_m3", 1, kSlab, runMarshakM3, "boundary-driven M3 radiation and stationary material"},
        {"marshak_m4", 1, kSlab, runMarshakM4, "boundary-driven M4 radiation and stationary material"},
        {"gaussian_diffusion_m1", 0.2, {32, 1}, runPeriodicRadiation, "M1 3D scattering Gaussian"},
        {"gaussian_diffusion_m2", 0.2, {32, 1}, runPeriodicRadiation, "M2 3D scattering Gaussian"},
        {"gaussian_diffusion_m3", 0.2, {32, 1}, runPeriodicRadiation, "M3 3D scattering Gaussian"},
        {"gaussian_diffusion_m4", 0.2, {32, 1}, runPeriodicRadiation, "M4 3D scattering Gaussian"},
        {"streaming_front_m1", 0.2, {128, 1}, runPeriodicRadiation, "M1 streaming step"},
        {"streaming_front_m2", 0.2, {128, 1}, runPeriodicRadiation, "M2 streaming step"},
        {"streaming_front_m3", 0.2, {128, 1}, runPeriodicRadiation, "M3 streaming step"},
        {"streaming_front_m4", 0.2, {128, 1}, runPeriodicRadiation, "M4 streaming step"},
        {"streaming_wave_m1", 0.2, {64, 1}, runPeriodicRadiation, "M1 oblique streaming wave"},
        {"streaming_wave_m2", 0.2, {64, 1}, runPeriodicRadiation, "M2 oblique streaming wave"},
        {"streaming_wave_m3", 0.2, {64, 1}, runPeriodicRadiation, "M3 oblique streaming wave"},
        {"streaming_wave_m4", 0.2, {64, 1}, runPeriodicRadiation, "M4 oblique streaming wave"},
        {"ensman_heating_m1", 1.6e5, {80, 1}, runEnsman, "M1 Ensman heating sphere (s)"},
        {"ensman_heating_m2", 1.6e5, {80, 1}, runEnsman, "M2 Ensman heating sphere (s)"},
        {"ensman_heating_m3", 1.6e5, {80, 1}, runEnsman, "M3 Ensman heating sphere (s)"},
        {"ensman_cooling_m1", 9.8e5, {80, 1}, runEnsman, "M1 Ensman cooling sphere (s)"},
        {"ensman_cooling_m2", 9.8e5, {80, 1}, runEnsman, "M2 Ensman cooling sphere (s)"},
        {"ensman_cooling_m3", 9.8e5, {80, 1}, runEnsman, "M3 Ensman cooling sphere (s)"},
        {"equilibrium_sphere_m1", 0.2, {64, 1}, runEnsman, "M1 steady Gaussian light source"},
        {"equilibrium_sphere_m2", 0.2, {64, 1}, runEnsman, "M2 steady Gaussian light source"},
        {"equilibrium_sphere_m3", 0.2, {64, 1}, runEnsman, "M3 steady Gaussian light source"},
        {"subcritical_shock_m1", 38300, {32, 1}, runEnsman, "M1 subcritical wall shock (s)"},
        {"subcritical_shock_m2", 38300, {32, 1}, runEnsman, "M2 subcritical wall shock (s)"},
        {"subcritical_shock_m3", 38300, {32, 1}, runEnsman, "M3 subcritical wall shock (s)"},
        {"supercritical_shock_m1", 7500, {32, 1}, runEnsman, "M1 supercritical wall shock (s)"},
        {"supercritical_shock_m2", 7500, {32, 1}, runEnsman, "M2 supercritical wall shock (s)"},
        {"supercritical_shock_m3", 7500, {32, 1}, runEnsman, "M3 supercritical wall shock (s)"},
        {"radiating_blast_m1", 22000, {64, 1}, runEnsman, "M1 radiating blast (s)"},
        {"radiating_blast_m2", 22000, {64, 1}, runEnsman, "M2 radiating blast (s)"},
        {"radiating_blast_m3", 22000, {64, 1}, runEnsman, "M3 radiating blast (s)"},
        {"gaussian_pulse", 0.2, kPulse, runGaussian, "P1 scattering with exact telegraph solution"},
        {"gaussian_pulse_m0", 0.2, kPulse, runPn, "M0 isotropic scattering with P1 comparison"},
        {"gaussian_pulse_p0", 0.2, kPulse, runPn, "P0 isotropic scattering with P1 comparison"},
        {"gaussian_pulse_m1", 0.2, kPulse, runGaussianM1, "M1 scattering with P1 comparison"},
        {"gaussian_pulse_m2", 0.2, kPulse, runGaussianM2, "M2 scattering with P1 comparison"},
        {"gaussian_pulse_m3", 0.2, kPulse, runGaussianM3, "M3 scattering with P1 comparison"},
        {"gaussian_pulse_m4", 0.2, kPulse, runGaussianM4, "M4 scattering with P1 comparison"},
        {"gaussian_pulse_pN", 0.2, kPulse, runPn, "Slab P_N scattering (degree >=1, AMR only CPU P1)"},
        {"gaussian_pulse_3d_m0", 0.2, {16, 1}, runPn, "Cartesian M0 stationary pulse"},
        {"gaussian_pulse_3d_p0", 0.2, {16, 1}, runPn, "Cartesian P0 stationary pulse"},
        {"gaussian_pulse_3d_pN", 0.2, {16, 1}, runPn, "Cartesian P_N scattering (degree >=1, AMR only CPU P1)"},
        {"radiation_3d_m0", 0.05, {8, 1}, runPn, "Cartesian M0 stationary gas exchange"},
        {"radiation_3d_p0", 0.05, {8, 1}, runPn, "Cartesian P0 stationary gas exchange"},
        {"radiation_m0", 0.05, {kExchange.width, kPulse.order}, runPn,
            "Gray M0 local energy exchange with stationary material"},
        {"radiation_p0", 0.05, {kExchange.width, kPulse.order}, runPn,
            "Gray P0 local energy exchange with stationary material"},
        {"radiation_pN", 0.05, {kExchange.width, kPulse.order}, runPn,
            "Gray slab P_N moving material exchange (degree >=1, AMR only CPU P1)"},
        {"radiation_m1", 0.05, kExchange, runRadiationM1,
            "M1 transport and moving material exchange"},
        {"radiation_m2", 0.05, {kExchange.width, kPulse.order}, runRadiationM2,
            "M2 transport and moving material exchange"},
        {"radiation_m3", 0.05, {kExchange.width, kPulse.order}, runRadiationM3,
            "M3 transport and moving material exchange"},
        {"radiation_m4", 0.05, {kExchange.width, kPulse.order}, runRadiationM4,
            "M4 transport and moving material exchange"},
        {"fld_euler", 0.1, {8, kHydro.order}, runFldEuler, "3D periodic Euler with optically thick gray or multigroup FLD"},
        {"radiation_fld", 0.05, {16, 1}, runFld,
            "3D FLD, periodic or reflecting (adaptive CPU multigroup)"},
        {"mcfld", 0.6, {8, 1}, runMcfld,
            "3D gray IMC and ordinary diffusion (box light-crossing times)"},
        {"radiation_diffusion", 0.05, kDiffusion, runDiffusion, "optically thick M1 cosine mode"},
#ifdef OCTOII_BUILD_MMS
        {"mms_hydro", 0.05, {16, 3}, runMms<mms::Mode::hydro>, "manufactured Euler solution"},
        {"mms_radiation", 0.05, {16, 3}, runMms<mms::Mode::radiation>, "manufactured M1 solution"},
        {"mms_coupled", 0.05, {16, 3}, runMms<mms::Mode::coupled>,
            "manufactured radiation hydrodynamics"},
#endif
    };

    namespace detail = catalog_detail;
    using detail::Modes;

    // These are possible distributed dispatch paths, not a guarantee that a
    // particular choice of method, refinement or backend runs on two sites.
    enum class Route {
        none, patches, nohWall, nohCorner, leblanc, airTube, acoustic, fixedHydro, fixedMHD,
        periodicDG, radiationFV, diffusionDG, fixedBenchmark, fld, mcfld, uniform
    };

    struct Capability {
        std::string_view driver;
        Modes modes{};
        Route route = Route::none;
        bool noh() const {
            return route == Route::nohWall || route == Route::nohCorner;
        }
        bool distributedAmr() const {
            return route == Route::patches || route == Route::periodicDG || noh() ||
                route == Route::leblanc || route == Route::airTube || route == Route::acoustic ||
                route == Route::fixedHydro || route == Route::fixedMHD || route == Route::radiationFV ||
                route == Route::diffusionDG || route == Route::fixedBenchmark ||
                route == Route::fld || route == Route::mcfld;
        }
    };

    constexpr std::string_view gravityModes[]{"multipole", "periodic",
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        "composite",
#endif
#ifdef OCTOII_JAMES
        "james",
#endif
    };
    constexpr std::string_view profileModes[]{"multipole",
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        "composite",
#endif
#ifdef OCTOII_JAMES
        "james",
#endif
        "smooth",
    };
    constexpr auto isolatedModes = Modes(profileModes).first(std::size(profileModes) - 1);

    constexpr Route staticRoute = detail::staticGravityEnabled ? Route::fixedBenchmark : Route::none;
    constexpr Capability staticGravity{"runGravity", gravityModes, staticRoute};

    bool campaign(Problem const &p) {
        return p.solve == runPeriodicRadiation || p.solve == runEnsman ||
            p.solve == runLiteratureRadiation || p.solve == runVolumeRadiation ||
            p.solve == runMcfld || p.solve == runFld || p.solve == runGrRad;
    }

    std::string_view defaultMomentAlias(Problem const &p) {
        std::string_view const key = p.name;
        return key.ends_with("_m1") && campaign(p) ? key.substr(0, key.size() - 3) : std::string_view{};
    }

    Capability describe(Problem const &p, std::string_view requested = {}) {
        std::string_view const name = p.name;
        if (p.solve == runHydro) {
            bool const patches = detail::planarHydro(name) || name == "sod_3d" || name == "sedov_3d";
            return {"runHydro", p.supportsSRHD ? Modes(detail::hydro) : Modes(detail::newtonian),
                patches ? Route::patches :
                (name == "noh" || name == "rayleigh_taylor") ? Route::fixedHydro : Route::none};
        }
        if (p.solve == runMHD)
            return {"runMHD", {}, name == "mhd_rotor_3d" ? Route::periodicDG :
                detail::fixedMHD(name) ? Route::fixedMHD : detail::finiteVolumeMHD(name) ? Route::none : Route::patches};
        if (p.solve == runAmrGravity)
            return {"runAmrGravity", detail::cosmology, Route::patches};
        if (p.solve == runLiteratureGravity) {
            if (detail::gravityPatches(name))
                return {"runLiteratureGravity", {}, Route::patches};
            if (detail::staticGravityCase(name))
                return {"runLiteratureGravity", detail::supportsSmoothGravity(name) ?
                    Modes(profileModes) : isolatedModes, staticRoute};
            if (name == "synchronized_binary")
                return {"runLiteratureGravity", detail::binary};
            return {"runLiteratureGravity", p.finalTime == 0 ? Modes(isolatedModes) : Modes{}};
        }
        if (p.solve == runLiteratureHydro) {
            auto const route = (name == "implosion" || name == "double_mach" || name == "keplerian_disk") ?
                Route::fixedHydro :
                name == "noh_wall" ? Route::nohWall :
                name == "noh_corner" ? Route::nohCorner :
                name == "leblanc" ? Route::leblanc :
                detail::airTube(name) ? Route::airTube :
                detail::acoustic(name) ? Route::acoustic :
                detail::advectedAir(name) ? Route::periodicDG : Route::none;
            return {"runLiteratureHydro", detail::newtonian, route};
        }
        if (p.solve == runVolumeHydro)
            return {"runVolumeHydro", detail::newtonian, detail::fixedVolume(name) ? Route::fixedHydro :
                detail::volumeEuler(name) ? Route::periodicDG : Route::none};
        if (p.solve == runVolumeRadiation)
            return {"runVolumeRadiation", detail::radiationModes(name),
                detail::volumeMomentFV(name) ? Route::radiationFV : Route::none};
        if (p.solve == runLiteratureRadiation)
            return {"runLiteratureRadiation", detail::radiationModes(name),
                detail::literatureFV(name) ? Route::radiationFV : Route::none};
        if (p.solve == runFldEuler) return {"runFldEuler", fldEulerModes, Route::patches};
        if (p.solve == runRadiationHydro)
            return {"runRadiationHydro", {}, Route::patches};
        if (p.solve == runPeriodicRadiation) return {"runPeriodicRadiation", {}, Route::patches};
        if (p.solve == runFront) return {"runFront", {}, Route::patches};
#define RADIATION_FV_DRIVER(fn) if (p.solve == fn) return {#fn, {}, Route::radiationFV}
        RADIATION_FV_DRIVER(runGaussian);
        RADIATION_FV_DRIVER(runGaussianM1);
        RADIATION_FV_DRIVER(runGaussianM2);
        RADIATION_FV_DRIVER(runGaussianM3);
        RADIATION_FV_DRIVER(runGaussianM4);
        RADIATION_FV_DRIVER(runRadiationM1);
        RADIATION_FV_DRIVER(runRadiationM2);
        RADIATION_FV_DRIVER(runRadiationM3);
        RADIATION_FV_DRIVER(runRadiationM4);
        RADIATION_FV_DRIVER(runMarshak);
        RADIATION_FV_DRIVER(runMarshakM2);
        RADIATION_FV_DRIVER(runMarshakM3);
        RADIATION_FV_DRIVER(runMarshakM4);
#undef RADIATION_FV_DRIVER
        if (p.solve == runPn)
            return {"runPn", {}, detail::fixedPn(name, requested) ? Route::radiationFV : Route::none};
        if (p.solve == runDiffusion) return {"runDiffusion", {}, Route::diffusionDG};
        if (p.solve == runMcfld)
            return {"runMcfld", detail::mcfld, Route::mcfld};
        if (p.solve == runFld)
            return {"runFld", detail::fldModes, Route::fld};
        if (p.solve == runGrRad)
            return {"runGrRad", detail::grrad, Route::uniform};
        if (name.starts_with("mms_"))
            return {"runMms", {}, Route::fixedBenchmark};
        if (name == "nuclear_burn")
            return {"runNuclearBurn", {}, detail::parcelEnabled ? Route::fixedBenchmark : Route::none};
        // Drivers without an explicit mode or distributed AMR entry point.
#define LOCAL_DRIVER(fn) if (p.solve == fn) return {#fn}
        if (p.solve == runEnsman)
            return {"runEnsman", {}, detail::ensmanFV(name) ? Route::radiationFV : Route::none};
#ifdef OCTOII_DWD
        LOCAL_DRIVER(runDwd);
#endif
        LOCAL_DRIVER(runFoCcz4);
        LOCAL_DRIVER(runGrhdPoisson);
        LOCAL_DRIVER(runKerrSchild);
        LOCAL_DRIVER(runLinearGr);
        LOCAL_DRIVER(runLinearGrHydro);
        LOCAL_DRIVER(runSchwarzschildPuncture);
        LOCAL_DRIVER(runTov);
        LOCAL_DRIVER(runValencia);
#undef LOCAL_DRIVER
        throw std::logic_error("Missing driver declaration for " + std::string(name));
    }

    Problem const *findProblem(std::string_view name) {
        for (auto const &p : catalog) {
            std::string_view const key = p.name;
            if (key.ends_with("_pN")) {
                if (detail::matchesDegree(key, name))
                    return &p;
            } else if (name == key || (!name.empty() && defaultMomentAlias(p) == name)) {
                return &p;
            }
        }
        return nullptr;
    }

    void writeRecord(std::string_view name, Capability cap, Mesh mesh = {},
        std::string_view momentAlias = {}) {
        auto &out = std::cout;
        bool const available = mesh.width != 0;
        out << R"({"name":)" << std::quoted(name) << R"(,"driver":)" << std::quoted(cap.driver)
            << R"(,"available":)" << (available ? "true" : "false")
            << R"(,"distributed_amr":)" << (cap.distributedAmr() ? "true" : "false")
            << R"(,"distributed_amr_layouts":)";
        if (cap.route == Route::mcfld || cap.route == Route::fixedHydro || cap.route == Route::fixedMHD)
            out << R"(["octree"])";
        else if (cap.distributedAmr())
            out << (cap.route == Route::diffusionDG ? R"(["patch"])" : R"(["patch","octree"])");
        else
            out << "[]";
        if (available)
            out << R"(,"default_width":)" << mesh.width << R"(,"default_order":)" << mesh.order;
        out << R"(,"modes":[)";
        char const *separator = "";
        for (auto mode : cap.modes) {
            out << separator << std::quoted(mode);
            separator = ",";
        }
        out << R"(],"aliases":[)";
        separator = "";
        auto const alias = [&](std::string_view value) {
            out << separator << std::quoted(value);
            separator = ",";
        };
        for (auto const &entry : detail::aliases)
            if (name == entry.name)
                alias(entry.alias);
        if (!momentAlias.empty())
            alias(momentAlias);
        if (name.size() > 6 && name.substr(name.size() - 6, 3) == "_3d" &&
            detail::graySuffix(name.substr(name.size() - 3))) {
            std::string alternate(name);
            std::rotate(alternate.end() - 6, alternate.end() - 3, alternate.end());
            alias(alternate);
        }
        out << ']';
        if (name.ends_with("_pN")) {
            out << R"(,"degree_min":1,"degree_placeholder":"N")";
            if (cap.distributedAmr())
                out << R"(,"distributed_amr_degrees":[1],"distributed_amr_backends":["cpu"])";
        }
        out << '}';
    }

}    // namespace

void printCatalog() {
    // Stream only compiled identifiers. No solver startup, owner discovery or option broadcast.
    auto &out = std::cout;
    out << R"({"schema":1,"build":{"nuclear_network":)";
#ifdef OCTOII_NUCLEAR
    out << std::quoted(nuclear::name);
#else
    out << R"("off")";
#endif
    out << R"(,"features":[)";
    char const *separator = "";
    [[maybe_unused]] auto const feature = [&](std::string_view key) {
        out << separator << std::quoted(key);
        separator = ",";
    };
#ifdef OCTOII_BUILD_MMS
    feature("OCTOII_BUILD_MMS");
#endif
#ifdef OCTOII_NUCLEAR
    feature("OCTOII_NUCLEAR");
#endif
#ifdef OCTOII_HELMHOLTZ
    feature("OCTOII_HELMHOLTZ");
#endif
#ifdef OCTOII_CUDA
    feature("OCTOII_CUDA");
#endif
#ifdef OCTOII_JAMES
    feature("OCTOII_JAMES");
#endif
#ifdef OCTOII_POISSON_FFTW
    feature("OCTOII_POISSON_FFTW");
#endif
#ifdef OCTOII_GRAVITY_FFTW
    feature("OCTOII_GRAVITY_FFTW");
#endif
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    feature("OCTOII_DISTRIBUTED_GRAVITY");
#endif
#ifdef OCTOII_DISTRIBUTED_2LPT
    feature("OCTOII_DISTRIBUTED_2LPT");
#endif
    out << R"(]},"distributed_amr_basis":"dispatch","normalize_hyphens":true,)"
           R"("mode_aliases":{"mms":{)"
           R"("default":"mms_coupled","ader_default":"mms_hydro","modes":{)";
    separator = "";
    for (auto mode : detail::mms) {
        out << separator << std::quoted(mode) << ":\"mms_" << mode << '"';
        separator = ",";
    }
    out << R"(}}},"problems":[)";
    writeRecord("dark_matter", {"runDarkMatter", detail::particleModes, Route::fixedBenchmark}, {32, 2});
    out << ',';
    writeRecord("gravity", staticGravity, {32, 2});
    out << ',';
    writeRecord("scf", {"runScf", detail::stellar}, {32, 4});
    for (auto const &p : catalog) {
        out << ',';
        writeRecord(p.name, describe(p), p.mesh, defaultMomentAlias(p));
    }
    // Keep disabled build variants visible without adding callable entries.
#ifndef OCTOII_BUILD_MMS
    for (auto mode : detail::mms) {
        out << ',';
        writeRecord("mms_" + std::string(mode), {"runMms"});
    }
#endif
#ifndef OCTOII_NUCLEAR
    out << ',';
    writeRecord("nuclear_burn", {"runNuclearBurn"});
#endif
#ifndef OCTOII_POISSON_FFTW
    for (auto name : {"grhd_poisson_2d", "grhd_poisson_3d", "grhd_svt", "grhd_svt_2d", "grhd_svt_3d"}) {
        out << ',';
        writeRecord(name, {"runGrhdPoisson"});
    }
#endif
    out << "]}\n";
}

bool isMHD(std::string name) {
    std::replace(name.begin(), name.end(), '-', '_');
    for (auto const &problem : catalog) {
        if (name == problem.name) {
            return problem.solve == runMHD;
        }
    }
    return false;
}

void list() {
    std::puts("problem                    t_end   width  order  description");
    std::puts("dark_matter                1          32      2  periodic collisionless particles");
    std::puts("gravity                    static     32      2  2-D or 3-D Poisson gravity");
    std::puts("scf                        static     32      4  single or binary stellar equilibrium");
    for (auto const& p : catalog) {
        if (p.finalTime == 0) {
            std::printf("%-26s static  %5d %6d  %s\n", p.name, p.mesh.width, p.mesh.order, p.description);
            continue;
        }
        std::printf("%-26s %-7g %5d %6d  %s%s\n", p.name, p.finalTime, p.mesh.width, p.mesh.order,
            p.description, p.supportsSRHD ? " (optional --run.mode=srhd)" : "");
    }
}

void run(Options const& options) {
    std::string name = detail::normalize(options.run.problem);
#ifdef OCTOII_DWD
    if (name == "dwd_merger") {
        detail::checkInterval(name, options.checkpoint.interval);
        if (!options.run.mode.empty() || options.amr.distributed || options.amr.levels ||
            options.grid.omega.rotating() || options.grid.scale.enabled() ||
            options.hydro.integrator != "rk" || options.hydro.reconstruction != "modal" ||
            options.reacting() || options.gravity.darkMatter || !options.checkpoint.restart.empty())
            throw std::invalid_argument("Use dwd.* settings for the Double_Det driver");
        auto const &p = *findProblem(name);
        return p.solve({name, options.run.finalTime ? options.run.finalTime : p.finalTime,
            dwd::input.width, kHydro.order, true, 0, options.checkpoint.restart, dwd::input.checkpoint});
    }
#endif
    bool const useNodal = options.hydro.nodal();
    if (useNodal) checkNodalHydro(options, name);
    bool const mmsAlias = name == "mms";
    if (mmsAlias) {
        detail::checkMode(name, options.run.mode, detail::mms);
        name += "_" + (options.run.mode.empty() ?
            std::string(options.hydro.integrator == "ader" ? "hydro" : "coupled") : options.run.mode);
    }
    bool const requestedMesh = options.amr.levels > 0 || options.amr.layout == "octree";
    if (requestedMesh)
        detail::checkBenchmarkBuild(name);
    bool const cosmology = name == "cosmology_3d";
    bool const volume = name == "sod_3d" || name == "sedov_3d" || cosmology;
    if (options.grid.omega.rotating() && (!volume || options.grid.boxLength != 1)) {
        throw std::invalid_argument(
            "Nonzero grid.omega requires a 3D AMR problem on the unit cube (sod_3d or sedov_3d)");
    }
    if (options.hydro.species && (name == "gravity" || name == "dark_matter" || name == "scf")) {
        throw std::invalid_argument("hydro.species requires hydrodynamics");
    }
    if (options.hydro.weno() && (name == "dark_matter" || name == "gravity" || name == "scf")) {
        throw std::invalid_argument("WENO requires a transport problem");
    }
    if (name == "dark_matter") {
        if (options.gravity.darkMatter) {
            throw std::invalid_argument("gravity.darkMatter requires an AMR gas problem");
        }
        if (requestedMesh)
            detail::checkBenchmark(name, options);
        else
            detail::checkMode(name, options.run.mode, detail::particles);
        runDarkMatter(options);
        return;
    }
    if (options.gravity.solver == gravity::Method::treepm && !options.gravity.darkMatter)
        throw std::invalid_argument("TreePM requires dark matter particles");
    bool const selfGravity = options.gravity.selfGravity || options.gravity.darkMatter;
    abel_frame::checkExpansion(options, volume, selfGravity);
    auto const *problem = findProblem(name);
    auto const cap = problem ? describe(*problem, name) : name == "gravity" ? staticGravity : Capability{};
    bool const fixedMhdCase = cap.route == Route::fixedMHD;
    bool const fvMHD = detail::finiteVolumeMHD(name);
    bool const mhd = problem && problem->solve == runMHD;
    bool const patchMHD = mhd && !fixedMhdCase && !fvMHD &&
        (options.hydro.magneticDiffusivity > 0 || (name != "alfven_wave" && name != "orszag_tang"));
    bool const coupled = name == "radiation_hydro_3d";
    bool const movingFld = problem && problem->solve == runFldEuler;
    // MCFLD has its own cell-centered octree and composite diffusion solve.
    bool const adaptive = name != "mcfld" && (coupled || movingFld || patchMHD || volume || requestedMesh);
    bool const fixedBenchmark = adaptive && cap.route == Route::fixedBenchmark;
    bool const relativisticGas = name.starts_with("grhd_") || name.starts_with("grmhd_");
    bool const puncture = name == "schwarzschild_puncture";
    bool const blackHole = name == "schwarzschild" || name == "kerr" || puncture;
    bool const linearGr = name == "linear_gr_wave" || name == "linear_gr_source";
    bool const spacetime = name == "gauge_wave" || blackHole || relativisticGas || linearGr;
    bool const star = name == "grhd_tov" || name == "grmhd_tov" || name == "grhd_rotating_star";
    if (relativisticGas && options.hydro.eos != "ideal" && !(star && options.hydro.eos == "bsk24")) {
        throw std::invalid_argument(name + (star ? " requires ideal or bsk24" : " requires an ideal gas"));
    }
    if (spacetime && adaptive) {
        throw std::invalid_argument(name + " requires a uniform Cartesian grid");
    }
    if (spacetime && !star && !blackHole && options.grid.boxLength != 1) {
        throw std::invalid_argument(name + " requires a unit domain");
    }
    bool const ader = !spacetime && options.hydro.integrator == "ader";
    bool const gravityProblem = detail::gravityPatches(name);
    bool const gravity = (adaptive && gravityProblem) || selfGravity;
    bool const diffusion = name == "radiation_fld" || name == "fld";
    bool const radiationFV = adaptive && cap.route == Route::radiationFV;
    bool const periodicDG = adaptive && cap.route == Route::periodicDG;
    bool const radiation = diffusion || radiationFV || name == "radiation_front" ||
        name.starts_with("streaming_front") || name.starts_with("streaming_wave") ||
        name.starts_with("gaussian_diffusion");
    bool const planar = detail::planarHydro(name);
    abel_frame::checkSource(options, planar, volume, cosmology);
    // Zero levels retain the uniform reference, which has no octree or restart.
    bool const noh = cap.noh() && options.amr.levels > 0;
    bool const corner = noh && cap.route == Route::nohCorner;
    bool const leblanc = cap.route == Route::leblanc && options.amr.levels > 0;
    bool const airTube = cap.route == Route::airTube && options.amr.levels > 0;
    bool const acoustic = cap.route == Route::acoustic && options.amr.levels > 0;
    bool const boundaryFV = noh || leblanc || airTube || acoustic;
    bool const fixedHydro = adaptive && cap.route == Route::fixedHydro;
    bool const fixedMHD = adaptive && fixedMhdCase;
    bool const distributedSolver = boundaryFV || fixedHydro || fixedMHD || periodicDG || radiationFV || fixedBenchmark ||
        cap.route == Route::fld || cap.route == Route::mcfld ||
        cap.route == Route::uniform || (adaptive && (cap.route == Route::patches || cap.route == Route::diffusionDG)) ||
        (name == "gravity" && (options.gravity.solver == gravity::Method::fft ||
            options.gravity.solver == gravity::Method::p3m ||
            (options.gravity.solver == gravity::Method::multigrid &&
                (options.run.mode.empty() || options.run.mode == "multipole"))));
    // Resident solvers can also resume a distributed checkpoint on a single owner.
    bool const residentCoupled = coupled && options.amr.distributed;
    bool const residentFld = cap.route == Route::fld && detail::residentFld(options);
    bool const resident = residentCoupled || residentFld || movingFld;
    if (options.amr.distributed && (!distributedSolver ||
            amr::distributed::sites() < (resident ? 1u : 2u))) {
        throw std::invalid_argument(
            "Distributed AMR requires a patch problem and at least two HPX localities");
    }
    if (fixedBenchmark) {
        detail::checkBenchmark(name, options);
    } else if (gravity) {
        bool const helmholtz = options.hydro.eos == "helmholtz" && volume && !cosmology;
        if ((!volume && !(adaptive && gravityProblem)) || (!helmholtz && options.hydro.eos != "ideal") ||
            options.grid.omega.rotating() || (cosmology ? options.run.mode != "2lpt" :
                !options.run.mode.empty() && !((helmholtz || options.abel.hydro) &&
                    options.run.mode == "newtonian")))
            throw std::invalid_argument("AMR gravity requires nonrotating 3D Newtonian hydro");
    } else if (boundaryFV || fixedHydro) {
        detail::checkBoundaryFV(name, options);
    } else if (periodicDG || movingFld) {
        if (!options.amr.distributed && amr::distributed::sites() > 1) {
            throw std::invalid_argument(name + " requires amr.distributed on multiple localities");
        }
    } else if (coupled) {
        if (options.grid.boxLength != 1 || options.hydro.eos != "ideal" ||
            !options.run.mode.empty() || options.reacting() || options.radiation.grouped()) {
            throw std::invalid_argument("Independent AMR requires gray M1 and ideal gas on the unit cube");
        }
        if (!residentCoupled && amr::distributed::sites() > 1) {
            throw std::invalid_argument("Multiple radiation_hydro_3d localities require --amr.distributed=true");
        }
        if (residentCoupled && (options.amr.batchCycles || options.amr.partition != AmrPartition::level)) {
            throw std::invalid_argument("Coupled AMR requires amr.batchCycles=0 and amr.partition=level");
        }
        if (options.hydro.gamma != 5.0 / 3.0)
            throw std::invalid_argument("Coupled AMR requires --hydro.gamma=5/3");
    } else if (adaptive && cap.route == Route::diffusionDG) {
        detail::checkDiffusionDG(name, options);
    } else if (adaptive && radiation) {
        detail::checkRadiationMode(options, residentFld, radiationFV || diffusion ? problem->name : "");
        if (radiationFV) {
            if (problem->solve == runVolumeRadiation || problem->solve == runLiteratureRadiation ||
                problem->solve == runEnsman)
                name = problem->name;
            detail::checkRadiationFV(name, options, problem->solve == runPn);
        }
    } else if (mhd) {
        if (ader && !adaptive) {
            throw std::invalid_argument("MHD ADER requires periodic patches");
        }
        if (adaptive && fvMHD && !fixedMHD) {
            throw std::invalid_argument("MHD AMR requires a verified tube or periodic problem");
        }
    } else if (adaptive && options.run.mode == "srhd") {
        if ((!planar && !volume) || options.hydro.eos != "ideal" || ader || options.grid.omega.rotating()) {
            throw std::invalid_argument("SRHD AMR requires stationary periodic hydro and RK");
        }
    } else if (adaptive || (ader && name != "mms_hydro")) {
        if ((ader && options.hydro.eos != "ideal") || options.run.mode == "srhd" ||
            (!volume && !planar)) {
            throw std::invalid_argument("AMR and ADER require periodic Newtonian ideal gas hydro");
        }
    }
    if (options.hydro.eos == "helmholtz") {
#ifndef OCTOII_HELMHOLTZ
        throw std::invalid_argument("Helmholtz EOS disabled. Configure with OCTOII_HELMHOLTZ=ON");
#else
        if ((!options.run.mode.empty() && options.run.mode != "newtonian") ||
            (!planar && !volume) || options.grid.omega.rotating()) {
            throw std::invalid_argument(
                "Helmholtz requires Newtonian sod, sedov, sod_3d, sedov_3d, kelvin_helmholtz or gresho");
        }
#endif
    }
    if (name == "scf" || name == "gravity") detail::checkInterval(name, options.checkpoint.interval);
    if (name == "scf") {
        detail::checkMode(name, options.run.mode, detail::stellar);
        runScf(options);
        return;
    }
    if (name == "gravity") {
        detail::checkMode(name, options.run.mode, gravityModes);
        runGravity(options);
        return;
    }
    if (ader && name.starts_with("mms_") && name != "mms_hydro") {
        throw std::invalid_argument("MMS with ADER requires hydro mode");
    }
    bool const mms = name.starts_with("mms_");
#ifndef OCTOII_BUILD_MMS
    if (mms) {
        throw std::invalid_argument(
            "MMS support is disabled. Configure with OCTOII_BUILD_MMS=ON");
    }
#endif
    if (problem) {
        auto const &p = *problem;
        bool const periodic = p.solve == runPeriodicRadiation;
        bool const volumeRad = p.solve == runVolumeRadiation;
        bool const literatureHydro = p.solve == runLiteratureHydro || p.solve == runVolumeHydro;
        bool const literatureGravity = p.solve == runLiteratureGravity;
        bool const campaignCase = campaign(p);
        std::string_view const key = p.name;
        bool const pn = p.solve == runPn;
        if (p.solve == runGrRad && !options.run.mode.empty() &&
            std::ranges::find(cap.modes, options.run.mode) == cap.modes.end()) {
            // Use the solver's parser for alternate integer spellings and its degree diagnostics.
            auto const method = grrad::detail::parseMode(options.run.mode);
            auto const canonical = std::string(method.spectral ? "groups_" : "") +
                (method.pn ? "p" : "m") + std::to_string(method.degree);
            detail::checkMode(name, canonical, cap.modes);
        } else if (!mmsAlias) {
            detail::checkMode(name, options.run.mode, cap.modes);
        }
        if (options.hydro.species && !gravity && (fixedHydro || p.solve != runHydro)) {
            throw std::invalid_argument("hydro.species is unavailable for " + name);
        }
        if ((radiationFV || p.solve == runHydro || p.solve == runMHD) && options.grid.boxLength != 1) {
            throw std::invalid_argument(name + " requires --grid.boxLength=1");
        }
        bool const srhd = p.supportsSRHD && options.run.mode == "srhd";
        if (srhd && !(options.hydro.gamma > 1 && options.hydro.gamma <= 2)) {
            throw std::invalid_argument("SRHD requires 1 < hydro.gamma <= 2");
        }
        auto const selected = pn ? std::string_view(name) : key;
        Mesh const mesh = fixedBenchmark ? detail::benchmarkMesh(name) : p.mesh;
        int const defaultOrder = radiationFV || fixedMHD ? 1 : (gravity || periodicDG) ? kHydro.order : mesh.order;
        Run const request{selected, options.run.finalTime ? options.run.finalTime : p.finalTime,
            options.grid.cellsPerAxis ? options.grid.cellsPerAxis : mesh.width,
            options.grid.order ? options.grid.order : (useNodal ? kNodalOrder : defaultOrder),
            options.output.enabled, options.output.interval,
            options.checkpoint.restart, options.checkpoint.interval, srhd,
            options.hydro.srhdSolver, options.hydro.integrator};
        if (!std::isfinite(request.finalTime) || (p.finalTime && request.finalTime <= 0) ||
            request.order < 1 || request.width < 1) {
            throw std::invalid_argument("Invalid end time, order or grid width");
        }
        if (fixedMHD) {
            detail::checkFixedMHD(name, options, request, p.finalTime);
        } else if (fixedHydro) {
            detail::checkFixedHydro(name, options, request, p.finalTime);
        } else if (periodicDG) {
            detail::checkPeriodicDG(name, options, request, mhd);
        } else if (residentCoupled) {
            auto const &a = options.amr;
            int const lightWidth = a.radiationCellsPerAxis ? a.radiationCellsPerAxis : request.width;
            int const lightLevels = a.radiationLevels < 0 ? a.levels : a.radiationLevels;
            if (request.order != kHydro.order) {
                throw std::invalid_argument("Coupled AMR requires grid.order=3");
            }
            if (a.ratio < 2 || a.blockSize < 2 || a.blockSize % 2 || request.width % a.blockSize ||
                lightWidth % a.blockSize || !amr::fitsHierarchy<3>(request.width, a.levels) ||
                !amr::fitsHierarchy<3>(lightWidth, lightLevels)) {
                throw std::invalid_argument("Invalid coupled AMR base, block size or finest width");
            }
            int const smaller = std::min(request.width, lightWidth);
            int larger = std::max(request.width, lightWidth);
            while (larger > smaller && larger % a.ratio == 0) {
                larger /= a.ratio;
            }
            if (larger != smaller) {
                throw std::invalid_argument(
                    "Hydro and radiation base widths must differ by a power of the AMR ratio");
            }
        }
        // The two Sod jumps are at x=1/4 and 3/4. The initial quadrature
        // assumes each discontinuity lies on a base-cell boundary.
        if ((name == "sod" || name == "sod_3d" || (adaptive && name == "radiation_front")) && request.width % 4) {
            throw std::invalid_argument(name + " requires grid.cellsPerAxis divisible by four");
        }
        bool const grayDG = (p.solve == runRadiationM1 && options.radiation.grouped()) ||
            p.solve == runGaussianM2 || p.solve == runRadiationM2 ||
            p.solve == runGaussianM3 || p.solve == runRadiationM3 ||
            p.solve == runGaussianM4 || p.solve == runRadiationM4;
        bool const volumeP2 = volumeRad && request.order == 3 && !key.ends_with("_m4") &&
            (key.starts_with("crossing_beams_3d_") || key.starts_with("emitting_sphere_3d_"));
        if (volumeP2 && !options.run.mode.empty()) {
            throw std::invalid_argument("Cartesian order 3 requires the default radiation mode");
        }
        if (options.hydro.weno()) {
            bool const uniformRadiation = !adaptive && (grayDG || p.solve == runDiffusion ||
                p.solve == runGaussian || p.solve == runGaussianM1 || p.solve == runFront);
            if (!gravity && (fixedHydro || p.solve != runHydro) && !(p.solve == runMHD && !fvMHD) &&
                !coupled && !mms && !uniformRadiation && !volumeP2) {
                throw std::invalid_argument("WENO reconstruction is unavailable for " + name);
            }
        }
        if (radiationFV && request.order != 1) {
            throw std::invalid_argument(name + " AMR requires grid.order=1");
        }
        if (volumeRad && !radiationFV && (adaptive || request.width > 128)) {
            throw std::invalid_argument("Cartesian gray benchmarks require a uniform grid up to 128");
        }
        if (campaignCase && ((!volumeP2 && request.order != 1) || request.width < 4 ||
                (periodic && request.width > 128))) {
            throw std::invalid_argument(name + " requires order 1 and grid.cellsPerAxis " +
                (periodic ? "4-128" : "at least 4"));
        }
        if (literatureHydro && !periodicDG && (request.width < 4 || request.order > 2)) {
            throw std::invalid_argument(name + " requires width >= 4 and order 1 or 2");
        }
        if ((airTube || acoustic) && request.finalTime > p.finalTime) {
            throw std::invalid_argument(name + " AMR exceeds the benchmark final time");
        }
        if (leblanc && request.finalTime > p.finalTime) {
            throw std::invalid_argument("leblanc AMR requires final time at most 6");
        }
        if (boundaryFV || radiationFV) {
            detail::checkFVMesh(name, options, request.width, corner);
            if (noh && (corner ? request.finalTime > 3 : request.finalTime * literature_hydro::nohWallSpeed() > 1)) {
                throw std::invalid_argument(name + " AMR shock would leave the domain");
            }
        }
        if (!useNodal && !pn && !spacetime && !mms && !fvMHD && !campaignCase &&
            !literatureGravity && !literatureHydro && !fixedHydro && !fixedMHD && !radiationFV &&
            ((!adaptive && request.width != p.mesh.width) ||
                (grayDG ? request.order > 4 : request.order != p.mesh.order))) {
            throw std::invalid_argument(name + " requires grid.cellsPerAxis=" +
                std::to_string(p.mesh.width) + " and grid.order=" +
                (grayDG ? "1-4" : std::to_string(p.mesh.order)));
        }
        if (gravity && request.order != kHydro.order) {
            throw std::invalid_argument("AMR gravity requires third-order DG");
        }
        bool const snapshots = gravity || boundaryFV || periodicDG || movingFld ||
            (!fixedHydro && p.solve == runHydro) || (!fixedMHD && p.solve == runMHD);
        if ((!snapshots || fvMHD) && !resident && p.solve != runMcfld) {
            detail::checkInterval(name, request.checkpointInterval);
            if (!request.restart.empty()) throw std::invalid_argument("Checkpoint restart is unavailable for " + name);
        }
        if (!snapshots && !literatureHydro && !volumeRad && !star && !blackHole && request.outputEvery) {
            throw std::invalid_argument(
                "--output.interval requires hydro, MHD or Cartesian gray snapshots, or TOV or black hole histories");
        }
        auto integrator = p.solve == runFld ? "backward_euler" : p.solve == runGrRad ? "grrad" : p.solve == runMcfld ? "mcfld" :
            (volumeP2 || puncture || p.solve == runGrhdPoisson) ? "ssprk3" :
            spacetime ? "ader" : options.hydro.integrator.c_str();
#ifdef OCTOII_NUCLEAR
        if (p.solve == runNuclearBurn) {
            integrator = nuclear::name == "net90" ? "net90" : "VODE";
        }
#endif
        std::printf("problem=%s final_time=%.12g width=%d order=%d integrator=%s\n", selected.data(),
            request.finalTime, request.width, request.order, integrator);
        if (options.hydro.weno()) std::printf("hydro.reconstruction=weno\n");
        if (options.hydro.species) {
            std::printf("hydro.species=%d\n", options.hydro.species);
            if (!options.hydro.composition.empty()) {
                std::printf("hydro.composition=%s\n", options.hydro.composition.format().c_str());
            }
        }
        if (srhd) {
            std::printf("mode=srhd hydro.gamma=%.12g c=1 hydro.srhdSolver=%s\n",
                options.hydro.gamma, request.srhdSolver == RiemannSolver::hllc ? "hllc" : "hll");
        }
        if (gravity) {
            runAmrGravity(request);
        } else if (periodicDG && !mhd) {
            runHydro(request);
        } else if (fixedHydro) {
            if (!name.ends_with("_3d"))
                runAmrPlanarFv(request);
            else if (name == "implosion_3d" || name == "noh_3d" || name == "rayleigh_taylor_3d" ||
                     name == "double_mach_3d" || name == "keplerian_disk_3d")
                runAmrVolumePhysical(request);
            else
                runAmrVolumeTube(request);
        } else if (acoustic) {
            runAmrAcoustic(request);
        } else if (airTube) {
            runAmrTube(request);
        } else if (leblanc) {
            runAmrLeBlanc(request);
        } else if (corner) {
            runAmrCorner(request);
        } else if (noh) {
            runAmrNoh(request);
        } else {
            p.solve(request);
        }
        return;
    }
    throw std::invalid_argument("Unknown problem '" + name + "'. Use --run.listProblems");
}

}    // namespace problems
