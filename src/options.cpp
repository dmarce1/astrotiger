// Read simulation options and distribute them to HPX localities.

#include <algorithm>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/modules/program_options.hpp>
#include <hpx/serialization/vector.hpp>

#if defined(OCTOII_NUCLEAR) && defined(OCTOII_HELMHOLTZ)
#include "nuclear_hydro.hpp"
#endif
#include "amr_problem_options.hpp"
#include "amr_time_options.hpp"
#include "dwd.hpp"
#include "options.hpp"
#include "mhd_options.hpp"
#include "problem_catalog.hpp"
#include "problems.hpp"
#include "saha_options.hpp"
#include "scf_options.hpp"
#include "star_formation_options.hpp"

static void setOptions(Options const& opts);
HPX_PLAIN_ACTION(setOptions);

static std::vector<abel::PhotonBin> parseSpectrum(std::string_view text) {
    std::vector<abel::PhotonBin> bins;
    auto const read = [&](double& value, char delimiter) {
        auto const end = text.data() + text.size();
        auto const [next, error] = std::from_chars(text.data(), end, value);
        if (error != std::errc{} || (next == end ? delimiter != ',' : *next != delimiter))
            throw std::invalid_argument("Expected --abel.spectrum=eV:flux[,eV:flux,...]");
        text.remove_prefix(next - text.data());
    };
    if (!text.empty()) {
        for (;;) {
            auto& bin = bins.emplace_back();
            read(bin.energy, ':');
            text.remove_prefix(1);
            read(bin.flux, ',');
            if (text.empty())
                break;
            text.remove_prefix(1);
        }
    }
    return bins;
}

static void configureAbel(Options& opts, auto const& values, std::string const& initial,
    std::string const& spectrum, double flux, double ratio) {
    auto& a = opts.abel;
    if (!a.hydro) {
        for (auto const& [key, value] : values)
            if (key.starts_with("abel.") && key != "abel.hydro" && !value.defaulted())
                throw std::invalid_argument(key + " requires --abel.hydro=true");
        return;
    }
#ifdef OCTOII_NUCLEAR
    if (opts.burn.hydro)
        throw std::invalid_argument("Abel and nuclear hydro sources require different equations of state");
#endif
    auto& h = opts.hydro;
    auto const& model = values["abel.model"].template as<std::string>();
    if (model != "modern" && model != "abel97")
        throw std::invalid_argument("--abel.model must be modern or abel97");
    a.modern = model == "modern";
    int const fields = a.modern ? int(abel::modern::massive) : int(abel::electron);
    if (h.eos != "ideal" || (!values["hydro.species"].defaulted() && h.species != fields))
        throw std::invalid_argument("Abel chemistry requires ideal gas and " +
            std::to_string(fields) + " transported species");
    if (!values.count("hydro.densityUnit"))
        h.densityUnit = 1.e-24;
    if (values["hydro.velocityUnit"].defaulted())
        h.velocityUnit = 1.e6;
    if (!(h.densityUnit > 0. && std::isnormal(h.densityUnit * (h.velocityUnit * h.velocityUnit)) &&
            a.timeUnit > 0. && std::isnormal(a.timeUnit) && a.tolerance > 0. && a.tolerance < 1. &&
            a.maxEnergyFraction > 0. && a.maxEnergyFraction <= 1.))
        throw std::invalid_argument("Invalid Abel units, tolerance or maximum energy fraction");
    if (!values.count("hydro.composition"))
        h.composition = chemistry::Composition::parse(
            a.modern ? "H,H+,H-,H2,H2+,He,He+,He++,D,D+,HD" : "H,H+,H-,H2,H2+,He,He+,He++");
    h.species = fields;
    if (a.modern)
        a.modernNetwork.emplace(h.composition);
    else
        a.network.emplace(h.composition);
    double const length = a.field.shieldingLength;
    if (!std::isfinite(length) || length < 0. || (!a.modern && length != 0.))
        throw std::invalid_argument("LW shielding requires modern chemistry and nonnegative length");
    a.field = abel::environment(parseSpectrum(spectrum), flux, ratio, a.field.redshift);
    a.field.shieldingLength = length;
    a.initial.assign(fields, 0.);
    auto const mixture = chemistry::Composition::parse(a.modern && values["abel.initial"].defaulted() ?
            "{{0.759862,H},{0.0001,H+},{0.24,He},{0.000038,D}}" : initial);
    if (mixture.size() != 1)
        throw std::invalid_argument("--abel.initial requires one mass mixture");
    for (auto const& component : mixture[0]) {
        std::size_t slot = 0;
        while (slot < h.composition.size() && h.composition[slot][0].particle != component.particle)
            ++slot;
        if (slot == h.composition.size())
            throw std::invalid_argument("Unknown species in --abel.initial");
        a.initial[slot] += component.massFraction;
    }
    // Check charge neutrality before allocating a grid.
    if (a.modern)
        a.modernNetwork->densities(a.initial, 0);
    else
        a.network->densities(a.initial, 0);
}

bool processOptions(int argc, char* argv[]) {
    namespace po = hpx::program_options;
    Options opts{};
    std::string compton, sahaMixture;
    auto const withDefault = [](auto& field) { return po::value(&field)->default_value(field); };

    po::options_description command("OctoII");
    command.add_options()    //
        ("help", "show these options and exit")
        ("run.catalog", "print the compiled problem catalog as JSON and exit")
        ("run.configFile", po::value(&opts.run.configFile),
            "INI configuration file (command-line values take precedence)");

    po::options_description run("Run control");
    run.add_options()    //
        ("run.listProblems", po::bool_switch(&opts.run.listProblems), "list problems and exit")
        ("run.problem", withDefault(opts.run.problem), "problem name (see --run.listProblems)")
        ("run.mode", po::value(&opts.run.mode),
            "hydro (newtonian, srhd), MMS (hydro, radiation, coupled) or "
            "gravity (multipole, james, periodic, driven), dark matter (sphere, wave, 2lpt, AMR-only boosted_wave) or "
            "SCF (single, binary), or a benchmark variant (see benchmark/)")
        ("run.finalTime", po::value(&opts.run.finalTime), "override the problem end time");

#ifdef OCTOII_NUCLEAR
    run.add_options()
        ("burn.hydro", withDefault(opts.burn.hydro), "couple nuclear burning to Helmholtz hydro")
        ("burn.timeUnit", withDefault(opts.burn.timeUnit), "seconds per hydro code time")
        ("burn.maxEnergyFraction", withDefault(opts.burn.maxEnergyFraction),
            "maximum fractional heating or cooling per step, shared by the two half burns")
        ("burn.density", withDefault(opts.burn.density), "nuclear_burn density in g/cm^3")
        ("burn.temperature", withDefault(opts.burn.temperature), "nuclear_burn base temperature in K")
        ("burn.fuel", withDefault(opts.burn.fuel), "isotope or mixture such as {{0.5,C-12},{0.5,O-16}}");
#endif
    std::string abelModel = "modern";
    std::string abelInitial = "{{0.7599,H},{0.0001,H+},{0.24,He}}";
    std::string spectrum;
    double lymanWernerFlux = 0., orthoParaRatio = 3.;
    run.add_options()
        ("abel.hydro", withDefault(opts.abel.hydro), "couple Abel chemistry and heat to ideal gas hydro")
        ("abel.model", withDefault(abelModel), "modern (12 species) or abel97 (9 species)")
        ("abel.shieldingLength", withDefault(opts.abel.field.shieldingLength), "modern LW column length in cm")
        ("abel.initial", withDefault(abelInitial), "initial species mass fractions (modern default includes D)")
        ("abel.timeUnit", withDefault(opts.abel.timeUnit), "seconds per hydro code time")
        ("abel.tolerance", withDefault(opts.abel.tolerance), "relative source integration tolerance")
        ("abel.maxEnergyFraction", withDefault(opts.abel.maxEnergyFraction),
            "maximum fractional heating or cooling shared by the two source half steps")
        ("abel.redshift", withDefault(opts.abel.field.redshift), "CMB redshift")
        ("abel.spectrum", withDefault(spectrum), "photon bins in eV:photons/cm^2/s, comma separated")
        ("abel.lymanWernerFlux", withDefault(lymanWernerFlux), "specific flux at 12.87 eV in erg/cm^2/s/Hz")
        ("abel.orthoParaRatio", withDefault(orthoParaRatio), "H2 ortho/para ratio for direct dissociation");
    auto& scale = opts.grid.scale;
    po::options_description grid("Grid and initial conditions");
    grid.add_options()    //
        ("grid.cellsPerAxis", po::value(&opts.grid.cellsPerAxis), "override the problem grid width")
        ("grid.order", po::value(&opts.grid.order),
            "DG order (uniform MMS, multigroup, gray M2-M4 use 1-4) or gravity (2 or 4, also 6 for FFT/P3M). "
            "Fixed AMR benchmarks use 1 for MMS and nuclear burn, 2 for static gravity and dark matter")
        ("grid.boxLength", withDefault(opts.grid.boxLength), "domain length in code units")
        ("grid.omega.x", withDefault(opts.grid.omega.x), "3D AMR x angular velocity (rad per clock unit)")
        ("grid.omega.y", withDefault(opts.grid.omega.y), "3D AMR y angular velocity (rad per clock unit)")
        ("grid.omega.z", withDefault(opts.grid.omega.z), "3D AMR z angular velocity (rad per clock unit)")
        ("grid.omega.clock", po::value<std::string>()->default_value("physical"),
            "clock for constant angular velocity (physical or supercomoving)")
        ("grid.scale.initial", withDefault(scale.initial), "3D AMR or dark matter scale factor at code time zero")
        ("grid.scale.rate", withDefault(scale.rate), "linear da/dt for H0=0")
        ("grid.scale.hubbleConstant", withDefault(scale.hubbleConstant),
            "H0 in inverse code time (positive enables Friedmann evolution)")
        ("grid.scale.omegaRadiation", withDefault(scale.omegaRadiation), "radiation fraction at a=1")
        ("grid.scale.omegaMatter", withDefault(scale.omegaMatter), "matter fraction at a=1")
        ("grid.scale.omegaCurvature", withDefault(scale.omegaCurvature), "curvature term at a=1")
        ("grid.scale.omegaLambda", withDefault(scale.omegaLambda), "vacuum fraction at a=1")
        ("grid.scale.contracting", withDefault(scale.contracting), "start on the contracting branch")
        ("initial.totalMass", withDefault(opts.initial.totalMass), "total mass in code units")
        ("initial.particleCount", withDefault(opts.initial.particleCount), "number of particles");

    addScfOptions(grid, opts.scf);
    auto& bg = opts.lpt.background;
    grid.add_options()
        ("lpt.hubble", withDefault(bg.hubble), "H0 / (100 km/s/Mpc) for dark matter 2lpt")
        ("lpt.omegaB", withDefault(bg.omegaB), "present baryon density fraction")
        ("lpt.omegaC", withDefault(bg.omegaC), "present cold dark matter density fraction")
        ("lpt.heliumMassFraction", withDefault(bg.heliumMassFraction), "primordial helium mass fraction")
        ("lpt.cmbTemperature", withDefault(bg.cmbTemperature), "CMB temperature today in K")
        ("lpt.nEff", withDefault(bg.nEff), "effective number of massless neutrino species")
        ("lpt.sigma8", withDefault(opts.lpt.sigma8), "linear rms at 8 Mpc/h today, zero for a uniform lattice")
        ("lpt.spectralIndex", withDefault(opts.lpt.spectralIndex), "primordial scalar spectral index")
        ("lpt.seed", withDefault(opts.lpt.seed), "CosmicTiger Fourier mode seed")
        ("lpt.closePack", withDefault(opts.lpt.closePack), "use two interleaved lattices (2 N^3 particles)");

    po::options_description amr("Adaptive mesh refinement");
    amr.add_options()
        ("amr.layout", withDefault(opts.amr.layout), "refinement layout (patch or octree)")
        ("amr.blockSize", withDefault(opts.amr.blockSize), "cells per axis in an octree leaf")
        ("amr.levels", withDefault(opts.amr.levels), "maximum number of refinements")
        ("amr.ratio", withDefault(opts.amr.ratio), "integer refinement factor per axis and subcycled level")
        ("amr.threshold", withDefault(opts.amr.threshold), "refinement threshold for jumps, shadow discrepancies or benchmark profiles")
        ("amr.shadow", withDefault(opts.amr.shadow), "tag periodic Euler patches using an independently evolved r:1 shadow")
        ("amr.radiationCellsPerAxis", po::value<int>(&opts.amr.radiationCellsPerAxis),
            "radiation_hydro_3d radiation base width (default grid.cellsPerAxis)")
        ("amr.radiationLevels", po::value<int>(&opts.amr.radiationLevels),
            "radiation_hydro_3d radiation level cap (default amr.levels)")
        ("amr.radiationThreshold", po::value<double>(&opts.amr.radiationThreshold),
            "radiation_hydro_3d radiation energy jump (default amr.threshold)")
        ("amr.regridInterval", po::value(&opts.amr.regridInterval),
            "cycles per regrid (default four fine steps or one patch-time cycle, zero freezes the mesh)")
        ("amr.subcycle", po::value(&opts.amr.subcycle),
            "take amr.ratio fine steps per parent step (default on for supported AMR)")
        ("amr.patchTime", withDefault(opts.amr.patchTime),
            "select dyadic timesteps per patch for single-locality CPU ADER hydro")
        ("amr.parallel", withDefault(opts.amr.parallel), "schedule independent patches on HPX workers")
        ("amr.distributed", withDefault(opts.amr.distributed), "distribute AMR patches over HPX localities")
        ("amr.partition", po::value<std::string>()->default_value("level"),
            "3D subcycle partition (level, domain or morton)")
        ("amr.batchCycles", withDefault(opts.amr.batchCycles),
            "cap cycles per hydro or radiation gather (0 uses the next event, MHD gathers per stage)");

    po::options_description physics("Physics");
    physics.add_options()    //
        ("hydro.reconstruction", withDefault(opts.hydro.reconstruction),
            "spatial reconstruction (modal DG, nodal cubic DG for periodic 2D Euler, or finite-volume weno)")
        ("hydro.integrator", withDefault(opts.hydro.integrator), "hydro time integrator (rk or ader)")
        ("hydro.fuShuThreshold", withDefault(opts.hydro.fuShuThreshold),
            "modified Fu-Shu threshold for Newtonian modal DG (0 limits all cells)")
        ("hydro.species", withDefault(opts.hydro.species),
            "number of advected chemical species (0 disables)")
        ("hydro.composition", po::value<std::string>(),
            "one element, molecule or mass mixture per species, e.g. {{0.75,H},{0.25,He}},H2")
        ("hydro.eos", withDefault(opts.hydro.eos), "ideal, helmholtz or bsk24 (relativistic stars)")
        ("hydro.sahaMixture", po::value(&sahaMixture),
            "Helmholtz equilibrium ionization, local or comma-separated mass fraction:A:Z triples (H to Zn)")
        ("hydro.sahaH2", withDefault(opts.hydro.sahaH2),
            "solve H2 dissociation equilibrium with local or fixed hydro.sahaMixture")
        ("hydro.sahaDeuterium", withDefault(opts.hydro.sahaDeuterium),
            "resolve HD and D2 alongside H2 in the molecular Saha equilibrium")
        ("hydro.sahaHydrogenIons", withDefault(opts.hydro.sahaHydrogenIons),
            "include H-, H2+ and H3+ in molecular Saha equilibrium (requires hydro.sahaH2)")
        ("hydro.sahaDeuteriumIons", withDefault(opts.hydro.sahaDeuteriumIons),
            "include D-, HD+, D2+, H2D+, HD2+ and D3+ in molecular Saha equilibrium")
        ("hydro.sahaHeliumHydrides", withDefault(opts.hydro.sahaHeliumHydrides),
            "include HeH+ and HeD+ in molecular Saha equilibrium (requires hydro.sahaDeuterium)")
        ("hydro.sahaLithiumHydrides", withDefault(opts.hydro.sahaLithiumHydrides), "LiH, LiD, LiH+, LiD+ (requires hydro.sahaDeuterium)")
        ("hydro.sahaMethylene", withDefault(opts.hydro.sahaMethylene),
            "CH2, CHD, CD2 and their singly charged ions (requires hydro.sahaCarbonHydrides)")
        ("hydro.sahaCarbonHydrides", withDefault(opts.hydro.sahaCarbonHydrides), "CH, CD, CH+, CD+ (requires hydro.sahaDeuterium)")
        ("hydro.sahaOxygenMolecules", withDefault(opts.hydro.sahaOxygenMolecules), "CO, OH and H2O (requires hydro.sahaDeuterium)")
        ("hydro.sahaFormylIons", withDefault(opts.hydro.sahaFormylIons), "include HCO+ and DCO+ with CO")
        ("hydro.sahaIsoformylIons", withDefault(opts.hydro.sahaIsoformylIons), "include HOC+ and DOC+ with formyl ions")
        ("hydro.sahaOxygenIons", withDefault(opts.hydro.sahaOxygenIons),
            "include CO+, OH+, H2O+ and H3O+ in molecular Saha equilibrium (requires hydro.sahaOxygenMolecules)")
        ("hydro.sahaDeuteratedOxygenIons", withDefault(opts.hydro.sahaDeuteratedOxygenIons),
            "include OD+, HDO+, D2O+, H2DO+, HD2O+ and D3O+ (requires deuterated oxygen and oxygen ions)")
        ("hydro.sahaDeuteratedOxygen", withDefault(opts.hydro.sahaDeuteratedOxygen),
            "include OD, HDO and D2O in molecular Saha equilibrium (requires hydro.sahaOxygenMolecules)")
        ("hydro.abar", withDefault(opts.hydro.abar), "Helmholtz mean ion mass number")
        ("hydro.zbar", withDefault(opts.hydro.zbar), "Helmholtz mean ion charge")
        ("hydro.densityUnit", po::value(&opts.hydro.densityUnit),
            "Helmholtz density unit in g/cm^3 (1e5, Sedov 1e-4)")
        ("hydro.velocityUnit", withDefault(opts.hydro.velocityUnit),
            "velocity unit for Helmholtz and ideal-gas temperature in cm/s")
        ("hydro.gamma", withDefault(opts.hydro.gamma),
            "gas index (SRHD 1 < gamma <= 2, MHD > 1, Brio-Wu 2) or BSk24 thermal index (default 1.75)")
        ("hydro.starOmega", withDefault(opts.hydro.starOmega), "grhd_rotating_star angular velocity (G=c=M_sun=1)")
        ("hydro.valenciaLimiter", withDefault(opts.hydro.valenciaLimiter),
            "enable local Valencia shock limiting and conservative rescaling")
        ("hydro.shockThreshold", withDefault(opts.hydro.shockThreshold),
            "relative jump threshold for Valencia subcell updates")
        ("hydro.atmosphereDensity", withDefault(opts.hydro.atmosphereDensity),
            "Valencia rest density floor (set with atmospherePressure)")
        ("hydro.atmospherePressure", withDefault(opts.hydro.atmospherePressure),
            "Valencia pressure floor (both floors zero disable atmosphere)")
        ("hydro.atmosphereCutoff", withDefault(opts.hydro.atmosphereCutoff),
            "reset gas at or below this multiple of the density floor")
        ("hydro.maxMagnetization", withDefault(opts.hydro.maxMagnetization),
            "GRMHD Eulerian B^2/rho ceiling (zero disables)")
        ("hydro.srhdSolver", po::value<std::string>(),
            "SRHD Riemann solver, hllc (default) or hll")
        ("hydro.mhdSolver", po::value<std::string>(),
            "MHD Riemann solver, hlld (default) or hll")
        ("hydro.mhdCleaning", po::value<std::string>(),
            "MHD divergence control, ct (default) or glm")
        ("hydro.magneticDiffusivity", withDefault(opts.hydro.magneticDiffusivity),
            "Ohmic magnetic diffusivity in code length squared per time (0 selects ideal MHD)")
        ("hydro.dualEnergy.pressureSwitch", withDefault(opts.hydro.dualEnergy.pressureSwitch),
            "recover pressure from tau at or below this thermal energy fraction")
        ("hydro.dualEnergy.updateSwitch", withDefault(opts.hydro.dualEnergy.updateSwitch),
            "refresh tau above this fraction of the neighborhood maximum energy")
        ("radiation.clightRsla", withDefault(opts.radiation.clightRsla),
            "radiation retardation factor c/c_hat (1 for full light speed)")
        ("radiation.fldPointwiseTarget", po::value(&opts.radiation.fldPointwiseTarget),
            "relative diffusion target in (0,1) using measured contrast (adaptive CPU multigroup FLD only)")
        ("radiation.groupEdges", po::value(&opts.radiation.groupEdges),
            "internal h nu/(kB T_ref) edges, comma separated (radiation_m1 through radiation_m4 or radiation_fld)")
        ("radiation.absorption", po::value(&opts.radiation.absorption),
            "absorption per code length, scalar or comma-separated by group (default 10)")
        ("radiation.scattering", po::value(&opts.radiation.scattering),
            "scattering per code length, scalar or comma-separated by group (default 30)")
        ("radiation.compton", po::value(&compton)->default_value("false"),
            "Comptonization model (false, true/kompaneets, relativistic or full)")
        ("radiation.pairs", po::value(&opts.radiation.pairs)->implicit_value(true),
            "enable two-photon pair creation and annihilation with full Comptonization")
        ("radiation.positronium", po::value(&opts.radiation.positronium)->implicit_value(true),
            "track radiative capture and para/ortho positronium decay")
        ("radiation.excitedPositronium",
            po::value(&opts.radiation.excitedPositronium)->implicit_value(true),
            "resolve 2S and 2P positronium capture, cascade and annihilation")
        ("radiation.higherPositronium",
            po::value(&opts.radiation.higherPositronium)->implicit_value(true),
            "include 3S, 3P and 3D positronium and E1 cascades through n=2")
        ("radiation.thirdFractions", po::value(&opts.radiation.thirdFractions),
            "initial 3S,3P,3D para/ortho fractions per net electron (six values)")
        ("radiation.relativisticPositronium",
            po::value(&opts.radiation.relativisticPositronium)->implicit_value(true),
            "use relativistic continuum capture and inverse photoionization rates")
        ("radiation.leptonTransport",
            po::value(&opts.radiation.leptonTransport)->implicit_value(true),
            "stream lab-frame kinetic lepton shells with a two-moment closure")
        ("radiation.leptonFlux", po::value(&opts.radiation.leptonFlux),
            "initial reduced x dipole of moving lepton shells in [-1,1]")
        ("radiation.leptonScattering", po::value(&opts.radiation.leptonScattering),
            "pitch-angle scattering opacity in inverse code lengths")
        ("radiation.anisotropicLeptons",
            po::value(&opts.radiation.anisotropicLeptons)->implicit_value(true),
            "resolve the outgoing lepton angular distribution in three-photon absorption")
        ("radiation.excitedFractions", po::value(&opts.radiation.excitedFractions),
            "initial Ps per net electron (2S para,2S ortho,2P para,2P ortho)")
        ("radiation.photoionization", po::value(&opts.radiation.photoionization)->implicit_value(true),
            "photoionize all enabled positronium levels")
        ("radiation.anisotropicThreePhoton",
            po::value(&opts.radiation.anisotropicThreePhoton)->implicit_value(true),
            "resolve incident directions in inverse three-photon absorption")
        ("radiation.paraFraction", po::value(&opts.radiation.paraFraction),
            "initial para-positronium per net electron (default 0)")
        ("radiation.orthoFraction", po::value(&opts.radiation.orthoFraction),
            "initial ortho-positronium per net electron (default 0)")
        ("radiation.nonthermalCompton",
            po::value(&opts.radiation.nonthermalCompton)->implicit_value(true),
            "scatter photons on free kinetic leptons with cooling and recoil (requires pairGammas)")
        ("radiation.inverseThreePhoton",
            po::value(&opts.radiation.inverseThreePhoton)->implicit_value(true),
            "include three-photon pair creation (implies threePhoton)")
        ("radiation.threePhoton", po::value(&opts.radiation.threePhoton)->implicit_value(true),
            "include three-photon annihilation (implies radiation.pairs)")
        ("radiation.threePhotonCutoff", po::value(&opts.radiation.threePhotonCutoff),
            "minimum photon fraction of the center-of-momentum beam energy (default 0.01)")
        ("radiation.pairGammas", po::value(&opts.radiation.pairGammas),
            "nonthermal lepton Lorentz factors starting at 1, comma separated (implies radiation.pairs)")
        ("radiation.pairWeights", po::value(&opts.radiation.pairWeights),
            "relative initial weights per pair gamma, comma separated (default all in first bin)")
        ("radiation.pairFraction", po::value(&opts.radiation.pairFraction),
            "initial positrons per net electron for radiation.pairs (default 0)")
        ("radiation.gasBeta", po::value(&opts.radiation.gasBeta),
            "initial multigroup slab velocity v_x/c for compton=full (default 0.01)")
        ("radiation.gasTemperature", po::value(&opts.radiation.gasTemperature),
            "initial multigroup slab temperature in K (default 1e7 for kompaneets, 1e9 for relativistic/full)")
        ("radiation.redistribution", po::value(&opts.radiation.redistribution),
            "separate low-speed scattering term, doppler (default) or none, unused in full")
        ("gravity.solver", po::value<std::string>()->default_value("multigrid"),
            "gravity solver (multigrid, fmm, fft, p3m or treepm)")
        ("gravity.dimensions", withDefault(opts.gravity.dimensions),
            "dimension of the static gravity problem (3, or 2 with fmm or fft)")
        ("gravity.selfGravity", withDefault(opts.gravity.selfGravity), "couple gravity to 3D AMR hydro")
        ("gravity.isolated", withDefault(opts.gravity.isolated),
            "James isolated potential for local Helmholtz AMR (periodic gas)")
        ("gravity.darkMatter", withDefault(opts.gravity.darkMatter),
            "include collisionless particles and self-gravity in 3D AMR hydro")
        ("gravity.multipoleDegree", withDefault(opts.gravity.multipoleDegree),
            "maximum gravity harmonic degree (0-16)");

    addStarFormationOptions(physics, opts.starFormation, withDefault);
    auto& mc = opts.mcfld;
    po::options_description mcfld("MCFLD (interface, streaming, equilibrium, diffusion, sphere or sod)");
    mcfld.add_options()
        ("mcfld.packetsPerCell", withDefault(mc.packetsPerCell), "packets per cell or source sample")
        ("mcfld.maxPackets", withDefault(mc.maxPackets), "maximum packets in one census or trial")
        ("mcfld.cuda", withDefault(mc.cuda), "force CUDA packet transport and diffusion for MCFLD")
        ("mcfld.maxCells", withDefault(mc.maxCells), "maximum MCFLD octree leaves")
        ("mcfld.seed", withDefault(mc.seed), "packet random seed")
        ("mcfld.diffusionThreshold", withDefault(mc.diffusionThreshold),
            "minimum cell optical depth for hybrid diffusion (>=3)")
        ("mcfld.p1Interface", withDefault(mc.p1Interface),
            "convert entire packets and sample the outgoing P1 half current (local CPU)")
        ("mcfld.subcellInterface", withDefault(mc.subcellInterface), "reconstruct planar cut cells")
        ("mcfld.hydro", po::value(&mc.hydro), "evolve gas (default off for interface and sphere)")
        ("mcfld.velocityX", withDefault(mc.velocityX), "initial gas velocity along x in cm/s")
        ("mcfld.transport", withDefault(mc.transport), "hybrid, imc or diffusion")
        ("mcfld.boundary", po::value(&mc.boundary),
            "reflecting, periodic or outflow (default outflow for sphere, reflecting otherwise)");

    po::options_description output("Output and checkpoints");
    output.add_options()    //
        ("rockstar.enabled", withDefault(opts.rockstar.enabled), "write ROCKSTAR halo catalogues at particle snapshots")
        ("rockstar.linkingLength", withDefault(opts.rockstar.linkingLength), "outer FOF link in mean particle spacings")
        ("rockstar.softening", withDefault(opts.rockstar.softening), "binding potential support in mean particle spacings")
        ("output.enabled", withDefault(opts.output.enabled), "write solution files and checkpoints")
        ("output.interval", po::value(&opts.output.interval),
            "steps between snapshots or TOV/black hole samples (Sod 1, others 0 for endpoints only)")
        ("lightcone.enabled", withDefault(opts.lightcone.enabled), "write dark matter light-cone sky maps")
        ("lightcone.mapSize", withDefault(opts.lightcone.mapSize), "HEALPix Nside, power of two 1..8192 (-1 automatic)")
        ("lightcone.directory", withDefault(opts.lightcone.directory), "directory for lc.healpix maps")
        ("lightcone.observerTime", withDefault(opts.lightcone.observerTime), "observation time (0 for finalTime)")
        ("lightcone.interval", withDefault(opts.lightcone.interval), "additional map flush interval in steps (0 off)")
        ("checkpoint.restart", po::value(&opts.checkpoint.restart),
            "resume hydro, MHD or dark matter from HDF5, or MCFLD from its binary checkpoint")
        ("checkpoint.interval", withDefault(opts.checkpoint.interval),
            "checkpoint hydro, MHD, particles or MCFLD every N steps and at completion (0 disables)");

    po::options_description settings;
    settings.add(run).add(grid).add(amr).add(physics).add(mcfld).add(output);
    dwd::addOptions(settings);
    command.add(settings);
    // Explicit values stored first take precedence over the same keys in the file.
    po::variables_map values;
    constexpr int style = po::command_line_style::default_style &
        ~po::command_line_style::allow_guessing;
    po::store(po::parse_command_line(argc, argv, command, style), values);
    if (values.count("help")) {
        std::cout << command << '\n';
        return false;
    }
    if (values.count("run.catalog")) {
        problems::printCatalog();
        return false;
    }
    if (values.count("run.configFile")) {
        auto const& path = values["run.configFile"].as<std::string>();
        std::ifstream file{path};
        if (!file) {
            throw std::invalid_argument("Cannot open configuration file " + path);
        }
        po::store(po::parse_config_file(file, settings), values);
        if (file.bad()) {
            throw std::invalid_argument("Cannot read configuration file " + path);
        }
    }
    po::notify(values);
    dwd::checkOptions(values, opts.run.problem);
    checkScfOptions(values, opts.run.problem, opts.run.mode, opts.scf.contact);
    if (opts.run.problem == "mcfld") {
        bool const sphere = opts.run.mode == "sphere";
        if (opts.amr.levels) {
            if ((!values["amr.layout"].defaulted() && opts.amr.layout != "octree") ||
                (!values["amr.blockSize"].defaulted() && opts.amr.blockSize != 1)) {
                throw std::invalid_argument(
                    "MCFLD requires octree AMR with one cell per leaf");
            }
            opts.amr.layout = "octree";
            opts.amr.blockSize = 1;
        }
        if (opts.amr.distributed && !opts.amr.levels && mc.cuda) {
            throw std::invalid_argument("Distributed uniform MCFLD requires CPU transport");
        }
        if (opts.amr.batchCycles > 1) {
            throw std::invalid_argument("MCFLD synchronizes at every coarse step");
        }
        if (values["grid.boxLength"].defaulted()) {
            opts.grid.boxLength = sphere ? 1.e10 : 100.;
        }
        if (sphere && !values.count("run.finalTime")) {
            opts.run.finalTime = 10.;
        }
        if (!values.count("mcfld.hydro")) {
            mc.hydro = !sphere && !opts.run.mode.empty() && opts.run.mode != "interface";
        }
        if (!values.count("mcfld.boundary") && sphere) {
            mc.boundary = "outflow";
        }
    } else {
        for (auto const& [key, value] : values) {
            if (key.starts_with("mcfld.") && !value.defaulted()) {
                throw std::invalid_argument(key + " requires --run.problem=mcfld");
            }
        }
    }
#ifdef OCTOII_NUCLEAR
    bool const oneZone = opts.run.problem == "nuclear_burn" || opts.run.problem == "nuclear-burn";
    if ((!oneZone && (!values["burn.density"].defaulted() ||
                         !values["burn.temperature"].defaulted())) ||
        (!oneZone && !opts.burn.hydro && !values["burn.fuel"].defaulted())) {
        throw std::invalid_argument("Standalone burn options require --run.problem=nuclear_burn");
    }
    if (!opts.burn.hydro &&
        (!values["burn.timeUnit"].defaulted() || !values["burn.maxEnergyFraction"].defaulted())) {
        throw std::invalid_argument("Hydro burn controls require --burn.hydro=true");
    }
    if (opts.burn.hydro) {
        if (oneZone)
            throw std::invalid_argument("--burn.hydro requires a hydro problem");
        if (values["hydro.eos"].defaulted())
            opts.hydro.eos = "helmholtz";
    }
#endif
    auto const &gravitySolver = values["gravity.solver"].as<std::string>();
    if (gravitySolver == "fmm") opts.gravity.solver = gravity::Method::fmm;
    else if (gravitySolver == "fft") opts.gravity.solver = gravity::Method::fft;
    else if (gravitySolver == "p3m") opts.gravity.solver = gravity::Method::p3m;
    else if (gravitySolver == "treepm") opts.gravity.solver = gravity::Method::treepm;
    else if (gravitySolver != "multigrid")
        throw std::invalid_argument("--gravity.solver must be multigrid, fmm, fft, p3m or treepm");
    if (opts.gravity.isolated && (!opts.gravity.selfGravity || opts.gravity.darkMatter ||
            opts.gravity.solver != gravity::Method::multigrid || opts.hydro.eos != "helmholtz" ||
            opts.amr.distributed))
        throw std::invalid_argument("gravity.isolated requires local Helmholtz self-gravity with multigrid");
    if (opts.gravity.dimensions != 3 && !(opts.gravity.dimensions == 2 &&
            (opts.gravity.solver == gravity::Method::fmm || opts.gravity.solver == gravity::Method::fft) &&
            opts.run.problem == "gravity")) {
        throw std::invalid_argument("2D gravity requires --run.problem=gravity and fmm or fft. "
                                    "Otherwise use --gravity.dimensions=3");
    }

    auto const& clock = values["grid.omega.clock"].as<std::string>();
    if (clock == "physical") {
        opts.grid.omega.clock = RotationClock::physical;
    } else if (clock == "supercomoving") {
        opts.grid.omega.clock = RotationClock::supercomoving;
    } else {
        throw std::invalid_argument("--grid.omega.clock must be physical or supercomoving");
    }

    if (!(opts.radiation.clightRsla >= 1 && std::isfinite(opts.radiation.clightRsla))) {
        throw std::invalid_argument("--radiation.clightRsla must be finite and at least 1");
    }
    if ((values.count("radiation.groupEdges") && opts.radiation.groupEdges.empty()) ||
        (values.count("radiation.absorption") && opts.radiation.absorption.empty()) ||
        (values.count("radiation.scattering") && opts.radiation.scattering.empty())) {
        throw std::invalid_argument("Empty radiation group option");
    }
    if (opts.radiation.redistribution != "doppler" && opts.radiation.redistribution != "none") {
        throw std::invalid_argument("--radiation.redistribution must be doppler or none");
    }
    if (values.count("radiation.redistribution") && opts.radiation.groupEdges.empty()) {
        throw std::invalid_argument("--radiation.redistribution requires --radiation.groupEdges");
    }
    if (values.count("radiation.gasTemperature") &&
        !(opts.radiation.gasTemperature > 0 && std::isfinite(opts.radiation.gasTemperature))) {
        throw std::invalid_argument("Expected positive finite --radiation.gasTemperature");
    }
    if (opts.radiation.higherPositronium) {
        if (values.count("radiation.excitedPositronium") && !opts.radiation.excitedPositronium) {
            throw std::invalid_argument("The n=3 cascade requires excited positronium");
        }
        opts.radiation.excitedPositronium = true;
    }
    if (values.count("radiation.thirdFractions") &&
        (!opts.radiation.higherPositronium || opts.radiation.thirdFractions.empty())) {
        throw std::invalid_argument("The n=3 populations require --radiation.higherPositronium");
    }
    if (opts.radiation.relativisticPositronium || opts.radiation.excitedPositronium ||
        opts.radiation.photoionization) {
        if (values.count("radiation.positronium") && !opts.radiation.positronium) {
            throw std::invalid_argument("Positronium processes require --radiation.positronium");
        }
        opts.radiation.positronium = true;
    }
    if (values.count("radiation.excitedFractions") &&
        (!opts.radiation.excitedPositronium || opts.radiation.excitedFractions.empty())) {
        throw std::invalid_argument("Excited populations require --radiation.excitedPositronium");
    }
    if (opts.radiation.leptonTransport) {
        if (opts.radiation.pairGammas.empty() || !(std::abs(opts.radiation.leptonFlux) <= 1) ||
            !(opts.radiation.leptonScattering >= 0 && std::isfinite(opts.radiation.leptonScattering))) {
            throw std::invalid_argument("Lepton transport needs pairGammas, |flux| <= 1 and opacity >= 0");
        }
        if (opts.radiation.inverseThreePhoton || opts.radiation.anisotropicThreePhoton) {
            if (values.count("radiation.anisotropicLeptons") && !opts.radiation.anisotropicLeptons) {
                throw std::invalid_argument("Transport with inverse absorption needs directional leptons");
            }
            opts.radiation.anisotropicLeptons = true;
        }
    } else if (values.count("radiation.leptonFlux") || values.count("radiation.leptonScattering")) {
        throw std::invalid_argument("Lepton flux and scattering require --radiation.leptonTransport");
    }
    if (opts.radiation.anisotropicLeptons) {
        if (opts.radiation.pairGammas.empty() ||
            (values.count("radiation.anisotropicThreePhoton") && !opts.radiation.anisotropicThreePhoton)) {
            throw std::invalid_argument(
                "Directional leptons require pairGammas and anisotropicThreePhoton");
        }
        opts.radiation.anisotropicThreePhoton = true;
    }
    if (opts.radiation.anisotropicThreePhoton) {
        if (values.count("radiation.inverseThreePhoton") && !opts.radiation.inverseThreePhoton) {
            throw std::invalid_argument("Directional absorption requires --radiation.inverseThreePhoton");
        }
        opts.radiation.inverseThreePhoton = true;
    }
    if (opts.radiation.inverseThreePhoton) {
        if (values.count("radiation.threePhoton") && !opts.radiation.threePhoton) {
            throw std::invalid_argument("Inverse absorption requires --radiation.threePhoton");
        }
        opts.radiation.threePhoton = true;
    }
    if (opts.radiation.nonthermalCompton && opts.radiation.pairGammas.empty()) {
        throw std::invalid_argument("Nonthermal Comptonization requires --radiation.pairGammas");
    }
    if (values.count("radiation.paraFraction") || values.count("radiation.orthoFraction")) {
        if (!opts.radiation.positronium || !(opts.radiation.paraFraction >= 0 &&
                std::isfinite(opts.radiation.paraFraction) && opts.radiation.orthoFraction >= 0 &&
                std::isfinite(opts.radiation.orthoFraction))) {
            throw std::invalid_argument(
                "Bound fractions require --radiation.positronium and finite nonnegative counts");
        }
    }
    if (values.count("radiation.threePhotonCutoff") &&
        (!opts.radiation.threePhoton || !(opts.radiation.threePhotonCutoff >= 1e-6 &&
            opts.radiation.threePhotonCutoff < 2. / 3))) {
        throw std::invalid_argument(
            "--radiation.threePhotonCutoff requires threePhoton and a value in [1e-6, 2/3)");
    }
    if (values.count("radiation.pairGammas") && opts.radiation.pairGammas.empty()) {
        throw std::invalid_argument("Empty --radiation.pairGammas");
    }
    if (values.count("radiation.pairWeights") &&
        (opts.radiation.pairWeights.empty() || opts.radiation.pairGammas.empty())) {
        throw std::invalid_argument("--radiation.pairWeights requires weights and pairGammas");
    }
    if (opts.radiation.positronium || opts.radiation.threePhoton ||
        !opts.radiation.pairGammas.empty()) {
        if (values.count("radiation.pairs") && !opts.radiation.pairs) {
            throw std::invalid_argument("Selected lepton reactions require --radiation.pairs");
        }
        opts.radiation.pairs = true;
    }
    if (opts.radiation.pairs && values["radiation.compton"].defaulted()) {
        compton = "full";
    }
    if (opts.radiation.pairs && compton != "full") {
        throw std::invalid_argument("--radiation.pairs requires full Comptonization");
    }
    if (values.count("radiation.pairFraction") &&
        (!opts.radiation.pairs || !(opts.radiation.pairFraction >= 0 &&
            std::isfinite(opts.radiation.pairFraction)))) {
        throw std::invalid_argument("--radiation.pairFraction requires pairs and a finite value >= 0");
    }
    if (compton == "full") {
        opts.radiation.compton = radiation::Compton::full;
    } else if (compton == "relativistic") {
        opts.radiation.compton = radiation::Compton::relativistic;
    } else if (compton == "kompaneets" || compton == "true" || compton == "1" ||
        compton == "yes" || compton == "on") {
        opts.radiation.compton = radiation::Compton::kompaneets;
    } else if (compton != "false" && compton != "0" && compton != "off" && compton != "no") {
        throw std::invalid_argument("Expected false, kompaneets, relativistic or full for --radiation.compton");
    }
    if (values.count("radiation.gasBeta") &&
        (opts.radiation.compton != radiation::Compton::full || !(std::abs(opts.radiation.gasBeta) < 1))) {
        throw std::invalid_argument("--radiation.gasBeta requires compton=full and |v/c| < 1");
    }
    if ((opts.radiation.compton != radiation::Compton::none || values.count("radiation.gasTemperature")) &&
        opts.radiation.groupEdges.empty()) {
        throw std::invalid_argument("Thermal radiation options require --radiation.groupEdges");
    }
    auto benchmark = opts.run.problem;
    std::replace(benchmark.begin(), benchmark.end(), '-', '_');
    bool const rotatingStar = benchmark == "grhd_rotating_star";
    if (rotatingStar)
        opts.run.problem = benchmark;
    if (!rotatingStar && !values["hydro.starOmega"].defaulted())
        throw std::invalid_argument("--hydro.starOmega requires grhd_rotating_star");
    bool const star = benchmark == "grhd_tov" || benchmark == "grmhd_tov" || rotatingStar;
    bool const fld = benchmark == "radiation_fld" || benchmark == "fld";
    if (values.count("radiation.fldPointwiseTarget") && (!fld || opts.amr.levels <= 0 || opts.radiation.groupEdges.empty() ||
            !(opts.radiation.fldPointwiseTarget > 0 && opts.radiation.fldPointwiseTarget < 1)))
        throw std::invalid_argument("--radiation.fldPointwiseTarget requires (0,1) and adaptive multigroup FLD");
    if (opts.radiation.grouped()) {
        if (fld) {
            if (opts.radiation.compton != radiation::Compton::none || values.count("radiation.gasTemperature") ||
                (values.count("radiation.redistribution") && opts.radiation.redistribution != "none")) {
                throw std::invalid_argument(
                    "Stationary FLD supports absorption and elastic scattering at fixed band edges");
            }
        } else if (benchmark == "radiation_m4") {
            if (opts.radiation.compton != radiation::Compton::full) {
                throw std::invalid_argument("Grouped M4 requires full Comptonization");
            }
        } else if (benchmark != "radiation_m1" && benchmark != "radiation_m2" &&
            benchmark != "radiation_m3") {
            throw std::invalid_argument(
                "Frequency groups require radiation_m1 through radiation_m4 or radiation_fld");
        }
    }
    auto const &hydro = opts.hydro;
    if (hydro.species < 0) {
        throw std::invalid_argument("--hydro.species must be nonnegative");
    }
    if (values.count("hydro.composition")) {
        try {
            opts.hydro.composition =
                chemistry::Composition::parse(values["hydro.composition"].as<std::string>());
        } catch (std::invalid_argument const& error) {
            throw std::invalid_argument(std::string("--hydro.composition ") + error.what());
        }
        auto const count = hydro.composition.size();
        if (count > std::numeric_limits<int>::max() ||
            (!values["hydro.species"].defaulted() && count != std::size_t(hydro.species))) {
            throw std::invalid_argument("hydro.composition must match hydro.species");
        }
        opts.hydro.species = int(count);
    }
    configureAbel(opts, values, abelInitial, spectrum, lymanWernerFlux, orthoParaRatio);
#ifdef OCTOII_NUCLEAR
    if (opts.burn.hydro) {
#ifdef OCTOII_HELMHOLTZ
        if (values.count("hydro.sahaMixture") || !values["hydro.abar"].defaulted() ||
            !values["hydro.zbar"].defaulted())
            throw std::invalid_argument("Burning requires local, fully ionized Helmholtz composition");
        nuclear::prepareHydro(opts);
        if (!values["hydro.species"].defaulted() && values["hydro.species"].as<int>() != hydro.species)
            throw std::invalid_argument("--hydro.species must match the nuclear network");
#else
        throw std::invalid_argument("--burn.hydro requires OCTOII_HELMHOLTZ=ON");
#endif
    }
#endif
    configureSaha(opts.hydro, values, sahaMixture);
    if (hydro.eos == "helmholtz") {
        opts.hydro.fixedPlasma =
            !values["hydro.abar"].defaulted() || !values["hydro.zbar"].defaulted();
        // A reacting network can include a neutron slot. prepareHydro has
        // validated the complete inventory and the charge of the actual fuel.
        if (hydro.localPlasma()
#ifdef OCTOII_NUCLEAR
            && !opts.burn.hydro
#endif
        ) {
            for (std::size_t s = 0; s < hydro.composition.size(); ++s) {
                if (!(hydro.composition.abundances(s).protons > 0)) {
                    throw std::invalid_argument(
                        "Local Helmholtz requires positive nuclear charge in every hydro.composition entry");
                }
            }
        }
        if (!values.count("hydro.densityUnit") &&
            (benchmark == "sedov" || benchmark == "blast" ||
                benchmark == "sedov_3d" || benchmark == "blast_3d")) {
            // The standard cold blast pressure lies below the dense electron pressure.
            opts.hydro.densityUnit = 1e-4;
        }
        if (!(hydro.zbar > 0 && hydro.zbar <= hydro.abar && std::isfinite(hydro.abar))) {
            throw std::invalid_argument("Helmholtz requires finite 0 < hydro.zbar <= hydro.abar");
        }
        double const energyUnit = hydro.velocityUnit * hydro.velocityUnit;
        double const pressureUnit = hydro.densityUnit * energyUnit;
        if (!(hydro.velocityUnit > 0 && std::isnormal(energyUnit) &&
                pressureUnit > 0 && std::isnormal(pressureUnit))) {
            throw std::invalid_argument("Helmholtz requires positive finite density and velocity units");
        }
    } else if (hydro.eos != "ideal" && !(star && hydro.eos == "bsk24")) {
        throw std::invalid_argument("--hydro.eos must be ideal, helmholtz or bsk24 (relativistic stars)");
    } else if (!hydro.composition.empty() &&
        !(hydro.velocityUnit > 0 && std::isnormal(hydro.velocityUnit * hydro.velocityUnit))) {
        throw std::invalid_argument("Ideal gas temperature requires a positive finite hydro.velocityUnit");
    }
    if (values.count("hydro.srhdSolver")) {
        if (opts.run.mode != "srhd") {
            throw std::invalid_argument("--hydro.srhdSolver requires --run.mode=srhd");
        }
        auto const &solver = values["hydro.srhdSolver"].as<std::string>();
        if (solver == "hll") {
            opts.hydro.srhdSolver = RiemannSolver::hll;
        } else if (solver == "hllc") {
            opts.hydro.srhdSolver = RiemannSolver::hllc;
        } else {
            throw std::invalid_argument("--hydro.srhdSolver must be hll or hllc");
        }
    }
    configureMHD(opts, values);
    auto const& dualEnergy = opts.hydro.dualEnergy;
    if (!(dualEnergy.pressureSwitch >= 0 && dualEnergy.updateSwitch >= 0 &&
            std::isfinite(dualEnergy.pressureSwitch) && std::isfinite(dualEnergy.updateSwitch))) {
        throw std::invalid_argument("hydro.dualEnergy switches must be finite and nonnegative");
    }
    hydro.checkReconstruction();
    if (!(hydro.fuShuThreshold >= 0 && std::isfinite(hydro.fuShuThreshold)))
        throw std::invalid_argument("hydro.fuShuThreshold must be finite and nonnegative");
    if (hydro.fuShuThreshold > 0 && (hydro.reconstruction != "modal" ||
            opts.run.mode == "srhd" || problems::isMHD(opts.run.problem) || hydro.eos == "bsk24"))
        throw std::invalid_argument("hydro.fuShuThreshold requires Newtonian modal DG");
    if (hydro.integrator != "rk" && hydro.integrator != "ader") {
        throw std::invalid_argument("--hydro.integrator must be rk or ader");
    }
    // Multiple leaves let the mixed problem share gas and particles even
    // before the first refinement. Explicit patch layout remains supported.
    bool const coupledLpt = benchmark == "cosmology_3d";
    if (coupledLpt && values["amr.layout"].defaulted()) {
        opts.amr.layout = "octree";
    }
    if (opts.amr.layout != "patch" && opts.amr.layout != "octree") {
        throw std::invalid_argument("--amr.layout must be patch or octree");
    }
    if (!values["amr.blockSize"].defaulted() && opts.amr.layout != "octree") {
        throw std::invalid_argument("--amr.blockSize requires --amr.layout=octree");
    }
    if (opts.amr.ratio < 2)
        throw std::invalid_argument("--amr.ratio must be at least 2");
    if (opts.amr.ratio != 2 && opts.amr.levels && opts.run.problem == "mcfld")
        throw std::invalid_argument("MCFLD packet octrees require --amr.ratio=2");
    if (opts.amr.levels < 0 || opts.amr.regridInterval < 0 ||
        !(opts.amr.threshold > 0 && std::isfinite(opts.amr.threshold))) {
        throw std::invalid_argument("Expected nonnegative AMR levels and interval, positive threshold");
    }
    if (opts.amr.shadow) {
        namespace catalog = problems::catalog_detail;
        auto const name = catalog::normalize(benchmark);
        int const r = opts.amr.ratio;
        int const width = opts.grid.cellsPerAxis;
        // Two shadow cells and one refinement need at least 2*r*r fine cells per axis.
        if (!opts.amr.levels || !opts.amr.regridInterval || r > 32768 / 2 / r ||
            (width && (width % r || width / r < 2)))
            throw std::invalid_argument("--amr.shadow requires levels>0, regridInterval>0 "
                "and base width divisible by r and >=2r");
        // Keep whole groups of r^D children on one owner.
        int &block = opts.amr.blockSize;
        if (values["amr.blockSize"].defaulted() && (block % r || (width && width % block)))
            block = r % 2 ? 2 * r : r;
        if (block % r)
            throw std::invalid_argument("--amr.shadow requires amr.blockSize divisible by amr.ratio");
        if (!(catalog::planarHydro(name) || name == "sod_3d" || name == "sedov_3d" ||
                catalog::volumeEuler(name)) || opts.gravity.selfGravity || opts.gravity.darkMatter ||
            opts.run.mode == "srhd" || hydro.eos != "ideal" || hydro.reconstruction != "modal" ||
            hydro.species || opts.reacting())
            throw std::invalid_argument("--amr.shadow requires periodic modal ideal Euler without gravity, species or reactions");
    }
    auto const &partition = values["amr.partition"].as<std::string>();
    if (partition == "morton") {
        opts.amr.partition = AmrPartition::morton;
    } else if (partition == "domain") {
        opts.amr.partition = AmrPartition::domain;
    } else if (partition == "level") {
        opts.amr.partition = AmrPartition::level;
    } else {
        throw std::invalid_argument("--amr.partition must be level, domain or morton");
    }
    if (opts.amr.batchCycles < 0 || (opts.amr.batchCycles && !opts.amr.distributed)) {
        throw std::invalid_argument("amr.batchCycles requires distributed mode and a nonnegative limit");
    }
    if (values.count("amr.radiationCellsPerAxis") || values.count("amr.radiationLevels") ||
        values.count("amr.radiationThreshold")) {
        if (benchmark != "radiation_hydro_3d") {
            throw std::invalid_argument("Independent radiation AMR requires radiation_hydro_3d");
        }
        if ((values.count("amr.radiationCellsPerAxis") && opts.amr.radiationCellsPerAxis <= 0) ||
            (values.count("amr.radiationLevels") && opts.amr.radiationLevels < 0) ||
            (values.count("amr.radiationThreshold") && !(opts.amr.radiationThreshold > 0 &&
                std::isfinite(opts.amr.radiationThreshold)))) {
            throw std::invalid_argument("Invalid radiation AMR width, levels or threshold");
        }
    }
    configureAmrTime(opts, values, fld);
    // Fixed benchmark meshes have no checkpoint writer. Reject explicit requests at dispatch.
    if (opts.amr.levels > 0 && values["checkpoint.interval"].defaulted() &&
        (benchmark == "gravity" || benchmark == "binary_potential" || benchmark == "gravity_prism" ||
         benchmark == "maclaurin_spheroid" || benchmark == "dark_matter" || benchmark == "mms" ||
         benchmark == "mms_hydro" || benchmark == "mms_radiation" || benchmark == "mms_coupled" ||
         benchmark == "nuclear_burn"))
        opts.checkpoint.interval = 0;
    if (opts.checkpoint.interval < 0) {
        throw std::invalid_argument("--checkpoint.interval must be nonnegative");
    }
    if (opts.rockstar.enabled && benchmark != "dark_matter" && !coupledLpt)
        throw std::invalid_argument("ROCKSTAR requires dark_matter or cosmology_3d");
    for (double x : {opts.rockstar.linkingLength, opts.rockstar.softening}) {
        if (!(x > 0 && std::isfinite(x)))
            throw std::invalid_argument("ROCKSTAR lengths must be positive and finite");
    }
    if (opts.output.interval < 0) {
        throw std::invalid_argument("--output.interval must be nonnegative");
    }
    if (values.count("run.finalTime") && !(opts.run.finalTime > 0)) {
        throw std::invalid_argument("--run.finalTime must be positive");
    }
    if (values.count("grid.cellsPerAxis") && opts.grid.cellsPerAxis <= 0) {
        throw std::invalid_argument("--grid.cellsPerAxis must be positive");
    }
    if (values.count("grid.order") && opts.grid.order <= 0) {
        throw std::invalid_argument("--grid.order must be positive");
    }
    if (benchmark == "dark_matter" &&
        (opts.run.mode == "wave" || (opts.amr.levels > 0 && opts.run.mode == "boosted_wave")) &&
        values["initial.particleCount"].defaulted()) {
        opts.initial.particleCount = 32 * 32 * 32;
    }
    if (opts.lightcone.enabled && benchmark != "dark_matter")
        throw std::invalid_argument("lightcone.enabled requires the standalone dark_matter problem");
    if (coupledLpt) {
        if ((!opts.run.mode.empty() && opts.run.mode != "2lpt") ||
            (!values["gravity.darkMatter"].defaulted() && !opts.gravity.darkMatter)) {
            throw std::invalid_argument("cosmology_3d requires 2lpt and gravity.darkMatter");
        }
        opts.run.mode = "2lpt";
        opts.gravity.darkMatter = true;
    }
    if (opts.run.mode == "2lpt") {
        if (!coupledLpt && benchmark != "dark_matter") {
            throw std::invalid_argument("2lpt requires dark_matter or cosmology_3d");
        }
        for (auto key : {"grid.scale.rate", "grid.scale.hubbleConstant", "grid.scale.omegaMatter",
                 "grid.scale.omegaRadiation", "grid.scale.omegaCurvature", "grid.scale.omegaLambda",
                 "grid.scale.contracting", "initial.totalMass"}) {
            if (!values[key].defaulted()) {
                throw std::invalid_argument(std::string("2lpt derives --") + key +
                    " from the flat lpt cosmology");
            }
        }
        if (values["grid.scale.initial"].defaulted())
            scale.initial = 0.02;
        if (values["grid.boxLength"].defaulted())
            opts.grid.boxLength = 100.;
        if (values["initial.particleCount"].defaulted())
            opts.initial.particleCount = (opts.lpt.closePack ? 2 : 1) * 32 * 32 * 32;
        if (coupledLpt) {
            // Freeze this epoch in physical coordinates. The hydro workers
            // and the checkpoint must both use a stationary AMR frame.
            opts.lptEpoch = scale.initial;
            scale = {};
        } else {
            scale = bg.expansion(scale.initial);
        }
    }
    if (!benchmark.starts_with("grhd_") && !benchmark.starts_with("grmhd_")) {
        for (auto key : {"hydro.valenciaLimiter", "hydro.shockThreshold", "hydro.atmosphereDensity",
                 "hydro.atmospherePressure", "hydro.atmosphereCutoff", "hydro.maxMagnetization"}) {
            if (!values[key].defaulted()) {
                throw std::invalid_argument(std::string(key) + " requires GRHD or GRMHD");
            }
        }
    }
    if ((benchmark == "schwarzschild" || benchmark == "kerr") && values["grid.boxLength"].defaulted()) {
        opts.grid.boxLength = 4;
    }
    if (benchmark == "schwarzschild_puncture" && values["grid.boxLength"].defaulted()) {
        opts.grid.boxLength = 12;
    }
    if (star) {
        if (values["grid.boxLength"].defaulted()) {
            opts.grid.boxLength = 32;
        }
        if (values["hydro.atmosphereDensity"].defaulted() &&
            values["hydro.atmospherePressure"].defaulted()) {
            opts.hydro.atmosphereDensity = 1.e-10;
            opts.hydro.atmospherePressure = 1.e-18;
        }
    }
    if ((star || benchmark == "brio_wu" || benchmark == "brio_wu_3d" || benchmark == "grmhd_shock") &&
        values["hydro.gamma"].defaulted()) {
        opts.hydro.gamma = hydro.eos == "bsk24" ? 1.75 : 2;
    }
    if ((benchmark == "mhd_rotor" || benchmark == "mhd_rotor_3d" || benchmark == "grhd_shock") &&
        values["hydro.gamma"].defaulted()) {
        opts.hydro.gamma = 1.4;
    }
    if (values["radiation.clightRsla"].defaulted()) {
        if (benchmark.starts_with("pressure_tube")) {
            opts.radiation.clightRsla = 2.99792458e10 / 4.03e8;
        } else if (benchmark.starts_with("dusty_shell")) {
            opts.radiation.clightRsla = 2.99792458e10 / (860 * 2e5);
        }
    }
    if (!values.count("output.interval") && opts.run.problem == "sod") {
        opts.output.interval = 1;
    }
    checkStarFormationOptions(opts, values, benchmark);
    setOptions(opts);
    return true;
}

void setOptions(Options const& opts) {
    if (hpx::get_locality_id() == 0) {
        std::vector<hpx::future<void>> futs;
        for (auto const &id : hpx::find_all_localities()) {
            if (hpx::naming::get_locality_id_from_id(id) != 0) {
                futs.push_back(hpx::async<setOptions_action>(id, opts));
            }
        }
        for (auto &future : futs) {
            future.get();
        }
    }
    globalOptions = opts;
}
