// Runtime parameters and command-line parsing interface.
/*
 * options.hpp
 *
 *  Created on: Jan 13, 2025
 *      Author: dmarce1
 */

#ifndef INCLUDE_OPTIONS_HPP_
#define INCLUDE_OPTIONS_HPP_

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "abel_modern.hpp"
#include "chemistry.hpp"
#include "cosmology.hpp"
#include "gravity.hpp"
#include "lightcone_parameters.hpp"
#include "lpt_parameters.hpp"
#include "multigroup.hpp"
#include "riemann_solver.hpp"
#include "rockstar_settings.hpp"
#include "scf.hpp"
#include "star_formation.hpp"

enum class RotationClock : int { physical, supercomoving };

enum class AmrPartition : unsigned char { morton, domain, level };

enum class MhdCleaning : int {
    ct,    // Constrained transport.
    glm    // Generalized Lagrange multiplier.
};

// Member paths match the public command-line and INI keys.
struct Options {
    struct Run {
        std::string problem = "sod";
        std::string mode;
        std::string configFile;
        double finalTime = 0;    // Zero selects the problem default.
        bool listProblems = false;
    } run;

#ifdef OCTOII_NUCLEAR
    struct Burn {
        double density = 1.e7;
        double temperature = 1.e9;
        std::string fuel = "He-4";
        bool hydro = false;
        double timeUnit = 1;    // seconds per code time
        double maxEnergyFraction = 0.1;
        // One entry per evolved isotope, independent of any mesh.
        std::vector<unsigned char> slot;    // network index -> transported field
        std::vector<double> initial;        // fuel fractions in transport order
    } burn;
#endif

    struct Abel {
        bool modern = true;
        bool hydro = false;
        double timeUnit = 1.e11;    // seconds per code time
        double maxEnergyFraction = 0.1;
        double tolerance = 1.e-4;
        ::abel::Environment field;
        std::vector<double> initial;
        std::optional<::abel::modern::Network> modernNetwork;
        std::optional<::abel::Network> network;
    } abel;

    bool reacting() const {
#ifdef OCTOII_NUCLEAR
        if (burn.hydro)
            return true;
#endif
        return abel.hydro;
    }

    struct Grid {
        double boxLength = 1;
        int cellsPerAxis = 0;    // Zero selects the problem default.
        int order = 0;
        struct Omega {
            double x = 0;
            double y = 0;
            double z = 0;
            RotationClock clock = RotationClock::physical;

            bool rotating() const {
                return x != 0 || y != 0 || z != 0;
            }
        } omega;
        cosmology::ScaleFactor scale;
    } grid;

    rockstar::Settings rockstar;

    struct Initial {
        double totalMass = 1.0e-3;
        std::size_t particleCount = 10000;
    } initial;

    cosmology::LptParameters lpt;
    double lptEpoch = 1;    // Initial snapshot only for stationary gas + dark matter.

    struct Amr {
        std::string layout = "patch";
        int blockSize = 4;
        int levels = 0;
        int ratio = 2;
        double threshold = 0.08;
        // Unspecified radiation settings inherit the corresponding gas setting.
        int radiationCellsPerAxis = 0;
        int radiationLevels = -1;
        double radiationThreshold = 0;
        int regridInterval = 4;
        bool subcycle = false;
        bool regridByFineStep = false;
        bool parallel = true;
        bool distributed = false;
        int batchCycles = 0;
        AmrPartition partition = AmrPartition::level;
        bool shadow = false;
        bool patchTime = false;
    } amr;

    struct Hydro {
        std::string integrator = "rk";
        double fuShuThreshold = 0;    // Zero applies the moment limiter in every cell.
        std::string reconstruction = "modal";
        bool weno() const {
            return reconstruction == "weno";
        }
        bool nodal() const {
            return reconstruction == "nodal";
        }
        void checkReconstruction() const {
            if (reconstruction != "modal" && !weno() && !nodal())
                throw std::invalid_argument("Expected reconstruction modal, nodal or weno");
        }
        std::string eos = "ideal";
        struct Nucleus {
            double fraction;    // Mass fraction, fixed for this run.
            double mass;        // A
            int charge;         // Nuclear Z, not the equilibrium free charge.

            bool operator==(Nucleus const&) const = default;

            void serialize(auto& ar, unsigned) {
                ar & fraction & mass & charge;
            }
        };
        std::vector<Nucleus> sahaMixture;    // Explicit fixed composition.
        bool localSaha = false;
        bool sahaH2 = false;    // Equilibrate H2 with neutral and ionized hydrogen.
        bool sahaDeuterium = false;    // Count H, D separately and equilibrate HD and D2.
        bool sahaHydrogenIons = false;    // Include H-, H2+ and H3+ in molecular equilibrium.
        bool sahaDeuteriumIons = false;    // Extend equilibrium to D-bearing ions.
        bool sahaHeliumHydrides = false;    // Equilibrate HeH+ and HeD+ with the resolved isotopes.
        bool sahaLithiumHydrides = false;    // LiH, LiD, LiH+ and LiD+.
        bool sahaOxygenMolecules = false;    // CO, OH and H2O.
        bool sahaDeuteratedOxygen = false;    // OD, HDO and D2O.
        bool sahaOxygenIons = false;    // CO+, OH+, H2O+ and H3O+.
        bool sahaDeuteratedOxygenIons = false;    // OD+, HDO+, D2O+, H2DO+, HD2O+ and D3O+.
        bool sahaFormylIons = false;    // HCO+ and DCO+.
        bool sahaIsoformylIons = false;    // HOC+ and DOC+.
        bool sahaCarbonHydrides = false;    // CH, CD and their singly charged ions.
        bool sahaMethylene = false;         // CH2, CHD, CD2 and their singly charged ions.
        chemistry::Composition::Ionization sahaProjection;
        void useLocalSaha() {
            if (composition.empty())
                throw std::invalid_argument("hydro.sahaMixture=local requires hydro.composition");
            sahaProjection = composition.ionization(sahaDeuterium);
            localSaha = true;
        }
        double abar = 12;
        double zbar = 6;
        double densityUnit = 1e5;     // g/cm^3
        double velocityUnit = 2e8;    // cm/s
        double gamma = 5.0 / 3.0;
        bool valenciaLimiter = true;
        double shockThreshold = 0.2;
        double atmosphereDensity = 0;
        double atmospherePressure = 0;
        double atmosphereCutoff = 1.01;
        double maxMagnetization = 0;
        double starOmega = 0.01509; // d(phi)/dt, BU2 in G=c=M_sun=1
        RiemannSolver srhdSolver = kDefaultSrhdSolver;
        RiemannSolver mhdSolver = kDefaultMhdSolver;
        MhdCleaning mhdCleaning = MhdCleaning::ct;
        double magneticDiffusivity = 0;    // eta = 1/(mu_0 sigma) in code units
        int species = 0;
        chemistry::Composition composition;
        bool fixedPlasma = false;    // Explicit abar/zbar keep labelled tracers passive.
        bool localPlasma() const {
            return eos == "helmholtz" && !composition.empty() && !fixedPlasma && sahaMixture.empty();
        }
        struct DualEnergy {
            double pressureSwitch = 0.001;
            double updateSwitch = 0.1;
        } dualEnergy;
    } hydro;

    struct Radiation {
        double clightRsla = 1;    // c / c_hat, applied to radiation time derivatives.
        double fldPointwiseTarget = 0.;    // Omitted disables the measured diffusion bound.
        std::string groupEdges;    // Internal h nu / (kB T_ref) boundaries.
        std::string absorption;
        std::string scattering;
        std::string redistribution = "doppler";
        radiation::Compton compton = radiation::Compton::none;
        bool pairs = false;
        bool positronium = false;
        bool excitedPositronium = false, photoionization = false;
        std::string excitedFractions;    // 2S and 2P, para then ortho for each.
        bool anisotropicThreePhoton = false;
        bool higherPositronium = false, relativisticPositronium = false;
        std::string thirdFractions;    // 3S, 3P and 3D, para then ortho.
        bool anisotropicLeptons = false;
        bool leptonTransport = false;
        double leptonFlux = 0., leptonScattering = 0.;
        double paraFraction = 0, orthoFraction = 0;    // Bound atoms per net electron.
        bool nonthermalCompton = false;
        bool inverseThreePhoton = false;
        bool threePhoton = false;
        double threePhotonCutoff = .01;    // Minimum photon energy in units of COM beam energy.
        std::string pairGammas;    // Lab Lorentz factors for transport, otherwise comoving.
        std::string pairWeights;   // Relative initial abundances per kinetic node.
        double pairFraction = 0;    // Initial positrons per net electron.
        double gasBeta = 0.01;    // Initial v_x/c for full relativistic exchange.
        double gasTemperature = 0;    // Initial slab temperature in K, zero for automatic.

        bool grouped() const {
            return !groupEdges.empty() || !absorption.empty() || !scattering.empty();
        }
    } radiation;

    struct Gravity {
        bool selfGravity = false;
        bool isolated = false;
        int multipoleDegree = 4;
        bool darkMatter = false;
        gravity::Method solver = gravity::Method::multigrid;
        int dimensions = 3;
    } gravity;

    star_formation::Parameters starFormation;

    scf::Parameters scf;

    struct Output {
        bool enabled = true;
        int interval = 0;    // Endpoints only unless the problem specifies a cadence.
    } output;

    lightcone::Parameters lightcone;

    struct Checkpoint {
        std::string restart;
        int interval = 100;
    } checkpoint;

    struct Mcfld {
        std::size_t packetsPerCell = 8;
        std::size_t maxPackets = 4194304;
        std::uint64_t seed = 42;
        double diffusionThreshold = 3;
        bool subcellInterface = false;
        bool p1Interface = false;
        bool hydro = false;
        double velocityX = 0;
        std::string transport = "hybrid";
        std::string boundary = "reflecting";

        bool cuda = false;
        std::size_t maxCells = 524288;

        bool operator==(Mcfld const&) const = default;
    } mcfld;

    void serialize(auto& ar, unsigned) {
        ar & run.problem & run.mode & run.configFile & run.finalTime & run.listProblems;
#ifdef OCTOII_NUCLEAR
        ar & burn.density & burn.temperature & burn.fuel & burn.hydro & burn.timeUnit;
        ar & burn.maxEnergyFraction & burn.slot & burn.initial;
#endif
        ar & grid.boxLength & grid.cellsPerAxis & grid.order;
        ar & grid.omega.x & grid.omega.y & grid.omega.z & grid.omega.clock;
        auto& scale = grid.scale;
        ar & scale.initial & scale.rate & scale.hubbleConstant & scale.omegaRadiation;
        ar & scale.omegaMatter & scale.omegaCurvature & scale.omegaLambda & scale.contracting;
        ar & rockstar.enabled;
        if (rockstar.enabled)
            ar & rockstar.linkingLength & rockstar.softening;
        ar & initial.totalMass & initial.particleCount;
        auto& background = lpt.background;
        ar & background.hubble & background.omegaB & background.omegaC;
        ar & background.heliumMassFraction & background.cmbTemperature & background.nEff;
        ar & lpt.sigma8 & lpt.spectralIndex & lpt.seed & lpt.closePack & lptEpoch;
        ar & amr.layout & amr.blockSize & amr.levels & amr.ratio & amr.threshold;
        ar & amr.radiationCellsPerAxis & amr.radiationLevels & amr.radiationThreshold;
        ar & amr.regridInterval & amr.subcycle & amr.parallel & amr.distributed & amr.batchCycles;
        ar & amr.partition & amr.regridByFineStep & amr.shadow & amr.patchTime;
        ar & hydro.reconstruction;
        ar & hydro.fuShuThreshold;
        ar & hydro.integrator & hydro.eos & hydro.abar & hydro.zbar & hydro.densityUnit & hydro.velocityUnit;
        ar & hydro.sahaMixture;
        ar & hydro.gamma & hydro.srhdSolver & hydro.mhdSolver & hydro.mhdCleaning;
        ar & hydro.magneticDiffusivity & hydro.species;
        ar & hydro.valenciaLimiter & hydro.shockThreshold & hydro.atmosphereDensity;
        ar & hydro.atmospherePressure & hydro.atmosphereCutoff & hydro.maxMagnetization;
        if (run.problem == "grhd_rotating_star")
            ar & hydro.starOmega;
        ar & hydro.composition & hydro.fixedPlasma & hydro.localSaha & hydro.sahaH2 & hydro.sahaDeuterium;
        ar & hydro.sahaHydrogenIons & hydro.sahaDeuteriumIons & hydro.sahaHeliumHydrides;
        ar & hydro.sahaLithiumHydrides;
        ar & hydro.sahaOxygenMolecules;
        ar & hydro.sahaDeuteratedOxygen;
        ar & hydro.sahaOxygenIons;
        ar & hydro.sahaDeuteratedOxygenIons;
        ar & hydro.sahaFormylIons;
        ar & hydro.sahaIsoformylIons & hydro.sahaCarbonHydrides & hydro.sahaMethylene;
        if constexpr (requires { ar >> hydro.localSaha; }) {
            if (hydro.localSaha)
                hydro.useLocalSaha();
            else
                hydro.sahaProjection = {};
        }
        ar & abel.hydro;
        if (abel.hydro) {
            ar & abel.timeUnit & abel.maxEnergyFraction & abel.tolerance & abel.field.redshift;
            for (auto& x : abel.field.photo)
                ar & x;
            for (auto& x : abel.field.heating)
                ar & x;
            ar & abel.modern;
            if (abel.modern)
                ar & abel.field.shieldingLength;
            if constexpr (requires { ar >> hydro.species; }) {
                if (abel.modern) {
                    abel.network.reset();
                    abel.modernNetwork.emplace(hydro.composition);
                } else {
                    abel.field.shieldingLength = 0.;
                    abel.modernNetwork.reset();
                    abel.network.emplace(hydro.composition);
                }
                abel.initial.resize(hydro.composition.size());
            }
            for (auto& mass : abel.initial)
                ar & mass;
        }
#ifdef OCTOII_NUCLEAR
        if constexpr (requires { ar >> hydro.species; }) {
            if (burn.hydro)
                hydro.composition.useMassNumbers();
        }
#endif
        ar & hydro.dualEnergy.pressureSwitch & hydro.dualEnergy.updateSwitch;
        ar & radiation.clightRsla & radiation.fldPointwiseTarget & radiation.groupEdges & radiation.absorption & radiation.scattering;
        ar & radiation.redistribution & radiation.compton & radiation.gasTemperature
           & radiation.gasBeta & radiation.pairs & radiation.pairFraction;
        ar & radiation.positronium & radiation.paraFraction & radiation.orthoFraction
           & radiation.nonthermalCompton & radiation.inverseThreePhoton
           & radiation.excitedPositronium & radiation.photoionization
           & radiation.excitedFractions & radiation.anisotropicThreePhoton
           & radiation.higherPositronium & radiation.thirdFractions
           & radiation.relativisticPositronium & radiation.anisotropicLeptons
           & radiation.leptonTransport & radiation.leptonFlux & radiation.leptonScattering;
        ar & radiation.threePhoton & radiation.threePhotonCutoff
           & radiation.pairGammas & radiation.pairWeights;
        ar & gravity.multipoleDegree & gravity.selfGravity & gravity.darkMatter;
        ar & gravity.solver & gravity.dimensions & gravity.isolated;
        ar & starFormation;
        if (run.problem == "scf")
            ar & scf;
        ar & output.enabled & output.interval;
        ar & lightcone.enabled;
        if (lightcone.enabled)
            ar & lightcone.mapSize & lightcone.directory & lightcone.observerTime & lightcone.interval;
        ar & checkpoint.restart & checkpoint.interval;
        ar & mcfld.packetsPerCell & mcfld.maxPackets & mcfld.seed;
        ar & mcfld.diffusionThreshold & mcfld.subcellInterface & mcfld.p1Interface;
        ar & mcfld.hydro & mcfld.velocityX & mcfld.transport & mcfld.boundary;
        ar & mcfld.cuda & mcfld.maxCells;
    }
};

// Header-only users (including the convergence driver) use the same defaults
// as HPX localities before processOptions distributes the parsed settings.
inline Options globalOptions{};

inline Options const& getOptions() {
    return globalOptions;
}

bool processOptions(int, char*[]);

#endif /* INCLUDE_OPTIONS_HPP_ */
