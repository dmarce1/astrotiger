#include <array>
#include <cstdlib>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <gtest/gtest.h>
#include <hpx/modules/serialization.hpp>

#include "../src/amr_time_options.hpp"
#include "options.hpp"

TEST(Options, PatchTimeRequiresLocalAderAndUsesWholeCycles) {
    Options opts;
    auto &a = opts.amr;
    a.levels = 2;
    std::set<std::string_view> keys;
    auto const configure = [&] { configureAmrTime(opts, keys, false); };
    configure();
    EXPECT_TRUE(a.subcycle);
    EXPECT_TRUE(a.regridByFineStep);
    a.patchTime = true;
    EXPECT_THROW(configure(), std::invalid_argument);
    opts.hydro.integrator = "ader";
    auto const *cuda = std::getenv("OCTOII_CUDA");
    if ((cuda && *cuda && std::string_view(cuda) != "0") || amr::distributed::sites() != 1) {
        EXPECT_THROW(configure(), std::invalid_argument);
        return;
    }
    configure();
    EXPECT_FALSE(a.regridByFineStep);
    EXPECT_EQ(a.regridInterval, 1);
    keys.insert("amr.regridInterval");
    a.regridInterval = 0;
    opts.run.problem = "blast-3d";
    configure();
    EXPECT_EQ(a.regridInterval, 0);
    a.ratio = 3;
    EXPECT_THROW(configure(), std::invalid_argument);
    a.ratio = 2;
    a.distributed = true;
    EXPECT_THROW(configure(), std::invalid_argument);
    a.distributed = false;
    keys.insert("amr.subcycle");
    a.subcycle = false;
    EXPECT_THROW(configure(), std::invalid_argument);
}

TEST(Options, HpxRoundTrip) {
    Options sent{};
    sent.run = {.problem = "gravity",
        .mode = "periodic",
        .configFile = "input.ini",
        .finalTime = 0.25,
        .listProblems = true};
#ifdef OCTOII_NUCLEAR
    sent.burn = {.density = 2.e7, .temperature = 1.5e9, .fuel = "{{0.7,C-12},{0.3,O-16}}"};
    sent.burn.timeUnit = 0.25;
    sent.burn.maxEnergyFraction = 0.075;
    sent.burn.initial = {0.7, 0.3};
    sent.burn.slot = {1, 0};
#endif
    sent.grid = {.boxLength = 2, .cellsPerAxis = 32, .order = 4};
    EXPECT_FALSE(sent.grid.omega.rotating());
    EXPECT_EQ(sent.grid.omega.clock, RotationClock::physical);
    sent.grid.omega = {0.25, -0.75, 2, RotationClock::supercomoving};
    EXPECT_FALSE(sent.grid.scale.enabled());
    sent.grid.scale = {0.25, 0.125, 2, 0.01, 0.4, -0.02, 0.61, true};
    sent.initial = {.totalMass = 3, .particleCount = 256};
    sent.lpt = {{0.7, 0.05, 0.24, 0.25, 2.7, 0.0}, 0.8, 0.97, 1234, true};
    sent.amr = {.layout = "octree", .blockSize = 8, .levels = 2, .threshold = 0.2, .regridInterval = 3, .subcycle = true};
    sent.amr.ratio = 3;
    sent.amr.regridByFineStep = true;
    sent.amr.shadow = true;
    EXPECT_FALSE(sent.amr.patchTime);
    sent.amr.patchTime = true;
    sent.amr.partition = AmrPartition::domain;
    sent.amr.radiationCellsPerAxis = 16;
    sent.amr.radiationLevels = 1;
    sent.amr.radiationThreshold = 0.04;
    EXPECT_FALSE(sent.hydro.weno());
    EXPECT_EQ(sent.hydro.fuShuThreshold, 0.);
    sent.hydro.fuShuThreshold = .03;
    sent.hydro.reconstruction = "weno";
    sent.hydro.integrator = "ader";
    sent.hydro.eos = "helmholtz";
    sent.hydro.sahaMixture = {{0.75, 1, 1}, {0.25, 4, 2}};
    sent.hydro.abar = 4;
    sent.hydro.zbar = 2;
    sent.hydro.densityUnit = 1e4;
    sent.hydro.velocityUnit = 3e8;
    sent.hydro.gamma = 1.4;
    sent.hydro.valenciaLimiter = false;
    sent.hydro.shockThreshold = 0.35;
    sent.hydro.atmosphereDensity = 1.e-7;
    sent.hydro.atmospherePressure = 1.e-9;
    sent.hydro.atmosphereCutoff = 1.3;
    sent.hydro.maxMagnetization = 100;
    EXPECT_EQ(sent.hydro.species, 0);
    EXPECT_TRUE(sent.hydro.composition.empty());
    sent.hydro.fixedPlasma = true;
    sent.hydro.species = 257;
    std::string mixture = "{{0.7,H},{0.3,He}},H2,C-12";
    for (int i = 3; i < sent.hydro.species; ++i) {
        mixture += ",H2";
    }
    sent.hydro.composition = chemistry::Composition::parse(mixture);
    EXPECT_EQ(sent.hydro.srhdSolver, RiemannSolver::hllc);
    sent.hydro.srhdSolver = RiemannSolver::hll;
    EXPECT_EQ(sent.hydro.mhdSolver, RiemannSolver::hlld);
    sent.hydro.mhdSolver = RiemannSolver::hll;
    EXPECT_EQ(sent.hydro.mhdCleaning, MhdCleaning::ct);
    sent.hydro.mhdCleaning = MhdCleaning::glm;
    sent.hydro.dualEnergy = {.pressureSwitch = 0.02, .updateSwitch = 0.3};
    sent.radiation.clightRsla = 4;
    sent.radiation.fldPointwiseTarget = 5.e-10;
    sent.radiation.groupEdges = "2,5";
    sent.radiation.absorption = "1,2,3";
    sent.radiation.scattering = "0,1,0";
    sent.radiation.redistribution = "none";
    sent.radiation.compton = radiation::Compton::full;
    sent.radiation.pairs = true;
    sent.radiation.positronium = true;
    sent.radiation.excitedPositronium = true;
    sent.radiation.photoionization = true;
    sent.radiation.excitedFractions = "0.01,0.02,0.03,0.04";
    sent.radiation.anisotropicThreePhoton = true;
    sent.radiation.anisotropicLeptons = true;
    sent.radiation.leptonTransport = true;
    sent.radiation.leptonFlux = -.25;
    sent.radiation.leptonScattering = 2.5;
    sent.radiation.higherPositronium = true;
    sent.radiation.relativisticPositronium = true;
    sent.radiation.thirdFractions = ".01,.02,0,0,.03,.04";
    sent.radiation.paraFraction = .01;
    sent.radiation.orthoFraction = .03;
    sent.radiation.inverseThreePhoton = true;
    sent.radiation.nonthermalCompton = true;
    sent.radiation.threePhoton = true;
    sent.radiation.threePhotonCutoff = .025;
    sent.radiation.pairGammas = "1,2,5";
    sent.radiation.pairWeights = "0,2,1";
    sent.radiation.pairFraction = .025;
    sent.radiation.gasBeta = -.85;
    sent.radiation.gasTemperature = 2e7;
    sent.gravity.multipoleDegree = 6;
    sent.gravity.darkMatter = true;
    sent.gravity.solver = gravity::Method::fmm;
    sent.gravity.dimensions = 2;
    sent.output = {.enabled = false, .interval = 5};
    sent.checkpoint = {.restart = "state.h5", .interval = 20};

    sent.mcfld = {.packetsPerCell = 32, .maxPackets = 1234567, .seed = 9876543210ULL,
        .diffusionThreshold = 5.5, .subcellInterface = true, .p1Interface = true,
        .hydro = true, .velocityX = -2.e5, .transport = "imc", .boundary = "periodic",
        .cuda = true, .maxCells = 45555};
    std::vector<char> buffer;
    {
        hpx::serialization::output_archive out(buffer);
        out << sent;
    }
    Options received{};
    hpx::serialization::input_archive in(buffer, buffer.size());
    in >> received;

    EXPECT_EQ(received.run.problem, sent.run.problem);
    EXPECT_EQ(received.run.mode, sent.run.mode);
    EXPECT_EQ(received.run.configFile, sent.run.configFile);
    EXPECT_EQ(received.run.finalTime, sent.run.finalTime);
    EXPECT_EQ(received.run.listProblems, sent.run.listProblems);
#ifdef OCTOII_NUCLEAR
    EXPECT_EQ(received.burn.density, sent.burn.density);
    EXPECT_EQ(received.burn.temperature, sent.burn.temperature);
    EXPECT_EQ(received.burn.fuel, sent.burn.fuel);
    EXPECT_EQ(received.burn.hydro, sent.burn.hydro);
    EXPECT_EQ(received.burn.timeUnit, sent.burn.timeUnit);
    EXPECT_EQ(received.burn.maxEnergyFraction, sent.burn.maxEnergyFraction);
    EXPECT_EQ(received.burn.initial, sent.burn.initial);
    EXPECT_EQ(received.burn.slot, sent.burn.slot);
#endif
    EXPECT_EQ(received.grid.boxLength, sent.grid.boxLength);
    EXPECT_EQ(received.grid.cellsPerAxis, sent.grid.cellsPerAxis);
    EXPECT_EQ(received.grid.order, sent.grid.order);
    EXPECT_EQ(received.grid.omega.x, sent.grid.omega.x);
    EXPECT_EQ(received.grid.omega.y, sent.grid.omega.y);
    EXPECT_EQ(received.grid.omega.z, sent.grid.omega.z);
    EXPECT_EQ(received.grid.omega.clock, sent.grid.omega.clock);
    EXPECT_EQ(received.grid.scale, sent.grid.scale);
    EXPECT_EQ(received.initial.totalMass, sent.initial.totalMass);
    EXPECT_EQ(received.initial.particleCount, sent.initial.particleCount);
    EXPECT_EQ(received.lpt.background.hubble, sent.lpt.background.hubble);
    EXPECT_EQ(received.lpt.background.omegaB, sent.lpt.background.omegaB);
    EXPECT_EQ(received.lpt.background.omegaC, sent.lpt.background.omegaC);
    EXPECT_EQ(received.lpt.background.heliumMassFraction, sent.lpt.background.heliumMassFraction);
    EXPECT_EQ(received.lpt.background.cmbTemperature, sent.lpt.background.cmbTemperature);
    EXPECT_EQ(received.lpt.background.nEff, sent.lpt.background.nEff);
    EXPECT_EQ(received.lpt.sigma8, sent.lpt.sigma8);
    EXPECT_EQ(received.lpt.spectralIndex, sent.lpt.spectralIndex);
    EXPECT_EQ(received.lpt.seed, sent.lpt.seed);
    EXPECT_EQ(received.lpt.closePack, sent.lpt.closePack);
    EXPECT_EQ(received.amr.layout, sent.amr.layout);
    EXPECT_EQ(received.amr.blockSize, sent.amr.blockSize);
    EXPECT_EQ(received.amr.levels, sent.amr.levels);
    EXPECT_EQ(received.amr.ratio, sent.amr.ratio);
    EXPECT_EQ(received.amr.threshold, sent.amr.threshold);
    EXPECT_EQ(received.amr.radiationCellsPerAxis, sent.amr.radiationCellsPerAxis);
    EXPECT_EQ(received.amr.radiationLevels, sent.amr.radiationLevels);
    EXPECT_EQ(received.amr.radiationThreshold, sent.amr.radiationThreshold);
    EXPECT_EQ(received.amr.regridInterval, sent.amr.regridInterval);
    EXPECT_EQ(received.amr.subcycle, sent.amr.subcycle);
    EXPECT_EQ(received.amr.regridByFineStep, sent.amr.regridByFineStep);
    EXPECT_EQ(received.amr.shadow, sent.amr.shadow);
    EXPECT_EQ(received.amr.patchTime, sent.amr.patchTime);
    EXPECT_EQ(received.amr.partition, sent.amr.partition);
    EXPECT_TRUE(received.hydro.weno());
    EXPECT_EQ(received.hydro.fuShuThreshold, sent.hydro.fuShuThreshold);
    EXPECT_EQ(received.hydro.integrator, sent.hydro.integrator);
    EXPECT_EQ(received.hydro.eos, sent.hydro.eos);
    EXPECT_EQ(received.hydro.sahaMixture, sent.hydro.sahaMixture);
    EXPECT_EQ(received.hydro.abar, sent.hydro.abar);
    EXPECT_EQ(received.hydro.zbar, sent.hydro.zbar);
    EXPECT_EQ(received.hydro.densityUnit, sent.hydro.densityUnit);
    EXPECT_EQ(received.hydro.velocityUnit, sent.hydro.velocityUnit);
    EXPECT_EQ(received.hydro.gamma, sent.hydro.gamma);
    EXPECT_EQ(received.hydro.valenciaLimiter, sent.hydro.valenciaLimiter);
    EXPECT_EQ(received.hydro.shockThreshold, sent.hydro.shockThreshold);
    EXPECT_EQ(received.hydro.atmosphereDensity, sent.hydro.atmosphereDensity);
    EXPECT_EQ(received.hydro.atmospherePressure, sent.hydro.atmospherePressure);
    EXPECT_EQ(received.hydro.atmosphereCutoff, sent.hydro.atmosphereCutoff);
    EXPECT_EQ(received.hydro.maxMagnetization, sent.hydro.maxMagnetization);
    EXPECT_EQ(received.hydro.species, sent.hydro.species);
    EXPECT_EQ(received.hydro.composition, sent.hydro.composition);
    EXPECT_EQ(received.hydro.fixedPlasma, sent.hydro.fixedPlasma);
    EXPECT_EQ(received.hydro.srhdSolver, sent.hydro.srhdSolver);
    EXPECT_EQ(received.hydro.mhdSolver, sent.hydro.mhdSolver);
    EXPECT_EQ(received.hydro.mhdCleaning, sent.hydro.mhdCleaning);
    EXPECT_EQ(received.hydro.dualEnergy.pressureSwitch, sent.hydro.dualEnergy.pressureSwitch);
    EXPECT_EQ(received.hydro.dualEnergy.updateSwitch, sent.hydro.dualEnergy.updateSwitch);
    EXPECT_EQ(received.radiation.clightRsla, sent.radiation.clightRsla);
    EXPECT_EQ(received.radiation.fldPointwiseTarget, sent.radiation.fldPointwiseTarget);
    EXPECT_EQ(received.radiation.groupEdges, sent.radiation.groupEdges);
    EXPECT_EQ(received.radiation.absorption, sent.radiation.absorption);
    EXPECT_EQ(received.radiation.scattering, sent.radiation.scattering);
    EXPECT_EQ(received.radiation.redistribution, sent.radiation.redistribution);
    EXPECT_EQ(received.radiation.compton, sent.radiation.compton);
    EXPECT_EQ(received.radiation.pairs, sent.radiation.pairs);
    EXPECT_EQ(received.radiation.positronium, sent.radiation.positronium);
    EXPECT_EQ(received.radiation.excitedPositronium, sent.radiation.excitedPositronium);
    EXPECT_EQ(received.radiation.photoionization, sent.radiation.photoionization);
    EXPECT_EQ(received.radiation.excitedFractions, sent.radiation.excitedFractions);
    EXPECT_EQ(received.radiation.anisotropicThreePhoton, sent.radiation.anisotropicThreePhoton);
    EXPECT_EQ(received.radiation.anisotropicLeptons, sent.radiation.anisotropicLeptons);
    EXPECT_EQ(received.radiation.leptonTransport, sent.radiation.leptonTransport);
    EXPECT_EQ(received.radiation.leptonFlux, sent.radiation.leptonFlux);
    EXPECT_EQ(received.radiation.leptonScattering, sent.radiation.leptonScattering);
    EXPECT_EQ(received.radiation.higherPositronium, sent.radiation.higherPositronium);
    EXPECT_EQ(received.radiation.relativisticPositronium, sent.radiation.relativisticPositronium);
    EXPECT_EQ(received.radiation.thirdFractions, sent.radiation.thirdFractions);
    EXPECT_EQ(received.radiation.paraFraction, sent.radiation.paraFraction);
    EXPECT_EQ(received.radiation.orthoFraction, sent.radiation.orthoFraction);
    EXPECT_EQ(received.radiation.inverseThreePhoton, sent.radiation.inverseThreePhoton);
    EXPECT_EQ(received.radiation.nonthermalCompton, sent.radiation.nonthermalCompton);
    EXPECT_EQ(received.radiation.threePhoton, sent.radiation.threePhoton);
    EXPECT_EQ(received.radiation.threePhotonCutoff, sent.radiation.threePhotonCutoff);
    EXPECT_EQ(received.radiation.pairGammas, sent.radiation.pairGammas);
    EXPECT_EQ(received.radiation.pairWeights, sent.radiation.pairWeights);
    EXPECT_EQ(received.radiation.pairFraction, sent.radiation.pairFraction);
    EXPECT_EQ(received.radiation.gasBeta, sent.radiation.gasBeta);
    EXPECT_EQ(received.radiation.gasTemperature, sent.radiation.gasTemperature);
    EXPECT_EQ(received.gravity.multipoleDegree, sent.gravity.multipoleDegree);
    EXPECT_EQ(received.gravity.darkMatter, sent.gravity.darkMatter);
    EXPECT_EQ(received.gravity.solver, sent.gravity.solver);
    EXPECT_EQ(received.gravity.dimensions, sent.gravity.dimensions);
    EXPECT_EQ(received.output.enabled, sent.output.enabled);
    EXPECT_EQ(received.output.interval, sent.output.interval);
    EXPECT_EQ(received.checkpoint.restart, sent.checkpoint.restart);
    EXPECT_EQ(received.checkpoint.interval, sent.checkpoint.interval);
    EXPECT_EQ(received.mcfld, sent.mcfld);
}

TEST(Options, HpxRebuildsLocalSahaProjection) {
    Options sent{};
    auto& hydro = sent.hydro;
    hydro.eos = "helmholtz";
    hydro.species = 2;
    hydro.composition = chemistry::Composition::parse("HD,{{0.5,H2},{0.5,He-4}}");
    hydro.sahaH2 = hydro.sahaDeuterium = true;
    hydro.sahaHydrogenIons = hydro.sahaDeuteriumIons = hydro.sahaHeliumHydrides = true;
    hydro.sahaLithiumHydrides = true;
    hydro.sahaOxygenMolecules = true;
    hydro.sahaDeuteratedOxygen = true;
    hydro.sahaOxygenIons = true;
    hydro.sahaDeuteratedOxygenIons = true;
    hydro.sahaFormylIons = true;
    hydro.sahaIsoformylIons = true;
    hydro.sahaCarbonHydrides = true;
    hydro.sahaMethylene = true;
    hydro.useLocalSaha();

    std::vector<char> buffer;
    {
        hpx::serialization::output_archive out(buffer);
        out << sent;
    }
    Options received{};
    hpx::serialization::input_archive in(buffer, buffer.size());
    in >> received;
    EXPECT_TRUE(received.hydro.localSaha);
    EXPECT_TRUE(received.hydro.sahaH2);
    EXPECT_TRUE(received.hydro.sahaDeuterium);
    EXPECT_TRUE(received.hydro.sahaHydrogenIons);
    EXPECT_TRUE(received.hydro.sahaDeuteriumIons);
    EXPECT_TRUE(received.hydro.sahaHeliumHydrides);
    EXPECT_TRUE(received.hydro.sahaLithiumHydrides);
    EXPECT_TRUE(received.hydro.sahaOxygenMolecules);
    EXPECT_TRUE(received.hydro.sahaDeuteratedOxygen);
    EXPECT_TRUE(received.hydro.sahaOxygenIons);
    EXPECT_TRUE(received.hydro.sahaDeuteratedOxygenIons);
    EXPECT_TRUE(received.hydro.sahaFormylIons);
    EXPECT_TRUE(received.hydro.sahaIsoformylIons);
    EXPECT_TRUE(received.hydro.sahaCarbonHydrides);
    EXPECT_TRUE(received.hydro.sahaMethylene);
    EXPECT_LT(received.hydro.sahaProjection.deuterium, received.hydro.sahaProjection.charges.size());
    EXPECT_EQ(received.hydro.sahaProjection.deuterium, hydro.sahaProjection.deuterium);
    EXPECT_TRUE(received.hydro.localPlasma());
    EXPECT_EQ(received.hydro.sahaProjection.charges, hydro.sahaProjection.charges);
    EXPECT_EQ(received.hydro.sahaProjection.weights, hydro.sahaProjection.weights);
}

#ifdef OCTOII_NUCLEAR
TEST(Options, ReactingHydroUsesBaryonFractionsOnEveryLocality) {
    Options sent{};
    sent.hydro.composition = chemistry::Composition::parse("H-1,He-4");
    EXPECT_LT(sent.hydro.composition.abundances(0).protons, 1.);
    sent.hydro.species = 2;
    sent.burn.hydro = true;
    sent.hydro.composition.useMassNumbers();
    std::vector<char> data;
    {
        hpx::serialization::output_archive output(data);
        output << sent;
    }
    Options copy{};
    hpx::serialization::input_archive input(data, data.size());
    input >> copy;
    ASSERT_TRUE(copy.burn.hydro);
    EXPECT_EQ(copy.hydro.composition, sent.hydro.composition);
    auto const plasma = copy.hydro.composition.plasma(std::array{0.5, 0.5}, 0);
    EXPECT_DOUBLE_EQ(plasma.abar, 1.6);
    EXPECT_DOUBLE_EQ(plasma.zbar / plasma.abar, 0.75);
}
#endif
