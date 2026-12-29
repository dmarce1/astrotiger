// Console-driven production HPX backend. Compare the entire ordered census
// with the serial operator, including the next draw after a migration.
namespace distributed_diffusion {

void comparePackets(Checks &checks, std::vector<Packet> const &a, std::vector<Packet> const &b,
    bool device = false) {
    checks.require(a.size() == b.size(), "census size");
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
        auto const &u = a[i];
        auto const &v = b[i];
        checks.require(u.cell == v.cell && u.randomState == v.randomState && u.remaining == v.remaining,
            "cell, time and RNG");
        if (device) {
            // CUDA sincos and host trigonometric functions can differ by ulps.
            for (int d = 0; d < 3; ++d)
                checks.require(std::abs(u.direction[d] - v.direction[d]) <= 2.e-11 &&
                    std::abs((u.position[d] - v.position[d]).value()) <= 2.e-11, "CUDA trajectory");
        } else {
            checks.require(u.direction == v.direction && u.position == v.position, "trajectory");
        }
        checks.require(std::abs(u.energy.value() - v.energy.value()) <=
            1.e-11 * std::max(u.energy.value(), v.energy.value()), "census energy");
    }
}

Config setup() {
    Config c;
    c.nx = 5;
    c.ny = 3;
    c.nz = 3;
    c.length = make<Length>(5.);
    c.lightSpeed = make<Velocity>(1.);
    c.cv = make<SpecificHeat>(1.);
    c.radiationConstant = make<RadiationConstant>(.1);
    c.linearTolerance = 1.e-13;
    c.couplingTolerance = 1.e-10;
    c.diffusionThreshold = 12.;
    c.packetsPerCell = 16;
    c.materialOpacity.model = OpacityModel::kramers;
    c.materialOpacity.kramersCoefficient = make<KramersCoefficient>(.0001);
    c.materialOpacity.scattering = make<MassOpacity>(1.);
    return c;
}

void evolve(Checks &checks, std::shared_ptr<Distribution> const &backend, Boundary boundary,
    bool cuts, RadiationMode mode) {
    auto c = setup();
    c.boundary = boundary;
    c.mode = mode;
    c.subcellInterface = cuts;
    Grid grid(c);
    for (size_t i = 0; i < grid.size(); ++i) {
        auto const [x, y, z] = grid.coordinates(i);
        double const density = 4. + 4. * x + .25 * (y - 1);
        auto const heat = make<EnergyDensity>(density);
        grid.gas[i] = {make<Density>(density), {}, heat, heat};
        grid.radiation[i] = make<EnergyDensity>(.2 + .03 * y + .04 * z);
    }
    Grid reference = grid;
    Radiation serial(c);
    serial.initialize(reference);
    c.distribution = backend;
    Radiation parallel(c);
    parallel.initialize(grid);
    auto const initial = totalEnergy(grid);
    Diagnostics a, b;
    double error = 0.;
    auto compare = [&](auto u, auto v) {
        double const delta = std::abs(u.value() - v.value());
        checks.require(delta <= 2.e-11 * std::max(1., std::abs(v.value())), "field/tally");
        error = std::max(error, delta);
    };
    size_t mixed = 0, across = 0;
    auto const &owners = backend->ownership(grid);
    if (cuts) {
        auto const faces = buildDiffusionFaces(grid, c);
        for (size_t i = 0; i < grid.size(); ++i) {
            if (!grid.diffusionRegion[i].cut)
                continue;
            ++mixed;
            for (auto const &face : faces[i])
                if (face.coupled && owners[i] != owners.at(face.other))
                    ++across;
        }
        checks.require(mixed && across, "coupled cut conductance across owners");
    }
    for (int n = 0; n < 2; ++n) {
        serial.step(reference, make<Time>(.12), a);
        parallel.step(grid, make<Time>(.12), b);
        validateState(grid, c);
        for (size_t i = 0; i < grid.size(); ++i) {
            checks.require(diffusionFraction(grid, i) == diffusionFraction(reference, i),
                "diffusion volume");
            compare(grid.radiation[i], reference.radiation[i]);
            compare(grid.radiationLab[i], reference.radiationLab[i]);
            if (cuts)
                compare(grid.radiationStreaming[i], reference.radiationStreaming[i]);
            compare(grid.gas[i].energy, reference.gas[i].energy);
            compare(grid.gas[i].thermalEnergy, reference.gas[i].thermalEnergy);
            for (int d = 0; d < 3; ++d)
                compare(grid.gas[i].momentum[d], reference.gas[i].momentum[d]);
        }
        comparePackets(checks, parallel.packets(), serial.packets());
        compare(b.mcToDiffusion, a.mcToDiffusion);
        compare(b.diffusionToMc, a.diffusionToMc);
        compare(b.escapedRadiation, a.escapedRadiation);
        compare(b.externalWork, a.externalWork);
        checks.require(b.linearIterations > 0 && b.linearResidual <= 2 * c.linearTolerance &&
            b.crossings == a.crossings, "true residual and crossing count");
    }
    double const drift = (totalEnergy(grid) + b.externalWork + b.escapedRadiation - initial) / initial;
    checks.require(std::abs(drift) < 1.e-11, "global radiation + material energy");
    checks.require(b.diffusionGhostReads && b.diffusionGhostValues >= b.diffusionGhostReads,
        "nonempty peer reads");
    if (mode == RadiationMode::hybrid)
        checks.require(b.migrations && b.mcToDiffusion > Energy{} && b.diffusionToMc > Energy{},
            "migrations and bidirectional conversion");
    std::printf("MCFLD uniform sites=%zu boundary=%d cuts=%zu coupled_remote=%zu "
        "migrations=%zu reads=%zu ghost_bytes=%zu residual=%.3g error=%.3g drift=%.3g\n",
        d::sites(), int(boundary), mixed, across, b.migrations, b.diffusionGhostReads,
        b.diffusionGhostValues * sizeof(double), b.linearResidual, error, drift);
}

// Attenuate before migrating. The next cell is vacuum. Every bundle reaches
// the diffusion interface below the original threshold but at exactly its
// migration weight, so resetting the reference would suppress every draw.
void tails(Checks &checks, std::shared_ptr<Distribution> const &backend) {
    auto c = setup();
    c.nx = 6;
    c.ny = c.nz = 1;
    c.length = make<Length>(6.);
    c.subcellInterface = true;
    c.interfaceTailFraction = .75;
    c.materialOpacity.model = OpacityModel::prescribed;
    c.distribution = backend;
    Grid grid(c);
    size_t const from = grid.size() / d::sites() - 1, target = from + 2;
    for (auto &gas : grid.gas)
        gas.density = make<Density>(1.);
    grid.kappaAbsorption[from] = make<MassOpacity>(2.);
    grid.diffusion[target] = 1;
    grid.diffusionRegion[target].fraction = 1.;
    auto const dt = make<Time>(1.51);
    std::vector<double> fleck(grid.size(), 1.);
    std::vector<VelocityVector> frame(grid.size());
    std::vector<Packet> input;
    for (uint64_t seed = 1; seed <= 64; ++seed)
        input.push_back({grid.center(from), {1., 0., 0.}, make<Energy>(1.), from, seed, dt});
    auto run = [&](auto &rays, Diagnostics &diag) {
        return backend->stream(grid, c, rays, dt, fleck, frame, diag);
    };
    grid.kappaScattering[target] = make<MassOpacity>(.01);
    auto bad = input;
    Diagnostics rejected;
    checks.rejects([&] { run(bad, rejected); }, "inadmissible remote interface");
    checks.require(rejected.migrations == input.size(), "rejection after transfer");
    grid.kappaScattering[target] = make<MassOpacity>(6.);
    auto serial = input;
    auto const a = tracePackets(grid, c, buildDiffusionFaces(grid, c), serial, dt,
        fleck, frame, grid.size());
    for (int trial = 0; trial < 2; ++trial) {
        auto rays = input;
        Diagnostics diag;
        auto const b = run(rays, diag);
        checks.require(diag.migrations == input.size() &&
            b.interfaceAnalogTailEncounters == input.size() &&
            b.interfaceAnalogTailConversions > 0 && b.interfaceAnalogTailConversions < input.size() &&
            b.interfaceAnalogTailConversions == a.interfaceAnalogTailConversions &&
            b.converted == a.converted && b.materialEnergy == a.materialEnergy &&
            b.materialMomentum == a.materialMomentum && b.incoming == a.incoming &&
            b.incomingMoment == a.incomingMoment, "analog conversion after owner change");
        comparePackets(checks, rays, serial);
        std::printf("MCFLD retry=%d migrations=%zu tails=%zu converted=%zu survivors=%zu\n",
            trial, diag.migrations, b.interfaceAnalogTailEncounters,
            b.interfaceAnalogTailConversions, rays.size());
    }
}

void opacityRange(Checks &checks, std::shared_ptr<Distribution> const &backend) {
    auto c = setup();
    c.nx = 2;
    c.ny = c.nz = 1;
    c.length = make<Length>(.02);
    c.mode = RadiationMode::diffusion;
    c.materialOpacity.model = OpacityModel::prescribed;
    c.distribution = backend;
    for (double const sigma : {1.e308, 8.e307}) {
        Grid grid(c);
        auto const heat = make<EnergyDensity>(1.);
        for (size_t i = 0; i < grid.size(); ++i) {
            grid.gas[i] = {make<Density>(1.), {}, heat, heat};
            grid.kappaScattering[i] = make<MassOpacity>(sigma);
        }
        grid.radiation[0] = heat;
        validateState(grid, c);
        Radiation radiation(c);
        radiation.initialize(grid);
        Diagnostics diag;
        radiation.step(grid, make<Time>(3.e-4 * sigma), diag);
        validateState(grid, c);
        checks.require(!diag.radiationRetries && diag.diffusionGhostReads &&
            std::abs(grid.radiation[0].value() - .5) < 2.e-12 &&
            std::abs(grid.radiation[1].value() - .5) < 2.e-12, "high-opacity remote conductance");
        std::printf("MCFLD opacity range sigma=%g reads=%zu endpoints=%.16g/%.16g\n", sigma,
            diag.diffusionGhostReads, grid.radiation[0].value(), grid.radiation[1].value());
    }
}

void rollback(Checks &checks, std::shared_ptr<Distribution> const &backend) {
    auto c = setup();
    c.mode = RadiationMode::diffusion;
    c.materialOpacity.model = OpacityModel::prescribed;
    c.distribution = backend;
    c.subcellInterface = true;
    c.linearIterations = 1;
    Grid grid(c);
    for (size_t i = 0; i < grid.size(); ++i) {
        auto const heat = make<EnergyDensity>(1.);
        grid.gas[i] = {make<Density>(1.), {}, heat, heat};
        grid.radiation[i] = make<EnergyDensity>(1. + (i % 7));
        grid.kappaScattering[i] = make<MassOpacity>(6.);
    }
    Radiation radiation(c);
    radiation.initialize(grid);
    auto const initial = grid.radiation;
    Diagnostics diag;
    bool failed = false;
    try {
        radiation.step(grid, make<Time>(1.e5), diag);
    } catch (std::runtime_error const &e) {
        failed = std::string_view(e.what()).find("linear solve failed") != std::string_view::npos;
    }
    checks.require(failed && grid.radiation == initial && radiation.packets().empty() &&
        !diag.radiationSubsteps && !diag.diffusionGhostReads, "rollback after PCG exhaustion");
    radiation.step(grid, make<Time>(1.e-7), diag);
    checks.require(grid.radiation != initial && diag.radiationSubsteps == 1 &&
        diag.diffusionGhostReads && diag.linearResidual <= 2 * c.linearTolerance, "PCG retry");

    c.nx = c.ny = c.nz = 1;
    Grid one(c);
    one.gas[0] = grid.gas[0];
    one.radiation[0] = initial[0];
    one.kappaScattering[0] = grid.kappaScattering[0];
    Radiation isolated(c);
    isolated.initialize(one);
    Diagnostics single;
    isolated.step(one, make<Time>(.1), single);
    checks.require(!single.diffusionGhostReads && one.radiation[0] == initial[0],
        "diagonal solve with empty owners");
    std::printf("MCFLD PCG rollback=%d retry_reads=%zu isolated_reads=%zu\n",
        int(failed), diag.diffusionGhostReads, single.diffusionGhostReads);
}

void exercise(Checks &checks, std::string const &mode) {
    checks.require(d::sites() == (mode == "run_diffusion_two" ? 2u : 3u), "HPX locality count");
    if (d::rank() != 0)
        return;
    auto const backend = makeDistribution(Partition::level, false);
    evolve(checks, backend, Boundary::outflow, false, RadiationMode::diffusion);
    evolve(checks, backend, Boundary::reflecting, false, RadiationMode::hybrid);
    evolve(checks, backend, Boundary::periodic, true, RadiationMode::hybrid);
    tails(checks, backend);
    opacityRange(checks, backend);
    rollback(checks, backend);
    evolve(checks, backend, Boundary::reflecting, true, RadiationMode::hybrid);
    evolve(checks, makeDistribution(Partition::morton, false), Boundary::outflow,
        true, RadiationMode::hybrid);
}

} // namespace distributed_diffusion
