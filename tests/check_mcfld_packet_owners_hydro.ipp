// Periodic octree, explicit Kramers opacity. Native advanceStep supplies
// the reference only. The distributed run makes its own CFL and AMR votes.
namespace thermal {

void kineticRange(Checks &checks, Config c) {
    c.amrThreshold = 2.;
    c.materialOpacity.kramersCoefficient = KramersCoefficient{};
    c.materialOpacity.scattering = MassOpacity{};
    auto const mesh = LeafMesh::build(c.nx, true, uniformlyRooted(c.nx), c.maxCells);
    auto init = [](std::uint32_t) {
        Conserved g{};
        g.density = make<Density>(0x1p540);
        g.momentum[0] = make<MomentumDensity>(0x1p538);
        g.energy = make<EnergyDensity>(0x1p540 + 0x1p535);
        g.thermalEnergy = make<EnergyDensity>(0x1p539);
        return g;
    };
    auto const interval = make<Time>(.015625);
    auto run = PacketRestart::startThermal(c, mesh, interval, sustained::stripe, init);
    PacketWork w;
    run.evolveHydroTo(1, sustained::stripe, w);
    Grid ref(c, mesh);
    for (auto &gas : ref.gas) gas = init(0);
    validateState(ref, c);
    Radiation serial(c);
    Diagnostics diag;
    serial.initialize(ref);
    advanceStep(ref, serial, c, interval, diag);
    auto expected = init(0);
    expected.thermalEnergy = make<EnergyDensity>(0x1p540);
    checks.require(ref.gas.front() == expected && w.gasStages == 4 &&
        (d::sites() == 1 || d::rank() >= 2 || w.gasSamples), "native kinetic range and remote gas");
    for (auto const &gas : run.data.patch->gas())
        checks.require(gas == expected, "owner conservative thermal recovery at large momentum");
    std::printf("MCFLD kinetic range site=%zu stages=%zu samples=%zu thermal=%a\n",
        d::rank(), w.gasStages, w.gasSamples, ref.gas.front().thermalEnergy.value());
}

// One-dimensional cold, supersonic flow on a 3D octree. Refine a
// whole slab so both the periodic seam and the interior plane are split.
// The two active stripes each need more than one bounded ghost request.
void planarGas(Checks &checks, Config c) {
    c.nx = c.ny = c.nz = 12;
    c.length = make<Length>(12.);
    c.amrThreshold = 2.;
    c.materialOpacity.kramersCoefficient = KramersCoefficient{};
    c.materialOpacity.scattering = MassOpacity{};
    auto leaves = uniformlyRooted(c.nx);
    std::erase_if(leaves, [](Leaf const &leaf) { return !leaf.index[0]; });
    for (int z = 0; z < 24; ++z)
        for (int y = 0; y < 24; ++y)
            for (int x = 0; x < 2; ++x) leaves.push_back({{x, y, z}, 1});
    auto const mesh = LeafMesh::build(c.nx, true, std::move(leaves), c.maxCells);
    auto init = [&](std::uint32_t i) {
        bool const left = mesh->leaves[i].level == 1;
        Conserved g{};
        g.density = make<Density>(left ? 1.125 : 1.);
        g.momentum[0] = g.density * make<Velocity>(left ? .4 : .398);
        g.thermalEnergy = make<EnergyDensity>(1.e-6);
        g.energy = g.thermalEnergy + .5 * g.momentum[0] * g.momentum[0] / g.density;
        return g;
    };
    auto const interval = make<Time>(.0625);
    auto run = PacketRestart::startThermal(c, mesh, interval, sustained::stripe, init);
    auto const ghosts = run.data.patch->ghosts();
    auto const layout = d::sites() == 3 ? three::diagonal : sustained::stripe;
    PacketWork w;
    run.evolveHydroTo(1, layout, w);
    Grid ref(c, mesh);
    for (std::size_t i = 0; i < ref.size(); ++i) ref.gas[i] = init(i);
    Radiation serial(c);
    Diagnostics diag;
    serial.initialize(ref);
    advanceStep(ref, serial, c, interval, diag);
    bool const changed = serial.regrid(ref, diag);
    checks.require(changed && w.regrids == 1 && run.mesh->leaves == ref.mesh->leaves &&
        run.data.state.census.empty() && w.gasSteps == 2 && w.gasStages == 4,
        "transparent planar flow and coarsening");
    for (std::size_t k = 0; k < run.data.material.size(); ++k) {
        auto const &g = run.data.patch->gas()[k];
        checks.require(g == ref.gas.at(run.data.patch->leaves()[k]) &&
            g.thermalEnergy > EnergyDensity{} && g.thermalEnergy < 1.e-3 * g.energy &&
            g.momentum[1] == MomentumDensity{} && g.momentum[2] == MomentumDensity{},
            "native cold entropy and planar symmetry");
    }
    if (d::sites() > 1 && d::rank() < 2) {
        constexpr auto limit = PacketPatch::batchLimit;
        checks.require(ghosts > limit && w.gasPeak == limit && w.gasMixed &&
            w.gasSamples == w.gasStages * ghosts && w.gasBytes == w.gasSamples * 44 &&
            w.gasBuffers == w.gasStages * ((ghosts + limit - 1) / limit),
            "bounded split-face gas exchange");
    } else checks.require(!ghosts && !w.gasBytes && !w.gasBuffers, "no idle gas requests");
    checks.require(!run.data.patch->gas().empty(), "all owners active after planar remap");
    std::printf("MCFLD planar site=%zu ghosts=%zu bytes=%zu/%zu peak=%zu mixed=%zu\n",
        d::rank(), ghosts, w.gasBytes, w.gasBuffers, w.gasPeak, w.gasMixed);
}

void hydro(Checks &checks, std::string const &mode) {
    bool const writer = mode == "run_hydro_write";
    bool const triple = mode == "run_hydro_three" || mode == "run_hydro_restart3";
    bool const cold = mode == "run_hydro_one" || mode == "run_hydro_two" ||
        mode == "run_hydro_restart3";
    if (d::sites() != (triple ? 3u : writer || mode == "run_hydro_two" ? 2u : 1u)) {
        checks.require(false, "hydro locality count");
        return;
    }
    auto c = settings();
    c.couplingIterations = 16;
    auto const mesh = initialMesh(c);
    auto const interval = make<Time>(.125);
    std::string const file = "mcfld_hydro.bin";
    auto init = [&](std::uint32_t i) { return initial(mesh->leaves[i]); };
    PacketPlacement const layout = triple ? three::diagonal : cold ? place : sustained::stripe;
    auto begin = [&] {
        if (cold) return PacketCheckpoint::load(file, c, layout);
        return PacketRestart::startThermal(c, mesh, interval, layout, init);
    };
    auto run = begin();
    if (cold) {
        checks.require(run.clock.steps == 1 && run.clock.next == interval,
            "restore gas sweep boundary");
        auto wrong = c;
        if (d::rank() + 1 == d::sites()) wrong.cfl *= .5;
        checks.rejects([&] { PacketCheckpoint::load(file, wrong, layout); }, "hydro CFL mismatch");
    } else {
        kineticRange(checks, c);
        planarGas(checks, c);
        // Finite inputs but an unrepresentable flux divergence in one
        // small region. A smaller dt cannot repair the derivative. Even
        // unaffected owners must exhaust the same native retry budget.
        auto extreme = c;
        extreme.length = make<Length>(1.e-10);
        extreme.materialOpacity.kramersCoefficient = KramersCoefficient{};
        extreme.materialOpacity.scattering = MassOpacity{};
        auto spike = [](std::uint32_t i) {
            Conserved g{};
            double const rho = i ? 1. : 1.e300;
            g.density = make<Density>(rho);
            g.energy = g.thermalEnergy = make<EnergyDensity>(.25 * rho);
            return g;
        };
        auto const tiny = make<Time>(1.e-12);
        Grid invalid(extreme, mesh);
        for (std::size_t i = 0; i < invalid.size(); ++i) invalid.gas[i] = spike(i);
        Diagnostics ignored;
        checks.rejects([&] { hydroStep(invalid, extreme, tiny * .5, ignored); },
            "native nonfinite stage");
        auto bad = PacketRestart::startThermal(extreme, mesh, tiny, layout, spike);
        PacketWork failed;
        checks.rejects([&] { bad.evolveHydroTo(1, layout, failed); }, "invalid stage vote");
        checks.require(failed.gasRetries == 13 && failed.gasStages == 13 && !failed.gasSteps &&
            !failed.passes && !bad.clock.steps && !bad.data.nextID, "bounded gas failure");
        for (std::size_t k = 0; k < bad.data.material.size(); ++k)
            checks.require(bad.data.patch->gas()[k] == spike(bad.data.patch->leaves()[k]),
                "gas rollback at positivity limit");
        PacketWork rejected;
        if (d::sites() > 1) {
            checks.rejects([&] {
                if (!d::rank()) run.evolveTo(1, layout, rejected);
                else run.evolveHydroTo(1, layout, rejected);
            }, "inconsistent gas sweep selection");
            checks.require(!rejected.gasStages && !rejected.passes, "agreement before gas exchange");
        }
        // One site has an invalid directory. Reject before using any
        // mesh lookup or pulling any gas, then retry the intact setup.
        auto const owner = run.owners.front();
        if (d::rank() + 1 == d::sites()) run.owners.front() = unsigned(d::sites());
        checks.rejects([&] { run.evolveHydroTo(1, layout, rejected); }, "stale gas layout");
        run.owners.front() = owner;
        auto blocked = c;
        blocked.cfl = std::numeric_limits<double>::min();
        auto stalled = PacketRestart::startThermal(blocked, mesh, interval, layout, init);
        checks.rejects([&] { stalled.evolveHydroTo(1, layout, rejected); }, "stalled gas CFL");
        sustained::compare(checks, run, stalled);
        checks.require(!rejected.gasStages && !rejected.passes &&
            std::ranges::equal(run.data.patch->gas(), stalled.data.patch->gas()),
            "no partial publication on gas failure");
    }

    Grid ref(c, mesh);
    Budget start;
    double mass = 0.;
    for (std::size_t i = 0; i < ref.size(); ++i) {
        auto const &g = ref.gas[i] = init(i);
        mass += (ref.cellVolume(i) * g.density).value();
        start.energy += (ref.cellVolume(i) * g.energy).value();
        for (int a = 0; a < 3; ++a)
            start.momentum[a] += (ref.cellVolume(i) * g.momentum[a]).value();
    }
    Radiation serial(c);
    Diagnostics diag;
    serial.initialize(ref);
    std::size_t epoch = 0, mixed = 0, sends = 0;
    for (unsigned i = 1; i <= 3; ++i) {
        auto const leaves = ref.size();
        auto const previous = diag.hydroLeafSteps;
        advanceStep(ref, serial, c, interval, diag);
        bool const changed = serial.regrid(ref, diag);
        epoch += diag.radiationSubsteps;
        PacketWork w;
        if (!cold || i > 1) {
            auto const ghosts = run.data.patch->ghosts();
            if (i == (cold ? 2u : 1u)) {
                auto const rejected = veto(checks, run, layout, true);
                checks.require(rejected.gasSteps >= 2 && rejected.passes &&
                    rejected.regrids == std::size_t(changed), "reject both half steps and recoil");
            }
            run.evolveHydroTo(i, layout, w);
            checks.require(w.accepted == 1 && w.regrids == std::size_t(changed) &&
                w.gasSteps * leaves == diag.hydroLeafSteps - previous &&
                w.gasSteps > 2 && w.gasStages == 2 * w.gasSteps && !w.gasRetries &&
                w.acceptedPasses == std::size_t(diag.couplingIterations),
                "native split, CFL subdivision, regrid and recoil counts");
            checks.require(w.gasSamples == ghosts * w.gasStages && w.gasBytes == 44 * w.gasSamples &&
                w.gasPeak <= PacketPatch::batchLimit && w.gasBuffers <= w.gasStages * (d::sites() - 1) &&
                (d::sites() == 1 ? !w.gasInterfaces : w.gasInterfaces && w.gasBuffers),
                "unique ghost gas buffers and positive remote faces");
            mixed += w.gasMixed;
            sends += w.sent;
        }
        double local = 0.;
        auto const gas = run.data.patch->gas();
        for (std::size_t k = 0; k < gas.size(); ++k) {
            auto const j = run.data.patch->leaves()[k];
            checks.require(gas[k].density > Density{} && gas[k].thermalEnergy > EnergyDensity{} &&
                internalEnergy(gas[k]) > EnergyDensity{}, "positive gas sweep");
            local += (ref.cellVolume(j) * gas[k].density).value();
        }
        std::vector<std::vector<double>> ledger(d::sites());
        ledger[0] = {local};
        auto const parts = d::exchange(std::move(ledger));
        if (!d::rank()) {
            double total = 0.;
            for (auto const &part : parts) total += part.at(0);
            checks.require(close(total, mass), "periodic gas mass conservation");
            std::printf("MCFLD hydro mass=%.16g residual=%.5g\n", total, total - mass);
        }
        std::printf("MCFLD hydro site=%zu step=%u rk=%zu stages=%zu bytes=%zu/%zu peak=%zu "
            "remote=%zu mixed=%zu sends=%zu regrid=%zu\n", d::rank(), i, w.gasSteps, w.gasStages,
            w.gasBytes, w.gasBuffers, w.gasPeak, w.gasInterfaces, w.gasMixed, w.sent, w.regrids);
        checks.require(run.data.thermalSteps == epoch, "gas sweep emission epochs");
        verify(checks, run, ref, serial, diag, start, i, w, interval);
        if (writer && i == 1) run.save(file);
    }
    if (d::sites() > 1) checks.require(mixed && sends, "remote split faces and rays");
    auto replay = begin();
    PacketWork w;
    replay.evolveHydroTo(3, layout, w);
    sustained::compare(checks, run, replay);
    checks.require(run.data.nextID == replay.data.nextID && replay.data.thermalSteps == epoch &&
        std::ranges::equal(run.data.patch->gas(), replay.data.patch->gas()),
        "gas and emission replay after late veto");
}

} // namespace thermal
