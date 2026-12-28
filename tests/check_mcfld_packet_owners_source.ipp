// External sphere luminosity in native IMC, without a public solver switch.
namespace thermal {

// Transparent matter at rest. Only eight centers are in the support on
// this lattice. The external photons alone carry all sampled momentum.
void transparent(Checks &checks, Config c) {
    c.materialOpacity.kramersCoefficient = KramersCoefficient{};
    c.materialOpacity.scattering = MassOpacity{};
    c.amrThreshold = 2.;
    auto const mesh = LeafMesh::build(4, true, uniformlyRooted(4), c.maxCells);
    Conserved gas{};
    gas.density = make<Density>(1.);
    gas.energy = gas.thermalEnergy = make<EnergyDensity>(1.);
    auto const init = [&](std::uint32_t) { return gas; };
    auto run = PacketRestart::startThermal(c, mesh, dt, sustained::stripe, init);
    PacketWork work;
    run.evolveTo(1, sustained::stripe, work);
    auto const &s = run.data.state;
    for (auto const &g : run.data.patch->gas())
        checks.require(g == gas, "transparent source leaves material untouched");
    Budget net;
    net.sum(s);
    for (auto const &ray : s.census) {
        auto const &x = mesh->leaves.at(ray.index / c.packetsPerCell).index;
        checks.require(std::ranges::all_of(x, [](int a) { return a == 1 || a == 2; }) &&
            ray.energy == .046875, "compact sphere source, uniform energy and sparse birth IDs");
    }
    checks.require(!work.regrids && work.substeps == 1 && run.data.nextID == 256,
        "transparent source ID range");
    std::vector<std::vector<double>> ledger(d::sites());
    ledger[0] = {double(net.packets), net.energy, s.injected.energy.value()};
    for (int a = 0; a < 3; ++a)
        ledger[0].push_back(net.momentum[a] - s.injected.momentum[a].value());
    auto const parts = d::exchange(std::move(ledger));
    if (!d::rank()) {
        std::array<double, 6> sum{};
        for (auto const &row : parts)
            for (std::size_t k = 0; k < sum.size(); ++k) sum[k] += row[k];
        checks.require(sum[0] == 32 && sum[1] == 1.5 && sum[2] == 1.5 &&
            close(sum[3], 0.) && close(sum[4], 0.) && close(sum[5], 0.),
            "transparent external four-momentum");
    }
    // With positive input the native sphere rejects an unresolved source.
    c.nx = c.ny = c.nz = 2;
    auto const coarse = LeafMesh::build(2, true, uniformlyRooted(2), c.maxCells);
    checks.rejects([&] { PacketRestart::startThermal(c, coarse, dt, sustained::stripe, init); },
        "no source center in the sphere");
    c.sphereLuminosity = Power{};
    auto dark = PacketRestart::startThermal(c, coarse, dt, sustained::stripe, init);
    dark.evolveTo(1, sustained::stripe, work);
    checks.require(dark.data.state.census.empty() &&
        dark.data.state.injected == PacketPatch::Injection{}, "disabled external input");
}

void source(Checks &checks, std::string const &mode) {
    bool const writer = mode == "run_source_write";
    bool const cold = mode == "run_source_one" || mode == "run_source_two";
    if (d::sites() != (writer || mode == "run_source_two" ? 2u : 1u)) {
        checks.require(false, "sphere source locality count");
        return;
    }
    auto c = settings();
    c.problem = "sphere";
    c.sphereLuminosity = make<Power>(2.);
    c.radiationConstant = make<RadiationConstant>(.2);
    c.maxPackets = 6000;
    c.couplingIterations = 16;
    auto const mesh = initialMesh(c);
    auto const init = [&](std::uint32_t i) { return initial(mesh->leaves[i]); };
    PacketPlacement const placement = cold ? place : sustained::stripe;
    std::string const path = "mcfld_source.bin";
    auto begin = [&] {
        if (cold) return PacketCheckpoint::load(path, c, placement);
        return PacketRestart::startThermal(c, mesh, dt, placement, init);
    };
    auto run = begin();
    bool const last = d::rank() + 1 == d::sites();
    if (cold) {
        traffic(checks, "source-load", run.traffic, 43);
        auto bad = c;
        if (last) bad.sphereLuminosity *= .5;
        checks.rejects([&] { PacketCheckpoint::load(path, bad, placement); },
            "asymmetric luminosity mismatch");
        checks.require(run.clock.steps == 2 && run.data.thermalSteps == 3 &&
            run.data.nextID == 1188 && (d::rank() ?
                run.data.state.injected == PacketPatch::Injection{} :
                run.data.state.injected.energy > Energy{}), "one copy of the historical input");
        // Permit exactly one successful substep after reload. A later
        // budget veto must roll back the illumination as well as the gas.
        auto ceiling = c;
        if (last) ceiling.maxPackets = run.data.nextID + run.owners.size() * c.packetsPerCell;
        auto limited = PacketCheckpoint::load(path, ceiling, placement);
        PacketWork work;
        checks.rejects([&] { limited.evolveTo(3, placement, work); }, "late source packet limit");
        sustained::compare(checks, run, limited);
        checks.require(work.substeps == 1 && work.retries && !work.accepted && !work.regrids &&
            limited.data.nextID == run.data.nextID &&
            limited.data.thermalSteps == run.data.thermalSteps &&
            std::ranges::equal(run.data.patch->gas(), limited.data.patch->gas()),
            "failed illuminated prefix leaves the accepted restart intact");
        auto const copy = path + "." + mode;
        auto const saved = run.data.state.injected;
        if (last) run.data.state.injected.momentum[0] = make<Momentum>(100.);
        checks.rejects([&] { run.save(copy); }, "spacelike external input");
        run.data.state.injected = saved;
        traffic(checks, "source-resave", run.save(copy), 43);
        checkpointConsole([&] {
            checks.require(sameBytes(path, copy), "canonical sphere checkpoint");
            std::filesystem::remove(copy);
        });
    } else {
        transparent(checks, c);
        auto unsupported = c;
        unsupported.materialOpacity.model = OpacityModel::problemDefault;
        checks.rejects([&] { PacketRestart::startThermal(unsupported, mesh, dt, placement, init); },
            "sphere requires explicit Kramers opacity");
        unsupported.materialOpacity.model = OpacityModel::prescribed;
        unsupported.hydro = false;
        checks.rejects([&] {
            PacketRestart::start(unsupported, mesh, dt, placement, [](auto, auto, Rays &) {});
        }, "prescribed driver cannot silently skip sphere luminosity");

        // Only the last owner has any emitting leaves. All sites must
        // reject before transport, including the empty console.
        auto weak = c;
        weak.sphereLuminosity = make<Power>(1.e-18);
        auto const remote = [](Leaf const &) { return unsigned(d::sites() - 1); };
        auto faint = PacketRestart::startThermal(weak, mesh, dt, remote, init);
        PacketWork work;
        bool rejected = false;
        try {
            faint.evolveTo(1, placement, work);
        } catch (std::runtime_error const &error) {
            rejected = std::string_view(error.what()) == (last ?
                "Unresolved MCFLD external emission" : "MCFLD peer rejected thermal radiation step");
        }
        checks.require(rejected && !work.passes && !work.retries && !work.accepted &&
            !faint.data.nextID && !faint.clock.steps && !faint.data.thermalSteps &&
            faint.data.state.injected == PacketPatch::Injection{},
            "collective weak-source veto before any RNG or heat advancement");
    }

    Grid ref(c, mesh);
    Budget start;
    for (std::size_t i = 0; i < ref.size(); ++i) {
        auto const &g = ref.gas[i] = init(i);
        start.energy += (ref.cellVolume(i) * g.energy).value();
        for (int a = 0; a < 3; ++a)
            start.momentum[a] += (ref.cellVolume(i) * g.momentum[a]).value();
    }
    Radiation serial(c);
    Diagnostics diag;
    serial.initialize(ref);
    std::uint64_t epoch = 0;
    for (unsigned i = 1; i <= 3; ++i) {
        serial.step(ref, dt, diag);
        bool const changed = serial.regrid(ref, diag);
        int const accepted = i == 1 ? 1 : i == 2 ? 2 : 7;
        checks.require(changed && diag.radiationSubsteps == accepted &&
            diag.radiationRetries == accepted - 1, "native illuminated regrid and retry tree");
        epoch += accepted;
        if (cold && i == 1) continue;
        PacketWork w;
        if (!cold || i > 2) {
            auto const owned = run.data.material.size(), ghosts = run.data.patch->ghosts();
            if (i > 1) {
                auto const rejected = veto(checks, run, placement);
                checks.require(rejected.substeps == std::size_t(accepted) && rejected.regrids == 1,
                    "reject after illumination, subdivision and migration");
            }
            run.evolveTo(i, placement, w);
            checks.require(w.accepted == 1 && w.regrids == 1 &&
                w.acceptedPasses == std::size_t(diag.couplingIterations) &&
                w.substeps == std::size_t(accepted) && w.retries + 1 == w.substeps,
                "illuminated transport matches native iteration counts");
            checkTraffic(checks, run, w, owned, ghosts, i);
        }
        checks.require(run.data.thermalSteps == epoch, "independent accepted emission epoch");
        verify(checks, run, ref, serial, diag, start, i, w);
        if (writer && i == 2) traffic(checks, "source-save", run.save(path), 43);
    }
    auto replay = begin();
    PacketWork w;
    replay.evolveTo(3, placement, w);
    sustained::compare(checks, run, replay);
    checks.require(replay.data.nextID == 5136 && replay.data.thermalSteps == 10 &&
        std::ranges::equal(run.data.patch->gas(), replay.data.patch->gas()),
        "exact accepted injection, recoil and gas after restart and retry");
}

} // namespace thermal
