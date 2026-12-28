// Full serial Radiation is used only in these small owner controls. No
// topology decisions, opacities or source packets flow from it to the run.
namespace thermal {

auto const dt = make<Time>(.75);
std::string const path = "mcfld_thermal.bin";
constexpr unsigned cut = 2, end = 5;

Conserved initial(Leaf const &leaf) {
    bool const hot = leaf == Leaf{{2, 2, 2}, 0};
    Conserved g{};
    g.density = make<Density>(hot ? 9. : 1.);
    g.thermalEnergy = make<EnergyDensity>(hot ? 18. : 1.);
    g.momentum[1] = g.density * make<Velocity>((leaf.index[0] & 1) ? .03125 : -.03125);
    g.energy = g.thermalEnergy + radiation_frame::dot(g.momentum, g.momentum) / (2. * g.density);
    return g;
}

bool close(double x, double y) {
    return std::abs(x - y) <= 4.e-13 * std::max({1., std::abs(x), std::abs(y)});
}

void verify(Checks &checks, PacketRestart const &run, Grid const &ref, Radiation const &serial,
    Diagnostics const &diag, Budget const &start, unsigned step, PacketWork const &w) {
    auto const &data = run.data;
    auto const &s = data.state;
    checks.require(run.clock == PacketClock{step, double(step) * dt, dt, dt} &&
        run.mesh->leaves == ref.mesh->leaves && data.nextID == serial.packets().size(),
        "thermal clock, serial mesh and ID cursor");
    if (run.mesh->leaves != ref.mesh->leaves) {
        std::fprintf(stderr, "Layouts step=%u ref=%zu owner=%zu serial=%zu nextID=%llu\n",
            step, ref.size(), run.owners.size(), serial.packets().size(),
            static_cast<unsigned long long>(data.nextID));
        for (auto const &ray : s.census) {
            if (ray.index >= serial.packets().size()) break;
            auto const &packet = serial.packets()[ray.index];
            if (ray.random != packet.randomState || !close(ray.energy, packet.energy.value())) {
                std::fprintf(stderr, "Difference ID=%u E=%.16g/%.16g x=%.16g/%.16g\n",
                    ray.index, ray.energy, packet.energy.value(), ray.position[0],
                    packet.position[0].value());
                break;
            }
        }
        return;
    }
    auto const gas = data.patch->gas();
    Budget net;
    net.sum(s);
    double energy = 0.;
    Vec3 p{};
    for (std::size_t i = 0; i < gas.size(); ++i) {
        auto const j = data.patch->leaves()[i];
        auto const &a = gas[i];
        auto const &b = ref.gas.at(j);
        auto const &m = data.material[i];
        auto const volume = ref.cellVolume(j);
        energy += (volume * a.energy).value();
        checks.require(a.density == b.density && a.density == m.density &&
            close(a.energy.value(), b.energy.value()) &&
            close(a.thermalEnergy.value(), b.thermalEnergy.value()) &&
            close(m.absorption.value(), (b.density * ref.kappaAbsorption[j]).value()) &&
            close(m.scattering.value(), (b.density * ref.kappaScattering[j]).value()),
            "serial dual energy and updated Kramers rates");
        for (int d = 0; d < 3; ++d) {
            p[d] += (volume * a.momentum[d]).value();
            checks.require(close(a.momentum[d].value(), b.momentum[d].value()) &&
                m.frame[d] == a.momentum[d] / a.density, "serial moving material recoil");
        }
    }
    std::size_t n = 0;
    std::size_t exact = 0;
    for (std::size_t id = 0; id < serial.packets().size(); ++id) {
        auto const &packet = serial.packets()[id];
        if (run.owners.at(packet.cell) != d::rank()) continue;
        if (n >= s.census.size()) {
            checks.require(false, "missing owner census history");
            break;
        }
        auto const &ray = s.census[n++];
        checks.require(ray.index == id && ray.cell == packet.cell &&
            ray.random == packet.randomState && ray.remaining == 0. &&
            close(ray.energy, packet.energy.value()), "serial thermal packet ID, RNG and energy");
        bool bitwise = ray.energy == packet.energy.value() && ray.direction == packet.direction;
        energy += ray.energy;
        for (int a = 0; a < 3; ++a) {
            bitwise = bitwise && ray.position[a] == packet.position[a].value();
            p[a] += ray.energy * ray.direction[a];
            checks.require(close(ray.position[a], packet.position[a].value()) &&
                close(ray.direction[a], packet.direction[a]), "serial lab packet trajectory");
        }
        exact += bitwise;
    }
    if (step == 1 && d::sites() == 1)
        checks.require(exact == n, "bitwise native volume source trajectories");
    checks.require(n == s.census.size(), "no duplicate thermal histories");
    std::vector<std::vector<double>> ledger(d::sites());
    ledger[0] = {energy, p[0], p[1], p[2], net.energy, net.momentum[0], net.momentum[1],
        net.momentum[2], double(net.packets), double(net.crossings), double(w.sent),
        double(w.received), double(w.resumed + w.terminal), double(w.fields),
        double(w.fieldsReceived), double(w.rays), double(w.raysReceived),
        double(w.flightBuffers), double(w.migrationBytes), double(w.migrationBuffers), double(exact)};
    auto const parts = d::exchange(std::move(ledger));
    if (d::rank()) return;
    std::array<double, 21> sum{};
    for (auto const &part : parts)
        for (std::size_t i = 0; i < sum.size(); ++i) sum[i] += part.at(i);
    checks.require(std::abs(sum[0] - start.energy) < 3.e-12 &&
        std::abs(sum[4]) < 1.e-13 && sum[8] == serial.packets().size() &&
        sum[9] == diag.crossings, "thermal global census, crossings and gas energy conservation");
    for (int a = 0; a < 3; ++a)
        checks.require(close(sum[1 + a], start.momentum[a]) && close(sum[5 + a], 0.),
            "thermal gas and cumulative recoil momentum conservation");
    checks.require(sum[10] == sum[11] && sum[11] == sum[12] &&
        sum[13] == sum[14] && sum[15] == sum[16], "closed thermal HPX transfers");
    std::printf("MCFLD thermal sites=%zu step=%u cells=%zu rays=%.0f exact=%.0f passes=%zu "
        "errE=%.4g net=%.4g sent=%.0f/%.0f fields=%.0f moved=%.0f migration=%.0f/%.0f\n",
        d::sites(), step, ref.size(), sum[8], sum[20], w.passes, sum[0] - start.energy,
        sum[4], sum[10], sum[17], sum[13], sum[15], sum[18], sum[19]);
}

void veto(Checks &checks, PacketRestart &run, PacketPlacement const &place) {
    auto const &data = run.data;
    auto const saved = data.state;
    auto const mesh = run.mesh;
    auto const clock = run.clock;
    auto const id = data.nextID;
    auto const m = data.material;
    auto const view = data.patch->gas();
    std::vector<Conserved> const gas(view.begin(), view.end());
    PacketWork w;
    checks.rejects([&] {
        run.evolveTo(clock.steps + 1, place, w, d::rank() + 1 == d::sites() ? 0 : SIZE_MAX);
    }, "late thermal admission veto");
    checks.require(w.passes > 1 && !w.accepted && (d::sites() == 1 || w.sent) &&
        (clock.steps || (w.regrids && (d::sites() == 1 || w.migrationBytes))) &&
        mesh == run.mesh && run.clock == clock && id == data.nextID && sameState(saved, data.state) &&
        std::ranges::equal(m, data.material, sameMedium) &&
        std::ranges::equal(gas, data.patch->gas()), "unchanged gas and RNG on rejection");
}

// Escapes leave holes in the live IDs. A cold start on another owner
// must issue new IDs above that range even with an empty console.
void outflow(Checks &checks, Config c) {
    c.nx = c.ny = c.nz = 1;
    c.length = make<Length>(1.);
    c.boundary = Boundary::outflow;
    c.packetsPerCell = 32;
    auto const root = LeafMesh::build(1, false, uniformlyRooted(1), c.maxCells);
    auto const remote = [](Leaf const &) { return 1u; };
    auto const local = [](Leaf const &) { return 0u; };
    auto run = PacketRestart::startThermal(c, root, dt, remote,
        [&](std::uint32_t i) { return initial(root->leaves[i]); });
    PacketWork w;
    run.evolveTo(1, remote, w);
    auto const &state = run.data.state;
    if (d::rank()) {
        Budget budget;
        budget.sum(state);
        checks.require(state.tally.escaped > Energy{} && !state.census.empty() &&
            state.census.size() < 32 && std::abs(budget.energy) < 1.e-14,
            "outflow loss, energy and sparse birth IDs");
    }
    auto const file = path + ".escape";
    run.save(file);
    auto cold = PacketCheckpoint::load(file, c, local);
    cold.evolveTo(2, local, w);
    checks.require(cold.data.nextID == 64 && (d::rank() ||
        (!cold.data.state.census.empty() && cold.data.state.census.back().index >= 32)),
        "escape cursor survives placement change");
    auto const before = cold.data.state;
    if (d::rank()) cold.data.nextID += 32;
    checks.rejects([&] { cold.evolveTo(3, local, w); }, "differing cursor vote");
    cold.data.nextID = 1ULL << 32;
    checks.rejects([&] { cold.evolveTo(3, local, w); }, "exhausted birth IDs");
    checks.require(cold.clock.steps == 2 && sameState(before, cold.data.state),
        "unissued histories leave census intact");
    cold.data.nextID = 64;
    cold.evolveTo(3, local, w);
    checks.require(cold.data.nextID == 96, "retry after cursor rejection");
    checkpointConsole([&] { std::filesystem::remove(file); });
}

void exercise(Checks &checks, std::string const &mode) {
    auto c = sustained::settings();
    c.hydro = true;
    c.cv = make<SpecificHeat>(1.);
    c.radiationConstant = make<RadiationConstant>(.002);
    c.materialOpacity.model = OpacityModel::kramers;
    c.materialOpacity.kramersCoefficient = make<KramersCoefficient>(.25);
    c.materialOpacity.scattering = make<MassOpacity>(.125);
    c.packetsPerCell = 4;
    c.amrThreshold = .5;
    c.couplingTolerance = 1.e-10;
    bool const writer = mode == "run_thermal_write";
    bool const cold = mode == "run_thermal_one" || mode == "run_thermal_two";
    checks.require(d::sites() == (writer || mode == "run_thermal_two" ? 2u : 1u),
        "thermal locality count");
    auto cells = uniformlyRooted(4);
    cells.erase(cells.begin());
    for (int i = 0; i < 8; ++i) cells.push_back({{i & 1, (i >> 1) & 1, i >> 2}, 1});
    auto const mesh = LeafMesh::build(4, true, std::move(cells), c.maxCells);
    PacketPlacement const place = [cold](Leaf const &leaf) {
        return d::sites() > 1 && (cold != bool(leaf.index[0] & 1));
    };
    auto const init = [&](std::uint32_t cell) { return initial(mesh->leaves[cell]); };
    auto begin = [&] {
        if (cold) return PacketCheckpoint::load(path, c, place);
        return PacketRestart::startThermal(c, mesh, dt, place, init);
    };
    auto run = begin();
    auto show = [&](CheckpointTraffic const &stats) {
        auto blocks = [](std::size_t n) { return (n + 31) / 32; };
        traffic(checks, cold ? "thermal-load" : "thermal-save", stats,
            blocks(run.owners.size()) + blocks(run.data.nextID));
    };
    if (cold) {
        show(run.traffic);
        for (std::size_t i = 0; i < run.owners.size(); ++i)
            checks.require(run.owners[i] == place(run.mesh->leaves[i]), "cold thermal placement");
        auto bad = c;
        if (d::rank() + 1 == d::sites()) bad.cv *= 2.;
        checks.rejects([&] { PacketCheckpoint::load(path, bad, place); },
            "asymmetric thermal restart physics");
    } else {
        auto bad = c;
        if (d::rank() + 1 == d::sites()) bad.maxPackets = mesh->leaves.size() * c.packetsPerCell - 1;
        auto limited = PacketRestart::startThermal(bad, mesh, dt, place, init);
        PacketWork w;
        checks.rejects([&] { limited.evolveTo(1, place, w); }, "global emission budget");
        checks.require(!limited.clock.steps && !w.sent && !limited.data.nextID,
            "no work or issued IDs on source veto");
        bad = c;
        bad.couplingIterations = 1;
        auto stiff = PacketRestart::startThermal(bad, mesh, dt, place, init);
        checks.rejects([&] { stiff.evolveTo(1, place, w); }, "unsettled recoil");
        checks.require(!stiff.clock.steps && w.passes == 1 && !stiff.data.nextID,
            "no failed replay accepted");
    }

    Grid ref(c, mesh);
    Budget start;
    for (std::size_t i = 0; i < ref.size(); ++i) {
        auto const &g = ref.gas[i] = init(i);
        start.energy += (ref.cellVolume(i) * g.energy).value();
        for (int a = 0; a < 3; ++a)
            start.momentum[a] += (ref.cellVolume(i) * g.momentum[a]).value();
    }
    if (!cold) {
        if (writer) outflow(checks, c);
        // Keep the more sensitive marker setting that exposed a different
        // source random stream even when the global energy ledger closed.
        auto sensitive = c;
        sensitive.amrThreshold = .24;
        auto test = PacketRestart::startThermal(sensitive, mesh, dt, place, init);
        PacketWork work;
        test.evolveTo(1, place, work);
        Grid copy = ref;
        Radiation oracle(sensitive);
        Diagnostics stats;
        oracle.initialize(copy);
        oracle.step(copy, dt, stats);
        oracle.regrid(copy, stats);
        verify(checks, test, copy, oracle, stats, start, 1, work);
    }
    Radiation serial(c);
    Diagnostics diag;
    serial.initialize(ref);
    veto(checks, run, place);
    for (unsigned i = 1; i <= end; ++i) {
        serial.step(ref, dt, diag);
        bool const changed = serial.regrid(ref, diag);
        checks.require(!diag.radiationRetries && diag.radiationSubsteps == 1 &&
            diag.couplingIterations > 1, "serial centered recoil without fallback");
        if (i == 1) {
            auto const &leaves = ref.mesh->leaves;
            checks.require(changed && leaves.size() > mesh->leaves.size() &&
                std::ranges::find(leaves, Leaf{{0, 0, 0}, 0}) != leaves.end(),
                "split hot region and restrict moving siblings");
        }
        if (cold && i < cut) continue;
        PacketWork w;
        if (!cold || i > cut) {
            auto const owned = run.data.material.size(), ghosts = run.data.patch->ghosts();
            run.evolveTo(i, place, w);
            checks.require(w.accepted == 1 && w.regrids == changed &&
                w.passes == std::size_t(diag.couplingIterations), "same midpoint replay count");
            constexpr auto limit = PacketPatch::batchLimit;
            checks.require(w.peakMigration <= limit && w.peakFlight <= limit &&
                w.flightBuffers * limit >= w.sent && w.migrationBuffers * limit >= w.fields + w.rays &&
                w.migrationBytes == w.fields * 96 + w.rays * 84 && w.fields <= owned &&
                w.faceBytes <= ghosts * 20 && w.tagBytes <= (owned + 3) / 4 &&
                (d::sites() == 1 ? !w.sent && !w.migrationBytes :
                    w.sent && w.resumed && (i != 1 || (w.fields && w.rays))),
                "real thermal traffic and buffer ceilings");
        }
        verify(checks, run, ref, serial, diag, start, i, w);
        if (run.mesh->leaves != ref.mesh->leaves) return;
        if (writer && i == cut) show(run.save(path));
    }
    auto replay = begin();
    PacketWork w;
    replay.evolveTo(end, place, w);
    sustained::compare(checks, run, replay);
    checks.require(run.data.nextID == replay.data.nextID &&
        std::ranges::equal(run.data.patch->gas(), replay.data.patch->gas()),
        "bitwise material and cursor replay after retry");
}

} // namespace thermal
