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
    Diagnostics const &diag, Budget const &start, unsigned step, PacketWork const &w,
    Time interval = dt) {
    auto const &data = run.data;
    auto const &s = data.state;
    checks.require(run.clock == PacketClock{step, double(step) * interval, interval, interval} &&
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
    // The native tracer reduces into cell totals, so the parallel driver
    // can order histories within each handoff round, not across rounds.
    // Keep the native tracer and bounded storage. Quantify the resulting
    // roundoff separately from exact ID, topology and RNG comparisons.
    // See Cleveland et al., JCP (2013), doi:10.1016/j.jcp.2013.05.041.
    std::array<double, 6> maxima{};
    auto measure = [&](int k, double x, double y) {
        maxima[k] = std::max(maxima[k], std::abs(x - y));
    };
    double heating = 0., cooling = 0., impulse = 0.;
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
        measure(0, a.energy.value(), b.energy.value());
        measure(0, a.thermalEnergy.value(), b.thermalEnergy.value());
        measure(2, m.absorption.value(), (b.density * ref.kappaAbsorption[j]).value());
        double const exchange = s.tally.materialEnergy[i].value();
        heating += std::max(0., exchange);
        cooling += std::max(0., -exchange);
        checks.require(a.density == b.density && a.density == m.density &&
            close(a.energy.value(), b.energy.value()) &&
            close(a.thermalEnergy.value(), b.thermalEnergy.value()) &&
            close(m.absorption.value(), (b.density * ref.kappaAbsorption[j]).value()) &&
            close(m.scattering.value(), (b.density * ref.kappaScattering[j]).value()),
            "serial dual energy and updated Kramers rates");
        for (int d = 0; d < 3; ++d) {
            p[d] += (volume * a.momentum[d]).value();
            measure(1, a.momentum[d].value(), b.momentum[d].value());
            impulse += std::abs(s.tally.materialMomentum[i][d].value());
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
        measure(3, ray.energy, packet.energy.value());
        for (int a = 0; a < 3; ++a) {
            bitwise = bitwise && ray.position[a] == packet.position[a].value();
            p[a] += ray.energy * ray.direction[a];
            measure(4, ray.position[a], packet.position[a].value());
            measure(5, ray.direction[a], packet.direction[a]);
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
        double(w.flightBuffers), double(w.migrationBytes), double(w.migrationBuffers), double(exact),
        heating, cooling, impulse, s.injected.energy.value(), s.injected.momentum[0].value(),
        s.injected.momentum[1].value(), s.injected.momentum[2].value()};
    ledger[0].insert(ledger[0].end(), maxima.begin(), maxima.end());
    auto const parts = d::exchange(std::move(ledger));
    if (d::rank()) return;
    std::array<double, 28> sum{};
    for (auto const &part : parts) {
        for (std::size_t i = 0; i < sum.size(); ++i) sum[i] += part.at(i);
        for (std::size_t i = 0; i < maxima.size(); ++i)
            maxima[i] = std::max(maxima[i], part.at(sum.size() + i));
    }
    checks.require(sum[22] > 0. && sum[23] > 0. && (step != end || sum[21] > 0.),
        "net material heating, cooling and recoil");
    std::printf("MCFLD deltas sites=%zu step=%u gas=%.5g momentum=%.5g opacity=%.5g "
        "photon=%.5g position=%.5g direction=%.5g heat=%.5g cool=%.5g impulse=%.5g\n",
        d::sites(), step, maxima[0], maxima[1], maxima[2], maxima[3], maxima[4], maxima[5],
        sum[21], sum[22], sum[23]);
    if (diag.injectedRadiation > Energy{}) {
        // Periodic box, c = 1. Recover native input momentum from the
        // change in the full material + radiation inventory (test_mcfld).
        Vec3 native{};
        for (std::size_t i = 0; i < ref.size(); ++i)
            for (int a = 0; a < 3; ++a)
                native[a] += (ref.cellVolume(i) * ref.gas[i].momentum[a]).value();
        for (auto const &packet : serial.packets())
            for (int a = 0; a < 3; ++a)
                native[a] += packet.energy.value() * packet.direction[a];
        double residual = 0.;
        for (int a = 0; a < 3; ++a) {
            native[a] -= start.momentum[a];
            checks.require(close(sum[25 + a], native[a]), "native injected laboratory momentum");
            residual = std::max(residual, std::abs(sum[25 + a] - native[a]));
        }
        std::printf("MCFLD injected sites=%zu step=%u E=%.16g native=%.16g "
            "p=(%.8g,%.8g,%.8g) dP=%.5g\n", d::sites(), step, sum[24],
            diag.injectedRadiation.value(), sum[25], sum[26], sum[27], residual);
    }
    checks.require(close(sum[24], diag.injectedRadiation.value()) &&
        std::abs(sum[0] - start.energy - sum[24]) < 3.e-12 &&
        std::abs(sum[4] - sum[24]) < 1.e-13 && sum[8] == serial.packets().size() &&
        sum[9] == diag.crossings, "thermal global census, crossings and gas energy conservation");
    for (int a = 0; a < 3; ++a)
        checks.require(close(sum[1 + a], start.momentum[a] + sum[25 + a]) &&
            close(sum[5 + a], sum[25 + a]),
            "thermal gas and cumulative recoil momentum conservation");
    checks.require(sum[10] == sum[11] && sum[11] == sum[12] &&
        sum[13] == sum[14] && sum[15] == sum[16], "closed thermal HPX transfers");
    std::printf("MCFLD thermal sites=%zu step=%u cells=%zu rays=%.0f exact=%.0f passes=%zu "
        "errE=%.4g net=%.4g sent=%.0f/%.0f fields=%.0f moved=%.0f migration=%.0f/%.0f\n",
        d::sites(), step, ref.size(), sum[8], sum[20], w.passes, sum[0] - start.energy - sum[24],
        sum[4] - sum[24], sum[10], sum[17], sum[13], sum[15], sum[18], sum[19]);
}

PacketWork veto(Checks &checks, PacketRestart &run, PacketPlacement const &place,
    bool hydro = false) {
    auto const &data = run.data;
    auto const saved = data.state;
    auto const mesh = run.mesh;
    auto const clock = run.clock;
    auto const id = data.nextID, epoch = data.thermalSteps;
    auto const m = data.material;
    auto const view = data.patch->gas();
    std::vector<Conserved> const gas(view.begin(), view.end());
    bool const last = d::rank() + 1 == d::sites();
    PacketWork w;
    if (d::sites() == 3) {
        // Retain the octree block congruence to reach the cursor vote.
        if (last) run.data.nextID += 7 * 4;
        checks.rejects([&] { run.evolveTo(clock.steps + 1, place, w); },
            "third owner birth cursor mismatch");
        checks.require(!w.passes && !w.sent, "no emissions before cursor agreement");
        run.data.nextID = id;
    }
    bool rejected = false;
    try {
        if (hydro) run.evolveHydroTo(clock.steps + 1, place, w, last ? 0 : SIZE_MAX);
        else run.evolveTo(clock.steps + 1, place, w, last ? 0 : SIZE_MAX);
    } catch (std::exception const &e) {
        rejected = std::string_view(e.what()) == (last ? "MCFLD checkpoint: resident packet limit" :
            "MCFLD peer rejected checkpoint");
    }
    bool const idle = gas.empty();
    checks.require(rejected && w.passes > 1 && !w.accepted &&
        (idle ? !w.sent && !w.received && w.fieldsReceived && w.raysReceived :
            d::sites() == 1 || w.sent) &&
        (clock.steps || (w.regrids && (d::sites() == 1 || w.migrationBytes))) &&
        mesh == run.mesh && run.clock == clock && id == data.nextID && sameState(saved, data.state) &&
        std::ranges::equal(m, data.material, sameMedium) &&
        std::ranges::equal(gas, data.patch->gas()) && data.thermalSteps == epoch,
        "unchanged gas and RNG on rejection");
    return w;
}

constexpr std::uint64_t idLimit = 1ULL << 32;

void exhausted(Checks &checks, PacketRestart &run, PacketPlacement const &placement) {
    auto const clock = run.clock;
    auto const epoch = run.data.thermalSteps;
    PacketWork w;
    bool rejected = false;
    try {
        run.evolveTo(clock.steps + 1, placement, w);
    } catch (std::overflow_error const &e) {
        rejected = std::string_view(e.what()) == "MCFLD packet ID space exhausted";
    } catch (std::exception const &) {
        // Keep every owner in the test even if one reports the wrong failure.
    }
    checks.require(rejected && !w.passes && !w.retries && !w.substeps && !w.accepted &&
        !w.regrids && run.clock == clock && run.data.nextID == idLimit &&
        run.data.thermalSteps == epoch, "hard ID exhaustion before transport");
}

// Reach the boundary from a fresh run without manufacturing a cursor or
// storing billions of rays. Sixteen dark intervals reserve 16 * 8^3 * 2^19 IDs.
void darkLimit(Checks &checks, Config c) {
    c.nx = c.ny = c.nz = 8;
    c.packetsPerCell = 1u << 19;
    c.materialOpacity.kramersCoefficient = KramersCoefficient{};
    c.materialOpacity.scattering = MassOpacity{};
    c.sphereLuminosity = Power{};
    auto const mesh = LeafMesh::build(8, true, uniformlyRooted(8), c.maxCells);
    auto const gas = initial(Leaf{});
    auto run = PacketRestart::startThermal(c, mesh, dt, sustained::stripe,
        [&](std::uint32_t) { return gas; });
    PacketWork w;
    run.evolveTo(16, sustained::stripe, w);
    checks.require(run.data.state.census.empty() && run.data.nextID == idLimit &&
        run.data.thermalSteps == 16 && w.substeps == 16 && !w.regrids, "dark ID reservations");
    exhausted(checks, run, sustained::stripe);
}

// Escapes leave holes in the live IDs. A cold start on another owner
// must issue new IDs above that range even with an empty console.
void outflow(Checks &checks, Config c) {
    c.nx = c.ny = c.nz = 1;
    c.length = make<Length>(1.);
    c.boundary = Boundary::outflow;
    c.packetsPerCell = 32;
    auto const root = LeafMesh::build(1, false, uniformlyRooted(1), c.maxCells);
    auto const site = unsigned(d::sites() - 1);
    auto const remote = [site](Leaf const &) { return site; };
    auto const local = [](Leaf const &) { return 0u; };
    auto run = PacketRestart::startThermal(c, root, dt, remote,
        [&](std::uint32_t i) { return initial(root->leaves[i]); });
    PacketWork w;
    run.evolveTo(1, remote, w);
    auto const &state = run.data.state;
    if (d::rank() == site) {
        Budget budget;
        budget.sum(state);
        checks.require(state.tally.escaped > Energy{} && !state.census.empty() &&
            state.census.size() < 32 && std::abs(budget.energy) < 1.e-14,
            "outflow loss, energy and sparse birth IDs");
    }
    auto const file = path + (d::sites() == 1 ? ".escape1" : ".escape");
    run.save(file);
    auto cold = PacketCheckpoint::load(file, c, local);
    cold.evolveTo(2, local, w);
    checks.require(cold.data.nextID == 64 && (d::rank() ||
        (!cold.data.state.census.empty() && cold.data.state.census.back().index >= 32)),
        "escape cursor survives placement change");
    if (d::sites() > 1) {
        auto const before = cold.data.state;
        if (d::rank()) cold.data.nextID += 7 * 32;
        checks.rejects([&] { cold.evolveTo(3, local, w); }, "differing cursor vote");
        checks.require(cold.clock.steps == 2 && sameState(before, cold.data.state),
            "unissued histories leave census intact");
        cold.data.nextID = 64;
    }
    cold.evolveTo(3, local, w);
    checks.require(cold.data.nextID == 96, "retry after cursor rejection");

    // Model a long one-leaf outflow with one full range left. Advance the
    // clock and epoch together so checkEpoch accepts this sparse history.
    // Use a short flight to retain the final seeded packet at census.
    auto const endEpoch = idLimit / c.packetsPerCell;
    cold.clock = {endEpoch - 1, double(endEpoch - 1) * dt, dt, make<Time>(0x1p-20)};
    cold.data.thermalSteps = endEpoch - 1;
    cold.data.nextID = idLimit - c.packetsPerCell;
    cold.save(file);
    auto last = PacketCheckpoint::load(file, c, remote);

    // Veto the completed range at the resident vote, then retry it in place.
    PacketWork vetoed;
    checks.rejects([&] { last.evolveTo(endEpoch, remote, vetoed, 0); }, "last range veto");
    checks.require(vetoed.substeps == 1 && !vetoed.accepted && last.clock == cold.clock &&
        last.data.nextID == cold.data.nextID && last.data.thermalSteps == cold.data.thermalSteps,
        "last range still available after veto");
    PacketWork accepted;
    last.evolveTo(endEpoch, remote, accepted);
    auto const &rays = last.data.state.census;
    checks.require(last.data.nextID == idLimit && last.data.thermalSteps == endEpoch &&
        accepted.substeps == 1 && (d::rank() != site ||
            (!rays.empty() && rays.back().index == UINT32_MAX)), "last legal thermal ID");

    // Compare the full state, including random streams, with clean continuation
    // from the original checkpoint under the same placement.
    auto clean = PacketCheckpoint::load(file, c, remote);
    PacketWork replay;
    clean.evolveTo(endEpoch, remote, replay);
    auto const copy = file + ".rejected";
    clean.save(file);
    last.save(copy);
    checkpointConsole([&] {
        checks.require(sameBytes(file, copy), "last range replay matches clean restart");
    });
    auto restored = PacketCheckpoint::load(file, c, local);
    exhausted(checks, restored, local);
    restored.save(copy);
    checkpointConsole([&] {
        checks.require(sameBytes(file, copy), "exhausted restart unchanged after veto");
        std::filesystem::remove(copy);
        std::filesystem::remove(file);
    });
}

void checkTraffic(Checks &checks, PacketRestart const &run, PacketWork const &w,
    std::size_t owned, std::size_t ghosts, unsigned step) {
    constexpr auto limit = PacketPatch::batchLimit;
    auto const peers = d::sites() - 1;
    // One partial buffer per destination per active flight round, and
    // per destination over the entire migration (including splits).
    auto bounded = [](std::size_t rows, std::size_t buffers, std::size_t routes) {
        if (!rows) return !buffers;
        return routes && buffers <= rows && buffers * limit >= rows &&
            buffers <= (rows + limit - 1) / limit + routes - 1;
    };
    checks.require(w.peakMigration <= limit && w.peakFlight <= limit &&
        bounded(w.sent, w.flightBuffers, w.handoffRounds * w.flightPeers) &&
        bounded(w.fields + w.rays, w.migrationBuffers, w.migrationPeers) &&
        w.flightPeers <= peers && w.migrationPeers <= peers &&
        w.migrationBytes == w.fields * 96 + w.rays * 84 && w.fields <= owned * peers &&
        w.samples == ghosts && w.faceBytes <= ghosts * 20 && w.tagBuffers <= peers &&
        w.tagBytes == (owned + 3) / 4 * w.tagBuffers, "per-peer thermal traffic ceilings");
    if (!owned) {
        checks.require(!w.sent && !w.received && !w.fields && !w.rays && w.fieldsReceived &&
            w.raysReceived && !run.data.patch->gas().empty() && !run.data.state.census.empty(),
            "empty owner becomes live after accepted migration");
        std::printf("MCFLD activated site=%zu fields=%zu rays=%zu nextID=%llu\n",
            d::rank(), w.fieldsReceived, w.raysReceived,
            static_cast<unsigned long long>(run.data.nextID));
    } else if (peers) {
        checks.require(w.sent && w.resumed && (step != 1 || (w.fields && w.rays)),
            "live thermal owner activity");
    } else checks.require(!w.sent && !w.migrationBytes, "no one-site traffic");
}

Config settings() {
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
    return c;
}

std::shared_ptr<LeafMesh const> initialMesh(Config const &c) {
    auto cells = uniformlyRooted(4);
    cells.erase(cells.begin());
    for (int i = 0; i < 8; ++i) cells.push_back({{i & 1, (i >> 1) & 1, i >> 2}, 1});
    return LeafMesh::build(4, true, std::move(cells), c.maxCells);
}

void exercise(Checks &checks, std::string const &mode) {
    auto const c = settings();
    bool const writer = mode == "run_thermal_write";
    bool const empty = mode == "run_thermal_empty3";
    bool const triple = empty || mode == "run_thermal_three" || mode == "run_thermal_restart3";
    bool const cold = empty || mode == "run_thermal_restart3" ||
        mode == "run_thermal_one" || mode == "run_thermal_two";
    if (d::sites() != (triple ? 3u : writer || mode == "run_thermal_two" ? 2u : 1u)) {
        checks.require(false, "thermal locality count");
        return;
    }
    auto const mesh = initialMesh(c);
    // Change placement at the first actual regrid. On the sparse
    // restart only two owners hold fields until that migration succeeds.
    PacketPlacement const placement = triple ? three::diagonal : cold ? place : sustained::stripe;
    PacketPlacement const initialOwners = [&](Leaf const &leaf) -> unsigned {
        if (empty) return place(leaf);
        if (!triple) return placement(leaf);
        return (three::diagonal(leaf) + leaf.index[1] + 1) % 3;
    };
    auto const init = [&](std::uint32_t cell) { return initial(mesh->leaves[cell]); };
    auto begin = [&] {
        if (cold) return PacketCheckpoint::load(path, c, initialOwners);
        return PacketRestart::startThermal(c, mesh, dt, initialOwners, init);
    };
    auto run = begin();
    auto show = [&](char const *operation, CheckpointTraffic const &stats) {
        auto blocks = [](std::size_t n) {
            return (n + PacketCheckpoint::rows - 1) / PacketCheckpoint::rows;
        };
        traffic(checks, operation, stats,
            blocks(run.owners.size()) + blocks(run.data.nextID));
    };
    if (cold) {
        show("thermal-load", run.traffic);
        for (std::size_t i = 0; i < run.owners.size(); ++i)
            checks.require(run.owners[i] == initialOwners(run.mesh->leaves[i]),
                "cold thermal placement");
        bool const idle = empty && d::rank() == 2;
        checks.require(run.clock.steps == cut && run.data.patch->gas().empty() == idle &&
            run.data.state.census.empty() == idle, "cold owner gas and live census");
        auto bad = c;
        if (d::rank() + 1 == d::sites()) bad.cv *= 2.;
        checks.rejects([&] { PacketCheckpoint::load(path, bad, initialOwners); },
            "asymmetric thermal restart physics");
    } else {
        auto bad = c;
        if (d::rank() + 1 == d::sites()) bad.maxPackets = mesh->leaves.size() * c.packetsPerCell - 1;
        auto limited = PacketRestart::startThermal(bad, mesh, dt, initialOwners, init);
        PacketWork w;
        checks.rejects([&] { limited.evolveTo(1, placement, w); }, "global emission budget");
        checks.require(!limited.clock.steps && !w.sent && !limited.data.nextID,
            "no work or issued IDs on source veto");
        bad = c;
        bad.couplingIterations = 1;
        auto stiff = PacketRestart::startThermal(bad, mesh, dt, initialOwners, init);
        checks.rejects([&] { stiff.evolveTo(1, placement, w); }, "unsettled recoil");
        checks.require(!stiff.clock.steps && !stiff.data.thermalSteps && !stiff.data.nextID &&
            w.passes == 13 && w.retries == 13 && w.maxDepth == 12 && !w.substeps,
            "no failed replay accepted at the subdivision limit");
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
        if (d::sites() == 1) darkLimit(checks, c);
        if (writer || d::sites() == 1) outflow(checks, c);
        // Keep the more sensitive marker setting that exposed a different
        // source random stream even when the global energy ledger closed.
        auto sensitive = c;
        sensitive.amrThreshold = .24;
        auto test = PacketRestart::startThermal(sensitive, mesh, dt, initialOwners, init);
        PacketWork work;
        test.evolveTo(1, placement, work);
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
    veto(checks, run, placement);
    if (triple && cold) {
        // After a real failed exchange, save with a different number of
        // owners. Every byte, including the birth cursor, must round-trip.
        auto const repeat = path + "." + mode;
        show("thermal-resave", run.save(repeat));
        checkpointConsole([&] {
            checks.require(sameBytes(path, repeat), "canonical thermal checkpoint after veto");
            std::filesystem::remove(repeat);
        });
    }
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
            auto const before = run.data.nextID;
            auto const births = run.owners.size() * c.packetsPerCell;
            run.evolveTo(i, placement, w);
            checks.require(run.data.nextID == before + births, "issue each volume birth range once");
            checks.require(w.accepted == 1 && w.regrids == changed && w.substeps == 1 &&
                !w.retries && run.data.thermalSteps == i &&
                w.passes == std::size_t(diag.couplingIterations), "same midpoint replay count");
            checkTraffic(checks, run, w, owned, ghosts, i);
        }
        verify(checks, run, ref, serial, diag, start, i, w);
        if (run.mesh->leaves != ref.mesh->leaves) return;
        if (writer && i == cut) show("thermal-save", run.save(path));
    }
    auto replay = begin();
    PacketWork w;
    replay.evolveTo(end, placement, w);
    if (triple) {
        checks.require(w.flightPeers == 2 && w.migrationPeers == 2 && w.handoffRounds > w.passes &&
            w.fieldsReceived && w.raysReceived && w.sent && w.resumed,
            "three active owners, concurrent destinations and multi-round flights");
        std::printf("MCFLD routes thermal cold=%d empty=%d site=%zu peers=%zu/%zu passes=%zu "
            "rounds=%zu sent=%zu/%zu migration=%zu/%zu fields_in=%zu rays_in=%zu\n",
            int(cold), int(empty), d::rank(), w.flightPeers, w.migrationPeers, w.passes,
            w.handoffRounds, w.sent * PacketPatch::rayBytes, w.flightBuffers,
            w.migrationBytes, w.migrationBuffers, w.fieldsReceived, w.raysReceived);
    }
    sustained::compare(checks, run, replay);
    checks.require(run.data.nextID == replay.data.nextID &&
        std::ranges::equal(run.data.patch->gas(), replay.data.patch->gas()),
        "bitwise material and cursor replay after retry");
}

} // namespace thermal
