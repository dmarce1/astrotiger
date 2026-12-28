// The limited-size serial oracle exists only in this test. The driver
// gets no global census, target layout, expected marks or reference fields.
namespace sustained {

constexpr std::uint64_t cut = 5, end = 13;
constexpr std::size_t population = 64;
auto const interval = make<Time>(.875);
std::string const path = "mcfld_owner_run.bin";

Config settings() {
    Config c;
    c.nx = c.ny = c.nz = 4;
    c.length = make<Length>(4.);
    c.lightSpeed = make<Velocity>(1.);
    c.mode = RadiationMode::imc;
    c.boundary = Boundary::periodic;
    c.amrLevels = 1;
    return c;
}

unsigned stripe(Leaf const &leaf) {
    return d::sites() > 1 && (leaf.index[0] & 1);
}

void seed(std::uint32_t i, Medium &m, Rays &rays) {
    unsigned const x = i % 4, y = (i / 4) % 4, z = i / 16;
    // An unscattered pulse moves through a weakly absorbing channel.
    // Outside it the dim packets continue their stochastic histories.
    bool const channel = y == 2 && z == 2;
    m.density = make<Density>(1. + x / 512.);
    m.absorption = make<Extinction>((x + 1) / 32.);
    m.scattering = make<Extinction>(channel ? 0. : (y + 1) / 4.);
    m.fleck = channel ? 1. : (4 + z) / 8.;
    m.frame[1] = make<Velocity>(y / 128.);
    rays.push_back({{x + .3125, y + .375, z + .28125}, {1., 0., 0.},
        channel && !x ? 512. : .5 + x / 8., 0.,
        0xade0789e83a12b7dULL + i * 0x100000001b3ULL, i, 4000000000u + i * 17, 0});
}

void populate(std::span<std::uint32_t const> owned, std::span<Medium> material, Rays &rays) {
    for (std::size_t i = 0; i < owned.size(); ++i) seed(owned[i], material[i], rays);
}

void boundaryBatches(Checks &checks, Config const &c, std::shared_ptr<LeafMesh const> const &mesh) {
    // Full parcels complete synchronously. With no tail or opposite
    // traffic there is no outstanding future to signal the next round.
    constexpr auto limit = PacketPatch::batchLimit;
    for (std::size_t count : {limit - 1, limit, limit + 1, 2 * limit}) {
        auto init = [count](auto, auto, Rays &rays) {
            if (d::rank()) return;
            for (std::uint32_t i = 0; i < count; ++i)
                rays.push_back({{i & 1 ? .875 : .75, .5, .5}, {1., 0., 0.},
                    .5, 0., 1234u + i, 0, i, 0});
        };
        auto run = PacketRestart::start(c, mesh, make<Time>(.25), stripe, init);
        run.advance();
        auto const &s = run.data.state;
        bool const sender = !d::rank() && d::sites() == 2;
        auto const received = d::rank() ? count : 0;
        checks.require(run.clock.steps == 1 && run.mesh == mesh &&
            s.sent == (sender ? count : 0) && s.received == received &&
            s.terminal == (sender ? (count + 1) / 2 : 0) && s.resumed == received / 2 &&
            s.batches == (sender ? (count + limit - 1) / limit : 0) &&
            s.largestBatch == (sender ? std::min(count, limit) : 0),
            "full, partial and terminal flight traffic");
        Budget budget;
        budget.sum(s);
        checks.require(budget.packets == (sender ? 0 : count) &&
            budget.energy == (sender ? 0. : .5 * count), "full flight energy and census");
        // Native placeInside nudges x one representable value into
        // cell 1 before any remaining flight is consumed.
        auto const entry = std::nextafter(1., 2.);
        for (std::size_t i = 0; i < s.census.size(); ++i) {
            auto const &r = s.census[i];
            checks.require(r.index == i && r.cell == 1 && r.remaining == 0. &&
                r.energy == .5 && r.position[0] == entry + (i & 1 ? .125 : 0.),
                "terminal and continued flight identity");
        }
        if (!d::rank())
            std::printf("MCFLD limit sites=%zu n=%zu sent=%zu terminal=%zu buffers=%zu peak=%zu\n",
                d::sites(), count, s.sent, s.terminal, s.batches, s.largestBatch);
    }
}

void startControls(Checks &checks, Config const &c, std::shared_ptr<LeafMesh const> const &mesh) {
    for (int k = 0; k < 5; ++k) {
        auto bad = c;
        if (d::rank() + 1 == d::sites()) {
            if (k == 0) bad.subcellInterface = true;
            if (k == 1) bad.materialOpacity.model = OpacityModel::kramers;
            if (k == 2) bad.hydro = true;
            if (k == 3) bad.subcycle = true;
            if (k == 4) bad.maxPackets = population - 1;
        }
        checks.rejects([&] { PacketRestart::start(bad, mesh, interval, stripe, populate); },
            "unsupported setup or asymmetric global storage veto");
    }
    checks.rejects([&] {
        PacketRestart::start(c, mesh, interval, stripe, [](auto owned, auto material, Rays &rays) {
            populate(owned, material, rays);
            if (d::sites() == 1) rays[1].index = rays[0].index;
            else if (!rays.empty()) rays.front().index = 1;
        });
    }, "duplicate initial ID");
}

void checkWork(Checks &checks, PacketWork const &w, std::size_t owned, std::size_t ghosts) {
    constexpr auto limit = PacketPatch::batchLimit;
    auto const peers = d::sites() - 1;
    // Final partial batches are per destination, not per locality.
    auto const bounded = [&](std::size_t n, std::size_t buffers, std::size_t destinations) {
        if (!n) return !buffers;
        auto const full = (n + limit - 1) / limit;
        return destinations && destinations <= peers && buffers >= full &&
            buffers >= destinations && buffers <= n && buffers <= full + destinations - 1;
    };
    checks.require(w.flightPeers <= peers && (!w.sent ||
        w.flightBuffers < (w.sent + limit - 1) / limit + w.handoffRounds * w.flightPeers) &&
        (peers || !w.sent) && w.flightBuffers <= w.sent &&
        w.peakFlight <= limit && w.flightBuffers * limit >= w.sent &&
        w.received >= w.resumed && w.sent >= w.terminal, "bounded flight buffers");
    checks.require(w.samples == ghosts && w.faceBytes == 20 * ghosts &&
        bounded(ghosts, w.faceBuffers, std::min(peers, w.faceBuffers)) &&
        w.tagBuffers <= peers && w.tagBytes == ((owned + 3) / 4) * w.tagBuffers,
        "bounded face samples and packed marks");
    auto const records = w.fields + w.rays;
    checks.require(w.regrids <= 1 && w.fields <= owned * peers && w.rays <= population * peers &&
        w.migrationBytes == 96 * w.fields + 84 * w.rays && w.peakMigration <= limit &&
        bounded(records, w.migrationBuffers, w.migrationPeers), "bounded migration payloads");
}

void retry(Checks &checks, PacketRestart &run, PacketPlacement const &placement) {
    auto const clock = run.clock;
    auto const before = run.data.state;
    auto const layout = run.mesh;
    auto const owners = run.owners;
    auto const fields = run.data.material;
    auto const *patch = run.data.patch.get();
    PacketWork rejected;
    if (d::sites() > 1) {
        checks.rejects([&] { run.evolveTo(end - d::rank(), placement, rejected); },
            "inconsistent stop on restart");
        checks.require(!rejected.accepted && !rejected.sent, "early target veto");
    }
    bool const receiver = d::rank() + 1 == d::sites();
    bool veto = false;
    try {
        run.evolveTo(end, placement, rejected, receiver ? 0 : population);
    } catch (std::exception const &e) {
        veto = std::string_view(e.what()) == (receiver ? "MCFLD checkpoint: resident packet limit" :
            "MCFLD peer rejected checkpoint");
    }
    checks.require(veto && !rejected.accepted && rejected.regrids == 1 &&
        (d::sites() == 1 || ((fields.empty() || rejected.received) &&
            (!receiver || rejected.fieldsReceived))),
        "collective veto after flight and remap exchanges");
    checks.require(run.clock == clock && run.mesh == layout && run.owners == owners &&
        run.data.patch.get() == patch && sameState(before, run.data.state) &&
        std::ranges::equal(fields, run.data.material, sameMedium),
        "post-exchange rollback before retry");
    checkWork(checks, rejected, fields.size(), patch->ghosts());
    std::printf("MCFLD driver veto site=%zu steps=%llu received=%zu fields=%zu rays=%zu\n",
        d::rank(), static_cast<unsigned long long>(clock.steps), rejected.received,
        rejected.fieldsReceived, rejected.raysReceived);
}

// Compare accepted state against serial transport and an independent
// level-one overlay restriction. Only small test ledgers cross localities.
void checkStep(Checks &checks, PacketRestart const &run, Serial const &ref, double energy,
    std::uint64_t step, PacketWork const &w, std::size_t crossings) {
    checks.require(run.clock == PacketClock{step, double(step) * interval, interval, interval} &&
        run.mesh->leaves == ref.grid.mesh->leaves, "serial time and evolved AMR layout");
    ref.compare(checks, *run.data.patch, run.data.material, run.data.state, run.owners);
    Budget local;
    local.sum(run.data.state);
    std::vector<std::vector<double>> ledger(d::sites());
    ledger[0] = {double(local.packets), double(local.crossings), local.energy, local.momentum[0],
        local.momentum[1], local.momentum[2], double(w.sent), double(w.received), double(w.terminal),
        double(w.resumed), double(w.fields), double(w.fieldsReceived), double(w.rays),
        double(w.raysReceived)};
    auto const parts = d::exchange(std::move(ledger));
    if (d::rank()) return;
    std::array<double, 14> sum{};
    for (auto const &part : parts)
        for (std::size_t i = 0; i < sum.size(); ++i) sum[i] += part.at(i);
    checks.require(sum[0] == population && sum[1] == ref.state.tally.crossings &&
        std::abs(sum[2] - energy) < 4.e-12 && std::abs(sum[3] - energy) < 4.e-12 &&
        std::abs(sum[4]) < 4.e-12 && std::abs(sum[5]) < 4.e-12, "cumulative packet ledger");
    checks.require(sum[6] == sum[7] && sum[6] <= crossings && sum[8] + sum[9] == sum[7] &&
        sum[10] == sum[11] && sum[12] == sum[13], "closed exchanges bounded by serial crossings");
    std::printf("MCFLD driver step=%llu sites=%zu leaves=%zu packets=%.0f crossings=%.0f "
        "energy=%.17g sent=%.0f resumed=%.0f fields=%.0f moved=%.0f\n",
        static_cast<unsigned long long>(step), d::sites(), run.owners.size(), sum[0], sum[1],
        sum[2], sum[6], sum[9], sum[10], sum[12]);
}

void compare(Checks &checks, PacketRestart const &a, PacketRestart const &b) {
    checks.require(a.clock == b.clock && a.mesh->leaves == b.mesh->leaves && a.owners == b.owners &&
        std::ranges::equal(a.data.material, b.data.material, sameMedium) &&
        sameState(a.data.state, b.data.state), "exact segmented and continuous run");
}

void report(Checks &checks, PacketWork const &w, bool cold, std::size_t changes) {
    checks.require(w.accepted == end - (cold ? cut : 0) && w.regrids == changes && changes >= 3,
        "repeated live regrids");
    if (d::sites() > 1) {
        checks.require(w.sent && w.resumed && w.fields && w.rays && w.samples && w.tagBytes,
            "real distributed sustained work");
    } else {
        checks.require(!(w.sent || w.received || w.faceBytes || w.tagBytes || w.migrationBytes),
            "one-site run has no remote payloads");
    }
    if (d::sites() == 3) {
        checks.require(w.flightPeers == 2 && w.migrationPeers == 2 && w.handoffRounds > w.accepted,
            "both direct destinations and multi-round trajectories");
        std::printf("MCFLD three cold=%d site=%zu peers=%zu/%zu rounds=%zu\n",
            int(cold), d::rank(), w.flightPeers, w.migrationPeers, w.handoffRounds);
    }
    std::printf("MCFLD sustained cold=%d sites=%zu site=%zu steps=%zu changes=%zu "
        "flight=%zu/%zu/%zu resumed=%zu faces=%zu/%zu tags=%zu/%zu "
        "migration=%zu/%zu/%zu fields=%zu rays=%zu\n", int(cold), d::sites(), d::rank(),
        w.accepted, w.regrids, w.sent * PacketPatch::rayBytes, w.flightBuffers, w.peakFlight,
        w.resumed, w.faceBytes, w.faceBuffers, w.tagBytes, w.tagBuffers, w.migrationBytes,
        w.migrationBuffers, w.peakMigration, w.fields, w.rays);
}

void exercise(Checks &checks, std::string const &mode) {
    bool const empty = mode == "run_empty3";
    bool const triple = empty || mode == "run_restart3" || mode == "run_three";
    bool const cold = empty || mode == "run_restart3" || mode == "run_one" || mode == "run_two";
    bool const writer = mode == "run_write";
    auto const count = triple ? 3u : (writer || mode == "run_two") ? 2u : 1u;
    if (d::sites() != count) {
        checks.require(false, "driver locality count");
        return;
    }
    auto const c = settings();
    PacketPlacement const placement = triple ? three::diagonal : cold ? place : stripe;
    // In the empty case owner 2 participates in restart and the first
    // flight with no leaves, then receives live cells at the first regrid.
    PacketPlacement const initialOwners = empty ? PacketPlacement(place) : placement;
    auto const root = LeafMesh::build(4, true, uniformlyRooted(4), c.maxCells);
    auto begin = [&] {
        if (cold) return PacketCheckpoint::load(path, c, initialOwners);
        return PacketRestart::start(c, root, interval, initialOwners, populate);
    };
    // Cold readers load before generating any reference cells or rays.
    auto run = begin();
    auto const blocks = [&] {
        constexpr auto n = PacketCheckpoint::rows;
        return (run.owners.size() + n - 1) / n + (population + n - 1) / n;
    };
    auto segmented = begin();
    if (cold) {
        checks.require(run.clock.steps == cut, "cold run starts at accepted interval");
        for (std::size_t i = 0; i < run.owners.size(); ++i)
            checks.require(run.owners[i] == initialOwners(run.mesh->leaves[i]),
                "cold owner directory");
        if (triple) {
            bool const idle = empty && d::rank() == 2;
            checks.require(idle == run.data.material.empty() && idle == run.data.state.census.empty(),
                "cold three-owner participation");
            std::printf("MCFLD three cold site=%zu empty=%d cells=%zu census=%zu\n",
                d::rank(), int(empty), run.data.material.size(), run.data.state.census.size());
        }
        traffic(checks, "continuous-read", run.traffic, blocks());
        retry(checks, run, placement);
    } else if (!triple) {
        startControls(checks, c, root);
        boundaryBatches(checks, c, root);
    }
    PacketWork work;
    Serial ref(c, root);
    for (std::uint32_t i = 0; i < population; ++i) seed(i, ref.medium[i], ref.state.census);
    Budget initial;
    initial.sum(ref.state);
    std::size_t changes = 0;
    for (std::uint64_t step = 1; step <= end; ++step) {
        bool const active = !cold || step > cut;
        PacketWork w;
        if (active) {
            auto const owned = segmented.data.material.size(), ghosts = segmented.data.patch->ghosts();
            segmented.evolveTo(step, placement, w);
            checkWork(checks, w, owned, ghosts);
            if (triple) {
                checks.require(!segmented.data.material.empty() &&
                    segmented.owners.size() > population && segmented.owners.size() < 8 * population,
                    "active three-way mixed mesh");
                if (empty && step == cut + 1 && d::rank() == 2)
                    checks.require(!owned && !w.sent && !w.received && w.fieldsReceived &&
                        w.raysReceived && !segmented.data.state.census.empty(),
                        "empty to live by migration");
            }
        }
        auto const previous = ref.state.tally.crossings;
        ref.step(c, interval);
        auto const target = adaptMesh(ref.grid, c, false);
        if (target != ref.grid.mesh) {
            changes += active;
            Serial projected(c, target);
            projected.project(ref);
            ref = std::move(projected);
        }
        if (active || step == cut)
            checkStep(checks, segmented, ref, initial.energy, step, w, ref.state.tally.crossings - previous);
        if (writer && step == cut) {
            run.evolveTo(cut, placement, work);
            compare(checks, run, segmented);
            traffic(checks, "continuous-write", run.save(path), blocks());
        }
    }
    run.evolveTo(end, placement, work);
    compare(checks, run, segmented);
    report(checks, work, cold, changes);
    PacketWork noop;
    run.evolveTo(end, placement, noop);
    checks.rejects([&] { run.evolveTo(end - 1, placement, noop); }, "backward endpoint");
    checks.require(!noop.accepted && !noop.sent, "unchanged endpoints");
    compare(checks, run, segmented);
}

} // namespace sustained
