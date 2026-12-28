// Exercise native centered IMC recoil rejection with actual opacity,
// emission and motion. No artificial rejection flag enters the solver.
namespace thermal {

void retry(Checks &checks, std::string const &mode) {
    bool const writer = mode == "run_retry_write";
    bool const cold = mode == "run_retry_one" || mode == "run_retry_two" ||
        mode == "run_retry_restart3";
    bool const triple = mode == "run_retry_three" || mode == "run_retry_restart3";
    if (d::sites() != (triple ? 3u : writer || mode == "run_retry_two" ? 2u : 1u)) {
        checks.require(false, "retry locality count");
        return;
    }
    bool const last = d::rank() + 1 == d::sites();
    PacketPlacement const placement = triple ? three::diagonal : cold ? place : sustained::stripe;
    auto c = settings();
    c.maxPackets = 6000;
    c.couplingIterations = 16;
    auto const mesh = initialMesh(c);
    auto const init = [&](std::uint32_t i) { return initial(mesh->leaves[i]); };
    std::string const path = "mcfld_retry.bin";
    for (bool uneven : {false, true}) {
        if (cold && uneven) break;
        c.radiationConstant = make<RadiationConstant>(uneven ? .025 : .2);
        c.materialOpacity.kramersCoefficient = make<KramersCoefficient>(uneven ? 1. : .25);
        auto begin = [&] {
            if (cold) return PacketCheckpoint::load(path, c, placement);
            return PacketRestart::startThermal(c, mesh, dt, placement, init);
        };
        auto run = begin();
        if (cold) {
            traffic(checks, "split-load", run.traffic, 70);
            checks.require(run.clock.steps == 2 && run.data.thermalSteps == 5 &&
                run.data.nextID == 2092, "restart after four accepted halves");
            auto const copy = path + "." + mode;
            if (last) run.data.thermalSteps = d::sites() == 1 ? 1 : 2;
            PacketWork w;
            checks.rejects([&] { run.evolveTo(3, placement, w); }, "inconsistent emission stream");
            checks.rejects([&] { run.save(copy); }, "inconsistent checkpoint epoch");
            // Even unanimous epoch 4 is impossible. Its excess over four
            // root grids would be 523 - 256 = 267, not divisible by seven.
            run.data.thermalSteps = 4;
            checks.rejects([&] { run.evolveTo(3, placement, w); }, "impossible octree birth count");
            checks.rejects([&] { run.save(copy); }, "impossible checkpoint birth count");
            checks.require(!w.passes && !w.sent && run.clock.steps == 2,
                "no births on epoch disagreement");
            run.data.thermalSteps = 5;
            veto(checks, run, placement);
            traffic(checks, "split-resave", run.save(copy), 70);
            checkpointConsole([&] {
                checks.require(sameBytes(path, copy), "exact split checkpoint after rejection");
                std::filesystem::remove(copy);
            });
        } else if (!uneven) {
            PacketWork unissued;
            run.data.nextID = 7 * c.packetsPerCell;
            checks.rejects([&] { run.evolveTo(1, placement, unissued); }, "nonzero initial cursor");
            checks.require(!unissued.passes && !unissued.retries && !run.data.thermalSteps,
                "reject invalid initial cursor before transport");
            run.data.nextID = 0;
            // Admit exactly the first successful substep of interval two.
            // The second emission then exceeds one locality's global cap.
            auto limit = c;
            if (last) limit.maxPackets = 284 + 113 * c.packetsPerCell;
            auto limited = PacketRestart::startThermal(limit, mesh, dt, placement, init);
            PacketWork first;
            limited.evolveTo(1, placement, first);
            auto const &data = limited.data;
            auto const saved = data.state;
            auto const material = data.material;
            auto const view = data.patch->gas();
            std::vector<Conserved> const gas(view.begin(), view.end());
            auto const oldMesh = limited.mesh;
            PacketWork w;
            checks.rejects([&] { limited.evolveTo(2, placement, w); }, "late birth budget");
            checks.require(w.substeps == 1 && w.retries == 2 && !w.accepted && !w.regrids &&
                limited.mesh == oldMesh && limited.clock == PacketClock{1, dt, dt, dt} &&
                data.thermalSteps == 1 && data.nextID == 284 && sameState(saved, data.state) &&
                std::ranges::equal(material, data.material, sameMedium) &&
                std::ranges::equal(gas, data.patch->gas()), "rollback after successful prefix");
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
            int const retries = i == 2 ? (uneven ? 2 : 3) : 0;
            checks.require(diag.radiationRetries == retries && diag.radiationSubsteps == retries + 1,
                "native centered IMC rejection tree");
            epoch += diag.radiationSubsteps;
            if (cold && i == 1) continue;
            PacketWork w;
            if (!cold || i > 2) {
                auto const owned = run.data.material.size(), ghosts = run.data.patch->ghosts();
                if (i == 2) {
                    auto const rejected = veto(checks, run, placement);
                    checks.require(rejected.substeps == std::size_t(diag.radiationSubsteps) &&
                        rejected.retries == std::size_t(retries) && rejected.regrids == 1,
                        "full split then post-migration veto");
                }
                run.evolveTo(i, placement, w);
                checks.require(w.accepted == 1 && w.regrids == changed &&
                    w.retries == std::size_t(retries) && w.substeps == std::size_t(retries + 1) &&
                    w.acceptedPasses == std::size_t(diag.couplingIterations) &&
                    (i == 2 ? w.maxDepth == 2 && w.passes > w.acceptedPasses :
                        !w.maxDepth && w.passes == w.acceptedPasses),
                    "native accepted replay and retry counts");
                checkTraffic(checks, run, w, owned, ghosts, i);
                if (triple)
                    checks.require(w.flightPeers == 2 && w.resumed && w.received,
                        "split thermal histories on both routes");
                if (i == 2)
                    std::printf("MCFLD split site=%zu uneven=%d retries=%zu depth=%u substeps=%zu "
                        "passes=%zu/%zu sent=%zu/%zu migration=%zu/%zu\n", d::rank(),
                        int(uneven), w.retries, w.maxDepth, w.substeps, w.acceptedPasses, w.passes,
                        w.sent * PacketPatch::rayBytes, w.flightBuffers,
                        w.migrationBytes, w.migrationBuffers);
            }
            checks.require(run.data.thermalSteps == epoch, "native accepted emission epoch");
            verify(checks, run, ref, serial, diag, start, i, w);
            if (writer && !uneven && i == 2)
                traffic(checks, "split-save", run.save(path), 70);
        }
        auto replay = begin();
        PacketWork w;
        replay.evolveTo(3, placement, w);
        sustained::compare(checks, run, replay);
        checks.require(run.data.nextID == replay.data.nextID &&
            run.data.thermalSteps == replay.data.thermalSteps &&
            std::ranges::equal(run.data.patch->gas(), replay.data.patch->gas()),
            "exact gas, birth cursor and accepted epoch after retry");
    }
}

} // namespace thermal
