// Production HPX transport and PCG on a changing periodic octree. Keep
// the native solve independent of the owner layout and compare each census.
namespace adaptive_diffusion {

struct Traffic {
    size_t mixed = 0, periodic = 0, migrations = 0;
    size_t solves = 0, reads = 0, values = 0, peak = 0;
    unsigned participants = 0;
};

// Observe the actual matrix, after inactive faces are omitted.
// A remote column is needed once per receiving owner, independently of
// the number of incident faces (SpMV volume model, Sandia PARA08).
class Probe : public Distribution {
    Checks &checks;
    std::shared_ptr<Distribution> backend;
    std::vector<unsigned char> consumers;

public:
    Traffic work;
    bool exhaust = false;
    explicit Probe(Checks &checks, Partition partition, bool device = false)
      : checks(checks), backend(makeDistribution(partition, device)) {}

    unsigned sites() const override { return backend->sites(); }
    unsigned cudaPacketSites() const override { return backend->cudaPacketSites(); }
    unsigned cudaDiffusionSites() const override { return backend->cudaDiffusionSites(); }
    std::vector<unsigned> const &ownership(Grid const &grid) override {
        return backend->ownership(grid);
    }
    void hydro(HydroBatch &batch) override { backend->hydro(batch); }

    CgResult solve(Grid const &grid, DiffusionMatrix const &rows,
        std::vector<double> const &diagonal, std::vector<double> &values,
        double target, int iterations) override {
        auto const &owner = ownership(grid);
        unsigned routes = 0;
        size_t columns = 0, peers = 0, mixed = 0, periodic = 0;
        consumers.assign(grid.size(), 0);
        for (size_t i = 0; i < grid.size(); ++i) {
            for (int k = rows.offset[i]; k < rows.offset[i + 1]; ++k) {
                size_t const j = rows.column[k];
                if (owner[i] == owner[j]) continue;
                unsigned const bit = 1u << owner[i];
                unsigned const route = 1u << (sites() * owner[i] + owner[j]);
                work.participants |= bit;
                columns += !(consumers[j] & bit);
                consumers[j] |= bit;
                peers += !(routes & route);
                routes |= route;
                if (grid.level(i) == grid.level(j)) continue;
                ++mixed;
                checks.require(rows.weight[k] > 0., "active remote coarse/fine coefficient");
                auto const a = grid.center(i), b = grid.center(j);
                for (int axis = 0; axis < 3; ++axis)
                    periodic += abs(a[axis] - b[axis]) > grid.h[axis];
            }
        }
        work.mixed = std::max(work.mixed, mixed);
        work.periodic = std::max(work.periodic, periodic);
        work.peak = std::max(work.peak, columns);
        // Cap the real solver only after one replay has crossed owners.
        auto const result = backend->solve(grid, rows, diagonal, values, target,
            exhaust && work.migrations ? 1 : iterations);
        size_t const applications = peers ? result.ghostReads / peers : 0;
        size_t const steps = result.iterations;
        checks.require(result.ghostValues == applications * columns &&
            result.ghostReads == applications * peers && (!peers ||
                (applications >= steps + 1 && applications <= 2 * steps + 1)),
            "unique ghost values and one read per directed peer per application");
        ++work.solves;
        work.reads += result.ghostReads;
        work.values += result.ghostValues;
        return result;
    }

    PacketTally stream(Grid const &grid, Config const &c, std::vector<Packet> &packets,
        Time dt, std::vector<double> const &fleck, std::vector<VelocityVector> const &frame,
        Diagnostics &diag) override {
        auto result = backend->stream(grid, c, packets, dt, fleck, frame, diag);
        work.migrations += diag.migrations;
        return result;
    }
};

// The density spike tags the corner and its periodic neighbors. A root
// with optical depth four changes representation on refinement, whereas
// a root with depth nine still conducts through all four child faces.
void fill(Grid &grid) {
    for (size_t i = 0; i < grid.size(); ++i) {
        auto const [x, y, z] = grid.coordinates(i);
        double const rho = x + y + z ? 1. : 8.;
        // Inflow next to the thin slab makes this one nominally thick
        // cell's moving Marshak acceptance exceed unity, forcing IMC.
        bool const fallback = x == 2 && y == 2 && z == 2;
        double const v = fallback ? -.4375 : .03125;
        double const sigma = fallback ? 3.125 : x == 3 ? .25 : x == 1 ? 4. : 9.;
        auto &g = grid.gas[i];
        g.density = make<Density>(rho);
        g.momentum[0] = make<MomentumDensity>(rho * v);
        g.thermalEnergy = make<EnergyDensity>(rho);
        g.energy = make<EnergyDensity>(rho + .5 * rho * v * v);
        grid.kappaScattering[i] = make<MassOpacity>(sigma / rho);
        grid.radiation[i] = make<EnergyDensity>(.125 + (x + y + z) / 256.);
    }
}

void compare(Checks &checks, Grid const &a, Grid const &b, Radiation const &serial,
    Radiation const &parallel, Diagnostics const &s, Diagnostics const &p, Energy initial,
    bool device = false) {
    checks.require(a.mesh->leaves == b.mesh->leaves && a.diffusion == b.diffusion &&
        a.kappaScattering == b.kappaScattering && a.kappaAbsorption == b.kappaAbsorption,
        "native leaf order, opacity and representation");
    distributed_diffusion::comparePackets(checks, parallel.packets(), serial.packets(), device);
    auto sameValue = [&](auto u, auto v) {
        checks.require(std::abs(u.value() - v.value()) <= 2.e-11 * std::max(1., std::abs(v.value())),
            "adaptive field or tally differs from native");
    };
    for (size_t i = 0; i < std::min(a.size(), b.size()); ++i) {
        sameValue(a.radiation[i], b.radiation[i]);
        sameValue(a.radiationLab[i], b.radiationLab[i]);
        sameValue(a.gas[i].energy, b.gas[i].energy);
        sameValue(a.gas[i].thermalEnergy, b.gas[i].thermalEnergy);
        checks.require(a.gas[i].density == b.gas[i].density &&
            a.gas[i].momentum == b.gas[i].momentum, "prescribed material flow");
    }
    sameValue(s.mcToDiffusion, p.mcToDiffusion);
    sameValue(s.diffusionToMc, p.diffusionToMc);
    sameValue(s.externalWork, p.externalWork);
    checks.require(s.crossings == p.crossings && s.interfaceFallbackCells == p.interfaceFallbackCells &&
        s.diffusionLeafSteps == p.diffusionLeafSteps && s.radiationSubsteps == p.radiationSubsteps &&
        s.radiationRetries == p.radiationRetries && s.couplingIterations == p.couplingIterations &&
        p.escapedRadiation == Energy{} && p.injectedRadiation == Energy{} &&
        !p.interfaceAnalogTailEncounters && !p.interfaceUnderflowTerminations,
        "native fallback, clock, crossings and periodic boundaries");
    double const drift = (totalEnergy(b) + p.externalWork - initial) / initial;
    checks.require(std::abs(drift) < 1.e-11,
        "periodic radiation, material and external work");
}

bool samePacket(Packet const &a, Packet const &b) {
    return a.energy == b.energy && a.cell == b.cell && a.randomState == b.randomState &&
        a.position == b.position && a.direction == b.direction && a.remaining == b.remaining;
}

void failAfterMigration(Checks &checks, Probe &probe, Radiation &solver, Grid &grid,
    Diagnostics &diag, Time dt) {
    auto const original = grid;
    auto const census = solver.packets();
    auto const before = diag;
    probe.work = {};
    probe.exhaust = true;
    bool failed = false;
    try {
        solver.step(grid, dt, diag);
    } catch (std::runtime_error const &e) {
        failed = std::string_view(e.what()).find("linear solve failed") != std::string_view::npos;
    }
    probe.exhaust = false;
    auto const &w = probe.work;
    checks.require(failed && w.solves > 1 && w.migrations && w.mixed && w.reads,
        "real PCG exhaustion following migration on the mixed grid");
    checks.require(original.mesh == grid.mesh && original.gas == grid.gas &&
        original.diffusion == grid.diffusion && original.radiation == grid.radiation &&
        original.radiationLab == grid.radiationLab && original.kappaScattering == grid.kappaScattering &&
        original.kappaAbsorption == grid.kappaAbsorption &&
        std::ranges::equal(census, solver.packets(), samePacket), "rollback of fields and live rays");
    checks.require(before.diffusionGhostValues == diag.diffusionGhostValues &&
        before.diffusionGhostReads == diag.diffusionGhostReads && before.crossings == diag.crossings &&
        before.migrations == diag.migrations && before.linearIterations == diag.linearIterations &&
        before.linearResidual == diag.linearResidual && before.radiationRetries == diag.radiationRetries &&
        before.couplingIterations == diag.couplingIterations && before.externalWork == diag.externalWork &&
        before.mcToDiffusion == diag.mcToDiffusion && before.diffusionToMc == diag.diffusionToMc &&
        before.radiationSubsteps == diag.radiationSubsteps &&
        before.interfaceFallbackCells == diag.interfaceFallbackCells &&
        before.diffusionLeafSteps == diag.diffusionLeafSteps, "no rejected work published");
    std::printf("MCFLD adaptive rejected=%d solves=%zu migrations=%zu reads=%zu census=%zu\n",
        int(failed), w.solves, w.migrations, w.reads, census.size());
}

Config settings(bool subcycle) {
    auto c = distributed_diffusion::setup();
    c.nx = c.ny = c.nz = 4;
    c.length = make<Length>(4.);
    c.boundary = Boundary::periodic;
    c.mode = RadiationMode::hybrid;
    c.materialOpacity.model = OpacityModel::prescribed;
    c.amrLevels = 1;
    c.amrThreshold = .8;
    c.diffusionThreshold = 3.;
    c.subcycle = subcycle;
    // Analog tails belong to cut geometry only. Use the strongest
    // threshold to detect an accidental draw on the octree path.
    c.interfaceTailFraction = 1.;
    return c;
}

void exerciseLayout(Checks &checks, Partition layout, bool subcycle) {
    auto c = settings(subcycle);
    Grid ref(c);
    fill(ref);
    auto grid = ref;
    Radiation serial(c);
    auto probe = std::make_shared<Probe>(checks, layout);
    c.distribution = probe;
    Radiation parallel(c);
    Diagnostics s, p;
    serial.initialize(ref, &s);
    parallel.initialize(grid, &p);
    auto const initial = totalEnergy(ref);
    compare(checks, ref, grid, serial, parallel, s, p, initial);
    checks.require(p.interfaceFallbackCells == 1 && !grid.diffusion[grid.index(2, 2, 2)] &&
        !parallel.packets().empty(), "moving interface fallback into streaming region");

    auto const dt = make<Time>(.25);
    for (int step = 0; step < 3; ++step) {
        if (step == 1) {
            // Compare against the still-unrefined reference before adapting it.
            auto const owners = probe->ownership(grid);
            bool const changed = parallel.regrid(grid, p);
            auto const &next = probe->ownership(grid);
            size_t moved = 0, demoted = 0, interfaces = 0;
            for (size_t i = 0; i < grid.size(); ++i) {
                auto const src = ref.mesh->locate(grid.coordinates(i), grid.level(i));
                moved += next[i] != owners[src];
                demoted += ref.diffusion[src] && !grid.diffusion[i];
                for (int axis = 0; axis < 3; ++axis)
                    for (int j : grid.adjacent(i, axis, 1))
                        interfaces += next[i] != next[j] && grid.diffusion[i] != grid.diffusion[j];
            }
            checks.require(changed && grid.size() > ref.size() && moved && demoted && interfaces,
                "refinement, changed ownership and remote moving interface");
            // Newly sampled streaming cells append to the existing ordered
            // census. Remapping must not draw another variate for a survivor.
            auto const &old = serial.packets();
            auto const &now = parallel.packets();
            checks.require(!old.empty() && now.size() > old.size(), "live and newly sampled census");
            size_t reassigned = 0;
            for (size_t k = 0; k < std::min(old.size(), now.size()); ++k) {
                reassigned += owners.at(old[k].cell) != next.at(now[k].cell);
                checks.require(old[k].randomState == now[k].randomState &&
                    old[k].position == now[k].position && old[k].direction == now[k].direction &&
                    old[k].remaining == now[k].remaining &&
                    abs(old[k].energy - now[k].energy) <= 1.e-11 * old[k].energy,
                    "remap preserves active histories");
            }
            checks.require(reassigned > 0, "live packets changed owner on refinement");
            std::printf("MCFLD adaptive remap sites=%u subcycle=%d cells=%zu/%zu moved=%zu "
                "demoted=%zu remote_interfaces=%zu reassigned=%zu census=%zu/%zu\n", probe->sites(), int(subcycle),
                ref.size(), grid.size(), moved, demoted, interfaces, reassigned, old.size(), now.size());
            checks.require(serial.regrid(ref, s), "native adaptive change");
            compare(checks, ref, grid, serial, parallel, s, p, initial);
            if (!subcycle) failAfterMigration(checks, *probe, parallel, grid, p, dt);
        }
        auto const previous = p;
        probe->work = {};
        serial.step(ref, dt, s);
        parallel.step(grid, dt, p);
        validateState(grid, c);
        compare(checks, ref, grid, serial, parallel, s, p, initial);
        auto const &w = probe->work;
        auto const reads = p.diffusionGhostReads - previous.diffusionGhostReads;
        auto const values = p.diffusionGhostValues - previous.diffusionGhostValues;
        auto const migrations = p.migrations - previous.migrations;
        checks.require(p.radiationSubsteps == (subcycle && step ? 2 : 1) && !p.radiationRetries &&
            p.linearIterations > 0 && p.linearResidual <= 2. * c.linearTolerance &&
            p.interfaceFallbackCells > previous.interfaceFallbackCells,
            "accepted adaptive clock, fallback and true residual");
        if (step) {
            checks.require(w.mixed && w.periodic && w.participants == (1u << probe->sites()) - 1 &&
                reads && reads <= w.reads && values >= reads && values <= w.values &&
                migrations && migrations <= w.migrations && p.mcToDiffusion > previous.mcToDiffusion &&
                p.diffusionToMc > previous.diffusionToMc, "remote mixed PCG and two-way conversion");
        }
        double const drift = (totalEnergy(grid) + p.externalWork - initial) / initial;
        // Logical payload of one forwarded ray, excluding packing and HPX headers.
        constexpr size_t rayBytes = 8 * sizeof(double) + sizeof(uint64_t) + 3 * sizeof(uint32_t);
        std::printf("MCFLD adaptive sites=%u subcycle=%d step=%d ticks=%d mixed=%zu periodic=%zu "
            "owners=%u migrations=%zu ray_bytes=%zu ghost_bytes=%zu reads=%zu peak_columns=%zu "
            "replay_bytes=%zu replay_reads=%zu fallback=%zu residual=%.4g drift=%.4g\n",
            probe->sites(), int(subcycle), step, p.radiationSubsteps, w.mixed, w.periodic,
            w.participants, migrations, migrations * rayBytes, values * sizeof(double), reads, w.peak,
            w.values * sizeof(double), w.reads, p.interfaceFallbackCells - previous.interfaceFallbackCells,
            p.linearResidual, drift);
    }
}

void exercise(Checks &checks, std::string const &mode) {
    if (d::sites() != (mode == "run_adaptive_two" ? 2u : 3u)) {
        checks.require(false, "adaptive diffusion locality count");
        return;
    }
    if (d::rank()) return;
    exerciseLayout(checks, Partition::level, false);
    exerciseLayout(checks, Partition::morton, true);
}

} // namespace adaptive_diffusion
