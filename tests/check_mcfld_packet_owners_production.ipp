// Production checkpoints with clipped apertures and subcycling. Each new
// runtime also advances its own uninterrupted native solution from t=0.
namespace production_restart {

using adaptive_diffusion::Probe;
using hybrid_restart::require;

auto const interval = make<Time>(.125);

// Fail after a real exchange has completed. The R15/R16 controls cover
// PCG exhaustion separately. On a strongly scattering subcycled mesh a
// one-iteration PCG cap can converge after enough subdivisions, introducing
// new emissions and eventually hitting the packet limit instead of a veto.
struct MigrationVeto : Probe {
    using Probe::Probe;
    bool armed = false;

    PacketTally stream(Grid const &grid, Config const &c, std::vector<Packet> &packets,
        Time dt, std::vector<double> const &fleck, std::vector<VelocityVector> const &frame,
        Diagnostics &diag) override {
        auto result = Probe::stream(grid, c, packets, dt, fleck, frame, diag);
        if (armed && work.migrations && work.reads && work.mixed)
            throw std::runtime_error("test veto after distributed cut transport");
        return result;
    }
};

struct State {
    Grid grid;
    Radiation solver;
    Diagnostics diag;
    CheckpointClock clock;

    explicit State(Config const &c) : grid(c), solver(c) { clock.regridInterval = 1; }

    void initialize(Config const &c) {
        // Two separated octets with streaming left children and bisected
        // right children expose clipped apertures to coarse y/z neighbors.
        std::vector<Leaf> leaves;
        for (auto const &root : uniformlyRooted(c.nx)) {
            auto const [x, y, z] = root.index;
            if (x == 1 && y == z && (y == 1 || y == 3)) {
                for (int k = 0; k < 8; ++k)
                    leaves.push_back({{2 * x + (k & 1), 2 * y + ((k >> 1) & 1),
                        2 * z + (k >> 2)}, 1});
            } else {
                leaves.push_back(root);
            }
        }
        grid = Grid(c, LeafMesh::build(c.nx, true, std::move(leaves), c.maxCells));
        for (size_t i = 0; i < grid.size(); ++i) {
            auto const [x, y, z] = grid.center(i);
            // The two downstream neighbors keep the cut octets above
            // the coarsening threshold. A separate spike tags new leaves.
            double const rho = x.value() > 3. ?
                (y.value() < 1. && z.value() < 1. ? 512. : 64.) :
                (x.value() > 2. && y == z && (y.value() == 1.5 || y.value() == 3.5) ?
                    180. : 24. + 12. * (x.value() - 1.75));
            auto const heat = make<EnergyDensity>(rho);
            grid.gas[i] = {make<Density>(rho), {}, heat, heat};
            grid.radiation[i] = make<EnergyDensity>(.125 + (x + y + z).value() / 256.);
        }
        solver.initialize(grid, &diag);
        clock.initial = totalEnergy(grid);
    }

    void advance(Config const &c) {
        int const ticks = 1 << grid.mesh->deepestLevel();
        advanceStep(grid, solver, c, interval, diag);
        require(diag.radiationSubsteps == ticks && !diag.radiationRetries, "subcycle schedule");
        clock.time += interval;
        ++clock.steps;
        clock.ticks += diag.radiationSubsteps;
        clock.replays += diag.couplingIterations;
        clock.retries += diag.radiationRetries;
        clock.residual = std::max(clock.residual, diag.linearResidual);
    }

    void regrid() {
        auto const count = grid.size();
        require(solver.regrid(grid, diag) && grid.size() > count, "expected a live refinement");
        clock.origin = clock.steps;
        ++clock.regrids;
    }

    void save(std::string const &path) const {
        Checkpoint::save(path, grid, solver, diag, clock);
    }

    void load(std::string const &path) {
        Checkpoint::load(path, grid, solver, diag, clock);
    }
};

std::string path(int stage) {
    return "mcfld_production_" + std::to_string(stage) + ".bin";
}

void sameImage(State const &s, std::string const &name) {
    auto const copy = name + ".check";
    s.save(copy);
    {
        std::ifstream a(name, std::ios::binary), b(copy, std::ios::binary);
        std::array<char, 4096> x, y;
        do {
            a.read(x.data(), x.size());
            b.read(y.data(), y.size());
            require(a.gcount() == b.gcount() && std::equal(x.begin(), x.begin() + a.gcount(),
                y.begin()), "checkpoint round trip changed accepted state");
        } while (a && b);
        require(a.eof() && b.eof() && !a.bad() && !b.bad(), "checkpoint comparison read failed");
    }
    std::filesystem::remove(copy);
}

void cold(Checks &checks, State &s, Config const &c, int stage) {
    auto const name = path(stage);
    for (bool geometry : {false, true}) {
        auto wrong = c;
        if (geometry) wrong.nx = wrong.ny = wrong.nz = c.nx + 1;
        else ++wrong.seed;
        State rejected(wrong);
        checks.rejects([&] { rejected.load(name); }, "wrong geometry or RNG configuration");
    }
    s.load(name);
    sameImage(s, name);
    auto const bad = name + ".bad";
    std::filesystem::copy_file(name, bad, std::filesystem::copy_options::overwrite_existing);
    {
        std::fstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(bad, std::ios::binary | std::ios::in | std::ios::out);
        file.seekg(-5, std::ios::end);
        char const byte = char(file.get() ^ 1);
        file.seekp(-5, std::ios::end);
        file.put(byte);
        file.close();
    }
    auto const mesh = s.grid.mesh;
    bool veto = false;
    try {
        s.load(bad);
    } catch (std::runtime_error const &e) {
        veto = std::string_view(e.what()).find("checksum mismatch") != std::string_view::npos;
    }
    std::filesystem::remove(bad);
    checks.require(veto && s.grid.mesh == mesh, "late rejection replaced live mesh");
    sameImage(s, name);
    s.load(name);
}

void compare(Checks &checks, State const &a, State const &b, Config const &c) {
    auto const &x = a.clock, &y = b.clock;
    checks.require(x.steps == y.steps && x.ticks == y.ticks && x.time == y.time &&
        x.initial == y.initial && x.regrids == y.regrids && x.origin == y.origin &&
        x.replays == y.replays && x.retries == y.retries && x.regridInterval == y.regridInterval &&
        x.regridByFineStep == y.regridByFineStep && y.residual <= 2. * c.linearTolerance,
        "checkpoint accounting and cadence");
    validateState(b.grid, c);
    auto const &p = a.grid, &q = b.grid;
    require(p.mesh->leaves == q.mesh->leaves && q.diffusionRegion.size() == p.size() &&
        q.radiationStreaming.size() == p.size() && q.absorptionExtinction.size() == p.size() &&
        q.scatteringExtinction.size() == p.size(), "production topology and cut storage");
    adaptive_diffusion::compare(checks, p, q, a.solver, b.solver, a.diag, b.diag, x.initial, c.cuda);
    auto same = [](ExtinctionPolynomial const &u, ExtinctionPolynomial const &v) {
        return u.mean == v.mean && u.slope == v.slope;
    };
    for (size_t i = 0; i < p.size(); ++i) {
        checks.require(same(p.absorptionExtinction[i], q.absorptionExtinction[i]) &&
            same(p.scatteringExtinction[i], q.scatteringExtinction[i]), "native P1 extinction");
        auto const &r = p.diffusionRegion[i], &s = q.diffusionRegion[i];
        checks.require(r.fraction == s.fraction && r.cut == s.cut && r.centroid == s.centroid &&
            r.plane.normal == s.plane.normal && r.plane.offset == s.plane.offset &&
            r.regularizedStreamingFraction == s.regularizedStreamingFraction,
            "native cut plane and centroid");
        checks.require(std::abs((p.radiationStreaming[i] - q.radiationStreaming[i]).value()) <=
            2.e-11 * std::max(1., std::abs(p.radiationStreaming[i].value())), "streaming moment");
    }
    checks.require(a.diag.cutCellRegularizations == b.diag.cutCellRegularizations &&
        a.diag.censusRecoilCorrections == b.diag.censusRecoilCorrections &&
        a.diag.interfaceAnalogTailConversions == b.diag.interfaceAnalogTailConversions &&
        a.diag.stiffRadiationSteps == b.diag.stiffRadiationSteps &&
        a.diag.hydroLeafSteps == b.diag.hydroLeafSteps &&
        a.diag.escapedGas == b.diag.escapedGas, "cut diagnostics");
}

// Rank cuts are not serialized. Recover the previous level partition
// from the canonical leaf order just to count changed live assignments.
size_t reassigned(State const &s, std::vector<unsigned> const &owner, unsigned previous) {
    auto const &g = s.grid;
    std::vector<unsigned char> changed(g.size());
    size_t slot = 0;
    for (int level = 0; level <= g.mesh->deepestLevel(); ++level)
        for (size_t i = 0; i < g.size(); ++i)
            if (g.level(i) == level) changed[i] = owner[i] != slot++ * previous / g.size();
    size_t moved = 0;
    for (auto const &p : s.solver.packets()) moved += changed.at(p.cell);
    return moved;
}

// Exercise both gas sweeps on the same mixed apertures as the replay.
// Start the distributed and reference sweeps from the same accepted image.
void gasFlux(Checks &checks, Grid const &g, Config c) {
    c.hydro = true;
    for (bool subcycle : {false, true}) {
        c.subcycle = subcycle;
        auto local = c;
        local.distribution.reset();
        auto a = g, b = g;
        Diagnostics x, y;
        auto const dt = .125 * hydroTimeStep(g, c);
        auto const initial = totalEnergy(g);
        hydroStep(a, local, dt, x);
        hydroStep(b, c, dt, y);
        checks.require(x.hydroLeafSteps == y.hydroLeafSteps && x.hydroLeafSteps >= g.size() &&
            a.gas == b.gas && a.radiation == b.radiation && b.gas != g.gas &&
            std::abs((totalEnergy(b) - initial) / initial) < 1.e-12,
            "distributed cut gas flux, recoil and conservative reflux");
    }
}

Config settings() {
    auto serial = adaptive_diffusion::settings(true);
    serial.amrLevels = 2;
    serial.subcellInterface = true;
    serial.interfaceTailFraction = 0.;
    serial.materialOpacity.model = OpacityModel::kramers;
    serial.materialOpacity.kramersCoefficient = KramersCoefficient{};
    serial.materialOpacity.scattering = make<MassOpacity>(1.);
    serial.diffusionThreshold = 12.;
    serial.maxCells = 4096;
    serial.maxPackets = 131072;
    return serial;
}

#ifdef OCTOII_MCFLD_CUDA
// Start four optical depths before an owner boundary and meet the
// embedded plane four optical depths beyond it. exp(-8) < .001 < exp(-4).
// Resetting the reference at migration would suppress every analog draw.
void migratedTails(Checks &checks, Config c, Grid const &source) {
    c.materialOpacity.model = OpacityModel::prescribed;
    c.interfaceTailFraction = .001;
    Grid grid(c, source.mesh);
    auto &backend = *c.distribution;
    auto const &owner = backend.ownership(grid);
    for (auto &g : grid.gas)
        g.density = make<Density>(1.);
    for (size_t i = 0; i < grid.size(); ++i) {
        if (grid.level(i)) continue;
        for (int axis = 0; axis < 3; ++axis) {
            for (int sign : {-1, 1}) {
                for (int j : grid.adjacent(i, axis, sign)) {
                    if (j < 0 || owner[i] == owner[j] || !grid.level(j)) continue;
                    auto const h = grid.spacing(j)[axis];
                    auto const k = grid.spacing(i)[axis];
                    auto const center = grid.center(j);
                    Vec3 direction{};
                    direction[axis] = sign;
                    auto &r = grid.diffusionRegion[j];
                    grid.diffusion[j] = 1;
                    r.fraction = .5;
                    r.cut = true;
                    r.plane = cut_cell::Plane(direction, double(sign) * center[axis]);
                    r.centroid = cut_cell::centroid(diffusionPolyhedron(grid, j));
                    grid.kappaAbsorption[i] = make<MassOpacity>(8. / k.value());
                    grid.kappaAbsorption[j] = make<MassOpacity>(8. / h.value());
                    auto start = center;
                    start[axis] = grid.center(i)[axis];
                    auto const dt = (.5 * (h + k) + h / 128.) / c.lightSpeed;
                    std::vector<Packet> cpu;
                    for (uint64_t seed = 1; seed <= 64; ++seed)
                        cpu.push_back({start, direction, make<Energy>(1.), i, seed, dt});
                    auto gpu = cpu;
                    std::vector<double> const fleck(grid.size(), 1.);
                    std::vector<VelocityVector> const frame(grid.size());
                    Diagnostics diag;
                    auto const a = tracePackets(grid, c, buildDiffusionFaces(grid, c),
                        cpu, dt, fleck, frame, grid.size());
                    auto const b = backend.stream(grid, c, gpu, dt, fleck, frame, diag);
                    checks.require(diag.migrations == 64 && b.interfaceAnalogTailEncounters == 64 &&
                        b.interfaceAnalogTailConversions == a.interfaceAnalogTailConversions &&
                        b.interfaceAnalogTailConversions && !gpu.empty() &&
                        std::abs((a.converted - b.converted).value()) < 1.e-12,
                        "CUDA lost the original reference on migration");
                    distributed_diffusion::comparePackets(checks, gpu, cpu, true);
                    std::printf("MCFLD CUDA migrated tails=%zu converted=%zu live=%zu\n",
                        b.interfaceAnalogTailEncounters, b.interfaceAnalogTailConversions, gpu.size());
                    return;
                }
            }
        }
    }
    require(false, "missing cross-owner coarse/fine path");
}

void cudaCuts(Checks &checks) {
    if (d::rank()) return;
    auto const serial = settings();
    auto c = serial;
    c.cuda = true;
    bool const distributed = d::sites() > 1;
    std::shared_ptr<MigrationVeto> probe;
    if (distributed) {
        probe = std::make_shared<MigrationVeto>(checks, Partition::level, true);
        c.distribution = probe;
    }
    State cpu(serial), gpu(c);
    cpu.initialize(serial);
    gpu.initialize(c);
    auto const initialSize = gpu.grid.size();
    size_t cuts = 0;
    for (auto const &r : gpu.grid.diffusionRegion)
        cuts += r.cut;
    require(cuts == 8, "two octets with four partial leaves each");
    if (probe)
        migratedTails(checks, c, gpu.grid);
    cpu.advance(serial);
    gpu.advance(c);
    compare(checks, cpu, gpu, c);
    require(gpu.diag.mcToDiffusion > Energy{} && gpu.diag.diffusionToMc > Energy{},
        "missing bidirectional CUDA conversion");
    if (probe) {
        require(probe->cudaPacketSites() == d::sites() &&
            probe->cudaDiffusionSites() == d::sites() && probe->work.mixed &&
            gpu.diag.migrations && gpu.diag.diffusionGhostReads, "missing CUDA owner work");
        std::printf("MCFLD CUDA sites=%u/%u mixed=%zu migrations=%zu ghost_bytes=%zu\n",
            probe->cudaPacketSites(), probe->cudaDiffusionSites(), probe->work.mixed,
            size_t(gpu.diag.migrations), size_t(gpu.diag.diffusionGhostValues) * sizeof(double));
    }
    cpu.regrid();
    gpu.regrid();
    compare(checks, cpu, gpu, c);
    auto const name = distributed ? "mcfld_gpu_hpx.bin" : "mcfld_gpu.bin";
    gpu.save(name);
    State restored(c);
    restored.load(name);
    sameImage(restored, name);
    if (probe) {
        probe->work = {};
        probe->armed = true;
        bool veto = false;
        try {
            restored.advance(c);
        } catch (std::runtime_error const &e) {
            veto = std::string_view(e.what()) == "test veto after distributed cut transport";
            if (!veto) throw;
        }
        probe->armed = false;
        require(veto, "missing CUDA migration veto");
        sameImage(restored, name);
    }
    std::filesystem::remove(name);
    cpu.advance(serial);
    restored.advance(c);
    compare(checks, cpu, restored, c);
    auto const &diag = restored.diag;
    double const drift =
        (totalEnergy(restored.grid) + diag.externalWork - restored.clock.initial) / restored.clock.initial;
    std::printf("MCFLD CUDA cuts=%zu leaves=%zu/%zu live=%zu ticks=%d residual=%.4g drift=%.4g\n",
        cuts, initialSize, restored.grid.size(), restored.solver.packets().size(),
        diag.radiationSubsteps, diag.linearResidual, drift);
}
#endif

void exercise(Checks &checks, std::string const &mode) {
#ifdef OCTOII_MCFLD_CUDA
    if (mode == "run_production_cuda") {
        cudaCuts(checks);
        return;
    }
#endif
    int const stage = mode == "run_production_seed" ? 1 : mode == "run_production_middle" ? 2 : 3;
    require(d::sites() == hybrid_restart::sites(stage), "production locality count");
    if (d::rank()) return;
    auto serial = settings();
    auto c = serial;
    auto probe = std::make_shared<MigrationVeto>(checks, Partition::level);
    c.distribution = probe;
    State b(c);
    if (stage == 1) b.initialize(c);
    else cold(checks, b, c, stage - 1);

    State a(serial);
    a.initialize(serial);
    for (int i = 1; i < stage; ++i) {
        a.advance(serial);
        a.regrid();
    }
    compare(checks, a, b, c);
    size_t moved = 0, cuts = 0, split = 0, remote = 0;
    {
        auto const &g = b.grid;
        auto const &owner = probe->ownership(g);
        if (stage > 1) {
            moved = reassigned(b, owner, hybrid_restart::sites(stage - 1));
            checks.require(moved, "live rays did not change owners");
        }
        auto const faces = buildDiffusionFaces(g, c);
        for (size_t i = 0; i < g.size(); ++i) {
            if (!g.diffusionRegion[i].cut || !g.level(i)) continue;
            ++cuts;
            if (stage == 1)
                checks.require(std::abs(diffusionFraction(g, i) - .5) < 1.e-13, "analytic half-cut");
            for (auto const &f : faces[i]) {
                if (!f.coupled || g.level(i) == g.level(f.other)) continue;
                ++split;
                remote += owner[i] != owner[f.other];
            }
        }
    }
    if (stage == 1) {
        checks.require(cuts == 8, "two octets with four half-cuts each");
        gasFlux(checks, b.grid, c);
    }
    checks.require(cuts && split && (stage == 3 || remote), "fine cut touches coarse neighbor");
    if (stage > 1) {
        probe->armed = true;
        bool veto = false;
        try {
            b.advance(c);
        } catch (std::runtime_error const &e) {
            veto = std::string_view(e.what()) == "test veto after distributed cut transport";
            if (!veto) throw;
        }
        probe->armed = false;
        require(veto, "must reject after real post-restart migrations and mixed PCG");
        std::printf("MCFLD production veto stage=%d migrations=%zu reads=%zu mixed=%zu\n",
            stage, probe->work.migrations, probe->work.reads, probe->work.mixed);
        sameImage(b, path(stage - 1));
    }

    auto const before = b.diag;
    probe->work = {};
    a.advance(serial);
    b.advance(c);
    compare(checks, a, b, c);
    auto const &w = probe->work;
    auto const &p = b.diag;
    size_t const migrations = p.migrations - before.migrations;
    size_t const reads = p.diffusionGhostReads - before.diffusionGhostReads;
    size_t const values = p.diffusionGhostValues - before.diffusionGhostValues;
    checks.require(migrations && migrations <= w.migrations && reads && reads <= w.reads &&
        values >= reads && values <= w.values && w.mixed && w.participants == (1u << d::sites()) - 1 &&
        p.mcToDiffusion > before.mcToDiffusion && p.diffusionToMc > before.diffusionToMc,
        "production mixed PCG, migration and bidirectional conversion");
    double const drift = (totalEnergy(b.grid) + p.externalWork - b.clock.initial) / b.clock.initial;
    std::printf("MCFLD production stage=%d sites=%zu cells=%zu cuts=%zu split=%zu remote=%zu "
        "moved=%zu live=%zu ticks=%d mixed=%zu migrations=%zu reads=%zu ghost_bytes=%zu "
        "residual=%.4g drift=%.4g\n", stage, d::sites(), b.grid.size(), cuts, split, remote,
        moved, b.solver.packets().size(), p.radiationSubsteps, w.mixed, migrations, reads,
        values * sizeof(double), p.linearResidual, drift);
    if (stage < 3) {
        a.regrid();
        b.regrid();
        compare(checks, a, b, c);
        if (!checks.errors) b.save(path(stage));
    }
}

} // namespace production_restart
