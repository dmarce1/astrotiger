// Same-executable test fixture for the console-owned hybrid solver. The
// physical leaf order and ordered histories survive restart. As in the
// AMReX restart tutorial, rebuild placement independently of the checkpoint.
// https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html
namespace hybrid_restart {

auto const dt = make<Time>(.25);

struct State {
    Grid grid;
    Radiation solver;
    Diagnostics diag;
    uint64_t ticks = 0;
    explicit State(Config const &c, std::shared_ptr<LeafMesh const> mesh = {})
      : grid(c, std::move(mesh)), solver(c) {}
};

void require(bool ok, char const *message) {
    if (!ok) throw std::runtime_error(message);
}

// Radiation has no public hybrid restart API. Prime its private epoch on
// an otherwise transparent scratch grid with a single marker cell per tick.
// No physical prefix is replayed. Only the final callback installs the
// decoded census, and no scratch fields, opacities or tallies are retained.
class Probe final : public adaptive_diffusion::Probe {
    uint64_t pending = 0, epoch = 0;
    std::vector<Packet> restored;

public:
    using adaptive_diffusion::Probe::Probe;

    PacketTally stream(Grid const &grid, Config const &c, std::vector<Packet> &packets,
        Time duration, std::vector<double> const &fleck, std::vector<VelocityVector> const &frame,
        Diagnostics &diag) override {
        if (!pending)
            return adaptive_diffusion::Probe::stream(grid, c, packets, duration, fleck, frame, diag);
        require(frame.size() == grid.size() && packets.size() == c.packetsPerCell,
            "unexpected scratch census");
        for (size_t i = 0; i < grid.size(); ++i)
            require(frame[i] == radiation_frame::velocity(grid.gas[i]), "wrong restored frame");
        // classify() releases the marker using the current tick, followed
        // by three position and two isotropic direction draws per ray.
        using radiation_detail::mix;
        ++epoch;
        for (size_t k = 0; k < packets.size(); ++k) {
            uint64_t rng = mix(c.seed ^ mix(0x123456789ULL) ^ mix(k + 0x987654321ULL) ^
                mix(7 * epoch + 1 + 0xabcdefULL));
            for (int i = 0; i < 5; ++i) radiation_detail::uniform(rng);
            require(packets[k].cell == 0 && packets[k].randomState == rng, "wrong marker epoch");
        }
        packets.clear();
        if (!--pending) packets.swap(restored);
        return PacketTally(grid.size());
    }

    void prime(State &s, Config const &c, uint64_t ticks, std::vector<Packet> packets) {
        Grid scratch(c, s.grid.mesh);
        scratch.gas = s.grid.gas;
        s.solver.initialize(scratch);
        pending = ticks;
        restored = std::move(packets);
        for (uint64_t i = 1; i <= ticks; ++i) {
            scratch.diffusion[0] = 1;
            scratch.radiation[0] = make<EnergyDensity>(.125);
            Diagnostics ignored;
            s.solver.step(scratch, dt, ignored);
            require(epoch == i && !ignored.radiationRetries && ignored.radiationSubsteps == 1,
                "scratch clock mismatch");
        }
        s.ticks = epoch;
        for (size_t i = 0; i < scratch.size(); ++i)
            if (!s.grid.diffusion[i])
                require(scratch.radiation[i] == s.grid.radiation[i] &&
                    scratch.radiationLab[i] == s.grid.radiationLab[i], "restored census moments");
        require(!pending && !work.solves && !work.migrations, "scratch traffic");
    }
};

// Stream scalars directly. Do not dump struct padding, caches, pointers,
// or an HPX backend. The fixed setup below has no cut faces or point source.
struct Archive {
    std::ifstream *in = nullptr;
    std::ofstream *out = nullptr;
    boost::crc_32_type crc{};

    template<class T>
    void scalar(T &x) {
        if constexpr (std::is_arithmetic_v<T>) {
            if constexpr (!std::is_const_v<T>)
                if (in) in->read(reinterpret_cast<char *>(&x), sizeof(x));
            if (out) out->write(reinterpret_cast<char const *>(&x), sizeof(x));
            crc.process_bytes(&x, sizeof(x));
        } else {
            double value = x.value();
            scalar(value);
            if constexpr (!std::is_const_v<T>)
                if (in) x = make<T>(value);
        }
    }

    void operator()(auto &...values) { (scalar(values), ...); }

    void expect(auto expected) {
        auto value = expected;
        scalar(value);
        require(value == expected, "wrong hybrid checkpoint or schedule");
    }

    void leaf(auto &l) { (*this)(l.index[0], l.index[1], l.index[2], l.level); }

    void packet(auto &p) {
        (*this)(p.position[0], p.position[1], p.position[2], p.direction[0], p.direction[1],
            p.direction[2], p.energy, p.cell, p.remaining, p.randomState);
    }

    void fields(auto &state) {
        auto &d = state.diag;
        (*this)(d.escapedRadiation, d.escapedGas, d.injectedRadiation, d.externalWork,
            d.interfaceFallbackCells, d.cutCellRegularizations, d.interfaceUnderflowTerminations,
            d.interfaceAnalogTailEncounters, d.interfaceAnalogTailConversions,
            d.censusRecoilCorrections, d.mcToDiffusion, d.diffusionToMc, d.crossings,
            d.linearIterations, d.linearResidual, d.couplingIterations, d.radiationSubsteps,
            d.hydroLeafSteps, d.diffusionLeafSteps, d.migrations, d.diffusionGhostValues,
            d.diffusionGhostReads, d.radiationRetries, d.stiffRadiationSteps);
        auto &g = state.grid;
        for (size_t i = 0; i < g.size(); ++i) {
            auto &u = g.gas[i];
            (*this)(u.density, u.momentum[0], u.momentum[1], u.momentum[2], u.energy,
                u.thermalEnergy, g.radiation[i], g.radiationLab[i], g.kappaAbsorption[i],
                g.kappaScattering[i], g.diffusion[i]);
        }
    }
};

unsigned sites(int stage) { return stage == 2 ? 3 : 2; }

void header(Archive &io, int stage, Config const &c) {
    io.expect(uint32_t{0x48594201});
    io.expect(stage);
    io.expect(sites(stage));
    io.expect(stage * dt.value());
    io.expect(c.nx);
    io.expect(c.length.value());
    io.expect(c.lightSpeed.value());
    io.expect(c.linearTolerance);
    io.expect(c.couplingTolerance);
    io.expect(c.seed);
    io.expect(c.packetsPerCell);
    io.expect(c.amrLevels);
    io.expect(c.amrThreshold);
    io.expect(c.diffusionThreshold);
    io.expect(int(c.subcycle));
}

uint32_t encode(Archive &io, int stage, Config const &c, State const &s,
    std::vector<unsigned> const &placement) {
    header(io, stage, c);
    auto const ticks = s.ticks;
    auto const cells = s.grid.size(), count = s.solver.packets().size();
    io(ticks, cells, count);
    for (auto const &leaf : s.grid.mesh->leaves) io.leaf(leaf);
    // One byte per leaf, used only to audit movements after cold placement.
    for (unsigned char const owner : placement) io(owner);
    io.fields(s);
    for (auto const &packet : s.solver.packets()) io.packet(packet);
    return io.crc.checksum();
}

uint32_t digest(int stage, Config const &c, State const &s, std::vector<unsigned> const &placement) {
    Archive io;
    return encode(io, stage, c, s, placement);
}

std::string path(int stage) {
    return "mcfld_hybrid_" + std::to_string(stage) + ".bin";
}

void save(int stage, Config const &c, State const &s, Probe &probe) {
    auto const name = path(stage);
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(name + ".tmp", std::ios::binary | std::ios::trunc);
    Archive io{nullptr, &out};
    auto const crc = encode(io, stage, c, s, probe.ownership(s.grid));
    out.write(reinterpret_cast<char const *>(&crc), sizeof(crc));
    out.close();
    std::filesystem::rename(name + ".tmp", name);
    std::printf("MCFLD hybrid saved=%d bytes=%zu crc=%08x\n", stage,
        size_t(std::filesystem::file_size(name)), unsigned(crc));
}

State load(std::string const &name, int stage, Config const &c, Probe &probe) {
    std::ifstream in;
    in.exceptions(std::ios::failbit | std::ios::badbit);
    in.open(name, std::ios::binary);
    Archive io{&in};
    header(io, stage, c);
    uint64_t ticks = 0;
    size_t cells = 0, count = 0;
    io(ticks, cells, count);
    require(ticks == uint64_t(stage) && cells > 64 && cells <= c.maxCells &&
        count && count <= c.maxPackets, "hybrid clock or size");
    std::vector<Leaf> leaves(cells);
    for (auto &leaf : leaves) io.leaf(leaf);
    State s(c, LeafMesh::build(c.nx, true, std::move(leaves), c.maxCells));
    require(s.grid.size() == cells, "unbalanced hybrid checkpoint");
    std::vector<unsigned> old(cells);
    for (auto &owner : old) {
        unsigned char previous = 0;
        io(previous);
        require(previous < sites(stage), "invalid previous owner");
        owner = previous;
    }
    io.fields(s);
    std::vector<Packet> packets(count);
    for (auto &p : packets) io.packet(p);
    uint32_t crc = 0;
    in.read(reinterpret_cast<char *>(&crc), sizeof(crc));
    require(crc == io.crc.checksum(), "hybrid checksum mismatch");
    require(in.peek() == std::char_traits<char>::eof(), "trailing hybrid checkpoint data");
    validateState(s.grid, c);
    auto const &next = probe.ownership(s.grid);
    size_t moved = 0;
    unsigned active = 0;
    for (auto const &p : packets) {
        require(p.cell < cells && !s.grid.diffusion[p.cell] && p.energy > Energy{} &&
            isfinite(p.energy) && p.remaining == Time{}, "invalid accepted packet");
        moved += old[p.cell] != next[p.cell];
        active |= 1u << next[p.cell];
    }
    require(moved && active == (1u << probe.sites()) - 1, "missing live placement change");
    probe.prime(s, c, ticks, std::move(packets));
    require(digest(stage, c, s, old) == crc, "decoded state differs from writer");
    std::printf("MCFLD hybrid cold=%u->%u ticks=%zu cells=%zu live=%zu moved=%zu crc=%08x\n",
        sites(stage), probe.sites(), size_t(ticks), cells, count, moved, unsigned(crc));
    return s;
}

State restart(int stage, Config const &c, Probe &probe) {
    auto const name = path(stage);
    auto const damaged = name + ".bad";
    // Corrupt the last ray's random stream just before the CRC trailer.
    // Keep the accepted checkpoint intact for the retry.
    std::filesystem::copy_file(name, damaged, std::filesystem::copy_options::overwrite_existing);
    {
        std::fstream file;
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file.open(damaged, std::ios::binary | std::ios::in | std::ios::out);
        file.seekg(-5, std::ios::end);
        char const byte = char(file.get() ^ 1);
        file.seekp(-5, std::ios::end);
        file.put(byte);
        file.close();
    }
    bool rejected = false;
    try {
        load(damaged, stage, c, probe);
    } catch (std::runtime_error const &e) {
        if (std::string_view(e.what()) != "hybrid checksum mismatch") throw;
        rejected = true;
    }
    std::filesystem::remove(damaged);
    require(rejected, "corrupt hybrid packet survived checksum");
    std::printf("MCFLD hybrid checksum veto stage=%d\n", stage);
    return load(name, stage, c, probe);
}

void initialize(State &s) {
    adaptive_diffusion::fill(s.grid);
    // At depth two the corner (root depth nine) demotes, while
    // its periodic y and z neighbors still conduct on the fine side.
    for (size_t i = 0; i < s.grid.size(); ++i) {
        auto const [x, y, z] = s.grid.coordinates(i);
        if (!x && (y || z)) s.grid.kappaScattering[i] = make<MassOpacity>(17.);
    }
    s.solver.initialize(s.grid, &s.diag);
}

void exercise(Checks &checks, std::string const &mode) {
    int const stage = mode == "run_hybrid_seed" ? 1 : mode == "run_hybrid_middle" ? 2 : 3;
    require(d::sites() == sites(stage), "wrong hybrid locality count");
    if (d::rank()) return;

    auto c = adaptive_diffusion::settings(false);
    c.amrLevels = 2;
    c.maxCells = 4096;
    c.maxPackets = 65536;
    State ref(c);
    auto probe = std::make_shared<Probe>(checks, stage == 2 ? Partition::morton : Partition::level);
    c.distribution = probe;
    auto run = stage == 1 ? State(c) : restart(stage - 1, c, *probe);
    if (stage == 1) initialize(run);

    // The serial trajectory starts from the original fields on each launch.
    // No reference data are used to construct the restarted solver.
    initialize(ref);
    auto const initial = totalEnergy(ref.grid);
    auto compare = [&] {
        validateState(run.grid, c);
        adaptive_diffusion::compare(checks, ref.grid, run.grid, ref.solver, run.solver,
            ref.diag, run.diag, initial);
        checks.require(ref.ticks == run.ticks, "accepted RNG epoch");
    };
    for (int i = 1; i < stage; ++i) {
        ref.solver.step(ref.grid, dt, ref.diag);
        ref.ticks += ref.diag.radiationSubsteps;
        require(ref.solver.regrid(ref.grid, ref.diag), "missing serial remap at checkpoint");
    }
    compare();
    if (stage > 1) {
        auto const &placement = probe->ownership(run.grid);
        auto const before = digest(stage - 1, c, run, placement);
        adaptive_diffusion::failAfterMigration(checks, *probe, run.solver, run.grid, run.diag, dt);
        checks.require(before == digest(stage - 1, c, run, probe->ownership(run.grid)),
            "rejected replay changed checkpoint payload");
    }

    auto const previous = run.diag;
    probe->work = {};
    ref.solver.step(ref.grid, dt, ref.diag);
    run.solver.step(run.grid, dt, run.diag);
    ref.ticks += ref.diag.radiationSubsteps;
    run.ticks += run.diag.radiationSubsteps;
    compare();
    auto const &p = run.diag;
    auto const &w = probe->work;
    auto const migrations = p.migrations - previous.migrations;
    auto const reads = p.diffusionGhostReads - previous.diffusionGhostReads;
    auto const values = p.diffusionGhostValues - previous.diffusionGhostValues;
    checks.require(migrations && migrations <= w.migrations && reads && reads <= w.reads &&
        values >= reads && values <= w.values && w.participants == (1u << probe->sites()) - 1 &&
        p.mcToDiffusion > previous.mcToDiffusion && p.diffusionToMc > previous.diffusionToMc &&
        p.linearResidual <= 2. * c.linearTolerance && !p.radiationRetries &&
        (stage == 1 || (w.mixed && w.periodic)), "accepted hybrid migration and PCG work");
    double const drift = (totalEnergy(run.grid) + p.externalWork - initial) / initial;
    std::printf("MCFLD hybrid stage=%d cells=%zu live=%zu mixed=%zu periodic=%zu owners=%u "
        "migrations=%zu reads=%zu ghost_bytes=%zu residual=%.4g drift=%.4g\n",
        stage, run.grid.size(), run.solver.packets().size(), w.mixed, w.periodic, w.participants,
        migrations, reads, values * sizeof(double), p.linearResidual, drift);
    if (stage == 3) return;

    // Compare survivors against the still-unrefined independent trajectory.
    auto const &prior = ref.solver.packets();
    require(run.solver.regrid(run.grid, run.diag), "missing live hybrid remap");
    auto const &now = run.solver.packets();
    require(!prior.empty() && now.size() > prior.size(), "expected survivors and new rays");
    size_t changed = 0;
    for (size_t i = 0; i < prior.size(); ++i) {
        auto const &a = prior[i], &b = now[i];
        changed += a.cell != b.cell;
        checks.require(a.position == b.position && a.direction == b.direction &&
            a.randomState == b.randomState && a.remaining == b.remaining &&
            abs(a.energy - b.energy) <= 1.e-11 * a.energy, "live remap resampled a survivor");
    }
    require(changed && run.grid.mesh->deepestLevel() == stage, "missing live refinement");
    std::printf("MCFLD hybrid remap depth=%d cells=%zu survivors=%zu new=%zu changed=%zu\n",
        stage, run.grid.size(), prior.size(), now.size() - prior.size(), changed);
    require(ref.solver.regrid(ref.grid, ref.diag), "missing serial live refinement");
    compare();
    if (!checks.errors) save(stage, c, run, *probe);
}

} // namespace hybrid_restart
