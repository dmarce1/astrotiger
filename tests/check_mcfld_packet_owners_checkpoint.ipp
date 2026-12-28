// Tests in this file run in distinct CTest processes. The writer supplies
// the migrated, accepted census. Readers start cold, with no input fields.
std::string const checkpointPath = "mcfld_owner_accepted.bin";

void checkpointConsole(auto const &operation) {
    std::exception_ptr failure;
    if (!d::rank()) {
        try {
            operation();
        } catch (...) {
            failure = std::current_exception();
        }
    }
    if (d::maximum({double(bool(failure)), 0., 0., 0.})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("MCFLD fixture I/O failed on console");
    }
}

void traffic(Checks &checks, char const *mode, CheckpointTraffic const &s,
    std::size_t expectedBlocks = 7) {
    if (d::rank()) return;
    checks.require(s.peak == PacketCheckpoint::rows && s.blocks == expectedBlocks,
        "bounded checkpoint staging");
    if (d::sites() > 1)
        checks.require(s.fieldBytes && s.fieldBuffers > 1 && s.packetBytes && s.packetBuffers > 1,
            "nonempty remote checkpoint blocks");
    else
        checks.require(!s.packetBytes && !s.fieldBytes && !s.metadataBytes, "local checkpoint traffic");
    std::printf("MCFLD checkpoint %s sites=%zu field=%zu/%zu census=%zu/%zu "
        "metadata=%zu/%zu peak=%zu blocks=%zu\n", mode, d::sites(),
        s.fieldBytes, s.fieldBuffers, s.packetBytes, s.packetBuffers,
        s.metadataBytes, s.metadataBuffers, s.peak, s.blocks);
}

// The console owns no leaves on save. A real escape leaves no live
// histories. On restart the globally accumulated loss must occur once.
void escapedCensus(Checks &checks) {
    Config c;
    c.nx = c.ny = c.nz = 1;
    c.amrLevels = 1;
    c.length = make<Length>(1.);
    c.lightSpeed = make<Velocity>(1.);
    c.mode = RadiationMode::imc;
    c.boundary = Boundary::outflow;
    auto const mesh = LeafMesh::build(1, false, uniformlyRooted(1), c.maxCells);
    std::vector<unsigned> const owners{1};
    PacketPatch::Transfer data(std::make_unique<PacketPatch>(c, *mesh, owners));
    Rays input;
    if (d::rank())
        input.push_back({{.75, .5, .5}, {1., 0., 0.}, 8., 1., 17, 0, UINT32_MAX, 0});
    auto const dt = make<Time>(1.);
    data.state = data.patch->stream(data.material, input, dt);
    auto const path = checkpointPath + ".outflow";
    auto const sent = PacketCheckpoint::save(path, {1, dt, dt, dt}, *mesh, owners, data);
    auto empty = PacketCheckpoint::load(path, c, [](Leaf const &) { return 0u; });
    empty.advance();
    checks.require(!sent.packetBuffers && empty.data.state.census.empty() &&
        empty.data.state.tally.escaped == make<Energy>(d::rank() ? 0. : 8.) &&
        empty.clock.steps == 2, "empty outflow census and escape total");
    checkpointConsole([&] { std::filesystem::remove(path); });
}

void saveAccepted(Checks &checks, LeafMesh const &mesh, std::vector<unsigned> const &owners,
    PacketPatch::Transfer &data) {
    checks.require(d::sites() == 2 && data.raysSent && data.fieldsSent,
        "two-site writer after real migration");
    PacketClock const clock{1, make<Time>(.125), make<Time>(.125), make<Time>(1.375)};
    auto save = [&] { return PacketCheckpoint::save(checkpointPath, clock, mesh, owners, data); };
    traffic(checks, "write", save());
    auto mismatched = clock;
    if (d::rank()) mismatched.time = mismatched.last = make<Time>(.25);
    checks.rejects([&] {
        PacketCheckpoint::save(checkpointPath, mismatched, mesh, owners, data);
    }, "asymmetric accepted epoch on save");
    // The last ID of the first prefix equals the first of the next.
    // Local ordering remains strict on both sites.
    auto &rays = data.state.census;
    std::vector<std::uint32_t> ids;
    for (std::size_t i = 0; i < rays.size(); ++i) {
        ids.push_back(rays[i].index);
        rays[i].index = std::uint32_t(2 * i + d::rank());
    }
    if (!d::rank()) rays.at(PacketCheckpoint::rows / 2).index = PacketCheckpoint::rows - 1;
    checks.rejects(save, "duplicate ID at prefix boundary");
    for (std::size_t i = 0; i < rays.size(); ++i) rays[i].index = ids[i];
    // The final ID collides across otherwise locally sorted histories,
    // after earlier blocks reached the temporary file.
    auto &last = data.state.census.back();
    auto const saved = last;
    last.index = UINT32_MAX;
    checks.rejects(save, "duplicate ID across owners");
    last = saved;
    if (d::rank()) last.remaining = .125;
    checks.rejects(save, "unfinished write");
    last = saved;
    checkpointConsole([&] {
        checks.require(!std::filesystem::exists(checkpointPath + ".tmp"),
            "rejected write removes only the partial file");
    });
    escapedCensus(checks);
}

// Copy in fixed chunks. The valid-checksum variant makes just the last
// packet's energy negative to exercise validation at its destination.
void damagedCopy(std::string const &path, bool physical) {
    std::ifstream in(checkpointPath, std::ios::binary);
    std::ofstream out(path, std::ios::binary);
    in.exceptions(std::ios::badbit | std::ios::failbit);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    auto const size = std::filesystem::file_size(checkpointPath);
    auto const end = size - sizeof(std::uint32_t);
    auto const offset = end - 7 * sizeof(double);
    boost::crc_32_type checksum;
    std::uint64_t magic;
    in.read(reinterpret_cast<char *>(&magic), sizeof(magic));
    out.write(reinterpret_cast<char const *>(&magic), sizeof(magic));
    for (std::size_t pos = sizeof(magic); pos < end; pos += sizeof(double)) {
        double word;
        in.read(reinterpret_cast<char *>(&word), sizeof(word));
        if (physical && pos == offset) word = -1.;
        checksum.process_bytes(&word, sizeof(word));
        out.write(reinterpret_cast<char const *>(&word), sizeof(word));
    }
    std::uint32_t const crc = checksum.checksum() ^ unsigned(!physical);
    out.write(reinterpret_cast<char const *>(&crc), sizeof(crc));
    out.close();
}

bool sameBytes(std::string const &a, std::string const &b) {
    std::ifstream left(a, std::ios::binary), right(b, std::ios::binary);
    if (!left || !right || std::filesystem::file_size(a) != std::filesystem::file_size(b))
        return false;
    std::array<char, 512> x{}, y{};
    while (left && right) {
        left.read(x.data(), x.size());
        right.read(y.data(), y.size());
        if (left.gcount() != right.gcount() ||
            !std::equal(x.begin(), x.begin() + left.gcount(), y.begin())) return false;
    }
    return left.eof() && right.eof();
}

unsigned place(Leaf const &leaf) {
    return d::sites() > 1 && !(leaf.index[0] & 1);
}

PacketRestart restoreAccepted(Checks &checks, Config const &c, bool pair) {
    checks.require(d::sites() == (pair ? 2 : 1), "actual restart locality count");
    auto current = PacketCheckpoint::load(checkpointPath, c, place);
    traffic(checks, "restore", current.traffic);
    auto const accepted = current.data.state;
    auto const medium = current.data.material;
    auto const clock = current.clock;
    auto const layout = current.mesh;
    auto const directory = current.owners;
    auto const path = checkpointPath + (pair ? ".two" : ".one");
    for (bool physical : {false, true}) {
        checkpointConsole([&] { damagedCopy(path, physical); });
        checks.rejects([&] { current = PacketCheckpoint::load(path, c, place); },
            physical ? "invalid final packet with valid checksum" : "late checksum failure");
    }
    auto mismatch = c;
    if (d::rank() + 1 == d::sites()) ++mismatch.seed;
    checks.rejects([&] { current = PacketCheckpoint::load(checkpointPath, mismatch, place); },
        "mismatched restart controls on one site");
    if (pair) {
        checks.rejects([&] {
            current = PacketCheckpoint::load(checkpointPath, c,
                [](Leaf const &) -> unsigned { return d::rank(); });
        }, "inconsistent restart partition");
    }
    checks.require(sameState(accepted, current.data.state) && current.clock == clock &&
        current.mesh == layout && current.owners == directory &&
        std::ranges::equal(medium, current.data.material, sameMedium), "restart rollback");
    current = PacketCheckpoint::load(checkpointPath, c, place);
    checks.require(sameState(accepted, current.data.state) &&
        std::ranges::equal(medium, current.data.material, sameMedium) &&
        current.clock == clock && current.mesh->leaves == layout->leaves &&
        current.owners == directory, "identical successful retry");
    PacketCheckpoint::save(path, current.clock, *current.mesh, current.owners, current.data);
    checkpointConsole([&] {
        checks.require(sameBytes(path, checkpointPath), "bitwise checkpoint round trip");
        std::filesystem::remove(path);
    });
    return current;
}

void restoredStep(Checks &checks, Config const &c, PacketRestart &current, Serial const &reference,
    State const &uninterrupted) {
    checks.require(current.clock == PacketClock{1, make<Time>(.125), make<Time>(.125),
        make<Time>(1.375)}, "accepted checkpoint clock");
    auto const saved = current.clock;
    auto const unchanged = current.data.state;
    auto veto = [&](PacketClock changed) {
        current.clock = changed;
        checks.rejects([&] { current.advance(); }, "clock veto");
        checks.require(current.clock == changed && sameState(current.data.state, unchanged),
            "clock veto rollback");
        current.clock = saved;
    };
    if (d::sites() == 2) {
        auto mismatch = saved;
        if (d::rank()) mismatch.time = mismatch.last = make<Time>(.25);
        veto(mismatch);
        mismatch = {2 + d::rank(), make<Time>(.5), saved.last, saved.next};
        veto(mismatch);
    }
    veto({UINT64_MAX - 1, make<Time>(100.), saved.last, saved.next});
    veto({2, make<Time>(1.e308), saved.last, make<Time>(4.e307)});
    if (!d::rank()) current.data.state.tally.crossings = UINT64_MAX;
    auto const path = checkpointPath + (d::sites() == 2 ? ".overflow2" : ".overflow1");
    PacketCheckpoint::save(path, saved, *current.mesh, current.owners, current.data);
    current = PacketCheckpoint::load(path, c, place);
    checkpointConsole([&] { std::filesystem::remove(path); });
    checks.require(current.data.state.tally.crossings == (d::rank() ? 0 : UINT64_MAX),
        "restored exact wide crossing counter");
    auto const overflow = current.data.state;
    checks.rejects([&] { current.advance(); }, "late crossing overflow");
    checks.require(current.clock == saved && sameState(current.data.state, overflow),
        "late crossing rollback");
    current.data.state.tally.crossings = unchanged.tally.crossings;
    auto const expected = current.data.patch->resume(current.data.material,
        current.data.state, current.clock.next);
    current.advance();
    auto const &s = current.data.state;
    checks.require(sameState(s, expected) && current.clock == PacketClock{
        2, make<Time>(1.5), make<Time>(1.375), make<Time>(1.375)}, "restarted next interval");
    reference.compare(checks, *current.data.patch, current.data.material, s, current.owners);
    if (d::sites() == 2)
        checks.require(s.sent && s.resumed && uninterrupted.resumed,
            "post-restart remote flight and continued histories");
    auto const group = [](State const &state) {
        Budget b;
        b.sum(state);
        std::vector<std::vector<double>> parts(d::sites());
        parts[0] = {double(b.packets), double(b.crossings), b.energy,
            b.momentum[0], b.momentum[1], b.momentum[2], double(state.sent), double(state.resumed)};
        std::array<double, 8> total{};
        for (auto const &part : d::exchange(std::move(parts)))
            for (std::size_t i = 0; i < part.size(); ++i) total[i] += part[i];
        return total;
    };
    auto const a = group(s);
    auto const b = group(uninterrupted);
    if (!d::rank()) {
        checks.require(a[0] == 72 && a[0] == b[0] && a[1] == b[1], "restart counts");
        for (int i = 2; i < 6; ++i)
            checks.require(std::abs(a[i] - b[i]) < 3.e-12, "uninterrupted cumulative ledger");
        std::printf("MCFLD restart sites=%zu packets=%.0f crossings=%.0f energy=%.17g "
            "sent=%.0f resumed=%.0f steps=%llu time=%.17g\n", d::sites(), a[0], a[1], a[2],
            a[6], a[7], static_cast<unsigned long long>(current.clock.steps), current.clock.time.value());
    }
}
