// Three HPX localities, no shared field or census input. The full serial
// result is generated locally only for validation.
namespace three {

unsigned diagonal(Leaf const &leaf) {
    return unsigned(leaf.index[0] + leaf.index[1] + leaf.index[2]) % 3;
}

unsigned slab(Leaf const &leaf) {
    return unsigned(leaf.index[0] >> leaf.level);
}

void seams(Checks &checks, Config const &c, std::shared_ptr<LeafMesh const> const &mesh) {
    // Interlace the three sorted subsequences. Each 32-row seam has a
    // different pair of contributing owners. The final ID uses all bits.
    auto start = [&](std::uint32_t duplicate) {
        return PacketRestart::start(c, mesh, make<Time>(.125), slab, [&](auto, auto, Rays &rays) {
            auto const rank = std::uint32_t(d::rank());
            for (std::uint32_t i = rank; i < 99; i += 3) {
                auto const id = i == duplicate ? i - 1 : i == 98 ? UINT32_MAX : i;
                rays.push_back({{rank + .25, .5, .5}, {1., 0., 0.}, 1., 0.,
                    0xff00112233445566ULL + i, rank, id, 0});
            }
        });
    };
    std::string const file = "mcfld_three_seams.bin";
    auto good = start(UINT32_MAX);
    good.advance();
    auto const written = good.save(file);
    if (!d::rank()) {
        checks.require(written.peak == 32 && written.blocks == 6 &&
            written.packetBytes == 66 * 96 && written.packetBuffers == 8,
            "three-owner sorted checkpoint blocks");
    }
    auto duplicateVeto = [&](auto const &operation) {
        bool veto = false;
        try {
            operation();
        } catch (std::exception const &e) {
            veto = std::string_view(e.what()) == "MCFLD checkpoint: duplicate packet ID";
        }
        checks.require(veto, "global duplicate at sorted ID seam");
    };
    for (unsigned id : {32u, 64u, 96u}) {
        duplicateVeto([&] { start(id); });
        auto &ray = good.data.state.census.at(id / 3);
        auto const saved = ray.index;
        if (d::rank() == id % 3) --ray.index;
        duplicateVeto([&] { good.save(file); });
        ray.index = saved;
    }
    // An idle console must still route all 99 records to the new owners.
    auto restored = PacketCheckpoint::load(file, c,
        [](Leaf const &leaf) { return 1u + slab(leaf) % 2; });
    auto const &rays = restored.data.state.census;
    checks.require(rays.size() == (d::rank() == 1 ? 66 : d::rank() ? 33 : 0),
        "changed placement after failed publications");
    if (!d::rank())
        checks.require(restored.data.material.empty() && restored.traffic.packetBytes == 99 * 96,
            "idle console receives no census");
    restored.save(file + ".retry");
    checkpointConsole([&] {
        checks.require(sameBytes(file, file + ".retry"), "canonical checkpoint after seam vetoes");
        std::filesystem::remove(file + ".retry");
        std::filesystem::remove(file);
        std::printf("MCFLD seam ids=99 veto=32,64,96 max=%u peak=%zu blocks=%zu bytes=%zu/%zu\n",
            UINT32_MAX, written.peak, written.blocks, written.packetBytes, written.packetBuffers);
    });
}

void routes(Checks &checks) {
    Config c;
    c.nx = c.ny = c.nz = 3;
    c.length = make<Length>(3.);
    c.lightSpeed = make<Velocity>(1.);
    c.mode = RadiationMode::imc;
    c.boundary = Boundary::periodic;
    c.amrLevels = 1;
    auto leaves = uniformlyRooted(3);
    leaves.pop_back();
    for (int i = 0; i < 8; ++i)
        leaves.push_back({{4 + (i & 1), 4 + ((i >> 1) & 1), 4 + (i >> 2)}, 1});
    auto mesh = LeafMesh::build(3, true, std::move(leaves), c.maxCells);
    seams(checks, c, mesh);

    // Each owner emits along +x and -x. Every ray must visit the other
    // two owners in order before its time runs out, including periodic wraps.
    auto const dt = make<Time>(2.25);
    constexpr auto limit = PacketPatch::batchLimit;
    constexpr auto perPeer = limit + 1, n = 2 * perPeer;
    std::vector<unsigned> owners, moved;
    for (auto const &leaf : mesh->leaves) {
        owners.push_back(slab(leaf));
        moved.push_back((slab(leaf) + 1 + (leaf.index[1] & 1)) % 3);
    }
    PacketPatch patch(c, *mesh, owners);
    std::vector<Medium> medium(patch.leaves().size());
    Rays local;
    Serial ref(c, mesh);
    for (std::uint32_t i = 0; i < 3 * n; ++i) {
        std::uint32_t const cell = i / 2 % 3;
        flight::Ray ray{{cell + .5, .5, .5}, {i % 2 ? -1. : 1., 0., 0.},
            .5, dt.value(), 0xa001100110011001ULL + i, cell, i, 0};
        if (cell == d::rank()) local.push_back(ray);
        ref.state.census.push_back(ray);
    }
    // IDs 0 and 5 start on owners 0 and 2 and meet on owner 1. Both
    // full batches and both tails must be drained before collective retry.
    if (d::rank() == 2) local.at(1).index = 0;
    bool veto = false;
    try {
        patch.stream(medium, local, dt);
    } catch (std::exception const &e) {
        veto = std::string_view(e.what()) == (d::rank() == 1 ? "Duplicate MCFLD packet ID" :
            "MCFLD flight rejected by another owner");
    }
    checks.require(veto, "inbox collision veto on all owners");
    if (d::rank() == 2) local.at(1).index = 5;
    auto const result = patch.stream(medium, local, dt);
    ref.step(c, dt);
    ref.compare(checks, patch, medium, result, owners);
    checks.require(result.handoffRounds == 2 && result.peakPeers == 2 && result.sent == 2 * n &&
        result.received == result.sent && result.resumed == result.sent && !result.terminal &&
        result.tally.crossings == result.sent && result.largestBatch == limit &&
        result.batches == 8 && result.census.size() == n, "full and partial direct routes");
    for (auto const &ray : result.census) {
        auto const source = ray.index / 2 % 3;
        checks.require(ray.cell == (source + (ray.index % 2 ? 1 : 2)) % 3 &&
            ray.cell == d::rank() && ray.energy == .5 && ray.remaining == 0.,
            "two ownership changes per live packet");
    }
    std::reverse(local.begin(), local.end());
    checks.require(sameState(result, patch.stream(medium, local, dt)), "reversed multi-hop replay");
    auto const transfer = patch.regrid(*mesh, moved, medium, result);
    ref.compare(checks, *transfer.patch, transfer.material, transfer.state, moved);
    checks.require(transfer.peers == 2 && transfer.largestBatch == limit &&
        transfer.fieldsSent == medium.size() && transfer.fieldsReceived == transfer.material.size() &&
        transfer.raysSent == n && transfer.raysReceived == n && transfer.batches == 4 &&
        transfer.bytes == medium.size() * 96 + n * 84, "mixed field and packet batches");
    std::printf("MCFLD routes site=%zu peers=%zu rounds=%zu live=%zu flight=%zu/%zu "
        "migration=%zu/%zu fields=%zu rays=%zu max=%zu\n", d::rank(), result.peakPeers,
        result.handoffRounds, result.resumed, result.sent * 84, result.batches,
        transfer.bytes, transfer.batches, transfer.fieldsSent, transfer.raysSent, transfer.largestBatch);
}

} // namespace three
