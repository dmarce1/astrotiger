// Private, same-host checkpoints for the fixed Q3 fixture. As in AMReX's
// restart tutorial, mesh identity survives repartition. Each region writes
// its own stream in global patch order. No ghosts, stage scratch or ranks.
// https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html
using Word = std::uint64_t;
using Path = std::filesystem::path;
using Header = std::array<Word, 18>;
enum class Fault { none, checksum, length, identity, invalid };
constexpr double checkpointTime = 3. / 64;

struct Clock {
    size_t accepted = 0;
    bool rollback = false;
};
Header metadata(Mesh const& m, bool hllc, int side, Clock clock, double time) {
    auto const& b = m.bounds.lower;
    return {0x4f43545133303031ULL, 1, n, Gas::kFields, 2, Word(side), Word(side ? 4 : 0),
        Word(side ? elements : 4), m.sod, hllc, std::bit_cast<Word>(Gas::kGamma), clock.accepted,
        std::bit_cast<Word>(time), std::bit_cast<Word>(b.rho), std::bit_cast<Word>(b.p),
        std::bit_cast<Word>(b.tau), clock.rollback,
        std::bit_cast<Word>(schedule.at(clock.accepted))};
}

// One pass over each stream. Fold the header, ordered fields and boundary
// integrals into the same accidental-damage check as the CT fixture.
template <bool reading>
Fault region(Mesh const& m, State& state, bool hllc, int side, Path const& file, Clock& clock) {
    auto const expected = metadata(m, hllc, side, {2, true}, checkpointTime);
    auto h = metadata(m, hllc, side, clock, state.time);
    auto const length = (h.size() + ((h[7] - h[6]) * nodes + 1) * Gas::kFields + 1) * sizeof(Word);
    try {
        std::fstream io;
        io.exceptions(std::ios::badbit | std::ios::failbit);
        if constexpr (reading) {
            if (std::filesystem::file_size(file) != length)
                return Fault::length;
            io.open(file, std::ios::binary | std::ios::in);
        } else
            io.open(file, std::ios::binary | std::ios::out | std::ios::trunc);
        auto const block = [&](auto& data) {
            auto* bytes = reinterpret_cast<char*>(data.data());
            if constexpr (reading)
                io.read(bytes, sizeof(data));
            else
                io.write(bytes, sizeof(data));
        };
        Word hash = 0;
        auto const record = [&](auto& data) {
            block(data);
            for (auto word : data)
                hash = (hash ^ word) * 1099511628211ULL;
        };
        record(h);
        if (h != expected)
            return Fault::identity;
        if constexpr (reading) {
            clock = {size_t(h[11]), bool(h[16])};
            state.time = std::bit_cast<double>(h[12]);
        }
        auto const gas = [&](Gas& u) {
            if constexpr (reading) {
                Gas::BaseType fields;
                block(fields);
                u = Gas(fields);
            } else
                block(static_cast<Gas::BaseType&>(u));
            for (double v : u)
                hash = (hash ^ std::bit_cast<Word>(v)) * 1099511628211ULL;
        };
        for (size_t p = h[6]; p < h[7]; ++p)
            for (auto& u : state.u[p - m.begin])
                gas(u);
        gas(state.outflow[side]);
        std::array<Word, 1> trailer{hash};
        block(trailer);
        io.close();
        if (std::filesystem::file_size(file) != length)
            return Fault::length;
        return trailer[0] == hash ? Fault::none : Fault::checksum;
    } catch (std::exception const& e) {
        std::fprintf(stderr, "Q3 checkpoint %s: %s\n", file.c_str(), e.what());
        return Fault::invalid;
    }
}

bool writeCheckpoint(Mesh& mesh, Report& r, bool hllc, std::string const& stem) {
    bool ok = true;
    Clock clock{r.accepted, r.rollback};
    for (int side : {0, 1})
        if (mesh.owns(side ? 4 : 0))
            ok &= region<false>(mesh, mesh.saved, hllc, side, stem + std::to_string(side), clock) ==
                Fault::none;
    return dist::maximum({ok ? 0. : 1., 0., 0., 0.})[0] == 0;
}

// Do not publish either region until both owners agree. The damaged or mismatched
// copies each fail on just one side, including with reversed ownership.
std::array<double, 4> restore(
    Mesh& mesh, Report& r, bool hllc, std::string const& stem, std::string const& extension) {
    State pending;
    pending.u.resize(mesh.saved.u.size());
    Clock clock;
    std::array<double, 4> status{};
    for (int side : {0, 1})
        if (mesh.owns(side ? 4 : 0)) {
            auto const fault = region<true>(
                mesh, pending, hllc, side, stem + std::to_string(side) + extension, clock);
            status[side] = static_cast<int>(fault);
        }
    Report audit;
    if (!status[0] && !status[1] && !admissible(pending, mesh.bounds, audit))
        status[2] = 1.;
    auto const vote = dist::maximum(status);
    if (vote == std::array<double, 4>{}) {
        mesh.saved = std::move(pending);
        r.accepted = clock.accepted;
        r.rollback = clock.rollback;
    }
    return vote;
}

template <RiemannSolver solver>
Report checkpoint(int id, std::string const& path, bool reading) {
    bool const shock = id & 1;
    bool constexpr hllc = solver == RiemannSolver::hllc;
    // Bits 0 and 1 select the profile and subcell solver. Bit 2
    // reverses ownership on the distributed end of each restart.
    int const coarse = dist::sites() == 1 ? -1 : id / 4;
    auto const stem = path + "/" + std::to_string(reading && coarse >= 0 ? id % 4 : id) + ".";
    Mesh mesh(shock, coarse), oracle(shock, -1);
    Report r;
    r.site = dist::rank();
    if (!reading) {
        r.valid = prefix<solver>(mesh, oracle, r) && writeCheckpoint(mesh, r, hllc, stem);
    } else {
        auto const unchanged = [&] {
            return compare(mesh.saved, oracle.saved, mesh.begin) && !r.accepted && !r.rollback &&
                (!mesh.part || !(mesh.part->packets || mesh.part->bytes));
        };
        auto const flipped = restore(mesh, r, hllc, stem, ".flip");
        bool ok = flipped == std::array<double, 4>{0, double(Fault::checksum), 0, 0} && unchanged();
        auto const truncated = restore(mesh, r, hllc, stem, ".short");
        ok &= truncated == std::array<double, 4>{double(Fault::length), 0, 0, 0} && unchanged();
        auto const foreign = restore(mesh, r, hllc, stem, ".other");
        ok &= foreign == std::array<double, 4>{0, double(Fault::identity), 0, 0} && unchanged();
        auto const good = restore(mesh, r, hllc, stem, "");
        ok &= good == std::array<double, 4>{} && mesh.saved.time == checkpointTime &&
            r.accepted == 2 && r.rollback;
        if (dist::maximum({ok ? 0. : 1., 0., 0., 0.})[0]) {
            r.valid = false;
            return r;
        }
        // Both independent references start from the initial data only
        // after the clean restore. Neither reference reads the checkpoint.
        Mesh live(shock, coarse);
        Report history;
        if (!prefix<solver>(live, oracle, history)) {
            r.valid = false;
            return r;
        }
        r.valid = r.rollback == history.rollback && compare(mesh.saved, live.saved, 0) &&
            compare(mesh.saved, oracle.saved, mesh.begin);
        r.valid = suffix<solver>(mesh, oracle, r, &live) && r.valid;
    }
    mesh.finish(r);
    return r;
}

Report restart(int id, std::string path, bool reading) {
    return id & 2 ? checkpoint<RiemannSolver::hllc>(id, path, reading) :
                    checkpoint<RiemannSolver::llf>(id, path, reading);
}

bool audit(int id, bool reading, Report const& a, Report const& b) {
    auto const sites = dist::sites();
    size_t const stages = reading ? 30 : 20, attempts = reading ? 30 : 26;
    auto const check = [&](Report const& r, int rank) {
        bool const coarse = rank == id / 4;
        size_t const donors = sites == 1 ? 0 : coarse ? 4 : 16;
        size_t const count = sites == 1 ? elements : coarse ? 4 : 32;
        return r.valid && r.bitwise && r.rollback && r.accepted == (reading ? 5 : 2) &&
            r.site == size_t(rank) && r.subfaces == 16 * stages &&
            r.compared == stages * count * nodes * Gas::kFields && r.failures == 0 &&
            r.shortfall == 0 && r.cell < 1.e-13 && r.correction < 1.e-13 && r.mortar < 1.e-13 &&
            r.moment < 1.e-13 &&
            r.bytes == donors * attempts * (faceNodes * (Gas::kFields + 1) + 3) * sizeof(double) &&
            r.packets == (sites == 1 ? 0 : 2 * attempts);
    };
    double const balance = error(Gas(a.balance) + Gas(b.balance), Gas{});
    double const rho = std::min(a.rho, b.rho), p = std::min(a.pressure, b.pressure);
    double const densityError = a.l1rho + b.l1rho, pressureError = a.l1p + b.l1p;
    bool const ok = check(a, 0) && (sites == 1 || check(b, 1)) && balance < 1.e-13 &&
        (!(id & 1) ||
            (rho >= .125 && p >= .1 &&
                std::min(a.tau, b.tau) >= Gas::entropyTracer(.1 * Gas::kInverseGammaMinusOne))) &&
        (!reading ||
            (id & 1 ? densityError < .025 && pressureError < .035 :
                      densityError < (id & 2 ? 1.e-12 : 1.e-5) && pressureError < 1.e-12));
    std::printf("cold id=%d sites=%zu mode=%s steps=%zu rejected_files=%d "
                "stages=%zu values=%zu halo=%zu packets=%zu min_rho=%.17g min_p=%.17g "
                "balance=%.5g L1_rho=%.10g L1_p=%.10g bitwise=%d valid=%d\n",
        id, sites, reading ? "recover" : "save", a.accepted, reading && ok ? 3 : 0, stages,
        a.compared + b.compared, a.bytes + b.bytes, a.packets + b.packets, rho, p, balance,
        densityError, pressureError, int(a.bitwise && b.bitwise), int(ok));
    return ok;
}
