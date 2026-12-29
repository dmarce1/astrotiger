// A fresh two-locality HPX job resumes the production v4 file. Only the
// test reads this separate stream of observations from the serial solver.
namespace wave {

using Grid = amr::MHD<3, 3>;
using Cut = std::vector<size_t>;
using Traffic = d::MagneticTraffic;
using Audit = Grid::CTChecks;
constexpr double dt = 0x1p-17;
constexpr auto sub = amr::TimeStepping::subcycle;

struct Record {
    bool writing;
    std::fstream file;

    Record(std::string const &name, bool write) : writing(write) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(name, std::ios::binary | (write ? std::ios::out | std::ios::trunc : std::ios::in));
    }

    void values(double const *data, size_t count, char const *reason) {
        if (writing) {
            file.write(reinterpret_cast<char const *>(data), count * sizeof(double));
            return;
        }
        std::array<double, 144> buffer;
        while (count) {
            size_t const n = std::min(count, buffer.size());
            file.read(reinterpret_cast<char *>(buffer.data()), n * sizeof(double));
            require(!std::memcmp(data, buffer.data(), n * sizeof(double)), reason);
            count -= n;
            data += n;
        }
    }

    void state(Grid const &grid, Grid::Layout const &layout, double time) {
        require(grid.size() == layout.size() && grid.background() == mhd::alfvenBackground<3>,
            "wave geometry");
        values(&time, 1, "wave time");
        for (size_t p = 0; p < grid.size(); ++p) {
            auto const &[level, box] = layout[p];
            require(grid.region(p).level == level && grid.region(p).box == box,
                "wave patch order");
            for (auto const &field : grid.state(p))
                for (auto const &mode : field) {
                    require(mode.size() == size_t(box.volume()), "wave field size");
                    values(std::begin(mode), mode.size(), "wave mode");
                }
            require(grid.potential(p).size() == size_t(box.volume()), "wave potential size");
            for (auto const &cell : grid.potential(p))
                values(cell.data(), cell.size(), "wave potential");
        }
    }

    void finish() {
        if (!writing)
            require(file.peek() == std::char_traits<char>::eof(), "unused wave observations");
        file.close();
    }
};

Grid::Layout nested() {
    auto layout = hierarchy<3>(true);
    auto const box = layout.back().box;
    auto const [left, right] = box.split(0, box.lowerBound(0) + box.span(0) / 2);
    layout.back().box = left;
    layout.push_back({2, right});
    return layout;
}

Cut cut(Grid::Layout const &layout, bool reverse) {
    Cut owners(layout.size());
    for (size_t p = 0; p < owners.size(); ++p)
        owners[p] = (p % 2) ^ reverse;
    return owners;
}

void verifyBounds(Grid const &grid, std::array<double, 8> const &before) {
    auto const totals = grid.totals();
    double drift = 0;
    for (size_t i = 0; i < totals.size(); ++i) {
        double const error = std::abs(totals[i] - before[i]);
        require(error < 2.e-12, "wave conservation");
        drift = std::max(drift, error);
    }
    double const div = grid.maxMagneticDivergence(), jump = grid.maxNormalJump();
    require(div < 2.e-12 && jump < 2.e-12, "wave CT");
    std::printf("Wave bounds drift=%.9g div=%.9g jump=%.9g\n", drift, div, jump);
}

enum class Fault { none, truncate, veto };

// The owner still computes every reply. Truncation is a protocol error
// after delivery. Poisoning one request instead invokes the owner's veto.
struct Probe {
    Fault fault;
    bool fired = false;
    size_t bytes = 0, buffers = 0, lines = 0;
    Traffic failed{};

    auto exchange(Audit const &audit, std::vector<d::ElectricJob> jobs, Traffic &traffic) {
        require(jobs.size() == 2 && jobs[0].data.empty(), "wave peer");
        auto &job = jobs[1];
        size_t const n = job.split.size();
        require(bool(n) == !job.data.empty(), "wave lines");
        bool const inject = fault != Fault::none && !fired && n && audit.intermediate.count;
        if (inject && fault == Fault::veto)
            job.data.front() = std::numeric_limits<double>::quiet_NaN();
        if (n) {
            bytes += sizeof(int) + n + job.data.size() * sizeof(double);
            buffers += 2;
            lines += n;
        }
        auto replies = d::electricBatches(std::move(jobs), traffic);
        auto &reply = replies.at(1);
        require(reply.size() == (inject && fault == Fault::veto ? 0 : 3 * n),
            "wave owner response");
        bytes += reply.size() * sizeof(double);
        if (inject) {
            fired = true;
            failed = traffic;
            if (fault == Fault::truncate)
                reply.pop_back();
        }
        return replies;
    }

    void verify(Traffic const &t) const {
        require((fault != Fault::none) == fired, "missing late wave fault");
        require(bytes == t.edgeBytes && buffers == t.edgeBuffers && lines == t.boundaryEdges &&
            lines && t.crossMixedEdges && t.cells && t.faces && t.donors, "wave transfer audit");
    }
};

// Subtract the complete failed prefix from the physical-retry counters.
// Each owner must see its own exact number of active cell updates. A held
// ADER parent still contributes an interior on each finest tick.
void advance(Grid &grid, double time, bool ader, bool cold, Record &record) {
    bool const peer = !record.writing;
    globalOptions.amr.distributed = peer;
    auto const layout = nested();
    auto const owners = cut(layout, true);
    auto const initial = grid.totals();
    bool const veto = cold && time == dt;
    Probe probe{veto ? Fault::veto : Fault::none};
    Audit audit;
    if (peer) {
        audit.owners = owners;
        audit.exchange = [&](auto jobs, auto &t) {
            return probe.exchange(audit, std::move(jobs), t);
        };
    }
    size_t stages = 0, values = 0;
    double shared = 0;
    audit.inspectElectric = [&](auto const &emf) {
        if (veto && !probe.fired)
            return;
        ++stages;
        shared = std::max(shared, circulation(grid, layout, owners,
            [&](amr::Cell c) { return emf[c.patch][c.index]; }, [&](double x, double y) {
                std::array<double, 2> const pair{x, y};
                record.values(pair.data(), pair.size(), "wave stage EMF");
                values += pair.size();
            }));
    };
    double const actual = grid.advance(time, time + (veto ? 2 : 1) * dt, sub, &audit);
    require(actual == dt && grid.lastFineSteps() == 4, "wave accepted clock");
    size_t updates = 0, remote = 0;
    for (size_t p = 0; p < layout.size(); ++p) {
        size_t const n = layout[p].box.volume(), r = amr::refinementPower(layout[p].level);
        updates += n * r;
        if (owners[p])
            remote += n * (ader ? 4 : 3 * r);
    }
    require(grid.lastCellUpdates() == updates && stages == (ader ? 4 : 18) &&
        audit.stages.count == stages && values && audit.intermediate.count == (ader ? 2 : 3) &&
        audit.closing.count == audit.intermediate.count, "wave substeps");
    for (auto const &part : {audit.stages, audit.intermediate, audit.closing}) {
        require(part.divergence < 2.e-12 && part.jump < 2.e-12, "wave stage CT");
        std::array<double, 3> const errors{part.divergence, part.jump, part.coarseFineJump};
        record.values(errors.data(), errors.size(), "wave CT extrema");
    }
    record.state(grid, layout, time + dt);
    verifyBounds(grid, initial);
    auto const t = grid.lastTraffic();
    if (peer) {
        probe.verify(t);
        require(t.cells == remote + probe.failed.cells &&
            t.interiorEdges == interiors(grid, owners, ader, true) + probe.failed.interiorEdges,
            "wave owner work");
    } else {
        require(!t.cells && !t.bytes && !t.buffers, "serial wave traffic");
    }
    std::printf("Wave %s %s cycle=%d stages=%zu coefficients=%zu shared=%.9g "
        "intermediate=%zu div=%.9g jump=%.9g cf=%.9g remote=%zu bytes=%zu buffers=%zu "
        "edgeBytes=%zu edgeBuffers=%zu crossMixed=%zu vetoBytes=%zu vetoBuffers=%zu\n",
        ader ? "ader" : "rk", cold ? "cold" : peer ? "full" : "serial",
        time == dt ? 2 : 3, stages, values, shared, audit.intermediate.count,
        audit.intermediate.divergence, audit.intermediate.jump, audit.intermediate.coarseFineJump,
        t.cells, t.bytes, t.buffers, t.edgeBytes, t.edgeBuffers, t.crossMixedEdges,
        probe.failed.bytes, probe.failed.buffers);
}

void reject(Grid &grid, Cut const &owners) {
    Audit audit;
    audit.owners = owners;
    Probe probe{Fault::truncate};
    audit.exchange = [&](auto jobs, auto &t) {
        return probe.exchange(audit, std::move(jobs), t);
    };
    int const fine = grid.lastFineSteps();
    size_t const updates = grid.lastCellUpdates();
    bool caught = false;
    try {
        grid.advance(dt, 3 * dt, sub, &audit);
    } catch (std::runtime_error const &error) {
        caught = !std::strcmp(error.what(), "Incorrect MHD electric reply size");
    }
    require(caught && probe.fired && grid.lastFineSteps() == fine &&
        grid.lastCellUpdates() == updates, "wave rollback counters");
    probe.verify(probe.failed);
    std::printf("Wave truncated stages=%zu intermediate=%zu bytes=%zu buffers=%zu\n",
        audit.stages.count, audit.intermediate.count, probe.failed.bytes, probe.failed.buffers);
}

void run(bool ader, bool cold) {
    require(d::sites() == 2, "wave restart needs two HPX localities");
    mhd_owners::options(true, ader, 2, false, false);
    hpx::async<mhdOwnerOptions_action>(d::workerTargets().at(1), true, ader, 2, false, false).get();
    globalOptions.amr.subcycle = true;
    std::string const name = ader ? "wave_ader" : "wave_rk";
    auto const old = hierarchy<3>(false), layout = nested();
    Cut const before{1, 1, 0, 0}, after = cut(layout, true);
    require(old.size() == before.size(), "wave prefix layout");
    std::array<size_t, 2> moved{};
    for (size_t p = 0; p < old.size(); ++p)
        for (size_t q = 0; q < layout.size(); ++q)
            if (old[p].level == layout[q].level && before[p] != after[q])
                moved[after[q]] += intersection(old[p].box, layout[q].box).volume();
    require(moved[0] && moved[1], "no bidirectional wave reassignment");
    std::printf("Wave %s toLocal=%zu toPeer=%zu\n", name.c_str(), moved[0], moved[1]);

    auto const solve = [&](bool serial) {
        Grid grid(4, 2);
        globalOptions.amr.distributed = !serial;
        std::string const file = name + ".h5";
        if (cold) {
            auto const step = amr::readCheckpoint(grid, file, 3 * dt);
            require(step.cycle == 1 && step.time == dt, "wave checkpoint clock");
        } else {
            grid.initialize([](auto const &x) { return mhd::alfvenWave3D(x); },
                [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<3>);
            require(grid.regrid(old), "initial wave refinement");
            Audit checks;
            if (!serial)
                checks.owners = before;
            require(grid.advance(0, dt, sub, &checks) == dt && grid.lastFineSteps() == 2,
                "wave prefix");
            if (!serial)
                require(grid.lastTraffic().cells && grid.lastTraffic().faces, "wave prefix work");
            auto const totals = grid.totals();
            require(grid.regrid(layout) && grid.coarseFineFaces(), "wave remap");
            verifyBounds(grid, totals);
            if (!serial)
                amr::writeCheckpoint(grid, file, 1, dt);
        }
        Record record(name + ".ref", serial);
        record.state(grid, layout, dt);
        if (cold) {
            reject(grid, after);
            record.file.seekg(0);
            record.state(grid, layout, dt);
        }
        advance(grid, dt, ader, cold, record);
        advance(grid, 2 * dt, ader, cold, record);
        record.finish();
    };
    if (!cold)
        solve(true);
    solve(false);
}

}    // namespace wave
