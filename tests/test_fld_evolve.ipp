namespace problems {
void runFldOwners(Run const &run);
}

// The two-site writer produces both a partial interval and a due regrid
// after real diffusion, exchange and migration. Readers change owner count.
namespace fixture {

enum class Phase { run, remember, compare, veto, resume };

struct StepReport {
    Token key;
    Report state;
    int remaining;
    std::size_t batches, regrids, changes;
    double lastDt, restartError;
    bool clipped;

    void serialize(auto &ar, unsigned) {
        ar & key & state & remaining & batches & regrids & changes & lastDt & restartError & clipped;
    }
};

StepReport evolveOwner(Token key, double end, std::size_t stop, bool defer, Phase phase) {
    static Snapshot control;
    auto const stamp = active.stamp();
    fld::GrayGoal const goal{end, stop, defer};
    fld::GrayProgress result{};
    double restartError = 0;
    // Batch size is a driver choice, independent of checkpoint phase.
    globalOptions.amr.batchCycles = phase == Phase::resume ? 1 : 0;
    if (phase == Phase::veto) {
        Snapshot before;
        before.remember(active.get(key));
        bool const last = d::rank() + 1 == d::sites();
        auto const intact = [&] {
            return active.key() == key && active.stamp() == stamp && before.exact(active.get(key));
        };
        auto const refuse = [&](fld::GrayGoal request) {
            bool refused = false;
            try {
                (void)fld::evolveGray(key, request);
            } catch (std::invalid_argument const &) {
                refused = true;
            }
            require(refused && intact(), "invalid lifecycle request consumed a pending regrid");
        };
        refuse({last ? 0. : end});
        refuse({last ? std::numeric_limits<double>::infinity() : end});
        refuse({end, last ? before.step - 1 : stop});
        if (d::sites() > 1) {
            // Adjacent step caps which would compare equal through double.
            refuse({end, (std::size_t{1} << 53) + last});
            refuse({end, stop, last});
        }
        bool staged = false, refused = false;
        try {
            (void)fld::evolveGray(key, goal, [&](auto const &candidate, auto const &traffic) {
                staged = traffic.changed && candidate.time() == before.time &&
                    candidate.steps() == before.step && boxes(candidate.layout()) != before.layout &&
                    candidate.values().size() == 2 * candidate.cells();
                result.transfers = traffic;
                return !last;
            });
        } catch (std::runtime_error const &e) {
            refused = std::string(e.what()) == "Gray FLD regrid rejected";
        }
        require(staged && refused && intact(), "late gray veto changed accepted state");
        result.key = key;
    } else {
        result = fld::evolveGray(key, goal);
        auto const &s = active.get(result.key);
        require(s.untilRegrid() == result.remaining && s.time() == result.time &&
            s.steps() == result.steps && active.stamp().revision == stamp.revision + result.changes,
            "incorrect lifecycle progress");
        if (phase == Phase::remember) control.remember(s);
        if (phase == Phase::compare || (phase == Phase::resume && d::sites() == 2))
            require(control.exact(s), "interrupted lifecycle differs from uninterrupted control");
        if (phase == Phase::resume && d::sites() != 2) {
            require(control.layout == boxes(s.layout()) && control.values.size() == s.values().size(),
                "restart changed final owner layout");
            auto const diff = compare(result.key, 0, control.values);
            restartError = std::max(diff[0], diff[1]);
        }
    }
    auto const &state = active.get(result.key);
    return {result.key, {state.cells(), state.steps(), state.localEnergy(), state.time(),
        result.work, result.transfers}, state.untilRegrid(), result.batches,
        result.regrids, result.changes, result.lastDt, restartError, result.clipped};
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::evolveOwner, evolveGray_action);

namespace fixture {

void holdLast(Token key, bool open) {
    static Snapshot held;
    if (open) globalOptions.amr.batchCycles = 0;
    if (d::rank() + 1 != d::sites()) {
        require(!active.key(), "gray setup left an owner behind");
    } else if (open) {
        owner(key, Op::open, 15, 0., 0);
        held.remember(active.get(key));
    } else {
        require(held.exact(active.get(key)), "gray setup overwrote occupied owner");
        active.close(key);
    }
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::holdLast, holdGray_action);

namespace fixture {

void occupiedSlot() {
    auto const key = d::nextMeshToken();
    auto const hold = [&](bool open) {
        auto const &sites = d::workerTargets();
        holdLast(key, open);
        for (std::size_t i = 1; i < sites.size(); ++i)
            hpx::async<holdGray_action>(sites[i], key, open).get();
    };
    std::string const empty;
    problems::Run const request{"radiation_fld", .01, width, 1, false, 0, empty, 0};
    hold(true);
    bool refused = false;
    try {
        problems::runFldOwners(request);
    } catch (std::exception const &e) {
        std::string const why = e.what();
        refused = why == "Another gray FLD run is active" || why == "Another owner rejected gray FLD setup";
    }
    hold(false);
    require(refused, "failed to reject occupied gray owner");
    problems::runFldOwners(request);
    std::printf("gray_setup_rejected sites=%zu retry=1\n", d::sites());
}

auto drive(Token &key, fld::GrayGoal goal, Phase phase) {
    auto const &targets = d::workerTargets();
    std::vector<hpx::future<StepReport>> futures;
    for (std::size_t i = 1; i < targets.size(); ++i)
        futures.push_back(hpx::async<evolveGray_action>(targets[i], key, goal.finalTime,
            goal.stopStep, goal.deferRegrid, phase));
    std::vector<StepReport> results(targets.size());
    std::exception_ptr failure;
    for (std::size_t i = 0; i < results.size(); ++i) {
        try {
            results[i] = i ? futures[i - 1].get() :
                evolveOwner(key, goal.finalTime, goal.stopStep, goal.deferRegrid, phase);
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    key = results.front().key;
    return results;
}

// Read only a block of the test oracle at once. The order in the file
// is global patch order, independent of the old and new partitions.
void exactRestore(Token key, std::string const &path) {
    auto const &layout = active.get(key).layout();
    H5::H5File file(path, H5F_ACC_RDONLY);
    auto data = file.openDataSet("energy_heat");
    auto space = data.getSpace();
    auto const diff = fieldError(key, layout, [&](std::size_t start, std::size_t n) {
        hsize_t const origin[]{start / 2, 0}, extent[]{n / 2, 2};
        space.selectHyperslab(H5S_SELECT_SET, extent, origin);
        Fields values(n);
        data.read(values.data(), H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, extent), space);
        return values;
    });
    require(diff == 0, "changed-count field mismatch on load");
}

void lifecycle(std::string const &mode) {
    bool const writer = mode == "write";
    auto const sites = d::sites();
    auto key = d::nextMeshToken();
    dispatch(key, Op::open, 15);
    auto layout = geometry(15);
    Reference reference(layout, medium(15), 15);
    double const c = getCodeConstants().c;
    double const end = .209375 / c;
    double residual = 0, error = 0, restartError = 0;
    long double drift = 0;
    std::size_t remote = 0, halo = 0, faces = 0, tags = 0, moved = 0, donors = 0;
    std::size_t packets = 0, peak = 0, rejected = 0;
    auto const run = [&](fld::GrayGoal goal, Phase phase = Phase::run) {
        auto const replies = drive(key, goal, phase);
        auto const &head = replies.front();
        long double sum = 0;
        for (std::size_t i = 0; i < sites; ++i) {
            auto const &r = replies[i];
            require(r.key == key && r.state.steps == head.state.steps && r.state.time == head.state.time &&
                r.batches == head.batches && r.changes == head.changes && r.regrids == head.regrids &&
                r.remaining == head.remaining && r.clipped == head.clipped && r.lastDt == head.lastDt,
                "lifecycle clocks disagree");
            restartError = std::max(restartError, r.restartError);
            sum += r.state.energy;
            auto const &b = r.state.batch;
            auto const &t = r.state.regrid;
            peak = std::max(peak, t.peakRows);
            if (phase == Phase::veto) {
                if (i) rejected += t.migration.donors;
                continue;
            }
            require(b.updates == b.materialSolves && (r.batches || !b.updates), "wrong gray solve count");
            if (i) remote += b.materialSolves;
            residual = std::max(residual, b.diffusion.relativeResidual);
            halo += b.haloBytes;
            faces += t.faces.bytes;
            tags += t.tileBytes;
            moved += t.migration.bytes;
            donors += t.migration.donors;
            packets += b.haloPackets + t.faces.packets + t.tileDeliveries + t.migration.packets;
        }
        drift = std::max(drift, std::abs(sum / reference.initial - 1));
        return head;
    };
    auto const check = [&] { error = std::max(error, serialError(key, layout, reference)); };
    auto const adapt = [&] {
        if (fld::adapt(layout, reference.values, width, 2))
            reference.rows = std::make_unique<fld::Composite>(layout, width, 1., false, solveOptions(15));
    };

    // Independent schedule for two full coarse steps, two level-one
    // steps and a shortened final step on level two.
    auto const full = run({end}, Phase::remember);
    require(full.state.steps == 6 && full.state.time == end && full.batches == 3 &&
        full.regrids == 3 && full.changes >= 2 && full.remaining == 2 && full.clipped,
        "uninterrupted adaptive lifecycle schedule");
    auto const idle = run({end}, Phase::compare);
    require(!idle.batches && !idle.regrids && !idle.lastDt, "completed lifecycle restarted");
    dispatch(key, Op::close);

    key = d::nextMeshToken();
    dispatch(key, Op::open, 15);
    std::string const mid = "fld_lifecycle_mid.h5", pending = "fld_lifecycle_due.h5";
    auto const partial = run({end, 3});
    double const dt = double(.0625L / c);
    reference.advance(dt);
    reference.advance(dt);
    adapt();
    reference.advance(dt / 2);
    require(partial.remaining == 1 && partial.state.steps == 3 && partial.state.time == reference.time &&
        partial.regrids == 1 && partial.changes == 1 && partial.batches == 2 && !partial.clipped,
        "partial gray interval");
    check();
    if (writer) fileOp(key, 0, FileOp::save, mid);
    auto const due = run({end, 4, true});
    reference.advance(dt / 2);
    require(!due.remaining && due.state.steps == 4 && due.state.time == reference.time &&
        due.batches == 1 && !due.regrids && !due.clipped, "pending gray interval");
    check();
    if (writer) fileOp(key, 0, FileOp::save, pending);

    auto const veto = run({end}, Phase::veto);
    require(!veto.remaining && veto.state.time == reference.time, "veto lost pending phase");
    auto const retry = run({end, 4});
    require(retry.regrids == 1 && retry.changes == 1 && !retry.batches && retry.remaining == 2 &&
        retry.state.time == reference.time, "failed to retry pending gray regrid");
    adapt();
    check();
    reference.advance(dt / 4);
    double const last = end - reference.time;
    require(last > 0 && last < dt / 4, "test missed final clip");
    reference.advance(last);
    adapt();
    require(full.lastDt == last, "incorrect adaptive terminal step");
    run({end}, Phase::compare);
    check();
    dispatch(key, Op::close);

    std::size_t io = 0;
    for (bool atDue : {false, true}) {
        auto const &path = atDue ? pending : mid;
        auto const &saved = atDue ? due : partial;
        key = d::nextMeshToken();
        io += fileOp(0, key, FileOp::read, path, 0, 15)[0];
        exactRestore(key, path);
        auto const pause = run({end, saved.state.steps, true});
        require(!pause.batches && !pause.regrids && pause.state.time == saved.state.time &&
            pause.remaining == saved.remaining, "restore lost interval phase");
        auto const result = run({end}, Phase::resume);
        require(result.regrids == 2 && result.changes == full.changes - 1 &&
            result.state.time == end && result.state.steps == 6 && result.remaining == 2 &&
            result.batches == (atDue ? 2u : 3u) && result.clipped && result.lastDt == last,
            "incorrect schedule resuming adaptive gray FLD");
        check();
        dispatch(key, Op::close);
    }

    std::printf("gray_lifecycle=2->%zu mid=3 due=4 steps=6 clipped_dt=%.9g changes=%zu "
                "remote_solves=%zu halo_bytes=%zu face_bytes=%zu tag_bytes=%zu migration_bytes=%zu "
                "donors=%zu packets=%zu peak_rows=%zu veto_remote_donors=%zu read_bytes=%zu "
                "residual=%.6g serial_error=%.6g restart_error=%.6g energy_drift=%.6Lg\n",
        sites, last, full.changes, remote, halo, faces, tags, moved, donors, packets,
        peak, rejected, io, residual, error, restartError, drift);
    require(peak <= 4096 && (sites == 1 ? !(remote || halo || faces || tags || moved || packets || io) :
        remote && halo && faces && tags && moved && donors && packets && rejected && io),
        "missing or excessive adaptive gray traffic");
    require(residual <= lifecycleTolerance && reference.residual <= lifecycleTolerance &&
        error < 1.e-9 && restartError < 1.e-9 && drift <= 1.e-10L, "adaptive gray lifecycle numerical control");
}

}    // namespace fixture
