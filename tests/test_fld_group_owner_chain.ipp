// Four distinct HPX launches share only the accepted checkpoint files.
// Replace a live owner so even a veto after the last block must roll back.
namespace fixture {

// No forecast. Heat exchange near the corner changes the band range
// within the very first batch, before either mesh or owner count changes.
constexpr auto chainPolicy = fld::GroupAccuracy::measured(5.e-10);

double checkChainPolicy(fld::GroupOwner const &owner) {
    auto const setup = owner.setup();
    int finest = 0;
    for (auto const &p : owner.layout()) finest = std::max(finest, p.level);
    double const n = width * amr::refinementPower(finest);
    double const factor = n * std::sqrt(n);
    double const bound = chainPolicy.relative / factor;
    require(setup.accuracy.relative == chainPolicy.relative && setup.accuracy.contrast == chainPolicy.contrast &&
        setup.options.tolerance == controls.tolerance &&
        owner.solverTolerance() == std::min(controls.tolerance, bound), "wrong restored diffusion budget");
    return factor;
}

// Each checkpoint segment runs on one fixed layout up to its final
// (possibly deferred) regrid. Probe only owner-local rows. The public
// batched evolve call below remains responsible for the accepted state.
fld::GroupProgress advanceChain(Token key, fld::GroupGoal goal) {
    auto &slot = fld::groupOwners();
    auto const &live = slot.get(key);
    auto const setup = live.setup();
    auto const first = live.steps() + 1;
    auto const factor = checkChainPolicy(live);
    int finest = 0;
    for (auto const &p : live.layout()) finest = std::max(finest, p.level);
    double const dx = setup.length / (width * amr::refinementPower(finest));
    double const dt = double(.5L * dx * setup.medium.lightRatio / getCodeConstants().c);
    auto const clone = [&](fld::GroupAccuracy accuracy) {
        // The initializer walks local patches and flattened rows in storage order.
        auto rows = live.values();
        fld::GroupOwner copy(live.layout(), width, setup.length, setup.medium,
            [&](int, Point const &, std::span<double> row) {
                require(row.size() <= rows.size(), "short chain input");
                std::copy_n(rows.begin(), row.size(), row.begin());
                rows = rows.subspan(row.size());
            }, setup.options, accuracy);
        bool const exact = rows.empty() && identical(copy.values(), live.values());
        require(!d::maximum({double(!exact), 0., 0., 0.})[0], "changed chain probe data");
        return copy;
    };

    // Start both solves from identical accepted inputs, including the
    // material update and any migration preceding this segment. The fixed
    // forecast is a separate negative control, never a restart override.
    constexpr double forecast = 16.;
    double fixedTolerance = 0.;
    if (live.steps()) {
        auto fixed = clone({chainPolicy.relative, forecast});
        fixedTolerance = fixed.solverTolerance();
        bool refused = false;
        try {
            fixed.advance(dt, 1);
        } catch (std::runtime_error const &e) {
            refused = std::string(e.what()) == "FLD pointwise budget exceeded";
        }
        bool const intact = refused && !fixed.steps() && fixed.time() == 0. &&
            identical(fixed.values(), live.values());
        require(!d::maximum({double(!intact), 0., 0., 0.})[0], "fixed forecast failed to reject cleanly");
    }

    // Veto the first material update on just the last owner. Keep the
    // candidate until the real batch retries it below.
    Fields trial;
    {
        Snapshot before;
        before.remember(live);
        auto const stamp = slot.stamp();
        bool reviewed = false;
        bool const refused = rejected([&] {
            fld::evolveGroups(key, goal, {}, [&](std::size_t step, double, std::span<double const> rows) {
                trial.assign(rows.begin(), rows.end());
                reviewed = step == first;
                return d::rank() + 1 != d::sites();
            });
        });
        bool const intact = refused && reviewed && slot.key() == key && slot.stamp() == stamp &&
            before.matches(slot.get(key));
        require(!d::maximum({double(!intact), 0., 0., 0.})[0], "chain step veto changed accepted state");
    }

    // Independently check each tighter or looser budget, including changes
    // inside one batch. A peak alone cannot detect a stale first-step range.
    auto replay = clone(chainPolicy);
    double time = live.time(), peak = 0., minimum = 1., worst = 0.;
    std::size_t cycles = 0;
    for (auto step = first; step <= goal.stopStep; ++step) {
        double low = std::numeric_limits<double>::infinity(), high = 0.;
        auto const rows = replay.values();
        for (std::size_t i = 0; i < rows.size(); i += replay.fields()) {
            auto const bands = rows.subspan(i, replay.fields() - 1);
            auto const bounds = std::minmax_element(bands.begin(), bands.end());
            low = std::min(low, *bounds.first);
            high = std::max(high, *bounds.second);
        }
        auto const range = d::maximum({high, -low, 0., 0.});
        double const contrast = range[0] / -range[1];
        double const expected = std::min(controls.tolerance, chainPolicy.relative / (factor * contrast));
        auto const delta = std::min(dt, goal.finalTime - time);
        auto const work = replay.advance(delta, 1);
        time += delta;
        require(work.peakContrast == contrast && work.pointwiseEstimate <= chainPolicy.relative &&
            work.diffusion.relativeResidual <= work.tightestTolerance &&
            std::abs(work.tightestTolerance / expected - 1.) <= 4 * std::numeric_limits<double>::epsilon(),
            "stale per-step measured contrast");
        if (step == first && fixedTolerance)
            require(contrast > forecast && work.tightestTolerance < fixedTolerance, "no measured tightening");
        if (step == 2)
            require(contrast > 8 * peak && work.tightestTolerance < minimum, "missed heating within batch");
        peak = std::max(peak, contrast);
        minimum = std::min(minimum, work.tightestTolerance);
        worst = std::max(worst, work.pointwiseEstimate);
        cycles += work.diffusion.cycles;
        if (!d::rank())
            std::printf("chain_step=%zu sites=%zu boundary=%s contrast=%.9g fixed_rejected_tol=%.9g "
                        "measured_tol=%.9g residual=%.9g estimate=%.9g cycles=%zu\n",
                step, d::sites(), setup.options.boundary == fld::Boundary::reflecting ? "reflecting" : "periodic",
                contrast, step == first ? fixedTolerance : 0., work.tightestTolerance,
                work.diffusion.relativeResidual, work.pointwiseEstimate, work.diffusion.cycles);
    }
    bool retried = false, matched = false;
    auto const result = fld::evolveGroups(key, goal, {}, [&](std::size_t step, double, std::span<double const> rows) {
        if (step == first) retried = identical(trial, rows);
        if (step == goal.stopStep) matched = identical(replay.values(), rows);
        return retried && (step != goal.stopStep || matched);
    });
    auto const &work = result.work;
    require(retried && matched && work.diffusion.cycles == cycles && work.peakContrast == peak &&
        work.tightestTolerance == minimum && work.pointwiseEstimate == worst, "chain retry or batch drift");
    return result;
}

using ChainTokens = std::array<Token, 7>;

Counts chainOwner(int id, Token key, ChainTokens ids, std::string const &path, double initial, std::uint64_t changes) {
    Evolution const problem(id, 0);
    auto &slot = fld::groupOwners();
    fld::GroupStream stream;
    if (key) {
        fld::RunHistory const history{initial, changes};
        if (!slot.get(key).untilRegrid()) {
            // A deferred regrid cannot be counted as already completed.
            // The valid history is saved immediately after the rejection.
            fld::RunHistory const premature{initial, changes + 1};
            auto const stamp = slot.stamp();
            bool const refused = rejected([&] { FileIO::save(key, path, &premature); });
            require(!d::maximum({double(!refused || slot.stamp() != stamp), 0., 0., 0.})[0],
                "pending regrid counted as completed");
        }
        stream = FileIO::save(key, path, &history);
        checkChainPolicy(slot.get(key));
    } else {
        key = ids[0];
        auto const medium = problem.physics.medium();
        slot.open(key, std::make_unique<fld::GroupOwner>(fld::initialLayout(width),
            width, 1., medium, std::cref(problem), problem.options, chainPolicy));
        if (path.empty()) return {};
        auto const stamp = slot.stamp();
        Snapshot before, staged;
        before.remember(slot.get(key));
        bool const last = d::rank() + 1 == d::sites();
        fld::RunHistory history{42., 37};
        auto const setup = slot.get(key).setup();
        for (int i = 1; i <= 5; ++i) {
            auto expected = setup;
            if (last) {
                // Reject one ULP of target drift or a switch to a fixed forecast.
                auto &policy = expected.accuracy;
                if (i == 1) policy.relative = std::nextafter(policy.relative, 0.);
                if (i == 2) policy.contrast = 1.;
                if (i == 3) policy = {};
                if (i == 4) expected.options.boundary = id == wallCase ?
                    fld::Boundary::periodic : fld::Boundary::reflecting;
            }
            bool reviewed = false;
            bool const refused = rejected([&] {
                FileIO::load(key, ids[i], expected, path, problem.end(), [&](auto const &candidate) {
                    staged.remember(candidate);
                    reviewed = true;
                    return !last;
                }, &history);
            });
            bool const intact = refused && reviewed == (i == 5) && slot.key() == key &&
                slot.stamp() == stamp && before.matches(slot.get(key)) &&
                history.initialMean == 42. && history.changes == 37;
            // No owner may start the next collective load after a failed assertion.
            require(!d::maximum({double(!intact), 0., 0., 0.})[0],
                "restart mismatch or veto changed live state or history");
        }
        stream = FileIO::load(key, ids.back(), setup, path, problem.end(), {}, &history);
        auto const &owner = slot.get(ids.back());
        require(staged.matches(owner) && history.initialMean == initial && history.changes == changes &&
            stamp.revision + 1 == slot.stamp().revision, "retry lost candidate or checkpoint history");
        checkChainPolicy(owner);
    }
    return {stream.bytes, stream.packets, stream.blocks, stream.peakRows, stream.peakValues,
        stream.metadataBytes, stream.metadataPackets};
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::chainOwner, groupChain_action);

namespace fixture {

Counts chainFile(int id, Token &key, std::string const &path, double initial, std::uint64_t changes) {
    ChainTokens ids{};
    if (!key) {
        ids[0] = d::nextMeshToken();
        if (!path.empty()) for (std::size_t i = 1; i < ids.size(); ++i) ids[i] = d::nextMeshToken();
    }
    auto const &targets = d::workerTargets();
    std::vector<hpx::future<Counts>> pending;
    for (std::size_t i = 1; i < targets.size(); ++i)
        pending.push_back(hpx::async<groupChain_action>(targets[i], id, key, ids, path, initial, changes));
    auto const stream = chainOwner(id, key, ids, path, initial, changes);
    for (auto &part : pending) require(part.get() == stream, "global stream counters differ");
    if (!key) {
        key = path.empty() ? ids[0] : ids.back();
        if (!path.empty()) verifySlices(key, path);
    }
    if (!path.empty()) {
        require(stream[2] && stream[3] <= FileIO::blockRows && stream[4] <= FileIO::targetValues,
            "unbounded checkpoint staging");
        for (int i : {0, 1, 5, 6}) require(bool(stream[i]) == (d::sites() > 1), "checkpoint traffic");
    }
    return stream;
}

void chainCase(int id, std::size_t start, std::size_t stop) {
    Oracle const ref(id);
    auto const end = ref.time;
    double const initial = double(ref.initial);
    auto const file = [&](std::size_t step) {
        return "group_chain_" + std::to_string(id) + "_" + std::to_string(step) + ".h5";
    };
    auto const sites = d::sites();
    bool const finish = stop == ref.step;
    Token key = 0;
    int const cap = int(sites % 3);
    auto const call = [&](Task task, fld::GroupGoal goal) {
        return drive(id, key, cap, goal, task, "");
    };
    if (finish) {
        // Same policy, uninterrupted, one site. Compare also with the
        // independent native oracle, which does not use that policy.
        chainFile(id, key, "", initial, 0);
        Budget baseline;
        baseline.record(call(Task::remember, {end}), ref, true);
        baseline.check();
        call(Task::close, {end});
    }
    std::uint64_t changes = start == 7 ? 2 : start == 6 ? 1 : 0;
    auto const in = chainFile(id, key, start ? file(start) : "", initial, changes);
    Budget budget;
    auto const pause = call(Task::evolve, {end, start, true});
    budget.record(pause, ref, false);
    auto const &saved = pause.front();
    require(saved.state.steps == start && !saved.batches && !saved.regrids &&
        saved.remaining == (start == 7 ? 2 : start ? 0 : 3), "wrong restored regrid phase");

    if (!saved.remaining) {
        auto const veto = call(Task::veto, {end});
        budget.record(veto, ref, false);
        auto const retry = call(Task::retry, {end, start});
        budget.record(retry, ref, false);
        auto const &r = retry.front();
        require(!r.batches && r.regrids == 1 && r.changes == 1 && r.remaining == 3 &&
            r.state.time == saved.state.time && r.state.steps == start, "retry changed the clock");
        changes += r.changes;
    }
    // No regrid inside this solve interval. A final regrid may replace
    // the owner, so use the mesh factor from before the first solve.
    double const factor = checkChainPolicy(fld::groupOwners().get(key));
    auto const result = call(Task::chain, {end, stop, stop == 3 || stop == 6});
    budget.record(result, ref, finish);
    checkChainPolicy(fld::groupOwners().get(key));
    auto const &r = result.front();
    auto const &work = r.state.batch;
    auto const estimate = work.pointwiseEstimate;
    require(work.peakContrast > 1. && (start || work.peakContrast > 128.), "missed heated band contrast");
    double const expected = std::min(controls.tolerance, chainPolicy.relative / factor / work.peakContrast);
    require(std::abs(work.tightestTolerance / expected - 1.) <= 4 * std::numeric_limits<double>::epsilon(),
        "did not update tolerance from measured contrast");
    auto const &t = budget.transport;
    changes += r.changes;
    require(r.state.steps == stop && (finish ? changes == ref.changes && r.regrids == 1 :
        !r.regrids && r.remaining == (stop == 7 ? 2 : 0)), "wrong chained stop or regrid count");
    require(budget.updates && estimate > 0. && estimate <= chainPolicy.relative &&
        t.distributed <= controls.tolerance && (stop != start + 1 || t.distributed <= work.tightestTolerance),
        "missing or inaccurate controlled solve");
    if (sites > 1) {
        require(t.remote && t.solves == t.remote && t.bytes && t.packets && t.faces.bytes && t.tiles &&
            t.migration.donors && t.migration.donors == budget.vetoDonors &&
            t.migration.bytes == t.vetoBytes && t.migration.packets == t.vetoPackets,
            "missing distributed work or inconsistent remap retry");
    } else require(!t.bytes && !t.faces.bytes && !t.tiles && !t.migration.bytes, "one-site traffic");
    budget.check();
    Counts out{};
    if (!finish) out = chainFile(id, key, file(stop), initial, changes);
    std::printf("group_chain=%s sites=%zu steps=%zu-%zu changes=%llu updates=%zu remote_solves=%zu "
        "halo=%zu/%zu faces=%zu/%zu tags=%zu/%zu migration=%zu/%zu veto=%zu/%zu "
        "read=%zu/%zu write=%zu/%zu metadata=%zu/%zu peak_io=%zu/%zu "
        "cycles=%zu peak_contrast=%.6g residual=%.6g min_tolerance=%.6g estimate=%.6g "
        "drift=%.6Lg radiation=%.6g heat=%.6g restart=%.6g\n",
        id == wallCase ? "reflecting" : "periodic", sites, start, stop,
        static_cast<unsigned long long>(changes), budget.updates, t.solves, t.bytes, t.packets,
        t.faces.bytes, t.faces.packets, t.tiles, t.deliveries, t.migration.bytes, t.migration.packets,
        t.vetoBytes, t.vetoPackets, in[0], in[1], out[0], out[1], in[5] + out[5], in[6] + out[6],
        std::max(in[3], out[3]), std::max(in[4], out[4]), work.diffusion.cycles,
        work.peakContrast, t.distributed, work.tightestTolerance, estimate,
        budget.error, t.errors[0], t.errors[1], budget.restart);
    call(Task::close, {end});
}

// Only supply data that the Gaussian CLI initializer cannot express.
// The driver uses its own default residual ceiling with the measured target.
void writeCornerSeed(int id) {
    Evolution const problem(id, 0);
    auto options = problem.options;
    options.tolerance = fld::Options{}.tolerance;
    auto &slot = fld::groupOwners();
    auto const key = d::nextMeshToken();
    slot.open(key, std::make_unique<fld::GroupOwner>(fld::initialLayout(width), width, 1.,
        problem.physics.medium(), std::cref(problem), options, chainPolicy));
    fld::RunHistory const history{double(slot.get(key).localEnergy()), 0};
    FileIO::save(key, id == wallCase ? "reflecting.h5" : "periodic.h5", &history);
    slot.close(key);
}

void chainTests(std::string const &mode) {
    if ((mode == "damage" || mode == "history") && d::sites() == 1) {
        auto const *source = std::getenv("OCTOII_GROUP_SOURCE");
        require(source && std::filesystem::copy_file(source, "copy.h5"), "missing checkpoint copy");
        if (mode == "damage") {
            corrupt("copy.h5", Damage::heat);
        } else {
            // Edit only the scalar attribute, leaving every checksummed
            // dataset (including the accepted step and phase) intact.
            H5::H5File file("copy.h5", H5F_ACC_RDWR);
            auto changes = file.openAttribute("layout_changes");
            std::uint64_t count = 0;
            changes.read(H5::PredType::NATIVE_UINT64, &count);
            require(count == 2, "expected two accepted layout changes");
            ++count;
            changes.write(H5::PredType::NATIVE_UINT64, &count);
        }
        return;
    }
    for (int id : {1, wallCase}) {
        if (mode == "cli" && d::sites() == 1) writeCornerSeed(id);
        else if (mode == "seed" && d::sites() == 1) chainCase(id, 0, 3);
        else if (mode == "grow" && d::sites() == 3) chainCase(id, 3, 6);
        else if (mode == "shrink" && d::sites() == 2) chainCase(id, 6, 7);
        else if (mode == "finish" && d::sites() == 1) chainCase(id, 7, 9);
        else throw std::runtime_error("invalid group chain stage or site count");
    }
}

}    // namespace fixture
