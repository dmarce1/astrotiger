// One action per owner per driver request, including multiple intervals.
// Only this test retains local snapshots and a separate serial reference.
namespace fixture {

constexpr int wallCase = 4;

struct Evolution {
    Problem const physics;
    fld::Options options = controls;
    explicit Evolution(int id, int cap) : physics(id == wallCase ? 1 : id) {
        if (id == wallCase) options.boundary = fld::Boundary::reflecting;
        auto &a = globalOptions.amr;
        a.ratio = 2;
        a.threshold = .4;
        a.regridInterval = id == 2 ? 0 : 3;
        a.batchCycles = cap;
    }

    double end() const {
        return .3203125 * physics.medium().lightRatio / getCodeConstants().c;
    }

    void operator()(int, Point const &x, std::span<double> row) const {
        double const shape = physics.id == 2 ? 1. + x[0] / 16. : 1.;
        for (std::size_t g = 0; g + 1 < row.size(); ++g)
            row[g] = background * physics.spectrum.fractions[g] * shape;
        // Probe the reflecting walls with a slope in the scattering
        // band and the same near-corner heat source as the periodic run.
        if (options.boundary == fld::Boundary::reflecting) row[2] *= 1. + x[0] / 64.;
        row.back() = x == Point{1, 1, 1} ? 4 * heat : heat;
    }
};

enum class Task { open, close, evolve, remember, compare, veto, retry, rejectStep, save, load, resume, units, limit,
    wrongBoundary, chain };

fld::GroupProgress advanceChain(Token key, fld::GroupGoal goal);

struct RunReply {
    Token key = 0;
    Report state;
    Counts io{};
    std::size_t batches = 0, regrids = 0, changes = 0, peak = 0;
    int remaining = 0, largest = 0;
    double last = 0., restart = 0.;
    bool clipped = false;

    void serialize(auto &ar, unsigned) {
        ar & key & state & io & batches & regrids & changes & peak &
            remaining & largest & last & restart & clipped;
    }
};

void invalidGoals(Token key, double end) {
    auto &slot = fld::groupOwners();
    auto const stamp = slot.stamp();
    auto const old = globalOptions.amr.batchCycles;
    Snapshot saved;
    saved.remember(slot.get(key));
    bool const last = d::rank() + 1 == d::sites();
    auto const refuse = [&](Token token, fld::GroupGoal request, int cap) {
        globalOptions.amr.batchCycles = cap;
        bool refused = false;
        try {
            fld::evolveGroups(token, request);
        } catch (std::invalid_argument const &) {
            refused = true;
        }
        globalOptions.amr.batchCycles = old;
        require(refused && slot.key() == key && slot.stamp() == stamp &&
            saved.matches(slot.get(key)), "invalid request changed pending state");
    };
    refuse(last ? 0 : key, {end}, old);
    refuse(key, {last ? 0. : end}, old);
    refuse(key, {last ? std::numeric_limits<double>::infinity() : end}, old);
    refuse(key, {end, saved.step - last}, old);
    refuse(key, {end}, last ? -1 : old);
    if (d::sites() > 1) {
        refuse(key, {end}, last ? old + 1 : old);
        refuse(key, {end, (std::size_t{1} << 53) + last}, old);
        refuse(key, {end, saved.step, last}, old);
        refuse(key, {last ? std::nextafter(end, 0.) : end}, old);
    }
}

// Only the last owner changes its units. A zero-field or single-site
// owner participates in exactly the same entry votes as every other one.
void checkUnits(Token key, Token probe, double end, std::string const &path) {
    auto &slot = fld::groupOwners();
    auto const stamp = slot.stamp();
    auto &s = slot.get(key);
    Snapshot before;
    before.remember(s);
    auto const bytes = s.haloBytes();
    double const scale = getUnits().code2cm();
    if (d::rank() + 1 == d::sites()) setLengthScale(2 * scale);
    auto const refuse = [&](auto fn) {
        bool const failed = rejected(fn);
        require(failed && slot.key() == key && stamp == slot.stamp() && before.matches(s) &&
            s.haloBytes() == bytes, "unit drift changed resident state");
    };
    refuse([&] { fld::evolveGroups(key, {end}); });
    if (s.untilRegrid()) {
        refuse([&] { s.advance(.015625, 1); });
        if (!path.empty()) {
            refuse([&] { FileIO::save(key, path); });
            refuse([&] { FileIO::load(key, probe, s.setup(), path, end); });
        }
    } else refuse([&] { fld::adaptGroups(key, probe); });
    setLengthScale(scale);
}

// The final representable epoch can be checkpointed. Neither an
// oversized direct batch nor a subsequent loop can take step SIZE_MAX.
void checkLimit(Token key, double end) {
    auto &s = fld::groupOwners().get(key);
    auto const last = std::numeric_limits<std::size_t>::max() - 1;
    Snapshot before;
    before.remember(s);
    require(s.steps() == last - 1 && s.untilRegrid() == 2 &&
        rejected([&] { s.advance(.015625, 2); }) && before.matches(s), "oversized final batch");
    auto const one = fld::evolveGroups(key, {end, last});
    require(one.steps == last && one.batches == 1 && one.time < end && one.remaining == 1,
        "lost final writable epoch");
    before.remember(s);
    require(rejected([&] { s.advance(.015625, 1); }) && before.matches(s) &&
        rejected([&] { fld::evolveGroups(key, {end}); }) && before.matches(s),
        "reserved checkpoint step accepted");
}

RunReply evolveOwner(int id, Token key, int cap, double end, std::size_t stop,
    bool defer, Task task, Token probe, std::string const &path) {
    static Snapshot final, staged;
    auto &slot = fld::groupOwners();
    auto const stamp = slot.stamp();
    Evolution const problem(id, cap);
    auto const medium = problem.physics.medium();
    fld::GroupGoal const goal{end, stop, defer};
    bool const last = d::rank() + 1 == d::sites();
    RunReply report;
    if (task == Task::close) {
        slot.close(key);
        return report;
    }
    if (task == Task::open) {
        slot.open(key, std::make_unique<fld::GroupOwner>(fld::initialLayout(width),
            width, 1., medium, std::cref(problem), problem.options));
    } else if (task == Task::wrongBoundary) {
        auto const &owner = slot.get(key);
        Snapshot before;
        before.remember(owner);
        auto wrong = owner.setup();
        if (last) wrong.options.boundary = id == wallCase ? fld::Boundary::periodic : fld::Boundary::reflecting;
        require(rejected([&] { FileIO::load(key, probe, wrong, path, end); }) &&
            slot.stamp() == stamp && before.matches(slot.get(key)), "restart ignored a boundary mismatch");
    } else if (task == Task::units) checkUnits(key, probe, end, path);
    else if (task == Task::limit) checkLimit(key, end);
    else if (task == Task::save || task == Task::load) {
        if (task == Task::load) {
            double const scale = getUnits().code2cm();
            if (last) setLengthScale(2 * scale);
            bool const refused = rejected([&] {
                FileIO::load(0, key, {width, 1., medium, problem.options}, path, end);
            });
            setLengthScale(scale);
            require(refused && !slot.key() && slot.stamp() == stamp, "cold restart ignored unit drift");
        }
        auto const io = task == Task::save ? FileIO::save(key, path) :
            FileIO::load(0, key, {width, 1., medium, problem.options}, path, end);
        report.io = {io.bytes, io.packets, io.blocks, io.peakRows,
            io.peakValues, io.metadataBytes, io.metadataPackets};
    } else if (task == Task::veto) {
        invalidGoals(key, end);
        Snapshot before;
        before.remember(slot.get(key));
        bool reviewed = false;
        bool const refused = rejected([&] {
            fld::evolveGroups(key, goal, [&](auto const &candidate, auto const &traffic) {
                staged.remember(candidate);
                report.state.veto = traffic;
                reviewed = traffic.changed && !same(before.layout, candidate.layout()) &&
                    candidate.steps() == before.step && candidate.time() == before.time;
                return !last;
            });
        });
        require(refused && reviewed && slot.key() == key && slot.stamp() == stamp &&
            before.matches(slot.get(key)), "late migration veto damaged the old mesh");
    } else if (task == Task::rejectStep) {
        // The first regrid has already been committed inside this call.
        // The fourth step's local material veto must retain the new key.
        bool migrated = false, reviewed = false;
        bool const refused = rejected([&] {
            fld::evolveGroups(key, goal, [&](auto const &candidate, auto const &traffic) {
                staged.remember(candidate);
                migrated = traffic.changed && candidate.steps() == 3;
                return true;
            }, [&](std::size_t n, double, std::span<double const>) {
                reviewed = n == 4;
                return n != 4 || !last;
            });
        });
        require(refused && migrated && reviewed && slot.key() != key &&
            stamp.revision + 1 == slot.stamp().revision && staged.matches(slot.get(slot.key())),
            "rejected solve lost the last accepted migration");
        staged = {};
        key = slot.key();
    } else {
        auto const result = task == Task::chain ? advanceChain(key, goal) : fld::evolveGroups(key, goal);
        key = result.key;
        auto const &state = slot.get(key);
        require(state.steps() == result.steps && state.time() == result.time &&
            state.untilRegrid() == result.remaining && stamp.revision + result.changes ==
            slot.stamp().revision, "resident progress disagrees with epoch");
        if (task == Task::remember) final.remember(state);
        if (task == Task::retry) {
            require(staged.matches(state), "retry differs from staged migration");
            staged = {};
        }
        if (task == Task::compare || (task == Task::resume && d::sites() == 2))
            require(final.matches(state), "batch split or retry changed accepted fields");
        if (task == Task::resume || (task == Task::chain && state.time() == end)) {
            require(same(final.layout, state.layout()) && final.field.size() == state.values().size(),
                "changed-count restart changed final mesh");
            auto const delta = compareGroups(key, 0, final.field, false);
            report.restart = std::max(delta[0], delta[1]);
        }
        report.state.batch = result.work;
        report.state.grid = result.transfers;
        report.batches = result.batches;
        report.regrids = result.regrids;
        report.changes = result.changes;
        report.peak = result.peakFieldCapacity;
        report.largest = result.largestBatch;
        report.last = result.lastDt;
        report.clipped = result.clipped;
    }
    auto const &state = slot.get(key);
    require(state.setup().options.boundary == problem.options.boundary, "lost FLD boundary identity");
    auto const values = state.values();
    double const factor = medium.gamma - 1.;
    for (std::size_t i = state.fields() - 1; i < values.size(); i += state.fields())
        require(factor * values[i] > 0 && std::isfinite(factor * values[i]), "nonphysical pressure");
    report.key = key;
    report.remaining = state.untilRegrid();
    report.state.cells = state.cells();
    report.state.steps = state.steps();
    report.state.time = state.time();
    report.state.energy = state.localEnergy();
    return report;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::evolveOwner, groupEvolution_action);

namespace fixture {

auto drive(int id, Token &key, int cap, fld::GroupGoal goal, Task task, std::string const &path) {
    auto const &targets = d::workerTargets();
    Token const probe = task == Task::units || task == Task::wrongBoundary ? d::nextMeshToken() : 0;
    std::vector<hpx::future<RunReply>> futures;
    for (std::size_t i = 1; i < targets.size(); ++i)
        futures.push_back(hpx::async<groupEvolution_action>(targets[i], id, key, cap,
            goal.finalTime, goal.stopStep, goal.deferRegrid, task, probe, path));
    std::vector<RunReply> replies(targets.size());
    std::exception_ptr failure;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        try {
            replies[i] = i ? futures[i - 1].get() :
                evolveOwner(id, key, cap, goal.finalTime, goal.stopStep, goal.deferRegrid, task, probe, path);
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    key = replies.front().key;
    return replies;
}

// Verify every loaded double independently, including owner changes.
// No owner fields return to the console. Only the test reads these slices.
void verifySlices(Token key, std::string const &path) {
    auto const &owner = fld::groupOwners().get(key);
    auto const &mesh = owner.layout();
    auto const stride = owner.fields();
    auto const peers = d::partition<3>(mesh, getOptions().amr.levels, d::sites(), false);
    std::vector<std::size_t> at(d::sites());
    H5::H5File file(path, H5F_ACC_RDONLY);
    auto data = file.openDataSet("band_energy_heat");
    auto space = data.getSpace();
    std::size_t start = 0;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const peer = peers[p];
        std::size_t end = start + mesh[p].box.volume();
        while (p + 1 < mesh.size() && peers[p + 1] == peer) end += mesh[++p].box.volume();
        while (start < end) {
            auto const count = std::min(end - start, FileIO::blockRows);
            hsize_t const offset[]{start, 0}, extent[]{count, stride};
            space.selectHyperslab(H5S_SELECT_SET, extent, offset);
            Fields values(count * stride);
            data.read(values.data(), H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, extent), space);
            if (peer)
                hpx::async<compareGroupOwner_action>(d::workerTargets()[peer], key,
                    at[peer], std::move(values), true).get();
            else compareGroups(key, at[peer], values, true);
            at[peer] += count * stride;
            start += count;
        }
    }
}

bool wallAdapt(fld::Layout &mesh, Fields &field, std::size_t stride);

// Independent native schedule and serial solve. No lifecycle code or
// restart values are used in this oracle.
struct Oracle {
    Evolution const problem;
    std::size_t const stride;
    fld::Layout mesh = fld::initialLayout(width);
    Fields field = seed(mesh, stride, problem);
    double time = 0., last = 0., residual = 0.;
    std::size_t step = 0, changes = 0, regrids = 0, updates = 0;
    long double initial = 0.;

    explicit Oracle(int id) : problem(id, 0), stride(problem.physics.spectrum.bands.size() + 1) {
        for (std::size_t i = 0; i < field.size(); i += stride) {
            long double rad = 0.;
            for (std::size_t g = 0; g + 1 < stride; ++g) rad += field[i + g];
            initial += field[i + stride - 1] + problem.physics.medium().lightRatio * rad;
        }
        initial /= width * width * width;
        auto const end = problem.end();
        while (time < end) {
            int finest = 0;
            for (auto const &p : mesh) finest = std::max(finest, p.level);
            double const dx = 1. / (width * amr::refinementPower(finest));
            double const dt = double(.5L * dx * problem.physics.medium().lightRatio / getCodeConstants().c);
            last = std::min(dt, end - time);
            updates += field.size() / stride;
            residual = std::max(residual, advanceNative(problem.physics, mesh, field, last, 1, problem.options));
            time = last == end - time ? end : time + last;
            ++step;
            if (id != 2 && step % 3 == 0) {
                ++regrids;
                if (id == wallCase ? wallAdapt(mesh, field, stride) :
                    fld::adapt(mesh, field, width, stride)) ++changes;
            }
            require(step <= 32, "native schedule ran too long");
        }
    }
};

struct Budget {
    Evidence transport;
    std::size_t peakFields = 0, updates = 0, vetoDonors = 0;
    double restart = 0.;
    long double error = 0.;

    auto counts() const {
        auto const &e = transport;
        return std::array{updates, e.solves, e.remote, e.bytes, e.packets, e.faces.bytes,
            e.faces.packets, e.faces.donors, e.tiles, e.deliveries, e.migration.bytes,
            e.migration.packets, e.migration.donors, peakFields, e.peak, e.payload, e.capacity};
    }

    void record(std::vector<RunReply> const &replies, Oracle const &reference, bool compare) {
        auto const &head = replies.front();
        long double sum = 0.;
        std::vector<Report> reports;
        for (std::size_t i = 0; i < replies.size(); ++i) {
            auto const &r = replies[i];
            auto const &s = r.state;
            require(r.key == head.key && s.time == head.state.time && s.steps == head.state.steps &&
                r.batches == head.batches && r.changes == head.changes && r.regrids == head.regrids &&
                r.remaining == head.remaining && r.largest == head.largest && r.last == head.last &&
                r.clipped == head.clipped && r.io == head.io, "lifecycle owners disagree");
            require(s.batch.materialSolves == (reference.problem.physics.id == 2 ? 0 : s.batch.updates),
                "wrong material work");
            if (r.batches) require(r.peak >= 2 * s.cells * reference.stride, "missing live field capacity");
            transport.record(s, i != 0);
            updates += s.batch.updates;
            vetoDonors += s.veto.migration.donors;
            peakFields = std::max(peakFields, r.peak);
            restart = std::max(restart, r.restart);
            sum += s.energy;
            if (compare) reports.push_back(s);
        }
        error = std::max(error, std::abs(sum / reference.initial - 1.L));
        if (compare) {
            require(head.state.time == reference.time && head.state.steps == reference.step &&
                head.last == reference.last && head.clipped, "wrong terminal clock or clip");
            transport.compare(head.key, reference.mesh, reference.field, reference.stride, reports);
        }
    }

    void check() const {
        require(error <= 1.e-10L && transport.distributed <= controls.tolerance &&
            restart <= 5.e-10 && transport.errors[0] <= 5.e-10 && transport.errors[1] <= 5.e-10,
            "multigroup lifecycle accuracy or conservation");
        require(transport.peak <= 4096 && transport.payload <= 16384, "unbounded remap staging");
    }
};

void evolutionCase(int id, std::string const &mode) {
    auto const sites = d::sites();
    Oracle const ref(id);
    double const end = ref.time;
    auto const stride = ref.stride;
    Token key = 0;
    auto const call = [&](Task task, int cap, fld::GroupGoal goal, std::string const &file = {}) {
        if (task == Task::open || task == Task::load) key = d::nextMeshToken();
        return drive(id, key, cap, goal, task, file);
    };

    Budget control;
    for (int cap : {0, 1, 2}) {
        call(Task::open, cap, {end});
        auto const reports = call(cap ? Task::compare : Task::remember, cap, {end});
        auto const &full = reports[0];
        Budget budget;
        budget.record(reports, ref, true);
        auto const &t = budget.transport;
        std::printf("%s_loop=%zu sites=%zu cap=%d steps=%zu batches=%zu largest=%d changes=%zu "
            "updates=%zu remote=%zu solves=%zu fields=%zu halo=%zu/%zu faces=%zu/%zu tags=%zu/%zu "
            "migration=%zu/%zu/%zu peak=%zu/%zu/%zu residual=%.6g serial=%.6g radiation=%.6g "
            "gas=%.6g drift=%.6Lg\n", id == wallCase ? "wall" : "groups", stride - 1, sites, cap,
            ref.step, full.batches, full.largest,
            full.changes, budget.updates, t.remote, t.solves, budget.peakFields, t.bytes, t.packets,
            t.faces.bytes, t.faces.packets, t.tiles, t.deliveries, t.migration.bytes,
            t.migration.packets, t.migration.donors, t.peak, t.payload, t.capacity,
            t.distributed, ref.residual, t.errors[0], t.errors[1], budget.error);
        std::size_t const interval = id == 2 ? ref.step : 3;
        auto const limit = cap ? std::min<std::size_t>(cap, interval) : interval;
        std::size_t expected = 0;
        for (std::size_t n = 0; n < ref.step; n += interval)
            expected += (std::min(ref.step - n, interval) + limit - 1) / limit;
        require(full.largest == int(limit) && full.batches == expected && full.changes == ref.changes &&
            full.regrids == ref.regrids && budget.updates == ref.updates, "wrong batch schedule");
        if (sites > 1) {
            require(t.remote && t.bytes && t.packets, "expected remote owner work");
            if (id != 2) require(t.solves && t.migration.donors && t.faces.bytes && t.tiles,
                "expected remote transfer and source solves");
        } else require(!t.bytes && !t.faces.bytes && !t.tiles && !t.migration.bytes, "one-site traffic");
        budget.check();
        if (cap) require(control.counts() == budget.counts(), "batch cap altered traffic or storage");
        else control = budget;
        auto const idle = call(Task::compare, cap, {end}).front();
        require(!idle.batches && !idle.regrids && !idle.last && !idle.state.batch.updates,
            "terminal call repeated work");
        call(Task::close, cap, {end});
    }
    if (id == 2) return;

    require(ref.changes >= 2 && ref.step == 9, "missing native two-level trajectory");
    auto const prefix = "multigroup_" + std::to_string(id);
    auto const midFile = prefix + "_mid.h5", dueFile = prefix + "_due.h5";
    Budget split;
    call(Task::open, 0, {end});
    auto const mid = call(Task::evolve, 0, {end, 4});
    split.record(mid, ref, false);
    require(mid[0].state.steps == 4 && mid[0].remaining == 2 && mid[0].changes == 1 &&
        !mid[0].clipped && mid[0].batches == 2, "missed mid-interval stop");
    if (mode == "write") call(Task::save, 0, {end}, midFile);
    call(Task::units, 0, {end}, mode == "local" ? "" : midFile);
    auto const due = call(Task::evolve, 1, {end, 6, true});
    split.record(due, ref, false);
    require(due[0].state.steps == 6 && !due[0].remaining && !due[0].regrids &&
        due[0].batches == 2 && !due[0].clipped, "missed pending phase");
    if (mode == "write") call(Task::save, 1, {end}, dueFile);
    if (mode != "local" && (id == wallCase || id == 1))
        call(Task::wrongBoundary, 1, {end}, dueFile);

    call(Task::units, 1, {end});
    auto const veto = call(Task::veto, 2, {end});
    split.record(veto, ref, false);
    require(!veto[0].remaining && (sites == 1 || split.vetoDonors), "missing remote late veto");
    auto const retry = call(Task::retry, 2, {end, 6});
    split.record(retry, ref, false);
    require(retry[0].changes == 1 && !retry[0].batches && retry[0].remaining == 3 &&
        retry[0].state.time == due[0].state.time, "retry advanced the clock");
    auto const final = call(Task::compare, 2, {end});
    split.record(final, ref, true);
    split.check();
    require(split.counts() == control.counts(), "split run changed accepted work");
    call(Task::close, 0, {end});

    call(Task::open, 0, {end});
    auto const rejected = call(Task::rejectStep, 0, {end});
    require(rejected[0].state.steps == 3 && rejected[0].remaining == 3, "post-migration rollback");
    call(Task::compare, 1, {end});
    call(Task::close, 1, {end});

    Budget resumed;
    std::size_t bytes = 0, packets = 0;
    if (mode != "local") for (bool pending : {false, true}) {
        auto const &file = pending ? dueFile : midFile;
        auto const &saved = (pending ? due : mid).front();
        auto const restore = call(Task::load, 1, {end}, file);
        resumed.record(restore, ref, false);
        bytes += restore[0].io[0];
        packets += restore[0].io[1];
        verifySlices(key, file);
        auto const pause = call(Task::evolve, 1, {end, saved.state.steps, true}).front();
        require(!pause.batches && !pause.regrids && pause.remaining == saved.remaining &&
            pause.state.time == saved.state.time, "restart lost the pending phase");
        auto const result = call(Task::resume, 1, {end});
        resumed.record(result, ref, true);
        require(result[0].batches == ref.step - saved.state.steps &&
            result[0].changes + 1 == ref.changes && result[0].regrids + 1 == ref.regrids,
            "changed-count continuation schedule");
        call(Task::close, 0, {end});
    }
    if (!id && mode != "local") {
        auto const file = prefix + "_limit_" + std::to_string(sites) + ".h5";
        std::filesystem::copy_file(midFile, file, std::filesystem::copy_options::overwrite_existing);
        auto const reserved = std::numeric_limits<std::size_t>::max();
        {
            H5::H5File input(file, H5F_ACC_RDWR);
            auto clock = input.openDataSet("epoch");
            std::array<std::uint64_t, 4> row{};
            clock.read(row.data(), H5::PredType::NATIVE_UINT64);
            row[0] = reserved - 2;
            row[2] = 3 - row[0] % 3;
            clock.write(row.data(), H5::PredType::NATIVE_UINT64);
        }
        call(Task::load, 0, {end}, file);
        call(Task::limit, 0, {end});
        call(Task::save, 0, {end}, file);
        call(Task::close, 0, {end});
        auto const last = call(Task::load, 0, {end}, file).front();
        require(last.state.steps == reserved - 1 && last.remaining == 1, "final epoch restart");
        verifySlices(key, file);
        call(Task::close, 0, {end});
        std::printf("group_guards sites=%zu unit_drift=refused step_limit=%zu\n", sites,
            last.state.steps);
    }
    auto const &t = resumed.transport;
    std::printf("%s_continue=%zu sites=%zu veto=%zu/%zu/%zu after_step_veto=1 "
        "read=%zu/%zu migration=%zu/%zu donors=%zu remote_solves=%zu restart=%.6g "
        "radiation=%.6g heat=%.6g drift=%.6Lg\n", id == wallCase ? "wall" : "groups",
        stride - 1, sites, split.vetoDonors,
        split.transport.vetoBytes, split.transport.vetoPackets, bytes, packets, t.migration.bytes,
        t.migration.packets, t.migration.donors, t.solves, resumed.restart, t.errors[0],
        t.errors[1], resumed.error);
    resumed.check();
    if (sites > 1) require(bytes && packets && t.solves && t.migration.donors, "no remote continuation");
}

void lifecycleTests(std::string const &mode) {
    auto const n = d::sites();
    require((mode == "local" && n == 1) || (mode == "write" && n == 2) ||
        (mode == "read" && (n == 1 || n == 3)), "wrong group lifecycle site count");
    for (int id : {0, 1, 2}) evolutionCase(id, mode);
}

}    // namespace fixture
