// Keep the original four-band pointwise failure visible in adaptiveTests.
// Here the serial reference uses 1e-14 throughout, independently of the
// measured range, iteration budget and preconditioner on the owners.
namespace fixture {

enum class AccuracyOp { open, advance, save, mismatch, restore, negative, close };

struct AccuracyCase {
    Adaptive const p{1, false};
    bool smooth, controlled;

    fld::GroupAccuracy policy() const {
        return controlled ? fld::GroupAccuracy{5.e-10, smooth ? 32. : 8.} : fld::GroupAccuracy{};
    }

    void operator()(int l, Point const &x, std::span<double> row) const {
        if (smooth) p.physics(l, x, row);
        else p(l, x, row);
    }
};

// The largest band is on the first owner and the smallest on the
// last. Thermal energy is deliberately outside the radiation range.
void measuredChecks(AccuracyCase const &test) {
    auto const &p = test.p;
    auto const mesh = p.start();
    auto const medium = p.physics.medium();
    constexpr auto automatic = fld::GroupAccuracy::measured(5.e-10);
    bool const last = d::rank() + 1 == d::sites();
    auto const seed = [&](int, Point const &x, std::span<double> row) {
        for (int g = 0; g < 4; ++g) row[g] = 0x1p-15;
        if (x == Point{0, 0, 0}) row[0] = 896. * 0x1p-24;
        if (x == Point{7, 7, 7}) row[2] = 0x1p-24;
        row.back() = heat;
    };
    for (double low : {0., 0x1p-60}) {
        fld::GroupOwner owner(mesh, width, 1., medium, [&](int l, auto x, auto row) {
            seed(l, x, row);
            if (last) row[2] = low;
        }, {}, automatic);
        Snapshot before;
        before.remember(owner);
        bool caught = false;
        try {
            owner.advance(p.dt, 1);
        } catch (std::runtime_error const &e) {
            caught = std::string(e.what()) == (low ? "FLD measured pointwise budget below working precision" :
                "FLD pointwise check requires positive input");
        }
        bool const valid = caught && before.matches(owner) && !owner.haloBytes();
        require(!d::maximum({double(!valid), 0., 0., 0.})[0], "invalid measured input reached diffusion");
    }

    fld::GroupBatch actual;
    {
        Fields accepted;
        {
            fld::GroupOwner measured(mesh, width, 1., medium, seed, {}, automatic);
            actual = measured.advance(p.dt, 1);
            accepted.assign(measured.values().begin(), measured.values().end());
        }
        {
            fld::GroupOwner fixed(mesh, width, 1., medium, seed, {}, {automatic.relative, 896.});
            auto const control = fixed.advance(p.dt, 1);
            bool const equal = actual.peakContrast == 896. && actual.pointwiseEstimate <= automatic.relative &&
                std::abs(actual.tightestTolerance / fixed.solverTolerance() - 1.) <=
                    2 * std::numeric_limits<double>::epsilon() &&
                actual.diffusion.cycles == control.diffusion.cycles && actual.haloBytes == control.haloBytes &&
                actual.haloPackets == control.haloPackets && identical(accepted, fixed.values());
            require(!d::maximum({double(!equal), 0., 0., 0.})[0], "measured contrast changed matching fixed solve");
        }
        // The input vote must still propagate a single invalid step and
        // disagreeing but individually valid field counts to every owner.
        fld::Composite rows(mesh, width, 1., true);
        Fields extinction(4, 1.);
        require(rejected([&] { rows.advance(accepted, extinction, last ? -1. : 1.); }),
            "invalid step on one owner accepted");
        if (d::sites() > 1) {
            if (last) {
                extinction.resize(3);
                accepted.resize(accepted.size() / 5 * 4);
            }
            require(rejected([&] { rows.advance(accepted, extinction, 1.); }), "mismatched field counts accepted");
        }
    }

    // Only one owner has any rows. A common near-underflow scale must
    // cancel in the ratio. This purely scattering solve needs no heat vote.
    auto scattering = medium;
    std::array<radiation::FrequencyGroup, 2> const bands{{
        {p.physics.temperature, 0., 1.}, {std::numeric_limits<double>::infinity(), 0., 1.}}};
    scattering.bands = bands;
    fld::Layout const single{{0, amr::Region<3>(width)}};
    fld::GroupOwner tiny(single, width, 1., scattering, [](int, auto, auto row) {
        row[0] = 0x1p-1020;
        row[1] = 0x1p-1019;
        row[2] = heat;
    }, controls, automatic);
    auto const uniform = tiny.advance(p.dt, 1);
    require(uniform.peakContrast == 2. && uniform.tightestTolerance == controls.tolerance &&
        uniform.diffusion.cycles == 0 && !uniform.haloBytes, "uniform measured solve on empty owners");
    if (!d::rank()) std::printf("measured sites=%zu contrast=%.9g tolerance=%.9g cycles=%zu "
        "fixed=exact zero=refused precision=refused tiny=accepted\n", d::sites(),
        actual.peakContrast, actual.tightestTolerance, actual.diffusion.cycles);
}

void accuracyFailures(AccuracyCase const &test) {
    auto const &p = test.p;
    auto const mesh = p.start();
    auto const medium = p.physics.medium();
    bool const last = d::rank() + 1 == d::sites();
    auto const badSetup = [&](fld::GroupAccuracy policy) {
        return rejected([&] {
            fld::GroupOwner invalid(mesh, width, 1., medium, std::cref(test), {}, policy);
        });
    };
    require(badSetup({-1., 1.}) && badSetup({.5, .75}) && badSetup(fld::GroupAccuracy::measured(0.)) &&
        badSetup({std::numeric_limits<double>::quiet_NaN(), 8.}) &&
        badSetup({1.e-20, 1.}), "invalid pointwise setup");
    if (d::sites() > 1)
        require(badSetup({5.e-10, last ? 4. : 8.}), "inconsistent pointwise setup");

    for (bool zero : {true, false}) {
        // Depress the uncoupled third band. A contrast forecast of one
        // leaves the nominal tolerance active on the root grid.
        auto const initial = [&](int l, Point const &x, auto row) {
            test(l, x, row);
            if (!zero) row[2] = 0x1p-24;
            else if (last) row[2] = 0.;
        };
        fld::GroupOwner owner(mesh, width, 1., medium, initial, {}, {5.e-10, 1.});
        Snapshot old;
        old.remember(owner);
        bool caught = false;
        try {
            owner.advance(p.dt, 1);
        } catch (std::runtime_error const &e) {
            caught = std::string(e.what()) == (zero ? "FLD pointwise check requires positive input" :
                "FLD pointwise budget exceeded");
        }
        require(caught && old.matches(owner), "pointwise rejection or rollback");
        if (!zero) {
            // With the observed input contrast of 896, a conservative
            // forecast accepts the original step from identical data.
            fld::GroupOwner planned(mesh, width, 1., medium, initial, {}, {5.e-10, 1024.});
            require(identical(planned.values(), owner.values()), "retry inputs differ");
            auto const full = planned.advance(p.dt, 1);
            require(planned.steps() == 1 && planned.time() == p.dt && full.pointwiseEstimate <= 5.e-10,
                "pointwise forecast retry");
            // Also exercise the rejected owner itself. Keep the initial
            // defect below the strict budget even without a PCG correction.
            double const dt = std::ldexp(p.dt, -40);
            auto const retry = owner.advance(dt, 1);
            require(owner.steps() == 1 && owner.time() == dt && retry.pointwiseEstimate <= 5.e-10,
                "pointwise retry");
            if (!d::rank()) std::printf("accuracy_negative sites=%zu zero=rejected budget=rejected "
                "rollback=exact full_retry=%.9g small_retry=%.9g\n", d::sites(),
                full.pointwiseEstimate, retry.pointwiseEstimate);
        }
    }
}

struct AccuracyReport {
    Report state;
    double estimate = 0., tolerance = 0.;
    std::size_t checkpoint = 0;
    void serialize(auto &ar, unsigned) { ar & state & estimate & tolerance & checkpoint; }
};

AccuracyReport accuracyOwner(Token key, Token next, AccuracyOp op, bool smooth, bool enabled) {
    AccuracyCase const test{.smooth = smooth, .controlled = enabled};
    auto const &p = test.p;
    auto &slot = fld::groupOwners();
    AccuracyReport out;
    auto &r = out.state;
    auto const policy = test.policy();
    std::string const file = "multigroup_accuracy.h5";
    if (op == AccuracyOp::negative) {
        accuracyFailures(test);
        measuredChecks(test);
        return out;
    }
    if (op == AccuracyOp::close) {
        slot.close(key);
        return out;
    }
    if (op == AccuracyOp::open) {
        slot.open(key, std::make_unique<fld::GroupOwner>(p.start(), width, 1.,
            p.physics.medium(), std::cref(test), p.options, policy));
    } else if (op == AccuracyOp::save) {
        out.checkpoint = FileIO::save(key, file).bytes;
    } else if (op == AccuracyOp::mismatch) {
        auto const setup = slot.get(key).setup();
        auto wrong = setup;
        if (d::rank() + 1 == d::sites()) wrong.accuracy.contrast *= 2.;
        auto const stamp = slot.stamp();
        Snapshot saved;
        saved.remember(slot.get(key));
        require(rejected([&] { FileIO::load(key, next, wrong, file, 1.); }) &&
            slot.stamp() == stamp && saved.matches(slot.get(key)), "accepted changed pointwise policy");
    } else if (op == AccuracyOp::restore) {
        slot.close(key);
        fld::GroupSetup const setup{width, 1., p.physics.medium(), p.options, policy};
        out.checkpoint = FileIO::load(0, next, setup, file, 1.).bytes;
        key = next;
    } else {
        auto &owner = slot.get(key);
        out.tolerance = owner.solverTolerance();
        try {
            r.batch = owner.advance(p.dt, owner.steps() == 6 ? 1 : period);
        } catch (std::exception const &e) {
            if (!d::rank()) std::fprintf(stderr, "accuracy smooth=%d step=%zu pcg=%.9g: %s\n",
                int(smooth), owner.steps(), out.tolerance, e.what());
            throw;
        }
        out.estimate = r.batch.pointwiseEstimate;
        r.before = owner.localEnergy();
        if (!owner.untilRegrid()) {
            r.grid = fld::adaptGroups(key, next);
            if (r.grid.changed) key = next;
        }
    }
    auto const &owner = slot.get(key);
    auto const actual = owner.setup().accuracy;
    r.ok = actual.relative == policy.relative && actual.contrast == policy.contrast;
    r.cells = owner.cells();
    r.steps = owner.steps();
    r.time = owner.time();
    r.energy = owner.localEnergy();
    return out;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::accuracyOwner, testGroupAccuracy_action);

namespace fixture {

void accuracyRun(bool smooth, bool enabled, std::string const &mode) {
    AccuracyCase const test{.smooth = smooth, .controlled = enabled};
    auto const &p = test.p;
    Token key = d::nextMeshToken();
    Evidence evidence;
    auto mesh = p.start();
    auto reference = seed(mesh, 5, test);
    std::size_t cycles = 0, io = 0;
    double bound = 0., minTolerance = 1.;
    auto const run = [&](AccuracyOp op, std::size_t steps = 0) {
        auto const next = d::nextMeshToken();
        auto const &targets = d::workerTargets();
        std::vector<hpx::future<AccuracyReport>> futures;
        for (std::size_t i = 1; i < targets.size(); ++i)
            futures.push_back(hpx::async<testGroupAccuracy_action>(targets[i], key, next, op, smooth, enabled));
        std::vector<Report> reports;
        long double sum = 0.;
        for (std::size_t i = 0; i < targets.size(); ++i) {
            auto const a = i ? futures[i - 1].get() : accuracyOwner(key, next, op, smooth, enabled);
            auto const &r = a.state;
            double clock = 0.;
            for (std::size_t n = 0; n < steps; ++n) clock += p.dt;
            require(r.ok && r.steps == steps && r.time == clock, "lost clock or settings");
            if (op == AccuracyOp::advance) {
                require(r.batch.diffusion.relativeResidual <= a.tolerance &&
                    a.estimate <= test.policy().relative, "unverified accuracy step");
                evidence.record(r, i > 0);
                sum += r.energy;
                minTolerance = std::min(minTolerance, a.tolerance);
                bound = std::max(bound, a.estimate);
                if (!i) cycles += r.batch.diffusion.cycles;
            } else if (op == AccuracyOp::open) evidence.initial += r.energy;
            if (!i) io += a.checkpoint;
            reports.push_back(r);
        }
        if (op == AccuracyOp::advance) {
            if (reports.front().grid.changed) {
                ++evidence.changes;
                key = next;
            }
            evidence.drift = std::max(evidence.drift, std::abs(sum / evidence.initial - 1.L));
        } else if (op == AccuracyOp::restore) key = next;
        if (op == AccuracyOp::advance || op == AccuracyOp::restore)
            evidence.compare(key, mesh, reference, 5, reports);
    };
    if (!smooth && enabled && mode == "local") run(AccuracyOp::negative);
    run(AccuracyOp::open);
    for (int step : {2, 4, 6, 7}) {
        auto opts = p.options;
        opts.tolerance = 1.e-14;
        advanceNative(p.physics, mesh, reference, p.dt, step == 7 ? 1 : period, opts);
        if (step < 7) fld::adapt(mesh, reference, width, 5);
        run(AccuracyOp::advance, step);
        if (!smooth && enabled && step == 4 && mode != "local") {
            if (mode == "write") run(AccuracyOp::save, step);
            run(AccuracyOp::mismatch, step);
            run(AccuracyOp::restore, step);
        }
    }
    run(AccuracyOp::close);
    auto const &e = evidence;
    std::printf("accuracy_case=%s sites=%zu enabled=%d restart=%d pcg=%.9g residual=%.9g estimate=%.9g "
        "radiation=%.9g heat=%.9g drift=%.6Lg cycles=%zu changes=%zu halo=%zu/%zu "
        "migration=%zu/%zu checkpoint=%zu remote=%zu\n",
        smooth ? "smooth" : "spike", d::sites(), int(enabled), int(!smooth && mode != "local"),
        minTolerance, e.distributed,
        bound, e.errors[0], e.errors[1], e.drift, cycles, e.changes, e.bytes, e.packets,
        e.migration.bytes, e.migration.packets, io, e.remote);
    require(cycles && e.drift <= 1.e-10 && e.errors[0] <= 5.e-10 && e.errors[1] <= 5.e-10,
        "accuracy trajectory missed tight serial control");
    require(enabled ? bound > 0. : bound == 0., "missing accuracy diagnostics");
    if (!smooth) require(e.changes == 2 && (d::sites() == 1 || e.migration.donors), "missing migration");
    if (d::sites() > 1) require(e.remote && e.bytes && e.packets, "no remote accuracy work");
}

void accuracyTests(std::string const &mode) {
    accuracyRun(false, true, "local");
    if (mode != "local") accuracyRun(false, true, mode);
    accuracyRun(true, false, mode);
    accuracyRun(true, true, mode);
}

}    // namespace fixture
