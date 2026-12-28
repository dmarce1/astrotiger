// Included by the checkpoint fixture. A displaced gas density peak
// independently triggers a jump between blocks while dust changes tags.
namespace joint_case {

constexpr dust::DustParameters settings{{n, 1, 2}, {n, 1, 2}, grain, 1., 1, .2, 1};
constexpr char due[] = "joint_due.h5", done[] = "joint_applied.h5", end[] = "joint_end.h5";

void peak(Gas &gas) {
    initialize(gas, false);
    Point const center{3, 3, 3};
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p) || gas.region(p).level) continue;
        auto const &box = gas.region(p).box;
        if (!box.contains(center)) continue;
        auto const i = box.flatten(center);
        auto &u = gas.state(p);
        u[3][0][i] = 3.;
        for (int j = 0; j < 3; ++j) {
            u[j][0][i] = 3. * gasV[j];
            u[4][0][i] += .5 * gasV[j] * gasV[j];
        }
    }
}

auto initial(dust::DustParameters cfg) {
    auto run = Run::start(cfg, tagged({0, 4, 0}), tagged(old));
    peak(run->gas());
    auto &mesh = run->leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const &[level, box] = mesh.region(p);
        forEach(box, [&](Point const &x) { mesh.state(p)[box.flatten(x)] = seed(x, level, old, next); });
    }
    return run;
}

// Separate budgets prevent a gas error from canceling a dust error.
// Density, three momenta and total gas energy or dust kinetic energy.
auto integrals(Run const &run) {
    std::array<long double, 10> sum{};
    auto const &gas = run.gas();
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        long double const width = n * amr::refinementPower(gas.region(p).level);
        auto const &u = gas.state(p);
        for (int f = 0; f < 5; ++f)
            for (double x : u[f][0]) sum[f] += x / (width * width * width);
    }
    auto const &mesh = run.leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        long double const width = n * amr::refinementPower(mesh.region(p).level);
        long double const volume = 1 / (width * width * width);
        for (auto const &u : mesh.state(p)) {
            sum[8] += volume * u.rho;
            if (!u.rho) continue;
            for (int j = 0; j < 3; ++j) {
                long double const m = u.momentum[j];
                sum[5 + j] += volume * m;
                sum[9] += .5L * volume * m * m / u.rho;
            }
        }
    }
    return sum;
}

// Independent, test-only donor enumeration. Projecting a single old
// coarse cell to many children must not send that cell twice to a peer.
void routes(Checks &checks, dust::Links const &links, Gas const &oldGas,
    Gas const &newGas, dust::GasRegrid const &move) {
    std::set<std::array<std::size_t, 3>> sends, receives;
    std::set<std::size_t> destinations;
    forEach(amr::Region<3>(n * amr::refinementRatio()), [&](Point const &x) {
        auto const a = oldGas.locateCell(1, x);
        auto const b = newGas.locateCell(1, x);
        auto const from = oldGas.owner(a.patch), to = newGas.owner(b.patch);
        if (from == to) return;
        if (from == links.me) {
            sends.insert({to, std::size_t(a.patch), std::size_t(a.index)});
            destinations.insert(to);
        }
        if (to == links.me) receives.insert({from, std::size_t(a.patch), std::size_t(a.index)});
    });
    checks.require(move.sendRows == sends.size() && move.receiveRows == receives.size() &&
        move.transfer.packets == destinations.size() &&
        move.transfer.bytes == sends.size() * 6 * kModeSize<3, Gas::order> * sizeof(double),
        "gas projection wire budget");
}

// Both candidates and the replacement overlap plan are complete at the
// veto. Reading the old and the accepted files provides unvetoed controls.
void veto(Checks &checks, dust::Links const &links, Run &run, bool reversed) {
    std::unique_ptr<Run> control;
    IO::restore(links, control, due, settings, reversed);
    auto const g = run.gasStamp(), s = run.dustStamp();
    auto const *a = &run.gas();
    auto const *b = &run.leaves();
    auto const updates = a->lastCellUpdates();
    int votes = 0;
    checks.rejects([&] {
        run.regrid(links, [&](auto const &gas, auto const &leaves, auto const &report) {
            ++votes;
            checks.require(&gas != a && &leaves != b && report.dust.changed && report.gas.changed,
                "joint veto preceded a remap");
            routes(checks, links, *a, gas, report.gas);
            if (links.me + 1 == links.sites) throw std::domain_error("Joint remap veto");
        });
    });
    checks.require(votes == 1 && g == run.gasStamp() && s == run.dustStamp() &&
        &run.gas() == a && &run.leaves() == b && updates == run.gas().lastCellUpdates(),
        "joint veto changed accepted owners");
    equal(checks, run, *control);
    checks.rejects([&] { run.advance(links, 2 * interval); });
}

// Change only the due endpoint. Then take a real step with the original
// partner and the newly projected mesh. Both clocks must keep their phase.
void schedules(Checks &checks, dust::Links const &links) {
    for (bool gas : {false, true}) {
        auto cfg = settings;
        if (gas) cfg.interval = 2;
        else cfg.gasInterval = 2;
        auto run = initial(cfg);
        run->advance(links, interval);
        auto const g = run->gasStamp(), s = run->dustStamp();
        auto const *fixedGas = &run->gas();
        auto const *fixedDust = &run->leaves();
        auto const report = run->regrid(links);
        checks.require(report.gas.changed == gas && report.dust.changed != gas &&
            (gas ? run->dustStamp() == s && &run->leaves() == fixedDust :
                   run->gasStamp() == g && &run->gas() == fixedGas),
            "independent cadence changed wrong layout");
        constexpr char path[] = "joint_schedules.h5";
        IO::save(links, *run, path);
        std::unique_ptr<Run> restored;
        IO::restore(links, restored, path, cfg);
        equal(checks, *run, *restored);
        checks.same(run->advance(links, 2 * interval).dt, interval);
        restored->advance(links, 2 * interval);
        equal(checks, *run, *restored);
        checks.require(run->pending() && run->gasChanges() == std::size_t(gas) &&
            run->changes() == std::size_t(!gas), "lost independent regrid count");
    }
}

constexpr char malformed[] = "joint_bad_node.h5";

// Preserve every mean. An excessive first nonconstant density mode on
// one writer-0 patch will give the reversed reader a negative DG node.
void corrupt(Checks &checks, dust::Links const &links, Run &run) {
    auto &gas = run.gas();
    std::size_t p = 0;
    while (p < gas.size() && gas.owner(p) != 0) ++p;
    checks.require(p < gas.size(), "missing gas writer");
    if (p == gas.size()) return;
    constexpr double bad = 1.e6;
    double value = 0;
    if (!links.me) value = std::exchange(gas.state(p)[3][1][0], bad);
    checks.rejects([&] { IO::save(links, run, done); });
    if (!links.me) gas.state(p)[3][1][0] = value;
    IO::save(links, run, malformed);
    dust::Links::checked([&] {
        if (links.me) return;
        H5::H5File file(malformed, H5F_ACC_RDWR);
        auto data = file.openDataSet("gas_modes");
        auto space = data.getSpace();
        hsize_t const shape[] = {1, 1}, offset[] = {p * 8, 3 * kModeSize<3, Gas::order> + 1};
        space.selectHyperslab(H5S_SELECT_SET, shape, offset);
        data.write(&bad, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, shape), space);
    });
}

void rejectNode(Checks &checks, dust::Links const &links, std::unique_ptr<Run> &run, bool reversed) {
    auto const *ptr = run.get();
    auto const g = run->gasStamp(), s = run->dustStamp();
    bool visited = false;
    try {
        IO::restore(links, run, malformed, settings, reversed,
            [&](auto const &, auto const &) { visited = true; });
        checks.require(false, "invalid DG node accepted");
    } catch (std::runtime_error const &ex) {
        bool const receiver = links.me + 1 == links.sites;
        checks.require(std::string(ex.what()) == (receiver ?
            "Inadmissible hydro node in checkpoint" : "Dust step rejected by another owner"),
            "wrong owner diagnosed invalid DG node");
    }
    checks.require(!visited && ptr == run.get() && g == run->gasStamp() &&
        s == run->dustStamp(), "published invalid node");
}

void exercise(Checks &checks, dust::Links const &links, int mode) {
    bool const writing = mode == 1, reversed = mode == 3;
    std::unique_ptr<Run> run;
    if (writing) {
        run = initial(settings);
        checks.same(run->advance(links, interval).dt, interval);
        IO::save(links, *run, due);
    } else {
        for (int i = 0; i < 3; ++i) {
            auto bad = i == 0 ? params : settings;
            if (i == 1) bad.gasThreshold = .1;
            if (i == 2) bad.gasInterval = 2;
            checks.rejects([&] { IO::restore(links, run, due, bad, reversed); });
            checks.require(!run, "accepted mismatched gas regrid settings");
        }
        auto const t = IO::restore(links, run, due, settings, reversed);
        payload(checks, links, *run, t, false, reversed);
    }
    Reference serial(tagged({0, 4, 0}), old, next);
    peak(serial.gas());
    serial.advance(checks, 0.);
    double error = serial.compare(checks, run->gas(), run->leaves());
    auto const start = integrals(*run);
    long double const loss = serial.change(next);
    checks.require(serial.gas().adapt(settings.gasThreshold), "missing serial gas adaptation");
    if (!writing) veto(checks, links, *run, reversed);
    auto const move = run->regrid(links, [&](Gas const &gas, auto const &, auto const &report) {
        routes(checks, links, run->gas(), gas, report.gas);
    });
    checks.require(move.gas.changed && move.dust.changed && run->gasChanges() == 1 &&
        run->changes() == 1 && !run->pending() &&
        run->gasStamp().revision == 1 && run->dustStamp().revision == 1, "missing joint remap");
    error = std::max(error, serial.compare(checks, run->gas(), run->leaves()));
    auto const finish = integrals(*run);
    if (writing) {
        IO::save(links, *run, done);
        corrupt(checks, links, *run);
    } else {
        rejectNode(checks, links, run, reversed);
        std::unique_ptr<Run> expected;
        IO::restore(links, expected, done, settings, reversed);
        equal(checks, *run, *expected);
    }
    auto const step = run->advance(links, 2 * interval);
    checks.same(step.dt, interval);
    serial.advance(checks, interval);
    error = std::max(error, serial.compare(checks, run->gas(), run->leaves()));
    if (writing) IO::save(links, *run, end);
    else {
        std::unique_ptr<Run> expected;
        IO::restore(links, expected, end, settings, reversed);
        equal(checks, *run, *expected);
        IO::restore(links, run, done, settings, reversed);
        checks.require(!run->pending() && run->changes() == 1 && run->gasChanges() == 1,
            "lost completed joint regrid");
        checks.rejects([&] { run->regrid(links); });
        run->advance(links, 2 * interval);
        equal(checks, *run, *expected);
    }
    if (writing) schedules(checks, links);
    auto const &a = move.gas;
    auto const &b = move.dust;
    std::vector<std::vector<double>> totals(links.sites);
    auto &row = totals[0];
    for (int f = 0; f < 10; ++f) row.push_back(double(finish[f] - start[f]));
    for (auto k : {a.refined, a.coarsened, a.migrated, a.splitParents,
             a.halos.bytes, a.halos.packets, a.marks.bytes, a.marks.packets,
             a.transfer.bytes, a.transfer.packets, a.repair.bytes, a.repair.packets,
             a.sendRows, a.receiveRows, b.migrated, b.splitParents, b.transfer.bytes,
             b.transfer.packets, step.drag.gasFiner, step.drag.dustFiner, step.drag.bytes,
             step.drag.packets, b.marks.bytes, b.marks.packets}) row.push_back(double(k));
    row.push_back(error);
    row.push_back(double(a.sendRows + a.receiveRows));
    auto rows = d::exchange(std::move(totals));
    if (links.me) return;
    auto &v = rows.front();
    for (std::size_t i = 1; i < rows.size(); ++i) {
        for (int j = 0; j < 34; ++j) v[j] += rows[i][j];
        for (int j : {34, 35}) v[j] = std::max(v[j], rows[i][j]);
    }
    checks.require(v[10] == 32 && v[11] == 8 && v[22] == v[23], "missing gas regrid");
    if (links.sites == 1) {
        for (int j = 12; j < 34; ++j) checks.require(!v[j], "one-site remap traffic");
    } else {
        for (int j = 12; j < 34; ++j)
            if (j != 20 && j != 21) checks.require(v[j] > 0, "missing remote joint work");
    }
    double residual = 0;
    for (int f = 0; f < 9; ++f) residual = std::max(residual, std::abs(v[f]));
    checks.require(residual < 2.e-15 && loss > 0 && v[9] < 0 &&
        std::abs(v[9] + loss) < 2.e-15 && std::abs(v[4] + v[9] + loss) < 2.e-15,
        "joint conservation or mixing");
    std::printf("joint mode=%d gas refined/coarsened/moved/split=%.0f/%.0f/%.0f/%.0f "
        "halos=%.0f/%.0f marks=%.0f/%.0f projection=%.0f/%.0f repair=%.0f/%.0f "
        "sent/recv=%.0f/%.0f dust moved/split=%.0f/%.0f transfer=%.0f/%.0f "
        "fine_gas/dust=%.0f/%.0f drag=%.0f/%.0f dust_marks=%.0f/%.0f "
        "serial=%g peak_rows=%.0f residual=%g dK=%.15g variance=%.15Lg\n",
        mode, v[10], v[11], v[12], v[13], v[14], v[15], v[16], v[17], v[18], v[19],
        v[20], v[21], v[22], v[23], v[24], v[25], v[26], v[27], v[28], v[29], v[30],
        v[31], v[32], v[33], v[34], v[35], residual, v[9], loss);
}

}    // namespace joint_case
