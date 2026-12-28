// Ratio-three periodic contact with a displaced pressureless peak.
// Included by slip.cpp to share the HPX launch and budget checks.
namespace seam {

constexpr int ratio = 3;
constexpr double finish = .26;
constexpr dust::DustParameters settings{{n, 1, 2}, {n, 1, 2}, {.003, 2.}, .1495, 4, .095, 3};

auto start() {
    auto const uniform = amr::makeLayout<3>(n, {}, amr::LayoutMode::octree, 2);
    auto run = Run::start(settings, uniform, uniform);
    auto &gas = run->gas();
    initialize(gas);
    auto &dust = run->leaves();
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const &box = gas.region(p).box;
        forEach(box, [&](Point const &x) {
            auto const i = box.flatten(x);
            if (gas.owns(p)) {
                auto &u = gas.state(p);
                double const rho = x == Point{3, 3, n - 1} ? 1.16 : 1.;
                u[3][0][i] = rho;
                u[2][0][i] = .5 * rho;
                u[4][0][i] = .015 + .125 * rho;
            }
            if (dust.owns(p)) {
                double const rho = x == Point{1, 1, n - 1} ? .16 : x == Point{1, 1, 0} ? .147 : .1;
                dust.state(p)[i] = {rho, {0., 0., .525 * rho}};
            }
        });
    }
    return run;
}

#include "seam_control.ipp"

constexpr std::size_t gasStep = 21, dustStep = 32;
constexpr char gasDue[] = "seam_gas_due.h5", gasDone[] = "seam_gas_done.h5";
constexpr char dustDue[] = "seam_dust_due.h5", dustDone[] = "seam_dust_done.h5";
constexpr char finalFile[] = "seam_end.h5";

struct Trial {
    dust::Traffic payload;
    std::size_t extra = 0, live = 0;
};

// Logical state bytes on this owner. Include the accepted fields once,
// then only the replacement field. Exclude routing and solver scratch.
Trial measure(Run const &run, Gas const &gas, dust::LeafMesh const &mesh,
    dust::JointRegrid const &move) {
    auto const bytes = [](auto const &m, std::size_t stride) {
        std::size_t cells = 0;
        for (std::size_t p = 0; p < m.size(); ++p)
            if (m.owns(p)) cells += m.region(p).box.volume();
        return cells * stride * sizeof(double);
    };
    constexpr auto modes = 6 * kModeSize<3, Gas::order>;
    bool const replaceGas = run.steps() == gasStep;
    require(move.gas.changed == replaceGas && move.dust.changed == !replaceGas &&
        (&gas != &run.gas()) == replaceGas && (&mesh != &run.leaves()) == !replaceGas,
        "Replaced the wrong field during independent adaptation");
    auto const extra = replaceGas ? bytes(gas, modes) : bytes(mesh, 4);
    return {Ledger::payload(move), extra, bytes(run.gas(), modes) + bytes(run.leaves(), 4) + extra};
}

Trial reject(Links const &links, Run &run, char const *path) {
    auto const g = run.gasStamp(), d = run.dustStamp();
    auto const *gas = &run.gas();
    auto const *leaves = &run.leaves();
    auto const work = gas->lastCellUpdates();
    auto const phases = gas->lastFineSteps();
    Trial trial;
    bool staged = false, rejected = false;
    try {
        run.regrid(links, [&](auto const &a, auto const &b, auto const &move) {
            trial = measure(run, a, b, move);
            staged = true;
            if (links.me + 1 == links.sites)
                throw std::domain_error("Last owner veto after seam projection");
        });
    } catch (std::exception const &) {
        rejected = true;
    }
    Links::checked([&] {
        require(staged && rejected && run.pending() && gas == &run.gas() &&
            leaves == &run.leaves() && run.gasStamp() == g && run.dustStamp() == d &&
            gas->lastCellUpdates() == work && gas->lastFineSteps() == phases,
            "Partial seam remap publication");
    });
    compare(links, run, path);
    return trial;
}

struct Checks {
    Ledger ledger;
    dust::Traffic failed;
    std::size_t extra = 0, live = 0, retries = 0, controls = 0;
    int gasMoves = 0, dustMoves = 0;
    long double flux = 0, expectedLoss = 0;
    double error = 0;
    bool forward = true;

    void step(Links const &links, Run &run, bool reference) {
        Slice const before(run.leaves());
        forward &= before.forward;
        double const next = std::min(finish, run.time() + .005);
        std::unique_ptr<Oracle> local;
        if (reference && (run.steps() + 1 == gasStep || run.steps() + 1 == dustStep))
            local = std::make_unique<Oracle>(run, next);
        double const dt = ledger.advance(links, run, next);
        flux += dt * before.rate;
        if (local) {
            same(local->dt, dt);
            error = std::max(error, local->check(run));
            ++controls;
        }
    }

    void regrid(Links const &links, Run &run, bool write, bool restart) {
        bool const gas = run.steps() == gasStep;
        bool const special = gas || run.steps() == dustStep;
        auto const *before = gas ? gasDue : dustDue;
        auto const *after = gas ? gasDone : dustDone;
        bool const retry = special && restart;
        Trial old, accepted;
        if (special) {
            if (write) ledger.record(IO::save(links, run, before));
            else if (retry) old = reject(links, run, before);
            else compare(links, run, before);
        }
        auto const r = run.regrid(links, [&](auto const &a, auto const &b, auto const &move) {
            if (links.sites == 1 && move.dust.changed)
                expectedLoss += variance(run.leaves(), b);
            if (special) accepted = measure(run, a, b, move);
        });
        ledger.record(run, r);
        if (r.changed() && links.sites > 1) {
            auto const moved = d::maximum({double(r.gas.migrated), double(r.dust.migrated), 0., 0.});
            gasMoves += moved[0] > 0;
            dustMoves += moved[1] > 0;
        }
        if (retry) {
            Links::checked([&] {
                require(r.changed() && old.extra == accepted.extra && old.live == accepted.live &&
                    old.payload.bytes == accepted.payload.bytes &&
                    old.payload.packets == accepted.payload.packets,
                    "Different candidate footprint or traffic on retry");
            });
            ++retries;
            extra = std::max(extra, old.extra);
            live = std::max(live, old.live);
            Ledger::add(failed, old.payload);
        }
        if (special) {
            if (write) ledger.record(IO::save(links, run, after));
            else compare(links, run, after);
        }
    }
};

// One diagnostic row per site. Compare physical totals and activity,
// without collecting owner fields or summing replicated layout counts.
void report(Links const &links, Run const &run, Checks const &c, Slice const &initial,
    std::array<double, 2> gasStart, bool restart) {
    auto const gasEnd = gasPeak(run.gas());
    auto const &l = c.ledger;
    auto const &u = l.current;
    auto const &v = l.start;
    Slice const last(run.leaves());
    enum Column {
        Mg, Md, Px, Py, Pz, Energy, Fv, Loss, Drag, Dm, Flux, GasWork, DustWork,
        GasMoved, DustMoved, GasFine, DustFine, Subfaces, GasBytes, GasPackets,
        DustBytes, DustPackets, DragBytes, DragPackets, GridBytes, GridPackets,
        FailedBytes, FailedPackets, IoBytes, IoPackets, Metadata, Extra, Live,
        StartLow, StartHigh, EndLow, EndHigh, GasLow, GasHigh, GasEndLow, GasEndHigh, Count
    };
    std::vector<std::vector<double>> rows(links.sites);
    rows[0] = {double(u.gas), double(u.dust), double(u.pg[0] + u.pd[0]),
        double(u.pg[1] + u.pd[1]), double(u.pg[2] + u.pd[2]),
        double(u.energy - v.energy + (u.kinetic - v.kinetic)), double(l.transport),
        double(l.remap), double(l.drag), double(last.mass - initial.mass), double(c.flux),
        double(l.gasUpdates), double(l.dustUpdates), double(l.gasMoved), double(l.dustMoved),
        double(l.gasFiner), double(l.dustFiner), double(l.subfaces),
        double(l.gas.bytes), double(l.gas.packets), double(l.dust.bytes), double(l.dust.packets),
        double(l.source.bytes), double(l.source.packets), double(l.grid.bytes), double(l.grid.packets),
        double(c.failed.bytes), double(c.failed.packets), double(l.file.bytes), double(l.file.packets),
        double(l.metadata), double(c.extra), double(c.live), initial.peak[0], initial.peak[1],
        last.peak[0], last.peak[1], gasStart[0], gasStart[1], gasEnd[0], gasEnd[1]};
    Links::checked([&] {
        require(c.forward && last.forward && run.time() == finish && !run.pending() &&
            run.gasChanges() >= 2 && run.changes() >= 3 && c.retries == (restart ? 2 : 0),
            "Incomplete periodic seam trajectory");
    });
    auto const all = d::exchange(std::move(rows));
    Links::checked([&] {
        if (links.me) return;
        std::array<double, Count> x{};
        for (auto const &row : all) {
            require(row.size() == Count && row[DustWork] > 0, "Idle owner in seam case");
            for (int i = 0; i < Extra; ++i) x[i] += row[i];
            for (int i = Extra; i < Count; ++i) x[i] = std::max(x[i], row[i]);
        }

        constexpr double cells = n * n * n;
        constexpr double mg = 1. + .16 / cells, md = .1 + (.06 + .047) / cells;
        double const dp = std::hypot(x[Px], x[Py], x[Pz] - (.5 * mg + .525 * md));
        double const residual = x[Energy] + x[Fv] + x[Loss];
        std::printf("seam sites=%zu start=%zu steps=%zu time=%g changes=%zu/%zu migrations=%d/%d "
                    "moved=%.0f/%.0f finer=%.0f/%.0f subfaces=%.0f updates=%.0f/%.0f "
                    "gas=%.0f/%.0f dust=%.0f/%.0f drag=%.0f/%.0f remap=%.0f/%.0f "
                    "vetoes=%zu failed=%.0f/%.0f extra=%.0f live=%.0f io=%.0f/%.0f metadata=%.0f "
                    "peak=%.8g/%.8g->%.8g/%.8g gas_peak=%.8g/%.8g->%.8g/%.8g "
                    "flux=%g balance=%g oracle=%zu maxerr=%g "
                    "dm=%g/%g dp=%g fv_loss=%g collapse=%g variance=%Lg dE=%g drag_err=%g\n",
            links.sites, restart ? gasStep : std::size_t(0), run.steps(), run.time(),
            run.gasChanges(), run.changes(), c.gasMoves, c.dustMoves, x[GasMoved], x[DustMoved],
            x[GasFine], x[DustFine], x[Subfaces], x[GasWork], x[DustWork],
            x[GasBytes], x[GasPackets], x[DustBytes], x[DustPackets], x[DragBytes], x[DragPackets],
            x[GridBytes], x[GridPackets], c.retries, x[FailedBytes], x[FailedPackets],
            x[Extra], x[Live], x[IoBytes], x[IoPackets], x[Metadata],
            x[StartLow], x[StartHigh], x[EndLow], x[EndHigh],
            x[GasLow], x[GasHigh], x[GasEndLow], x[GasEndHigh], x[Flux], x[Dm] - x[Flux],
            c.controls, c.error, x[Mg] - mg, x[Md] - md, dp, x[Fv], x[Loss], c.expectedLoss,
            residual, x[Drag]);
        require(x[StartHigh] > x[StartLow] && x[EndLow] > x[EndHigh] &&
            x[GasHigh] > x[GasLow] && x[GasEndLow] > x[GasEndHigh] &&
            x[Flux] > 0 && std::abs(x[Dm] - x[Flux]) < 1.e-14, "Incorrect periodic transport");
        require(std::abs(x[Mg] - mg) < 1.e-12 && std::abs(x[Md] - md) < 1.e-12 &&
            dp < 1.e-12 && std::abs(residual) < 1.e-13 && std::abs(x[Drag]) < 1.e-13 &&
            x[Fv] > 0 && x[Loss] > 0, "Seam conservation or mixing error");
        if (links.sites == 1) {
            require(c.controls == (restart ? 0 : 2) && c.expectedLoss > 0 &&
                std::abs(l.remap - c.expectedLoss) < 1.e-17L, "Incorrect collapse loss");
            for (int i = GasMoved; i < Extra; ++i) require(x[i] == 0, "Serial network traffic");
        } else {
            require(c.gasMoves >= (restart ? 1 : 2) && c.dustMoves >= 2 &&
                x[GasFine] > 0 && x[DustFine] > 0 && x[Subfaces] > 0,
                "Insufficient remote work on seam");
            for (int i = GasBytes; i < FailedBytes; ++i) require(x[i] > 0, "Missing owner traffic");
            if (restart)
                require(x[FailedBytes] > 0 && x[FailedPackets] > 0 &&
                    x[Live] > x[Extra] && x[Extra] > 0, "Missing retry cost");
        }
    });
}

void trajectory(Links const &links, bool write, bool restart) {
    Checks checks;
    std::unique_ptr<Run> run;
    if (restart) {
        checks.ledger.record(IO::restore(links, run, gasDue, settings));
        require(run->pending() && run->steps() == gasStep &&
            settings.gasDue(gasStep) && !settings.dustDue(gasStep), "Wrong restart phase");
        checkPlacement(*run);
    } else run = start();

    Slice const initial(run->leaves());
    auto const gasStart = gasPeak(run->gas());
    checks.ledger.start = checks.ledger.current = totals(*run);
    while (true) {
        if (run->pending()) checks.regrid(links, *run, write, restart);
        if (run->time() == finish) break;
        checks.step(links, *run, links.sites == 1 && !restart);
    }
    if (write) checks.ledger.record(IO::save(links, *run, finalFile));
    else compare(links, *run, finalFile);
    report(links, *run, checks, initial, gasStart, restart);
}

void exercise(Links const &links, std::string const &mode) {
    globalOptions.amr.ratio = ratio;
    require((mode == "SeamWrite" && links.sites == 2) ||
        (mode == "SeamOne" && links.sites == 1) ||
        (mode == "SeamThree" && links.sites == 3), "Invalid seam case");
    trajectory(links, links.sites == 2, false);
    if (links.sites != 2) trajectory(links, false, true);
}

}    // namespace seam
