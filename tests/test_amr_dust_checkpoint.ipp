// Shares the evolving R4 concentration pair and its independent serial control.
namespace checkpoint_case {

using namespace regrid_case;
using Run = dust::AdaptiveRun;
using IO = dust::DustCheckpoint;
constexpr dust::DustParameters params{{n, 1, 2}, {n, 1, 2}, grain, 1., 1};
constexpr Point old{2, 2, 2}, next{4, 4, 4};
constexpr char before[] = "dust_due.h5", after[] = "dust_regridded.h5", final[] = "dust_final.h5";

auto fresh() {
    auto run = Run::start(params, tagged({0, 4, 0}), tagged(old));
    initialize(run->gas(), true);
    auto &dust = run->leaves();
    for (std::size_t p = 0; p < dust.size(); ++p) {
        if (!dust.owns(p)) continue;
        auto const &[level, box] = dust.region(p);
        forEach(box, [&](Point const &x) { dust.state(p)[box.flatten(x)] = seed(x, level, old, next); });
    }
    return run;
}

void equal(Checks &checks, Run const &a, Run const &b) {
    checks.require(a.steps() == b.steps() && a.pending() == b.pending() &&
        a.changes() == b.changes() && a.gasChanges() == b.gasChanges() &&
        a.parameters().gasInterval == b.parameters().gasInterval &&
        a.parameters().gasThreshold == b.parameters().gasThreshold &&
        a.parameters().signature() == b.parameters().signature(),
        "different checkpoint phase or parameters");
    checks.same(a.time(), b.time());
    auto const mesh = [&](auto const &one, auto const &two) {
        checks.require(one.size() == two.size(), "different patch counts");
        for (std::size_t p = 0; p < std::min(one.size(), two.size()); ++p)
            checks.require(one.region(p).level == two.region(p).level &&
                one.region(p).box == two.region(p).box && one.owner(p) == two.owner(p),
                "different checkpoint mesh");
    };
    mesh(a.gas(), b.gas());
    mesh(a.leaves(), b.leaves());
    auto const u = snapshot(a.gas(), a.leaves()), v = snapshot(b.gas(), b.leaves());
    checks.require(u.size() == v.size(), "different restored field sizes");
    for (std::size_t i = 0; i < std::min(u.size(), v.size()); ++i) checks.same(u[i], v[i]);
}

void payload(Checks &checks, dust::Links const &links, Run const &run,
    dust::CheckpointTraffic const &t, bool writing, bool reversed, bool thermal = false) {
    std::size_t bytes = 0, packets = 0, batches = 0;
    auto const count = [&](auto const &mesh, std::size_t columns, bool gas) {
        auto const writers = d::partition(mesh.layout(), 1, 2, gas);
        std::size_t moved = 0, rows = 0;
        bool send = false;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const owner = mesh.owner(p);
            if (owner != writers[p]) ++moved;
            checks.require(owner == (links.sites == 1 ? 0 : reversed ? 1 - writers[p] : writers[p]),
                "unexpected restart cut");
            for (std::size_t k = 0; k < std::size_t(mesh.region(p).box.volume()); ++k) {
                if (owner && (writing ? owner == links.me : !links.me)) {
                    send = true;
                    bytes += columns * sizeof(double);
                }
                if (++rows % 64 == 0) {
                    ++batches;
                    packets += send;
                    send = false;
                }
            }
        }
        checks.require(rows % 64 != 0, "missing short checkpoint batch");
        ++batches;
        packets += send;
        if (!writing && (reversed || links.sites == 1))
            checks.require(moved && (!reversed || moved == mesh.size()), "no owner change");
    };
    count(run.gas(), 6 * kModeSize<3, Gas::order>, true);
    count(run.leaves(), (4 + thermal) * run.leaves().bins(), false);
    checks.require(t.bytes == bytes && t.packets == packets && t.batches == batches &&
        t.peakRows == 64, "incorrect checkpoint payload or staging bound");
    std::size_t const header = (run.parameters().signature().size() + 7) * sizeof(double);
    std::size_t const geometry = (run.gas().size() + run.leaves().size()) * 4 * sizeof(std::uint16_t);
    auto const metadata = links.me ? 0 : (header + (writing ? 0 : geometry)) * (links.sites - 1);
    checks.require(t.metadata == metadata, "checkpoint metadata payload");
}

// Mutate only this private scratch file. A failed save must leave the
// previous endpoint readable even if the last remote dust row is bad.
void boundaries(Checks &checks, dust::Links const &links, Run &run) {
    constexpr char path[] = "dust_rejection.h5";
    IO::save(links, run, path);
    std::unique_ptr<Run> due;
    IO::restore(links, due, before, params);
    checks.rejects([&] { IO::save(links, links.me ? *due : run, path); });
    auto &dust = run.leaves();
    auto p = dust.size();
    while (p && dust.owner(p - 1) != 1) --p;
    checks.require(p != 0, "missing remote dust owner");
    double original = 0.;
    if (links.me && p) {
        auto &m = dust.state(p - 1).back().momentum[2];
        original = std::exchange(m, std::numeric_limits<double>::quiet_NaN());
    }
    checks.rejects([&] { IO::save(links, run, path); });
    if (links.me && p) dust.state(p - 1).back().momentum[2] = original;
    std::unique_ptr<Run> live;
    IO::restore(links, live, path, params);
    equal(checks, run, *live);
    auto const *previous = live.get();
    auto const modify = [&](auto const &fn) {
        dust::Links::checked([&] {
            if (links.me) return;
            H5::H5File file(path, H5F_ACC_RDWR);
            fn(file);
            file.close();
        });
    };
    auto const reject = [&] {
        checks.rejects([&] { IO::restore(links, live, path, params); });
        checks.require(previous == live.get(), "bad file replaced live run");
        equal(checks, run, *live);
    };
    auto const clock = [&](double steps, double pending) {
        modify([&](H5::H5File &file) {
            std::array<double, 4> const row{steps, interval, pending, 1.};
            file.openDataSet("clock").write(row.data(), H5::PredType::NATIVE_DOUBLE);
        });
    };
    clock(2., 2.);
    reject();
    clock(1., 1.);    // The one due change cannot be both committed and pending.
    reject();
    clock(double(Run::lastStep) + 1., 0.);
    reject();
    clock(double(Run::lastStep), 0.);
    IO::restore(links, live, path, params);
    auto const saved = snapshot(live->gas(), live->leaves());
    auto const g = live->gasStamp(), s = live->dustStamp();
    checks.rejects([&] { live->advance(links, 2 * interval); });
    checks.require(live->steps() == Run::lastStep && !live->pending() && live->changes() == 1 &&
        live->gasStamp() == g && live->dustStamp() == s, "advanced past checkpoint step limit");
    checks.same(live->time(), interval);
    auto const now = snapshot(live->gas(), live->leaves());
    checks.require(saved.size() == now.size(), "clock limit changed field size");
    for (std::size_t i = 0; i < std::min(saved.size(), now.size()); ++i) checks.same(saved[i], now[i]);
    IO::save(links, *live, path);
    IO::restore(links, due, path, params);
    equal(checks, *live, *due);

    // A finite metadata record cannot excuse invalid late field data.
    modify([&](H5::H5File &file) {
        auto data = file.openDataSet("dust_conserved");
        auto space = data.getSpace();
        hsize_t const shape[] = {1, 1}, offset[] = {p * 8 - 1, 3};
        space.selectHyperslab(H5S_SELECT_SET, shape, offset);
        double const bad = std::numeric_limits<double>::infinity();
        data.write(&bad, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, shape), space);
    });
    checks.rejects([&] { IO::restore(links, live, path, params); });
    equal(checks, *live, *due);
    IO::save(links, run, path);
    IO::restore(links, live, path, params);
    equal(checks, *live, run);
}

// Step two is due, but all blocks stay coarse. The revision cannot tell
// a deferred no-op apart from a completed one.
void unchangedLayout(Checks &checks, dust::Links const &links) {
    constexpr char path[] = "dust_unchanged.h5";
    auto settings = params;
    settings.threshold = 10.;
    settings.interval = 2;
    auto const coarse = amr::makeLayout<3>(n, {{}}, tree, 2);
    auto run = Run::start(settings, coarse, coarse);
    initialize(run->gas(), false);
    for (std::size_t p = 0; p < run->leaves().size(); ++p)
        for (auto &u : run->leaves().state(p)) u = initialDust({}, false);
    checks.same(run->advance(links, interval).dt, interval);
    checks.require(!run->pending(), "regrid due too soon");
    IO::save(links, *run, path);
    std::unique_ptr<Run> copy;
    auto incompatible = settings;
    incompatible.threshold *= 2;
    checks.rejects([&] { IO::restore(links, copy, path, incompatible); });
    checks.require(!copy, "published an incompatible first restart");
    IO::restore(links, copy, path, settings);
    equal(checks, *run, *copy);
    checks.same(run->advance(links, 2 * interval).dt, interval);
    IO::save(links, *run, path);
    IO::restore(links, copy, path, settings);
    checks.require(copy->pending() && !copy->changes(), "pending unchanged layout");
    checks.require(!copy->regrid(links).changed() && !copy->pending() && !copy->changes(),
        "unchanged regrid did not clear phase");
    checks.rejects([&] { IO::save(links, links.me ? *copy : *run, path); });
    IO::save(links, *copy, path);
    IO::restore(links, run, path, settings);
    checks.rejects([&] { run->regrid(links); });
    equal(checks, *run, *copy);

    dust::Links::checked([&] {
        if (links.me) return;
        H5::H5File file(path, H5F_ACC_RDWR);
        auto data = file.openDataSet("gas_blocks");
        auto space = data.getSpace();
        hsize_t const shape[] = {1, 1}, offset[] = {0, 1};
        space.selectHyperslab(H5S_SELECT_SET, shape, offset);
        std::uint16_t const bad = 1;   // Unaligned corner.
        data.write(&bad, H5::PredType::NATIVE_UINT16, H5::DataSpace(2, shape), space);
    });
    checks.rejects([&] { IO::restore(links, run, path, settings); });
    equal(checks, *run, *copy);
    IO::save(links, *run, path);
}

void write(Checks &checks, dust::Links const &links) {
    auto run = fresh();
    Reference serial(run->gas().layout(), old, next);
    auto const save = [&](char const *path) {
        auto const t = IO::save(links, *run, path);
        payload(checks, links, *run, t, true, false);
        std::unique_ptr<Run> read;
        auto const r = IO::restore(links, read, path, params);
        payload(checks, links, *read, r, false, false);
        equal(checks, *read, *run);
        if (links.me)
            std::printf("dust write %s step=%zu pending=%d changes=%zu bytes=%zu packets=%zu "
                "batches=%zu peak_rows=%zu\n", path, run->steps(), int(run->pending()),
                run->changes(), t.bytes, t.packets, t.batches, t.peakRows);
    };
    checks.same(run->advance(links, interval).dt, interval);
    serial.advance(checks, 0.);
    serial.compare(checks, run->gas(), run->leaves());
    save(before);
    checks.require(run->regrid(links).changed(), "writer did not regrid");
    serial.change(next);
    serial.compare(checks, run->gas(), run->leaves());
    save(after);
    boundaries(checks, links, *run);
    checks.same(run->advance(links, 2 * interval).dt, interval);
    serial.advance(checks, interval);
    auto const error = serial.compare(checks, run->gas(), run->leaves());
    save(final);
    if (!links.me) std::printf("dust uninterrupted serial_error=%g\n", error);
}

void read(Checks &checks, dust::Links const &links, bool reversed) {
    std::unique_ptr<Run> live;
    IO::restore(links, live, after, params, reversed);
    auto const *previous = live.get();
    auto const saved = snapshot(live->gas(), live->leaves());
    auto const g0 = live->gasStamp(), d0 = live->dustStamp();
    auto const unchanged = [&] {
        checks.require(live.get() == previous && live->gasStamp() == g0 && live->dustStamp() == d0 &&
            !live->pending() && live->changes() == 1 && live->steps() == 1, "partial restart");
        checks.same(live->time(), interval);
        auto const now = snapshot(live->gas(), live->leaves());
        checks.require(now.size() == saved.size(), "partial field replacement");
        for (std::size_t i = 0; i < std::min(saved.size(), now.size()); ++i)
            checks.same(saved[i], now[i]);
    };
    for (int i = 0; i < 5; ++i) {
        auto bad = params;
        if (!i) bad.grain.radius *= 2;
        if (i == 1) bad.grain.materialDensity *= 2;
        if (i == 2) bad.gas.width += 2;
        if (i == 3) bad.interval = 2;
        if (i == 4 && links.me + 1 == links.sites) bad.threshold = .5;
        checks.rejects([&] { IO::restore(links, live, before, bad, reversed); });
        unchanged();
    }
    if (links.sites > 1) {
        checks.rejects([&] { IO::restore(links, live, before, params, bool(links.me)); });
        unchanged();
    }
    int visits = 0;
    checks.rejects([&] {
        IO::restore(links, live, before, params, reversed, [&](Run const &trial, auto const &t) {
            ++visits;
            payload(checks, links, trial, t, false, reversed);
            checks.require(trial.pending() && !trial.changes() && trial.steps() == 1 &&
                trial.gasStamp().id != g0.id && trial.dustStamp().id != d0.id,
                "incomplete restart trial");
            if (links.me + 1 == links.sites) throw std::domain_error("Late restart veto");
        });
    });
    checks.require(visits == 1, "missed final checkpoint vote");
    unchanged();
    std::unique_ptr<Run> expected;
    IO::restore(links, expected, final, params, reversed);
    auto const finish = [&] {
        checks.require(!live->pending() && live->changes() == 1 && live->steps() == 1,
            "wrong completed regrid phase");
        checks.rejects([&] { live->regrid(links); });
        auto const result = live->advance(links, 2 * interval);
        checks.same(result.dt, interval);
        checks.require(live->pending() && live->steps() == 2, "missing next phase");
        equal(checks, *live, *expected);
        return result;
    };
    finish();    // Rejected replacement left the old plans usable.
    auto const t = IO::restore(links, live, before, params, reversed);
    payload(checks, links, *live, t, false, reversed);
    checks.rejects([&] { live->advance(links, 2 * interval); });
    checks.rejects([&] {
        live->regrid(links, [&](auto const &, auto const &, auto const &) {
            if (links.me + 1 == links.sites) throw std::domain_error("Restart regrid veto");
        });
    });
    checks.require(live->pending() && !live->changes(), "lost the pending regrid");
    auto const move = live->regrid(links).dust;
    checks.require(move.changed && live->dustStamp().revision == 1, "missing restart adaptation");
    auto const step = finish();
    IO::restore(links, live, after, params, reversed);
    finish();
    std::vector<std::vector<double>> totals(links.sites);
    for (auto n : {move.migrated, move.splitParents, move.transfer.bytes, move.transfer.packets,
             step.gas.bytes, step.gas.packets, step.dust.bytes, step.dust.packets,
             step.drag.bytes, step.drag.packets})
        totals[0].push_back(double(n));
    auto rows = d::exchange(std::move(totals));
    if (links.me) return;
    auto &v = rows.front();
    auto const route = routing(old, next, links.sites);
    for (std::size_t i = 1; i < rows.size(); ++i)
        for (std::size_t j = 0; j < v.size(); ++j) v[j] += rows[i][j];
    checks.require(v[0] == route.moved && v[1] == route.splits &&
        v[2] == route.rows * 4 * sizeof(double) && v[3] == route.peers.size(), "wrong migration");
    for (double value : v)
        checks.require(links.sites == 1 ? value == 0 : value > 0, "restart remote activity");
    std::printf("dust restart 2->%zu reversed=%d due+completed late_veto retry "
        "bytes=%zu packets=%zu metadata=%zu batches=%zu peak_rows=%zu "
        "migrated=%.0f split=%.0f remap=%.0f/%.0f gas=%.0f/%.0f dust=%.0f/%.0f drag=%.0f/%.0f\n",
        links.sites, int(reversed), t.bytes, t.packets, t.metadata, t.batches, t.peakRows,
        v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9]);
}

#include "test_amr_dust_joint.ipp"

using BinOrder = std::array<std::size_t, 3>;

auto reordered(dust::DustParameters cfg, BinOrder order) {
    auto const table = cfg.grains();
    cfg.grain = table[order[0]];
    cfg.additionalGrains = {table[order[1]], table[order[2]]};
    return cfg;
}

// Check the requested slots directly, independently of any round trip
// through the writer. Include the thermal field even in the cold case.
void checkBins(Checks &checks, Run const &trial, Run const &source, BinOrder order) {
    checks.require(trial.parameters().signature() == reordered(source.parameters(), order).signature(),
        "wrong restored grain table");
    auto const &mesh = trial.leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const a = mesh.state(p), b = source.leaves().state(p);
        checks.require(a.size() == b.size(), "different dust ownership");
        for (std::size_t i = 0; i < std::min(a.size(), b.size()); i += order.size())
            for (std::size_t k = 0; k < order.size(); ++k) {
                auto const &u = a[i + k], &v = b[i + order[k]];
                checks.same(u.rho, v.rho);
                checks.same(u.thermal, v.thermal);
                for (int d = 0; d < 3; ++d) checks.same(u.momentum[d], v.momentum[d]);
            }
    }
}

void repeatedGrains(Checks &checks, dust::Links const &links, Run const &source) {
    // Keep distinct populations and edit only a separate scratch header.
    constexpr char path[] = "dust_bin_keys.h5";
    IO::save(links, source, path);
    auto const replace = [&](auto const &values) {
        dust::Links::checked([&] {
            if (links.me) return;
            H5::H5File file(path, H5F_ACC_RDWR);
            file.openDataSet("gas_dust_rk_v4").write(values.data(), H5::PredType::NATIVE_DOUBLE);
        });
    };
    auto cfg = source.parameters();
    cfg.additionalGrains[0] = {cfg.grain.radius, 2. * cfg.grain.materialDensity};
    cfg.additionalGrains[1] = cfg.grain;
    replace(cfg.signature());
    auto const order = links.me ? BinOrder{0, 2, 1} : BinOrder{1, 0, 2};
    auto const target = reordered(cfg, order);
    std::unique_ptr<Run> original, live;
    IO::restore(links, original, path, cfg);
    IO::restore(links, live, path, target);
    checkBins(checks, *live, *original, order);
    auto const *previous = live.get();
    auto bad = target;
    bad.additionalGrains.back() = target.grain;
    checks.rejects([&] { IO::restore(links, live, path, bad); });
    auto invalid = cfg.signature();
    invalid.back() = std::numeric_limits<double>::quiet_NaN();
    replace(invalid);
    checks.rejects([&] { IO::restore(links, live, path, target); });
    checks.require(live.get() == previous, "malformed grains replaced live state");
    checkBins(checks, *live, *original, order);
    replace(cfg.signature());
    IO::restore(links, live, path, target);
    checkBins(checks, *live, *original, order);

    // The two equal definitions carry distinct densities and temperatures.
    // Match them by occurrence through migration, halo exchange and recoil.
    auto const common = original->regrid(links).dust;
    auto const mixed = live->regrid(links).dust;
    checks.require(common.changed && mixed.changed && common.transfer.bytes == mixed.transfer.bytes &&
        common.transfer.packets == mixed.transfer.packets, "duplicate grain remap traffic");
    checkBins(checks, *live, *original, order);
    checks.same(original->advance(links, 2 * interval).dt, interval);
    checks.same(live->advance(links, 2 * interval).dt, interval);
    checkBins(checks, *live, *original, order);
    constexpr char back[] = "dust_bin_keys_back.h5";
    IO::save(links, *live, back);
    IO::restore(links, live, back, cfg);
    equal(checks, *original, *live);
    std::printf("grain duplicates owner=%zu remap=%zu/%zu migrated=%zu split=%zu\n",
        links.me, mixed.transfer.bytes, mixed.transfer.packets, mixed.migrated, mixed.splitParents);
}

// Split each seed into three bins. No individual density reaches the
// threshold, but their sum must trigger the same moving refinement.
void multigrain(Checks &checks, dust::Links const &links, int mode) {
    constexpr char due[] = "dust_bins_due.h5", end[] = "dust_bins_end.h5";
    constexpr char cold[] = "dust_bins_cold.h5";
    constexpr std::array fractions{.5, .375, .125};
    BinOrder order{0, 1, 2};
    bool const writing = mode == 1, reversed = mode == 3;
    auto cfg = joint_case::settings;
    cfg.additionalGrains = {{.0001, 3.}, {.012, 1.}};
    std::unique_ptr<Run> run;
    if (writing) {
        auto bad = cfg;
        if (links.me) bad.additionalGrains.pop_back();
        checks.rejects([&] { Run::start(bad, tagged({0, 4, 0}), tagged(old)); });
        bad = cfg;
        bad.additionalGrains.back().radius = 0.;
        checks.rejects([&] { Run::start(bad, tagged({0, 4, 0}), tagged(old)); });
        auto const start = [&](BinOrder slots) {
            auto seedRun = Run::start(reordered(cfg, slots), tagged({0, 4, 0}), tagged(old));
            joint_case::peak(seedRun->gas());
            auto &mesh = seedRun->leaves();
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                if (!mesh.owns(p)) continue;
                auto const &[level, box] = mesh.region(p);
                forEach(box, [&](Point const &x) {
                    auto const base = seed(x, level, old, next);
                    auto cell = mesh.cell(p, box.flatten(x));
                    for (std::size_t k = 0; k < fractions.size(); ++k) {
                        auto &u = cell[k];
                        u.rho = base.rho * fractions[slots[k]];
                        for (int j = 0; j < 3; ++j)
                            u.momentum[j] = base.momentum[j] * fractions[slots[k]];
                    }
                });
            }
            checks.same(seedRun->advance(links, interval).dt, interval);
            return seedRun;
        };
        run = start(order);
        auto &mesh = run->leaves();
        // First exercise the legacy v3 file, then set a distinct specific
        // energy per bin and carry it through restart, regrid and transport.
        auto const v3 = IO::save(links, *run, cold);
        payload(checks, links, *run, v3, true, false);
        std::unique_ptr<Run> copy;
        IO::restore(links, copy, cold, cfg);
        equal(checks, *run, *copy);
        // Fresh mixed orders must match the common-order solve before
        // and after saving in the console's non-identity order.
        auto const slots = links.me ? BinOrder{1, 0, 2} : BinOrder{2, 0, 1};
        copy = start(slots);
        checkBins(checks, *copy, *run, slots);
        constexpr char mixed[] = "dust_bins_mixed.h5";
        auto const other = IO::save(links, *copy, mixed);
        payload(checks, links, *copy, other, true, false);
        IO::restore(links, copy, mixed, cfg);
        equal(checks, *run, *copy);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const states = mesh.state(p);
            for (std::size_t i = 0; i < states.size(); ++i)
                states[i].thermal = std::ldexp(states[i].rho, int(i % mesh.bins()) - 1);
        }
        auto const t = IO::save(links, *run, due);
        payload(checks, links, *run, t, true, false, true);
        IO::restore(links, copy, due, cfg);
        equal(checks, *run, *copy);
        repeatedGrains(checks, links, *run);
    } else {
        std::unique_ptr<Run> reference;
        std::array<int, 2> cases{};
        for (bool thermal : {false, true}) {
            auto const *path = thermal ? due : cold;
            IO::restore(links, reference, path, cfg, reversed);
            do {
                auto local = order;
                if (links.me) std::rotate(local.begin(), local.begin() + 1, local.end());
                auto const t = IO::restore(links, run, path, reordered(cfg, local), reversed);
                payload(checks, links, *run, t, false, reversed, thermal);
                checkBins(checks, *run, *reference, local);
                ++cases[thermal];
            } while (std::next_permutation(order.begin(), order.end()));
            checks.require(cases[thermal] == 6, "missed a grain permutation");
        }
        // Both continuations rotate the embedded first bin. They use
        // opposite cycles, so a reversed permutation cannot slip through.
        order = reversed && !links.me ? BinOrder{1, 2, 0} : BinOrder{2, 0, 1};
        auto const requested = reordered(cfg, order);
        auto const *previous = run.get();
        if (links.sites > 1) {
            auto different = requested;
            if (links.me) different.additionalGrains.back().materialDensity *= 2.;
            checks.rejects([&] { IO::restore(links, run, due, different, reversed); });
            if (links.me) different.additionalGrains.pop_back();
            checks.rejects([&] { IO::restore(links, run, due, different, reversed); });
        }
        auto bad = requested;
        bad.grain.radius = std::nextafter(bad.grain.radius, 0.);
        checks.rejects([&] { IO::restore(links, run, due, bad, reversed); });
        bad = requested;
        bad.threshold *= 2.;
        checks.rejects([&] { IO::restore(links, run, due, bad, reversed); });
        bad = requested;
        bad.additionalGrains.pop_back();
        checks.rejects([&] { IO::restore(links, run, due, bad, reversed); });
        checks.rejects([&] { IO::restore(links, run, due, joint_case::settings, reversed); });
        checks.rejects([&] { IO::restore(links, run, joint_case::due, cfg, reversed); });
        int visits = 0;
        checks.rejects([&] {
            IO::restore(links, run, due, requested, reversed, [&](Run const &trial, auto const &) {
                ++visits;
                checkBins(checks, trial, *reference, order);
                if (links.me + 1 == links.sites) throw std::domain_error("Reordered restart veto");
            });
        });
        checks.require(visits == 1 && run.get() == previous, "bad grain restart publication");
        checkBins(checks, *run, *reference, links.me ? BinOrder{1, 0, 2} : BinOrder{2, 1, 0});
        auto const t = IO::restore(links, run, due, requested, reversed);
        checkBins(checks, *run, *reference, order);
        if (!links.me)
            std::printf("grain restart sites=%zu reversed=%d v3=%d v4=%d bytes=%zu packets=%zu "
                        "metadata=%zu peak=%zu\n", links.sites, int(reversed), cases[0], cases[1],
                t.bytes, t.packets, t.metadata, t.peakRows);
    }
    auto const masses = [&] {
        std::array<long double, fractions.size()> sum{};
        auto const &mesh = run->leaves();
        checks.require(mesh.bins() == fractions.size(), "lost grain bins");
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &[level, box] = mesh.region(p);
            long double const width = n * amr::refinementPower(level);
            long double const volume = 1 / (width * width * width);
            forEach(box, [&](Point const &x) {
                auto const cell = mesh.cell(p, box.flatten(x));
                for (std::size_t k = 0; k < sum.size(); ++k) {
                    sum[order[k]] += volume * cell[k].rho;
                    checks.same(cell[k].thermal, std::ldexp(cell[k].rho, int(order[k]) - 1));
                }
            });
        }
        return sum;
    };
    auto const first = masses();
    auto const move = run->regrid(links);
    auto const expectedLayout = tagged(next);
    auto const &layout = run->leaves().layout();
    checks.require(move.gas.changed && move.dust.changed &&
        std::equal(layout.begin(), layout.end(), expectedLayout.begin(), expectedLayout.end(),
            [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }),
        "lost multigrain adaptation");
    checks.same(run->advance(links, 2 * interval).dt, interval);
    auto const last = masses();
    std::vector<std::vector<double>> totals(links.sites);
    for (std::size_t k = 0; k < first.size(); ++k)
        totals[0].push_back(double(last[k] - first[k]));
    auto const rows = d::exchange(std::move(totals));
    if (!links.me) {
        for (std::size_t k = 0; k < first.size(); ++k) {
            double residual = 0;
            for (auto const &row : rows) residual += row[k];
            checks.require(std::abs(residual) < 2.e-15, "changed mass in a dust bin");
        }
    }
    if (writing) IO::save(links, *run, end);
    else {
        std::unique_ptr<Run> expected;
        IO::restore(links, expected, end, cfg, reversed);
        checkBins(checks, *run, *expected, order);
        auto const *path = reversed ? "dust_bins_back_two.h5" : "dust_bins_back_one.h5";
        IO::save(links, *run, path);
        IO::restore(links, run, path, cfg, reversed);
        equal(checks, *run, *expected);
    }
}

void run(Checks &checks, dust::Links const &links, int mode) {
    globalOptions.amr.ratio = 3;
    checks.require(mode >= 1 && mode <= 3 && links.sites == (mode == 2 ? 1 : 2),
        "wrong checkpoint mode or locality count");
    if (mode == 1) {
        write(checks, links);
        unchangedLayout(checks, links);
    } else read(checks, links, mode == 3);
    joint_case::exercise(checks, links, mode);
    multigrain(checks, links, mode);
}

}    // namespace checkpoint_case
