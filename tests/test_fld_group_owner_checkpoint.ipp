// Only the test retains local snapshots of an uninterrupted run at the
// destination count. The full serial oracle never reads the checkpoint.
namespace fixture {

using FileIO = fld::GroupCheckpoint;
using Counts = std::array<std::size_t, 7>;
enum class Op {
    open, close, advance, adapt, remember, verify, overrun, save, load,
    collision, corrupt, disabled, pressure, coupling, edge, tolerance, past, veto, replay, stale
};

struct Scenario {
    Adaptive const p;
    std::vector<radiation::FrequencyGroup> wide;
    explicit Scenario(int id) : p(id, true) {
        globalOptions.amr.regridInterval = id == 1 ? 1 : 2;
        if (id == 2) {
            auto &a = globalOptions.amr;
            a.ratio = 2;
            for (int i = 1; i <= 20; ++i)
                wide.push_back({i == 20 ? std::numeric_limits<double>::infinity() :
                    i * p.physics.temperature, 0., double(i)});
        }
    }

    fld::Layout start() const {
        if (p.id == 2) return fld::initialLayout(width);
        return amr::makeLayout<3>(width, {{Point{4, 4, 4}}}, amr::LayoutMode::octree, 2);
    }

    void operator()(int level, Point const &x, std::span<double> row) const {
        if (p.id == 2) {
            // Uniform, distinct energies (one dark band), spatially
            // varying gas. Heat must not trigger a spurious refinement.
            for (std::size_t i = 0; i + 1 < row.size(); ++i) row[i] = double(i) * 0x1p-20;
            row.back() = heat * (1 + x[0] + 8 * x[1] + 64 * x[2]);
            return;
        }
        // Uniform radiation gives a partition-independent first step.
        // Material exchange creates a jump on the already mixed grid.
        for (std::size_t i = 0; i + 1 < row.size(); ++i)
            row[i] = background * p.physics.spectrum.fractions[i];
        row.back() = level == 1 && x == Point{8, 8, 8} ? 5 * heat : heat;
    }
};

struct Snapshot {
    fld::Layout layout;
    Fields field;
    double time;
    std::size_t step;
    int remaining;

    void remember(fld::GroupOwner const &s) {
        layout = s.layout();
        field.assign(s.values().begin(), s.values().end());
        time = s.time();
        step = s.steps();
        remaining = s.untilRegrid();
    }

    bool matches(fld::GroupOwner const &s) const {
        return same(layout, s.layout()) && identical(field, s.values()) &&
            time == s.time() && step == s.steps() && remaining == s.untilRegrid();
    }
};

struct FileReport {
    Counts io{};
    Report state;
    double minPressure = std::numeric_limits<double>::max(), maxPressure = 0.;

    void serialize(auto &ar, unsigned) {
        ar & io & state & minPressure & maxPressure;
    }
};

FileReport fileOwner(int id, Token key, Token next, Op op, std::string const &path, int index) {
    static std::array<Snapshot, 5> saved;
    auto &slot = fld::groupOwners();
    bool const last = d::rank() + 1 == d::sites();
    Scenario const s(id);
    auto const &p = s.p;
    fld::GroupSetup setup{width, 1., p.physics.medium(), p.options};
    if (!s.wide.empty()) setup.medium.bands = s.wide;
    auto const stamp = slot.stamp();
    FileReport r;
    auto &state = r.state;
    if (op == Op::open) {
        slot.open(key, std::make_unique<fld::GroupOwner>(
            s.start(), width, 1., setup.medium, std::cref(s), setup.options));
    } else if (op == Op::close) {
        if (last && next) slot.prepare(key, next);
        slot.close(key);
        if (!next) saved = {};
        return r;
    } else if (op == Op::advance) state.batch = slot.get(key).advance(p.dt, 1);
    else if (op == Op::adapt) {
        state.grid = fld::adaptGroups(key, next);
        if (state.grid.changed) key = next;
    } else if (op == Op::remember) saved.at(index).remember(slot.get(key));
    else if (op == Op::verify)
        require(saved.at(index).matches(slot.get(key)), "restart differs from uninterrupted run");
    else if (op == Op::overrun) {
        auto &owner = slot.get(key);
        require(rejected([&] { owner.advance(p.dt, owner.untilRegrid() + 1); }) &&
            saved.at(index).matches(owner), "skipped restored synchronization");
    } else {
        auto bands = s.wide.empty() ? p.physics.spectrum.bands : s.wide;
        if (op == Op::coupling && last) {
            ++bands[1].absorption;
            --bands[1].scattering;
        }
        if (op == Op::edge && last) bands[0].upper *= .875;
        setup.medium.bands = bands;
        if (op == Op::disabled && last) globalOptions.amr.distributed = false;
        if (op == Op::pressure && last) setup.medium.gamma += .01;
        if (op == Op::tolerance && last) setup.options.tolerance *= 2;
        if (op == Op::stale && last) slot.prepare(key, next);
        double const stop = op == Op::past && last ? 0. : 1.;
        bool reviewed = false;
        auto const perform = [&] {
            fld::GroupStream stats;
            if (op == Op::save || op == Op::collision) stats = FileIO::save(key, path);
            else stats = FileIO::load(key, next, setup, path, stop, [&](auto const &candidate) {
                reviewed = true;
                return !(op == Op::veto && last) && candidate.fields() == bands.size() + 1;
            });
            r.io = {stats.bytes, stats.packets, stats.blocks, stats.peakRows, stats.peakValues,
                stats.metadataBytes, stats.metadataPackets};
        };
        if (op != Op::save && op != Op::load) {
            bool const failed = rejected(perform);
            if (op == Op::disabled) globalOptions.amr.distributed = true;
            require(failed && slot.key() == key && stamp == slot.stamp() &&
                (!key || saved.back().matches(slot.get(key))), "partial checkpoint replacement");
            if (op == Op::coupling)
                require(bands[1].extinction() == p.physics.spectrum.bands[1].extinction(), "bad opacity test");
            if (op == Op::veto) require(reviewed, "veto did not see rebuilt candidate");
            if (op == Op::corrupt) require(!reviewed, "corruption passed validation");
            return r;
        }
        perform();
        if (op == Op::load) key = next;
    }

    auto const &owner = slot.get(key);
    auto const values = owner.values();
    auto const stride = owner.fields();
    double const factor = owner.setup().medium.gamma - 1.;
    for (std::size_t i = stride - 1; i < values.size(); i += stride) {
        double const pressure = factor * values[i];
        require(std::isfinite(pressure) && pressure > 0., "invalid restart gas pressure");
        r.minPressure = std::min(r.minPressure, pressure);
        r.maxPressure = std::max(r.maxPressure, pressure);
    }
    state.cells = owner.cells();
    state.energy = owner.localEnergy();
    state.time = owner.time();
    state.steps = owner.steps();
    return r;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::fileOwner, groupFileOwner_action);

namespace fixture {

auto fileCall(int id, Token key, Token next, Op op, std::string const &path = {}, int index = 0) {
    auto const &sites = d::workerTargets();
    std::vector<hpx::future<FileReport>> futures;
    for (std::size_t i = 1; i < sites.size(); ++i)
        futures.push_back(hpx::async<groupFileOwner_action>(sites[i], id, key, next, op, path, index));
    std::vector<FileReport> reports(d::sites());
    std::exception_ptr failure;
    for (std::size_t i = 0; i < reports.size(); ++i) {
        try {
            reports[i] = i ? futures[i - 1].get() : fileOwner(id, key, next, op, path, index);
            require(reports[i].io == reports.front().io, "checkpoint counts disagree");
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    return reports;
}

enum class Damage { heat, band, phase, chunk, bypass, spectrum };

void corrupt(std::string const &path, Damage op) {
    H5::H5File file(path, H5F_ACC_RDWR);
    if (op == Damage::phase) {
        auto clock = file.openDataSet("epoch");
        std::array<std::uint64_t, 4> values;
        clock.read(values.data(), H5::PredType::NATIVE_UINT64);
        values[2] = 17;
        clock.write(values.data(), H5::PredType::NATIVE_UINT64);
        return;
    }
    if (op == Damage::spectrum) {
        auto bands = file.openDataSet("bands");
        auto space = bands.getSpace();
        hsize_t const start[]{1, 1}, count[]{1, 2};
        space.selectHyperslab(H5S_SELECT_SET, count, start);
        H5::DataSpace const mem(2, count);
        double pair[2];
        bands.read(pair, H5::PredType::NATIVE_DOUBLE, mem, space);
        ++pair[0];
        --pair[1];
        bands.write(pair, H5::PredType::NATIVE_DOUBLE, mem, space);
        return;
    }
    auto data = file.openDataSet("band_energy_heat");
    auto space = data.getSpace();
    hsize_t dims[2]{};
    require(space.getSimpleExtentDims(dims) == 2 && dims[0] > 2 * FileIO::blockRows &&
        dims[1] > 2, "bad checkpoint shape");
    if (op == Damage::band || op == Damage::heat) {
        // HDF5 recomputes a valid checksum for the unphysical final row.
        hsize_t const first[]{dims[0] - 1, dims[1] - (op == Damage::heat ? 1 : 2)}, one[]{1, 1};
        space.selectHyperslab(H5S_SELECT_SET, one, first);
        double const invalid = op == Damage::band ? -1. : 0.;
        data.write(&invalid, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, one), space);
        return;
    }
#if H5_VERSION_GE(1, 10, 5)
    // Rewrite the very last chunk outside the normal filter pipeline.
    // Either preserve its stale checksum or bypass the filter altogether.
    hsize_t const origin[]{(dims[0] - 1) / FileIO::blockRows * FileIO::blockRows, 0};
    hsize_t bytes = 0;
    require(H5Dget_chunk_storage_size(data.getId(), origin, &bytes) >= 0 && bytes > 4,
        "missing final chunk");
    std::vector<unsigned char> buffer(bytes);
    std::uint32_t skipped = 0;
    require(H5Dread_chunk(data.getId(), H5P_DEFAULT, origin, &skipped, buffer.data()) >= 0 &&
        !skipped, "unprotected source chunk");
    if (op == Damage::chunk) buffer[0] ^= 1;
    else {
        skipped = 1;
        bytes -= 4;
    }
    require(H5Dwrite_chunk(data.getId(), H5P_DEFAULT, skipped, origin, bytes, buffer.data()) >= 0,
        "failed to damage final chunk");
#endif
}

void restartCase(int id, bool writer) {
    auto const sites = d::sites();
    Scenario const s(id);
    auto const &p = s.p;
    auto const stride = p.physics.spectrum.bands.size() + 1;
    std::string const prefix = "group_fld_" + std::to_string(id);
    auto const primary = prefix + "_two.h5", adapted = prefix + "_after.h5";
    auto const local = prefix + "_" + std::to_string(sites);
    auto const bad = local + "_invalid.h5", evolved = local + "_diffused.h5";
    Token key = d::nextMeshToken();
    auto mesh = s.start();
    auto reference = seed(mesh, stride, s);
    Evidence error;
    std::size_t step = 0, remote = 0, moved = 0, packets = 0, bytes = 0;
    double time = 0., minPressure = 1.e30, maxPressure = 0., pressureError = 0.;
    long double initial = 0., drift = 0.;
    auto const inspect = [&](auto const &results, bool control) {
        std::vector<Report> reports;
        long double energy = 0.;
        double lo = std::numeric_limits<double>::max(), hi = 0.;
        for (std::size_t i = 0; i < results.size(); ++i) {
            auto const &r = results[i];
            auto const &s = r.state;
            energy += s.energy;
            lo = std::min(lo, r.minPressure);
            hi = std::max(hi, r.maxPressure);
            if (control) {
                require(s.steps == step && s.time == time, "serial clock mismatch");
                reports.push_back(s);
            } else {
                if (i) remote += s.batch.materialSolves;
                moved += s.grid.migration.donors;
                packets += s.batch.haloPackets;
                bytes += s.batch.haloBytes;
            }
            error.distributed = std::max(error.distributed, s.batch.diffusion.relativeResidual);
        }
        if (!initial) initial = energy;
        drift = std::max(drift, std::abs(energy - initial) / initial);
        minPressure = std::min(minPressure, lo);
        maxPressure = std::max(maxPressure, hi);
        if (control) {
            error.compare(key, mesh, reference, stride, reports);
            double refLo = std::numeric_limits<double>::max(), refHi = 0.;
            for (std::size_t i = stride - 1; i < reference.size(); i += stride) {
                double const pressure = (gammaGas - 1.) * reference[i];
                refLo = std::min(refLo, pressure);
                refHi = std::max(refHi, pressure);
            }
            pressureError = std::max({pressureError, std::abs(lo - refLo) / refLo,
                std::abs(hi - refHi) / refHi});
        }
    };
    auto const advance = [&](bool control) {
        auto const results = fileCall(id, key, 0, Op::advance);
        if (control) {
            ++step;
            time += p.dt;
            error.serial = std::max(error.serial, advanceNative(p.physics, mesh, reference,
                p.dt, 1, p.options));
        }
        inspect(results, control);
    };
    auto const adapt = [&](bool control, bool first) {
        auto const next = d::nextMeshToken();
        auto const results = fileCall(id, key, next, Op::adapt);
        bool const changed = results[0].state.grid.changed;
        require(changed || !first, "expected a changed mixed mesh");
        for (auto const &r : results) require(r.state.grid.changed == changed, "regrid disagreement");
        if (changed) key = next;
        if (control) require(changed == fld::adapt(mesh, reference, width, stride), "wrong mesh change");
        inspect(results, control);
    };
    auto const snapshot = [&](bool control, int index) {
        fileCall(id, key, 0, control ? Op::remember : Op::verify, {}, index);
    };
    auto const save = [&](std::string const &path) {
        return fileCall(id, key, 0, Op::save, path).front().io;
    };
    auto const load = [&](std::string const &path, int index) {
        auto const next = d::nextMeshToken();
        auto results = fileCall(id, key, next, Op::load, path);
        key = next;
        snapshot(false, index);
        fileCall(id, key, 0, Op::overrun, {}, index);
        inspect(results, false);
        auto const &io = results.front().io;
        require(io[2] >= 3 && io[3] == FileIO::blockRows && io[4] == io[3] * stride, "unbounded rows");
        require(sites == 1 ? !io[0] && !io[1] && !io[5] && !io[6] :
            io[0] && io[1] && io[5] && io[6], "checkpoint payload mismatch");
        return io;
    };
    auto const firstRegrid = [&](bool control) {
        if (!id) advance(control);
        adapt(control, true);
        snapshot(control, 1);
    };
    auto const finish = [&](bool control) {
        if (!id) advance(control);
        adapt(control, false);
        snapshot(control, 3);
        advance(control);
        snapshot(control, 4);
    };
    inspect(fileCall(id, key, 0, Op::open), true);
    advance(true);
    snapshot(true, 0);
    Counts written{};
    if (writer) written = save(primary);
    firstRegrid(true);
    if (writer && id) save(adapted);
    advance(true);
    snapshot(true, 2);
    auto const post = save(evolved);
    finish(true);

    // Reject malformed files and asymmetric failures while retaining
    // the exact live final state (including its pending phase).
    for (auto damage : {Damage::phase, Damage::spectrum, Damage::heat, Damage::band,
             Damage::chunk, Damage::bypass}) {
#if !H5_VERSION_GE(1, 10, 5)
        if (damage == Damage::chunk || damage == Damage::bypass) continue;
#endif
        std::filesystem::copy_file(primary, bad, std::filesystem::copy_options::overwrite_existing);
        corrupt(bad, damage);
        fileCall(id, key, d::nextMeshToken(), Op::corrupt, bad);
    }
    std::filesystem::remove(bad);
    for (auto op : {Op::coupling, Op::edge, Op::pressure, Op::tolerance, Op::past, Op::stale})
        fileCall(id, key, d::nextMeshToken(), op, primary);
    if (writer) {
        std::filesystem::copy_file(primary, primary + ".tmp");
        fileCall(id, key, 0, Op::collision, primary);
        require(std::filesystem::remove(primary + ".tmp"), "temporary file clobbered");
    }
    auto const consumed = d::nextMeshToken();
    fileCall(id, key, consumed, Op::veto, primary);
    fileCall(id, key, consumed, Op::replay, primary);
    auto const warm = load(primary, 0);
    if (writer) require(warm == written, "writer and reader stream counts differ");
    if (id) load(adapted, 1);
    require(load(evolved, 2) == post, "diffused checkpoint stream counts");
    finish(false);

    // Consume one token on the last owner only. A cold open on the
    // others must roll back, then all sites retry against the same file.
    auto const stale = d::nextMeshToken();
    fileCall(id, key, stale, Op::close);
    key = 0;
    fileCall(id, 0, stale, Op::replay, primary);
    auto const cold = load(primary, 0);
    require(warm == cold, "warm and cold counts differ");
    firstRegrid(false);
    advance(false);
    snapshot(false, 2);
    finish(false);
    fileCall(id, key, 0, Op::close);
    std::filesystem::remove(evolved);
    require(error.distributed <= p.options.tolerance && error.serial <= p.options.tolerance &&
        error.errors[0] <= 5.e-10 && error.errors[1] <= 5.e-10 && pressureError <= 5.e-10 &&
        drift <= 1.e-10L && minPressure > 0 && maxPressure > minPressure, "restart numerical controls");
    require(error.mixed && (sites == 1 || (remote && bytes && packets && moved && error.interfaces)),
        "missing mixed owner restart work");
    std::printf("group_restart=2->%zu bands=%zu phase=%s exact=1 io=%zu/%zu meta=%zu/%zu "
        "blocks=%zu peak=%zu/%zu post_io=%zu/%zu moved=%zu remote_solves=%zu halo=%zu/%zu "
        "residual=%.6g serial=%.6g radiation=%.6g heat=%.6g pressure=%.6g range=%.6g/%.6g drift=%.6Lg\n",
        sites, stride - 1, id ? "pending" : "mid", cold[0], cold[1], cold[5], cold[6],
        cold[2], cold[3], cold[4], post[0], post[1], moved, remote, bytes, packets, error.distributed,
        error.serial, error.errors[0], error.errors[1], pressureError, minPressure, maxPressure, drift);
}

void wideRestart(bool writer) {
    // Twenty radiation bands plus heat cross the nominal 4096-value
    // target at 196 rows. Both sides must agree on 195-row disk chunks.
    constexpr int id = 2;
    auto key = d::nextMeshToken();
    std::string const path = "group_fld_wide.h5";
    fileCall(id, key, 0, Op::open);
    auto const &owner = fld::groupOwners().get(key);
    require(owner.layout().size() == d::sites(), "expected uniform x slabs");
    auto const before = owner.localEnergy();
    fileCall(id, key, 0, Op::advance);
    fileCall(id, key, 0, Op::remember, {}, 0);
    Counts saved{};
    if (writer) saved = fileCall(id, key, 0, Op::save, path).front().io;
    auto const continueRun = [&](bool control) {
        auto results = fileCall(id, key, 0, Op::advance);
        for (auto const &r : results) require(!r.state.batch.materialSolves, "scattering changed heat");
        results = fileCall(id, key, d::nextMeshToken(), Op::adapt);
        for (auto const &r : results)
            require(!r.state.grid.changed && !r.state.grid.migration.bytes, "spurious slab regrid");
        fileCall(id, key, 0, control ? Op::remember : Op::verify, {}, 4);
    };
    continueRun(true);
    fileCall(id, key, d::nextMeshToken(), Op::disabled, path);
    auto const next = d::nextMeshToken();
    auto const io = fileCall(id, key, next, Op::load, path).front().io;
    key = next;
    fileCall(id, key, 0, Op::verify, {}, 0);
    continueRun(false);
    require(fld::groupOwners().get(key).localEnergy() == before, "wide energy mismatch");
    require((!writer || saved == io) && io[2] == 3 && io[3] == 195 &&
        io[4] == 4095 && io[4] <= FileIO::targetValues, "wide stream bound");
    fileCall(id, key, 0, Op::close);
    std::printf("group_wide=2->%zu bands=20 exact=1 rows=%zu peak_values=%zu "
        "io=%zu/%zu meta=%zu/%zu\n", d::sites(), io[3], io[4], io[0], io[1], io[5], io[6]);
}

void restartTests(std::string const &mode) {
    H5::Exception::dontPrint();
    bool const writer = mode == "write";
    require(writer ? d::sites() == 2 : mode == "read" && (d::sites() == 1 || d::sites() == 3),
        "wrong checkpoint owner count");
    for (int id : {0, 1}) restartCase(id, writer);
    wideRestart(writer);
}

}    // namespace fixture
