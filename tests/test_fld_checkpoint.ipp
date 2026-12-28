// Included by test_fld_owners.cpp to share the independent serial solver,
// owner dispatch, and slice oracle. Only the test keeps local snapshots.
namespace fixture {

using FileIO = fld::GrayCheckpoint;
enum class FileOp { save, read, badFile, badMedium, stale, remember, verify, collision, overrun };
using Counters = std::array<std::size_t, 4>;

struct Snapshot {
    Boxes layout;
    Fields values;
    double time;
    std::size_t step;
    int remaining;

    void remember(fld::GrayOwner const &s) {
        layout = boxes(s.layout());
        values.assign(s.values().begin(), s.values().end());
        time = s.time();
        step = s.steps();
        remaining = s.untilRegrid();
    }

    bool exact(fld::GrayOwner const &s) const {
        return layout == boxes(s.layout()) && step == s.steps() && remaining == s.untilRegrid() &&
            std::bit_cast<std::uint64_t>(time) == std::bit_cast<std::uint64_t>(s.time()) &&
            values.size() == s.values().size() && (values.empty() ||
                std::memcmp(values.data(), s.values().data(), values.size() * sizeof(double)) == 0);
    }
};

Counters fileOwner(Token key, Token next, FileOp op, std::string const &path, int index, int scenario) {
    static std::array<Snapshot, 4> saved;
    if (op == FileOp::remember || op == FileOp::verify) {
        auto const &s = active.get(key);
        if (op == FileOp::remember) saved.at(index).remember(s);
        else require(saved.at(index).exact(s), "restart differs from uninterrupted target");
        int const remaining = getOptions().amr.regridInterval == 3 ? 2 : (index == 1 ? 0 : 1);
        require(s.untilRegrid() == remaining, "wrong restored regrid phase");
        return {};
    }
    if (op == FileOp::overrun) {
        auto &s = active.get(key);
        bool refused = false;
        try {
            s.advance(.0025 / getCodeConstants().c, s.untilRegrid() + 1);
        } catch (std::invalid_argument const &) {
            refused = true;
        }
        require(refused && saved.at(index).exact(s), "advance skipped the saved regrid boundary");
        return {};
    }
    auto setup = fld::GraySetup{width, 1., medium(scenario), solveOptions(scenario)};
    if (op == FileOp::badMedium && d::rank() + 1 == d::sites()) setup.medium.density *= 2;
    if (op == FileOp::stale && d::rank() + 1 == d::sites()) {
        if (key) (void)active.prepare(key, next);
        else {
            active.open(next, std::make_unique<fld::GrayOwner>(
                geometry(13), width, 1., medium(13), initialFields(13)));
            active.close(next);
        }
    }
    auto const stamp = active.stamp();
    bool const negative = op != FileOp::save && op != FileOp::read;
    fld::GrayStream stats;
    bool rejected = false;
    try {
        if (op == FileOp::save || op == FileOp::collision)
            stats = FileIO::save(key, path);
        else
            stats = FileIO::load(key, next, setup, path, 1.);
    } catch (std::runtime_error const &) {
        if (!negative) throw;
        rejected = true;
    }
    if (negative) {
        require(rejected && active.key() == key && active.stamp() == stamp &&
                (!key || saved.back().exact(active.get(key))),
            "checkpoint failure changed active gray state");
    }
    return {stats.bytes, stats.packets, stats.blocks, stats.peakRows};
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::fileOwner, grayFile_action);

namespace fixture {

Counters fileOp(Token key, Token next, FileOp op, std::string const &path = {}, int index = 0, int scenario = 13) {
    std::vector<hpx::future<Counters>> futures;
    auto const &targets = d::workerTargets();
    for (std::size_t i = 1; i < targets.size(); ++i)
        futures.push_back(hpx::async<grayFile_action>(targets[i], key, next, op, path, index, scenario));
    Counters stats{};
    std::exception_ptr failure;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        try {
            if (!i) stats = fileOwner(key, next, op, path, index, scenario);
            else require(stats == futures[i - 1].get(), "inconsistent gray stream accounting");
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    if (op == FileOp::save || op == FileOp::read) {
        require(stats[2] >= 2 && stats[3] == FileIO::blockRows, "expected multiple bounded blocks");
        require(d::sites() == 1 ? !stats[0] && !stats[1] : stats[0] && stats[1],
            "wrong gray checkpoint owner traffic");
    }
    return stats;
}

// Edit the last row through HDF5, producing a valid chunk checksum but a
// nonphysical heat. Independently damage the last chunk on disk to require
// checksum validation even when the changed data would remain physical.
void corrupt(std::string const &path, bool raw) {
    std::uint64_t address = 0;
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto data = file.openDataSet("energy_heat");
        auto space = data.getSpace();
        hsize_t dims[2]{};
        require(space.getSimpleExtentDims(dims) == 2 && dims[0] > 2 * FileIO::blockRows &&
            dims[1] == 2, "bad gray checkpoint shape");
        if (raw) {
#if H5_VERSION_GE(1, 10, 5)
            hsize_t size = 0;
            unsigned mask = 0;
            haddr_t offset = HADDR_UNDEF;
            hsize_t const origin[]{(dims[0] - 1) / FileIO::blockRows * FileIO::blockRows, 0};
            require(H5Dget_chunk_info_by_coord(data.getId(), origin, &mask, &offset, &size) >= 0 &&
                mask == 0 && size > 4 && offset != HADDR_UNDEF, "missing checksum chunk");
            address = offset;
#endif
        } else {
            hsize_t const first[]{dims[0] - 1, 1}, one[]{1, 1};
            space.selectHyperslab(H5S_SELECT_SET, one, first);
            double const invalid = -1.;
            data.write(&invalid, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, one), space);
        }
    }
    if (raw) {
        std::fstream io(path, std::ios::binary | std::ios::in | std::ios::out);
        io.seekg(address);
        int const byte = io.get();
        require(byte >= 0, "missing late chunk");
        io.seekp(address);
        io.put(char(byte ^ 1));
        io.close();
        require(bool(io), "failed to alter late chunk");
    }
}

// Compare on each owner using only bounded test-oracle slices. The serial
// reference owns its own independent field and never reads the checkpoint.
double fieldError(Token key, fld::Layout const &layout, auto read) {
    auto const owners = d::partition<3>(layout, getOptions().amr.levels, d::sites(), false);
    auto const expected = boxes(layout);
    auto const &targets = d::workerTargets();
    std::vector<std::size_t> cursor(d::sites());
    for (std::size_t i = 0; i < d::sites(); ++i)
        require(i ? hpx::async<sameGrayMesh_action>(targets[i], key, expected).get() :
            sameMesh(key, expected), "checkpoint run differs from serial layout");
    std::size_t start = 0;
    double peak = 0;
    for (std::size_t p = 0; p < layout.size(); ++p) {
        auto const site = owners[p];
        auto const end = start + 2 * layout[p].box.volume();
        while (start < end) {
            auto const n = std::min(end - start, 2 * FileIO::blockRows);
            Fields data = read(start, n);
            auto const diff = site ? hpx::async<compareGrayOwner_action>(
                targets[site], key, cursor[site], std::move(data)).get() : compare(key, cursor[site], data);
            peak = std::max({peak, diff[0], diff[1]});
            start += n;
            cursor[site] += n;
        }
    }
    return peak;
}

double serialError(Token key, fld::Layout const &layout, Reference const &reference) {
    return fieldError(key, layout, [&](std::size_t start, std::size_t n) {
        return Fields(reference.values.begin() + start, reference.values.begin() + start + n);
    });
}

void restart(std::string const &mode) {
    auto const sites = d::sites();
    bool const writer = mode == "write";
    require(writer ? sites == 2 : mode == "read" && (sites == 1 || sites == 3),
        "wrong FLD restart site count");
    H5::Exception::dontPrint();
    std::string const path = "fld_two.chk.h5";
    auto const prefix = "fld_test_" + std::to_string(sites);
    auto const pending = prefix + "_pending.h5";
    auto const damaged = prefix + "_bad.h5";
    auto key = d::nextMeshToken();
    dispatch(key, Op::open, 13);
    auto layout = geometry(13);
    auto const m = medium(13);
    Reference reference(layout, m, 13);
    double const dt = .0025 / getCodeConstants().c;
    double maxError = 0, maxResidual = 0;
    long double drift = 0;
    std::size_t remote = 0, moved = 0, halo = 0;
    auto const advance = [&](int step, bool control) {
        auto const reports = dispatch(key, Op::run, 1, dt);
        long double sum = 0;
        for (std::size_t i = 0; i < reports.size(); ++i) {
            auto const &r = reports[i];
            require(r.steps == std::size_t(step) && r.batch.materialSolves == r.cells,
                "wrong step count or missing source work");
            sum += r.energy;
            if (!control) {
                if (i) remote += r.batch.materialSolves;
                halo += r.batch.haloBytes;
            }
            maxResidual = std::max(maxResidual, r.batch.diffusion.relativeResidual);
        }
        drift = std::max(drift, std::abs((sum - reference.initial) / reference.initial));
        if (control) reference.advance(dt);
    };
    auto const adapt = [&](int step, bool control) {
        auto const next = d::nextMeshToken();
        auto const reports = dispatch(key, Op::adapt, 0, 0., next);
        bool const changed = reports[0].regrid.changed;
        if (changed) key = next;
        require(changed || step > 2, "missing adaptive transition");
        for (auto const &r : reports) {
            require(r.regrid.changed == changed, "regrid disagreement");
            if (!control || step == 1) moved += r.regrid.migration.donors;
        }
        if (control) {
            require(changed == fld::adapt(layout, reference.values, width, 2),
                "regrid decision differs from serial");
            if (changed) reference.rows = std::make_unique<fld::Composite>(layout, width, 1., false);
            require(reports[0].time == reference.time, "serial clock mismatch");
            maxError = std::max(maxError, serialError(key, layout, reference));
        }
    };
    auto const snapshot = [&](bool control, int n) {
        fileOp(key, 0, control ? FileOp::remember : FileOp::verify, {}, n);
    };
    auto const resume = [&](std::string const &name) {
        auto const next = d::nextMeshToken();
        auto stats = fileOp(key, next, FileOp::read, name);
        key = next;
        return stats;
    };
    auto const finish = [&](bool control) {
        adapt(2, control);
        snapshot(control, 2);
        advance(3, control);
        adapt(3, control);
        snapshot(control, 3);
    };

    // All counts start with uniform radiation. Local absorption against a
    // hot spot creates the first jump before any partition-dependent PCG.
    advance(1, true);
    adapt(1, true);
    snapshot(true, 0);
    Counters io{};
    if (writer) io = fileOp(key, 0, FileOp::save, path);
    advance(2, true);
    snapshot(true, 1);
    fileOp(key, 0, FileOp::save, pending);
    finish(true);

    // Negative tests use a live, later state. Neither a failed write nor a
    // rejected replacement may damage the full step or its scheduled phase.
    auto const copy = [&] {
        std::filesystem::copy_file(path, damaged, std::filesystem::copy_options::overwrite_existing);
    };
    copy();
    corrupt(damaged, false);
    fileOp(key, d::nextMeshToken(), FileOp::badFile, damaged);
#if H5_VERSION_GE(1, 10, 5)
    copy();
    corrupt(damaged, true);
    fileOp(key, d::nextMeshToken(), FileOp::badFile, damaged);
#endif
    copy();
    {
        H5::H5File file(damaged, H5F_ACC_RDWR);
        int const invalid = -1;
        file.openAttribute("until_regrid").write(H5::PredType::NATIVE_INT, &invalid);
    }
    fileOp(key, d::nextMeshToken(), FileOp::badFile, damaged);
    copy();
    {
        H5::H5File file(damaged, H5F_ACC_RDWR);
        file.move("energy_heat", "protected_fields");
        auto source = file.openDataSet("protected_fields");
        auto space = source.getSpace();
        auto const &type = H5::PredType::NATIVE_DOUBLE;
        auto plain = file.createDataSet("energy_heat", type, space);
        hsize_t dims[2]{};
        space.getSimpleExtentDims(dims);
        // Valid physical values, same shape, but no chunk checksum.
        std::array<double, 2 * FileIO::blockRows> rows;
        for (hsize_t i = 0; i < dims[0]; i += FileIO::blockRows) {
            hsize_t const first[]{i, 0}, count[]{std::min<hsize_t>(dims[0] - i, FileIO::blockRows), 2};
            space.selectHyperslab(H5S_SELECT_SET, count, first);
            H5::DataSpace const mem(2, count);
            source.read(rows.data(), type, mem, space);
            plain.write(rows.data(), type, mem, space);
        }
    }
    fileOp(key, d::nextMeshToken(), FileOp::badFile, damaged);
    fileOp(key, d::nextMeshToken(), FileOp::badMedium, path);
    fileOp(key, d::nextMeshToken(), FileOp::stale, path);
    if (writer) {
        std::filesystem::copy_file(damaged, path + ".tmp");
        fileOp(key, 0, FileOp::collision, path);
        require(std::filesystem::remove(path + ".tmp"), "unowned temporary was removed");
    }
    std::filesystem::remove(damaged);

    // Warm retry on the destination count. Verify the saved pending phase
    // separately and also take a cold restart from the two-owner file.
    auto const warm = resume(path);
    snapshot(false, 0);
    fileOp(key, 0, FileOp::overrun, {}, 0);
    resume(pending);
    snapshot(false, 1);
    fileOp(key, 0, FileOp::overrun, {}, 1);
    finish(false);
    dispatch(key, Op::close);
    key = 0;
    fileOp(key, d::nextMeshToken(), FileOp::stale, path);
    auto const cold = resume(path);
    if (!writer) io = cold;
    require(warm == cold && cold == io && cold[2] >= 3, "stream counts differ after restart");
    snapshot(false, 0);
    advance(2, false);
    snapshot(false, 1);
    finish(false);
    maxError = std::max(maxError, serialError(key, layout, reference));
    dispatch(key, Op::close);
    // A domain-wide octree block is stored as x slabs for distributed
    // runs. Preserve its phase when saving between scheduled adaptations.
    key = d::nextMeshToken();
    dispatch(key, Op::open, 14);
    dispatch(key, Op::run, 1, dt);
    snapshot(true, 0);
    auto const slab = prefix + "_slabs.h5";
    fileOp(key, 0, FileOp::save, slab);
    dispatch(key, Op::run, 1, dt);
    resume(slab);
    snapshot(false, 0);
    fileOp(key, 0, FileOp::overrun, {}, 0);
    dispatch(key, Op::close);
    std::filesystem::remove(slab);
    std::filesystem::remove(pending);
    require(maxResidual <= tolerance && reference.residual <= tolerance &&
            maxError < 1.e-9 && drift <= 1.e-10L, "gray restart numerical control failed");
    require(sites == 1 || (moved && remote && halo), "no remote gray restart work");
    std::printf("gray_restart=2->%zu exact=1 regrids=2 blocks=%zu peak=%zu "
                "io_bytes=%zu io_packets=%zu donors=%zu remote_solves=%zu halo_bytes=%zu "
                "residual=%.6g serial_error=%.6g energy_drift=%.6Lg\n",
        sites, io[2], io[3], io[0], io[1], moved, remote, halo, maxResidual, maxError, drift);
}

}    // namespace fixture
