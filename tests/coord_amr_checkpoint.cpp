// Replay a moving Euler contact across accepted steps and real layout changes.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>

#include <H5Cpp.h>

#include "coord/amr_checkpoint.hpp"
#include "coord_modal_common.hpp"

namespace {

namespace fs = std::filesystem;
using Run = coord::adaptivity::DiskEuler;
using Checkpoint = coord::adaptivity::DiskCheckpoint;
using Index = coord::forest::Index;
using check_modal::require;

struct Temporary {
    fs::path path = fs::temp_directory_path() / ("coord_amr_checkpoint_" +
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Temporary() { require(fs::create_directory(path), "exclusive test directory"); }
    ~Temporary() {
        std::error_code ignored;
        fs::remove_all(path, ignored);
    }
};

void identical(Run const &a, Run const &b) {
    require(a.parameters() == b.parameters() && a.ledger() == b.ledger(), "clock or ledger changed");
    auto const &x = a.op();
    auto const &y = b.op();
    require(x.size() == y.size() && x.faces().size() == y.faces().size(), "layout changed");
    for (Index i = 0; i < x.size(); ++i) {
        auto const &l = x.leaf(i);
        auto const &r = y.leaf(i);
        require(l.root == r.root && l.level == r.level && l.lower == r.lower &&
            x.root(i) == y.root(i) && x.cell(i).volume() == y.cell(i).volume(), "leaf changed");
    }
    for (std::size_t i = 0; i < x.faces().size(); ++i) {
        auto const &l = x.faces()[i];
        auto const &r = y.faces()[i];
        require(l.owner == r.owner && l.peer == r.peer && l.ownerFace == r.ownerFace &&
            l.peerFace == r.peerFace && l.tile == r.tile && l.orientation == r.orientation &&
            l.rootSeam == r.rootSeam, "mortar changed");
    }
    require(a.field().size() == x.size() && b.field().size() == x.size() &&
        !std::memcmp(a.field().data(), b.field().data(), x.size() * sizeof(Run::Op::Modes)),
        "field bits changed");
}

void replay(std::string const &path) {
    Run::Parameters const p{};
    Run reference(p);
    Checkpoint::save(path, reference);
    auto replayed = Checkpoint::load(path, p);
    identical(reference, replayed);
    Run::Op::Scratch work, fresh;
    bool between = false, after = false, crossed = false;
    int subsequent = 0;
    while (!reference.finished()) {
        auto const time = reference.ledger().time;
        auto const event = reference.ledger().event;
        auto const splits = reference.ledger().splits;
        auto const merges = reference.ledger().merges;
        reference.advance(work);
        replayed.advance(fresh);
        identical(reference, replayed);
        auto const &h = reference.ledger();
        bool const changed = splits != h.splits || merges != h.merges;
        if (changed) {
            require(h.event == event + 1 && h.time == p.eventTime(h.event), "regrid schedule");
            subsequent += after;
        }
        if (time < 0.12 && h.time >= 0.12) crossed = between;
        if (!between && h.event == 1 && h.time > p.eventTime(1)) {
            Checkpoint::save(path, replayed);
            replayed = Checkpoint::load(path, p);
            fresh = {};
            identical(reference, replayed);
            between = true;
            std::cout << "between events step=" << h.steps << " time=" << h.time << '\n';
        } else if (between && changed && !after) {
            Checkpoint::save(path, replayed);
            Run replacement(p);
            require(replacement.op().size() != replayed.op().size(), "restart needs a new layout");
            Checkpoint::restore(path, replacement);
            replayed = std::move(replacement);
            fresh = {};
            identical(reference, replayed);
            after = true;
            std::cout << "post-regrid step=" << h.steps << " event=" << h.event
                      << " leaves=" << replayed.op().size() << '\n';
        }
    }
    auto const &h = reference.ledger();
    require(between && after && crossed && subsequent && h.splits && h.merges &&
        h.event == 8 && h.time == 0.25 && h.steps == 64, "incomplete restart exercise");
    require(std::ranges::any_of(h.boundary, [](auto x) { return x != 0; }) &&
        std::ranges::any_of(h.remap, [](auto x) { return x != 0; }), "missing ledger entries");
    Checkpoint::save(path, replayed);
    auto final = Checkpoint::load(path, p);
    identical(reference, final);
    require(final.finished(), "restarted final event is pending");
    std::cout << "bit-identical final modes steps=" << h.steps << " splits=" << h.splits
              << " merges=" << h.merges << " subsequent changes=" << subsequent
              << " fileBytes=" << fs::file_size(path) << '\n';
}

void rejects(auto const &attempt, std::string_view reason) {
    try {
        attempt();
    } catch (std::exception const &e) {
        if (std::string_view(e.what()).find(reason) == std::string_view::npos) throw;
        return;
    }
    throw std::runtime_error("Expected rejection for " + std::string(reason));
}

void eventRollback(std::string const &path) {
    Run::Parameters const p{};
    Run live(p), reference(p);
    Run::Op::Scratch work, uninterrupted;
    while (!reference.finished()) {
        reference.advance(uninterrupted);
        if (reference.ledger().splits == live.ledger().splits &&
            reference.ledger().merges == live.ledger().merges) {
            live.advance(work);
            continue;
        }
        Run const before = live;
        auto const field = live.field().data();
        auto const faces = live.op().faces().data();
        rejects([&] {
            live.advance(work, [&](Run::Op const &next) {
                require(next.size() == reference.op().size(), "wrong candidate layout");
                throw std::runtime_error("refused candidate grid");
            });
        }, "refused candidate grid");
        identical(before, live);
        require(field == live.field().data() && faces == live.op().faces().data(),
            "failed event replaced live storage");
        Checkpoint::save(path, live);
        auto resumed = Checkpoint::load(path, p);
        identical(before, resumed);
        live.advance(work);
        Run::Op::Scratch fresh;
        resumed.advance(fresh);
        identical(reference, live);
        identical(reference, resumed);
        std::cout << "rollback and both retries exact at event=" << live.ledger().event << '\n';
        return;
    }
    throw std::runtime_error("no changed grid to reject");
}

void replace(H5::H5File &file, char const *name, hsize_t i, hsize_t j, auto value) {
    auto data = file.openDataSet(name);
    auto space = data.getSpace();
    hsize_t const start[]{i, j}, size[]{1, 1};
    space.selectHyperslab(H5S_SELECT_SET, size, start);
    auto const &type = std::is_floating_point_v<decltype(value)> ? H5::PredType::NATIVE_DOUBLE
                                                               : H5::PredType::NATIVE_UINT64;
    if constexpr (std::is_floating_point_v<decltype(value)>) {
        double const real = value;
        data.write(&real, type, H5::DataSpace(2, size), space);
    } else {
        std::uint64_t const integer = value;
        data.write(&integer, type, H5::DataSpace(2, size), space);
    }
}

void negative(std::string const &path) {
    Run::Parameters p{};
    Run live(p);
    Run::Op::Scratch work;
    live.advance(work);
    Run const before = live;
    auto const field = live.field().data();
    auto const faces = live.op().faces().data();
    auto const cells = &live.op().cell(0);
    std::string const bad = path + ".bad";
    int failures = 0;
    auto const reject = [&](std::string_view reason) {
        rejects([&] { Checkpoint::restore(bad, live); }, reason);
        identical(before, live);
        require(field == live.field().data() && faces == live.op().faces().data() &&
            cells == &live.op().cell(0), "rejected file replaced live storage");
        ++failures;
    };
    auto const corrupt = [&](auto edit, std::string_view reason) {
        fs::copy_file(path, bad, fs::copy_options::overwrite_existing);
        {
            H5::H5File file(bad, H5F_ACC_RDWR);
            edit(file);
        }
        reject(reason);
    };
    auto const change = [&](char const *key, int i, int j, auto value, std::string_view why) {
        corrupt([&](auto &file) { replace(file, key, i, j, value); }, why);
    };

    constexpr auto schema = "octoII_disk_contact_modal_euler_llf_ssprk3";
    change(schema, 0, 0, 2, schema);
    change(schema, 0, 1, 9, schema);
    change(schema, 0, 3, 3, schema);
    change(schema, 0, 6, 7, schema);
    change("parameters", 0, 1, 0.5, "parameters");
    change("disk", 0, 1, 2.5, "disk");
    change("roots", 0, 3, 0, "roots");
    change("connections", 0, 3 * 8 + 5, 1., "connections");    // +Y loses its reversal
    change("connections", 0, 6, 1., "connections");
    change("counts", 0, 0, std::numeric_limits<std::uint64_t>::max(), "generation counts");
    change("counts", 0, 1, 0, "clock");
    change("counts", 0, 2, 7, "clock");
    change("clock", 0, 0, std::numeric_limits<double>::infinity(), "clock");
    change("leaves", 0, 0, 5, "leaf identity");
    change("leaves", 0, 2, 1, "unordered forest");
    change("leaves", 0, 1, 32, "leaf identity");
    change("boundary", 0, 0, std::numeric_limits<double>::infinity(), "boundary");
    change("source", 0, 0, 1., "physical ledger");
    change("remap", 0, 0, 1., "physical ledger");
    change("limiter", 0, 0, 1., "physical ledger");
    auto const saved = Checkpoint::load(path, p);
    auto const last = saved.op().size() - 1;
    change("modes", last, 14, std::numeric_limits<double>::quiet_NaN(), "nonfinite mode");
    change("modes", last, 2, -1., "inadmissible modes");
    change("modes", last, 2, 1.5, "physical ledger");
    // A one-bit change of an affine slope preserves all integral checks.
    auto const bits = std::bit_cast<std::uint64_t>(saved.field()[0][1][0]);
    change("modes", 0, 5, std::bit_cast<double>(bits ^ std::uint64_t{1}), "checksum");
    corrupt([](auto &file) {
        file.unlink("modes");
        hsize_t const dims[]{1, 15};
        file.createDataSet("modes", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, dims));
    }, "Incompatible dataset modes");
    // Both links resolve to the original bytes and would pass the CRC.
    corrupt([&](auto &file) {
        file.moveLink("modes", "saved_modes");
        require(H5Lcreate_external(path.c_str(), "/modes", file.getId(), "modes",
            H5P_DEFAULT, H5P_DEFAULT) >= 0, "create external dataset link");
    }, "indirect dataset link");
    corrupt([](auto &file) {
        file.moveLink("counts", "saved_counts");
        file.link("saved_counts", "counts");
    }, "indirect dataset link");
    fs::copy_file(path, bad, fs::copy_options::overwrite_existing);
    fs::resize_file(bad, fs::file_size(bad) / 2);
    reject("Disk checkpoint read failed");

    // A conflicting temporary name must preserve both the previous checkpoint
    // and the unrelated temporary file.
    std::ofstream(path + ".tmp") << "reserved";
    bool refused = false;
    try {
        Checkpoint::save(path, live);
    } catch (std::ios_base::failure const &error) {
        std::ios_base::failure const expected("Cannot reserve temporary output " + path +
            ".tmp. Check the directory and wait for any active writer. If none is running, "
            "move the temporary file and its .lock file aside before retrying");
        refused = std::string_view(error.what()) == expected.what();
        if (!refused) throw;
    }
    require(refused, "missing temporary reservation failure");
    std::string sentinel;
    std::ifstream input(path + ".tmp");
    std::getline(input, sentinel);
    require(sentinel == "reserved" && input.eof(), "overwrote conflicting file");
    identical(saved, Checkpoint::load(path, p));
    std::cout << "rejected=" << failures << " with unchanged live storage\n";
}

void nondefault(std::string const &path) {
    Run::Parameters p{.level = 3, .core = 0.6, .radius = 2.3, .cfl = 0.57};
    Run run(p);
    require(run.op().size() > 256, "expected multiple leaf batches");
    Run::Op::Scratch first, second;
    run.advance(first);
    Checkpoint::save(path, run);
    auto changed = p;
    changed.finish = 5 * std::numeric_limits<double>::denorm_min();
    require(changed.eventTime(1) > 0 && changed.eventTime(1) == changed.eventTime(2),
        "expected rounded event collision");
    rejects([&] { Run invalid(changed); }, "Indistinguishable disk event times");
    rejects([&] { Checkpoint::load(path, changed); }, "Indistinguishable disk event times");
    changed = p;
    changed.radius += 0.25;
    rejects([&] { Checkpoint::load(path, changed); }, "disk");
    changed = p;
    changed.velocity[0] *= 2.;
    rejects([&] { Checkpoint::load(path, changed); }, "parameters");
    auto resumed = Checkpoint::load(path, p);
    identical(run, resumed);
    run.advance(first);
    resumed.advance(second);
    identical(run, resumed);
}

}    // namespace

int main() {
    H5::Exception::dontPrint();
    Temporary const tmp;
    auto const path = (tmp.path / "disk.h5").string();
    replay(path);
    negative(path);
    eventRollback((tmp.path / "retry.h5").string());
    nondefault((tmp.path / "other.h5").string());
}
