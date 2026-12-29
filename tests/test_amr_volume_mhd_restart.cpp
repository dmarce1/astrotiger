// Exercise a real process boundary. No state from the writing process is
// available to the reader except the committed checkpoint on shared storage.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_volume_mhd_restart.hpp"

namespace amr::volume_mhd_tube::restart {

static void compare(FaceAudit const& audit, Clock now, Clock reference, bool edges) {
    auto const& g = audit.local;
    auto const& serial = audit.serial;
    FaceAudit::equal(now.time, reference.time, "clock", -1, -1);
    FaceAudit::expect(now.steps == reference.steps && g.retries == serial.retries, "step history");
    audit.fields(edges);
    audit.restriction();
    // Check even the inactive fourth slots. They must be restored verbatim.
    for (int p = 0; p < g.owned; ++p)
        FaceAudit::equal(g.cells[p].b[3], serial.cells[g.local[p]].b[3], "low", g.local[p], 3);
    walls(g, [&](int i) {
        for (int f = 0; f < 8; ++f)
            FaceAudit::equal(g.boundary[i][f], serial.boundary[i][f], "wall", i, f);
    });
}

static double step(Grid& g, Clock& clock, double end) {
    double const stop = g.kind == Shock::sheet ? std::min(std::floor(clock.time) + 1., end) : end;
    double const remaining = stop - clock.time;
    double const dt = g.advance(remaining);
    FaceAudit::expect(dt > 0 && dt <= remaining && clock.time + dt > clock.time, "stalled step");
    clock.time = dt == remaining ? stop : clock.time + dt;
    ++clock.steps;
    return dt;
}

static void exercise(Shock kind, std::string const& mode, Path const& path) {
    globalOptions.hydro.gamma = kind == Shock::brio ? 2. : 5. / 3.;
    double const end = kind == Shock::brio ? .08 : kind == Shock::ot ? .5 : kind == Shock::sheet ? 10. : .2;
    Grid g(kind, 12, true);
    Clock now, reference;
    std::optional<Grid> serial;
    FaceAudit::vote(kind, "reference", [&] {
        FaceAudit::offline([&] { serial.emplace(kind, g.width, true); });
    });
    FaceAudit audit(g, *serial);
    int donor = -1, slot = -1, detector = -1;
    FaceAudit::vote(kind, "layout", [&] {
        audit.map();
        if (mode == "write" && distributed::sites() == 3) {
            // Choose an actual fine face that has to change owners in
            // both directions. Slot 3 is the low face, 0 the high face.
            for (std::size_t i = 1; i < g.layers.size() && donor < 0; ++i) {
                auto const& left = g.layers[i - 1];
                auto const& right = g.layers[i];
                if (left.n == right.n) continue;
                auto const& fine = left.n > right.n ? left : right;
                for (int id = fine.start; id < fine.start + fine.n * fine.n; ++id) {
                    if (g.owner[id] != 2) continue;
                    donor = id;
                    slot = left.n > right.n ? 0 : 3;
                    break;
                }
            }
            FaceAudit::expect(donor >= 0, "third owner has no fine subface");
        }
        compare(audit, now, reference, false);
    });
    bool const reject = mode == "reject";
    if (mode != "write") {
        // Inject a bit error into a single incident fine donor only. In
        // reject mode the caller supplies a damaged file instead.
        bool const accepted = restore(g, now, end, path, reject ? -1 : audit.poison, audit.field, &detector);
        FaceAudit::vote(kind, "rollback", [&] {
            FaceAudit::expect(!accepted && detector >= 0 && std::filesystem::exists(path),
                "expected single-owner import rejection");
            if (!reject) FaceAudit::expect(detector == g.owner[audit.poison], "wrong fault owner");
            compare(audit, now, reference, false);
        });
        if (!reject) {
            // Commit before advancing the independent serial control. No
            // oracle fields are used to construct or repair the reader.
            if (!restore(g, now, end, path)) throw std::runtime_error("cold import failed");
            FaceAudit::vote(kind, "restored", [&] {
                FaceAudit::offline([&] {
                    for (int i = 0; i < 3; ++i) step(*serial, reference, end);
                });
                compare(audit, now, reference, false);
            });
        }
    }

    while (!reject && (mode == "write" ? now.steps < 3 : now.time < end)) {
        double const dt = step(g, now, end);
        FaceAudit::vote(kind, "trajectory", [&] {
            audit.inputs();
            FaceAudit::offline([&] {
                FaceAudit::equal(dt, step(*serial, reference, end), "dt", now.steps, -1);
            });
            compare(audit, now, reference, true);
        }, now.steps);
    }
    auto const stats = distributed::maximum({double(g.mixed), double(g.remoteSeams),
        double(g.transverse), double(!g.owned || (!reject && distributed::sites() > 1 && !g.packets))});
    FaceAudit::expect(stats[3] == 0 && (distributed::sites() == 1 ||
        (stats[0] && stats[2] && (ref::tube(kind) || stats[1]))), "missing owner work");
    if (mode == "write") write(g, now, end, path);
    if (!distributed::rank())
        std::printf("PASS cold kind=%d mode=%s sites=%zu steps=%d time=%.17g cells=%zu bytes=%zu "
            "cf=%.0f seam=%.0f halo=%zu packets=%zu donor=%d slot=%d detector=%d\n",
            int(kind), mode.c_str(), distributed::sites(),
            now.steps, now.time, g.owner.size(), length(g), stats[0], stats[1], g.bytes, g.packets, donor, slot, detector);
}

void run(std::string mode, std::string prefix) {
    auto& a = globalOptions.amr;
    a.layout = "octree";
    a.ratio = 2;
    a.levels = 1;
    a.blockSize = 2;
    a.subcycle = false;
    a.regridInterval = 0;
    a.distributed = distributed::sites() > 1;
    for (Shock kind : {Shock::brio, Shock::ryu, Shock::ot, Shock::blast, Shock::axial, Shock::sheet})
        exercise(kind, mode, Path(prefix) / (std::to_string(int(kind)) + ".ct"));
}

}    // namespace amr::volume_mhd_tube::restart

HPX_PLAIN_ACTION(amr::volume_mhd_tube::restart::run, coldMhdRestart_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("Cold 3D CT restart");
    options.add_options()("sites", po::value<int>()->required(), "Required localities")
        ("operation", po::value<std::string>()->required(), "write, resume or reject")
        ("prefix", po::value<std::string>()->required(), "Shared temporary directory");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        auto const mode = vm["operation"].as<std::string>();
        auto const prefix = vm["prefix"].as<std::string>();
        int const sites = vm["sites"].as<int>();
        bool failed = sites != int(amr::distributed::sites()) || prefix.empty() ||
            (mode == "write" ? (sites != 2 && sites != 3) : mode != "resume" && mode != "reject");
        if (!failed) {
            std::vector<hpx::future<void>> pending;
            for (auto const& id : hpx::find_remote_localities())
                pending.push_back(hpx::async<coldMhdRestart_action>(id, mode, prefix));
            auto const check = [&](auto const& fn) {
                try {
                    fn();
                } catch (std::exception const& e) {
                    std::fprintf(stderr, "Cold CT restart: %s\n", e.what());
                    failed = true;
                }
            };
            check([&] { amr::volume_mhd_tube::restart::run(mode, prefix); });
            for (auto& f : pending) check([&] { f.get(); });
        }
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
