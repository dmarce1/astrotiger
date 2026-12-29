// Exact staggered FV1 controls and collective rollback on a mixed mesh.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_volume_mhd_faces.hpp"
#include "amr_volume_mhd_tube.hpp"
#include "amr_volume_mhd_tube_mesh.hpp"
#include "mhd_volume_ct.hpp"

namespace {

namespace dist = amr::distributed;
namespace tube = amr::volume_mhd_tube;
using tube::Grid;
using tube::Shock;

void require(bool ok, char const* what) {
    if (dist::maximum({0, 0, 0, double(!ok)})[3]) throw std::runtime_error(what);
}

void uniform(Shock shock, int w, double end) {
    Grid grid(shock, w, false);
    mhd::volume::ConstrainedGrid native(shock, w);
    double t = 0;
    int step = 0;
    while (t < end) {
        double const expected = native.advance(end - t);
        double const dt = grid.advance(end - t);
        bool match = dt == expected;
        for (int p = 0; p < grid.owned; ++p) {
            auto const& ref = native.state(grid.local[p]);
            for (int f = 0; f < 9; ++f) {
                double const v = grid.cells[p].u[f];
                if (std::bit_cast<std::uint64_t>(ref[f]) == std::bit_cast<std::uint64_t>(v)) continue;
                if (match) std::printf("Mismatch step=%d id=%d field=%d ref=%.17g got=%.17g\n",
                    step, grid.local[p], f, ref[f], v);
                match = false;
            }
        }
        require(match, "uniform CT volume mismatch");
        t = dt == end - t ? end : t + dt;
        ++step;
    }
    require(native.maxDivergence() < 1.e-10 && grid.divMax < 1.e-10, "native divergence");
    if (!dist::rank()) std::printf("Uniform kind=%d width=%d steps=%d all fields bitwise\n", int(shock), w, step);
}

void veto(Shock shock) {
    Grid grid(shock, 12, true);
    require(grid.owned > 0, "missing work");
    // Preserve the gas pressure in both traces, but make the updated
    // face average inadmissible on just one owner even as dt tends to zero.
    double& face = grid.cells.front().b[2];
    double const original = face;
    if (dist::rank() + 1 == dist::sites()) face = 100.;
    auto const before = grid.cells;
    bool rejected = false;
    try {
        grid.advance(1.e-9);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    bool ok = rejected && grid.retries == 12;
    for (int p = 0; p < grid.owned; ++p)
        ok &= before[p].u == grid.cells[p].u && before[p].b == grid.cells[p].b;
    for (auto const& f : grid.boundary) ok &= f == tube::Integral{};
    require(ok, "failed CT rollback");
    face = original;
    // A non-planar entropy perturbation must actually move in y and z.
    for (int p = 0; p < grid.owned; ++p) {
        auto const x = grid.center(grid.coords[p]);
        auto& u = grid.cells[p].u;
        if (x[0] < .3 && x[1] < .25 && x[2] < .25) u[4] += .01;
    }
    require(grid.advance(1.e-4) == 1.e-4, "retry after repair");
    bool y = false, z = false;
    for (int p = 0; p < grid.owned; ++p) {
        auto const x = grid.center(grid.coords[p]);
        if (x[0] > .2) continue;
        auto const& u = grid.cells[p].u;
        auto const init = mhd::volume::shockState(shock, x);
        y |= std::abs(u[1] - init[1]) > 1.e-10;
        z |= std::abs(u[2] - init[2]) > 1.e-10;
    }
    auto const active = dist::maximum({double(y), double(z), double(grid.transverse), double(grid.mixed)});
    require(active[0] && active[1] && grid.divMax < 1.e-10, "missing transverse evolution");
    require(dist::sites() == 1 || (active[2] && active[3]), "missing mixed or transverse remote faces");
    if (!dist::rank()) std::printf("PASS transverse CT, collective veto x12 and retry\n");
}

// Only the owner of one high x-face corrupts it. Its neighbor on the
// low x-plane must see the same flux, including when the face is remote.
void periodicVeto(Shock shock) {
    Grid grid(shock, 12, true);
    int seam = -1;
    int const last = int(grid.layers.size()) - 1;
    for (int p = 0; p < grid.owned; ++p)
        if (grid.coords[p] == tube::Index{last, 0, 0}) seam = p;
    auto const active = dist::maximum({double(seam >= 0), double(grid.mixed),
        double(grid.seams), double(grid.transverse)});
    require(active[0] && active[2] && grid.boundary.empty() &&
            (dist::sites() == 1 || (active[1] && active[3])), "missing periodic interface");

    double saved = 0;
    if (seam >= 0) {
        saved = grid.cells[seam].b[0];
        grid.cells[seam].b[0] = 100.;
    }
    auto const before = grid.cells;
    bool rejected = false;
    try {
        grid.advance(1.e-9);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    bool same = rejected && grid.retries == 12 && grid.divMax == 0;
    for (int p = 0; p < grid.owned; ++p)
        same &= before[p].u == grid.cells[p].u && before[p].b == grid.cells[p].b;
    require(same, "periodic CT veto leaked a trial state");
    if (seam >= 0) grid.cells[seam].b[0] = saved;
    require(grid.advance(1.e-4) == 1.e-4 && grid.divMax < 1.e-10, "periodic retry after repair");
    if (!dist::rank()) std::printf("PASS periodic seam veto x12 and retry, kind=%d\n", int(shock));
}

}    // namespace

void volumeTubeTest(bool brio) {
    auto& a = globalOptions.amr;
    a.layout = "octree";
    a.ratio = 2;
    a.levels = 1;
    a.blockSize = 2;
    a.subcycle = false;
    a.regridInterval = 0;
    a.distributed = dist::sites() > 1;
    globalOptions.hydro.gamma = brio ? 2. : 5. / 3.;
    auto const shock = brio ? Shock::brio : Shock::ryu;
    uniform(shock, 12, brio ? .08 : .2);
    veto(shock);
    tube::FaceAudit::run(shock, 0.);
    tube::FaceAudit::run(shock, brio ? .08 : .2);
    if (brio) return;
    for (auto const test : {Shock::ot, Shock::blast, Shock::axial, Shock::sheet}) {
        periodicVeto(test);
        tube::FaceAudit::run(test, 0.);
        tube::FaceAudit::run(test, .02);
        if (test == Shock::sheet) tube::FaceAudit::run(test, .1);
        tube::FaceAudit::run(test, test == Shock::sheet ? 10. : test == Shock::ot ? .5 : .2);
    }
}

HPX_PLAIN_ACTION(volumeTubeTest, volumeTubeTest_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("3D MHD tubes");
    options.add_options()("sites", po::value<int>()->required(), "Required localities")
        ("fields", "Write both final mixed meshes for a separate cross-run comparison")
        ("periodic", "Also advance the periodic mixed grids to their nominal endpoints")
        ("capacity", "Additionally exercise the maximum volume hierarchy on one owner");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        bool failed = vm["sites"].as<int>() != int(dist::sites());
        auto const run = [&](auto const& fn) {
            try {
                fn();
            } catch (std::exception const& e) {
                std::fprintf(stderr, "Volume MHD tube error %s\n", e.what());
                failed = true;
            }
        };
        for (bool brio : {true, false}) {
            std::vector<hpx::future<void>> pending;
            for (auto const& id : hpx::find_remote_localities())
                pending.push_back(hpx::async<volumeTubeTest_action>(id, brio));
            run([&] { volumeTubeTest(brio); });
            for (auto& f : pending) run([&] { f.get(); });
            if (failed) break;
            std::string const restart;
            run([&] {
                problems::runAmrVolumeMhdTube({brio ? "brio_wu_3d" : "ryu_jones_2a_3d",
                    brio ? .08 : .2, 12, 1, bool(vm.count("fields")), 0, restart, 0});
            });
            if (failed) break;
        }
        if (!failed && vm.count("periodic")) {
            std::string const restart;
            for (auto name : {"orszag_tang_3d", "mhd_blast_3d", "mhd_blast_axis_3d", "current_sheet_3d"}) {
                auto const kind = mhd::volume::identify(name);
                double const end = kind == Shock::sheet ? 10. : kind == Shock::ot ? .5 : .2;
                run([&] {
                    problems::runAmrVolumeMhdTube({name, end, 12, 1, bool(vm.count("fields")), 0, restart, 0});
                });
            }
        }
        if (!failed && vm.count("capacity")) {
            run([] {
                if (dist::sites() != 1) throw std::invalid_argument("Capacity check requires one site");
                std::string const restart;
                for (int block : {4, 16}) {
                    globalOptions.amr.blockSize = block;
                    problems::runAmrVolumeMhdTube({"ryu_jones_2a_3d", .002, 32, 1, false, 0, restart, 0});
                }
            });
        }
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
