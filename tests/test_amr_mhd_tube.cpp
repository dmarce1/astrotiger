// The native RK grid at total degree zero is the uniform FV1 control.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_mhd_tube_step.hpp"
#include "hyper_subgrid.hpp"
#include "runge_kutta.hpp"

namespace {
namespace dist = amr::distributed;
namespace tube = amr::mhd_tube;
using tube::Line;

void require(bool ok, char const* what) {
    if (dist::maximum({0, 0, 0, double(!ok)})[3]) throw std::runtime_error(what);
}

template <class Boundary>
void uniform(bool ryu, double end, auto profile) {
    constexpr int n = 64;
    using RK = RungeKutta<double, 1>::type;
    HyperSubgrid<double, 1, n, 1, RK, MHDState, Degree::total, void, TransverseShocks<1>, Boundary> native;
    native.initialize(profile);
    native.applyLimiter();
    Line line(ryu, n, 4, 0);
    double t = 0;
    int steps = 0;
    double error = 0;
    while (t < end) {
        double const dt = native.template advanceHydro<true>(t, end);
        double const expected = native.stepEndTime(t, dt, end);
        double const next = line.advance(t, end);
        error = std::max(error, std::abs(next - expected));
        for (std::size_t i = 0; i < line.cells.size(); ++i) {
            for (int f = 0; f < 9; ++f) {
                double const a = line.cells[i][f];
                double const b = native.state()[f][0][line.first * line.block + i];
                if (!(a == b)) error = std::max({error, std::abs(a - b), 1.e-30});
            }
        }
        if (error != 0)
            std::printf("Native mismatch at %d time %.17g vs %.17g error %.17g\n", steps, expected, next, error);
        require(error == 0, "native FV1 mismatch");
        t = next;
        ++steps;
    }
    std::printf("Native ryu=%d steps=%d max error=%.17g\n", int(ryu), steps, error);
}

void mixed(bool ryu, double end) {
    Line line(ryu, 64, 4, 1);
    require(line.tiles.size() == 17 && (dist::sites() != 2 ||
        (line.owners[8] == 0 && line.owners[9] == 1 && line.tiles[8].level != line.tiles[9].level)),
        "missing coarse/fine transition");
    auto time = line.advance(0, end);
    auto const saved = line.cells;
    auto const a = line.left, b = line.right;
    double const rate = line.rate;
    line.exchange();
    // Force a late one-owner failure. Other ranks have a valid trial, but
    // must discard it and keep both their state and boundary integrals.
    bool const bad = dist::rank() == line.owners[9];
    require(!line.trial(bad ? 100. : 1.e-6), "did not reject a bad local trial");
    require(saved == line.cells && a == line.left && b == line.right && rate == line.rate, "rollback");
    while (time < end) time = line.advance(time, end);
    bool ok = true;
    for (auto const& u : line.cells)
        ok &= u[5] == line.bx && u[8] == 0 && u.sanityCheck() && (ryu || (u[2] == 0 && u[7] == 0));
    require(ok, "MHD invariant lost after retry");
}
}    // namespace

void checkMhdTube() {
    globalOptions.amr.ratio = 2;
    for (bool ryu : {false, true}) {
        globalOptions.hydro.gamma = ryu ? 5. / 3. : 2.;
        double const end = ryu ? .2 : .08;
        if (ryu) uniform<tube::ref::Reservoir>(true, end, tube::ref::ryuJones);
        else uniform<mhd::Outflow>(false, end, mhd::brioWu);
        mixed(ryu, end);
        Line idle(ryu, 4, 4, 0);
        require(idle.advance(0, .001) == .001, "idle owner failed");
    }
}

HPX_PLAIN_ACTION(checkMhdTube, checkMhdTube_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("1D MHD");
    options.add_options()("sites", po::value<int>()->required(), "Required localities");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        bool failed = vm["sites"].as<int>() != int(dist::sites());
        std::vector<hpx::future<void>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkMhdTube_action>(id));
        auto const run = [&](auto const& fn) {
            try {
                fn();
            } catch (std::exception const& e) {
                std::fprintf(stderr, "MHD tube error: %s\n", e.what());
                failed = true;
            }
        };
        run(checkMhdTube);
        for (auto& f : pending) run([&] { f.get(); });
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
