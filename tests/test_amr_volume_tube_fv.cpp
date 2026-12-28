// Uniform controls compare every accepted FV1 mode with the native 3D solver.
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

#include "amr_volume_tube_fv.hpp"

namespace {
namespace tube = amr::volume_tube;
namespace ref = problems::literature_hydro;
namespace dist = amr::distributed;

void require(bool ok, char const* message) {
    if (dist::maximum({0, 0, 0, double(!ok)})[3]) throw std::runtime_error(message);
}

template <class State>
void uniform(std::string const& name, int width, double end) {
    tube::Domains const domains{ref::Domain(name, width), ref::Domain(name, width * 2)};
    auto const& d = domains[0];
    ref::Grid<State> native(d);
    tube::Mesh<State> mesh(width, tube::layout(width, name));
    auto const visit = [&](auto const& fn) {
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& box = mesh.layout[p].box;
            forEach(box, [&](auto const& x) {
                fn(mesh.cells[p][box.flatten(x)], native.cells[d.index(x[0], x[1], x[2])]);
            });
        }
    };
    visit([](auto& u, auto const& q) { u = q; });
    tube::Stepper<State> step(mesh, domains);
    double time = 0;
    int cycles = 0;
    while (time < end) {
        double const left = end - time;
        double const expected = native.advance(time, left, 1);
        double const dt = step.advance(time, left);
        bool ok = expected == dt && native.retries == step.retries;
        visit([&](auto const& u, auto const& q) {
            for (int f = 0; f < State::fieldCount(); ++f)
                ok &= std::bit_cast<std::uint64_t>(u[f]) == std::bit_cast<std::uint64_t>(q[f]);
        });
        require(ok, "native volume state or step mismatch");
        time = dt >= left ? end : time + dt;
        ++cycles;
    }
    if (!dist::rank()) std::printf("Uniform %s width=%d cycles=%d bitwise\n", name.c_str(), width, cycles);
}

void failure() {
    using State = ref::VolumeAir;
    constexpr int width = 12;
    std::string const name = "interacting_blasts_3d";
    tube::Domains const domains{ref::Domain(name, width), ref::Domain(name, 2 * width)};
    tube::Mesh<State> mesh(width, tube::layout(width, name));
    auto const target = dist::sites() - 1;
    auto const checkVote = [&] {
        bool rejected = false;
        try {
            tube::localPhase([&] {
                if (dist::rank() == target) throw std::runtime_error("single owner failure");
            });
        } catch (std::runtime_error const&) {
            rejected = true;
        }
        require(rejected, "phase failure missed");
    };
    checkVote();
    int last = -1;
    State const initial = ref::gas<State>(1, 0, 0, 1);
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        std::ranges::fill(mesh.cells[p], initial);
        last = p;
    }
    tube::Stepper<State> step(mesh, domains);
    // A bad tracer on the last owner is detected after the energy halo.
    // Only that owner sees it. All others must discard their wall impulse.
    require(last >= 0, "missing owner work");
    if (dist::rank() == target) mesh.cells[last].back().setTau(-1.);
    bool rejected = false;
    try {
        step.advance(0, 1.e-5);
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    if (dist::rank() == target) mesh.cells[last].back().setTau(initial.getTau());
    bool ok = rejected && step.retries == 20 && !step.tauUses;
    for (auto const& b : step.boundaries) ok &= b.total == tube::Integral{};
    for (int p = 0; p < int(mesh.layout.size()); ++p)
        if (mesh.part.owns(p))
            for (auto const& u : mesh.cells[p]) ok &= u == initial;
    require(ok, "partial state or budget published on rejection");
    checkVote();
    require(step.advance(0, 1.e-5) == 1.e-5, "retry failed");
    for (auto const& b : step.boundaries) ok &= b.total[0] > 0 && !b.total[3] && !b.total[4];
    require(ok, "retry lost boundary flux");
}

}    // namespace

void checkVolumeTubeFv() {
    auto& a = globalOptions.amr;
    a.layout = "octree";
    a.levels = 0;
    a.blockSize = 4;
    a.ratio = 2;
    // A single block leaves the second owner idle in all collectives.
    uniform<ref::VolumeAir>("double_rarefaction_3d", 4, 0.15);
    a.blockSize = 2;
    uniform<ref::VolumeAir>("double_rarefaction_3d", 8, 0.15);
    uniform<ref::VolumeAir>("shu_osher_3d", 8, 1.8);
    uniform<ref::VolumeAir>("interacting_blasts_3d", 8, 0.038);
    uniform<ref::VolumeMonatomic>("leblanc_3d", 8, 6.);
    uniform<ref::VolumeMonatomic>("noh_wall_3d", 8, 0.6);
    a.levels = 1;
    failure();
}

HPX_PLAIN_ACTION(checkVolumeTubeFv, checkVolumeTubeFv_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("Volume tube physics");
    options.add_options()("sites", po::value<int>()->required(), "Required localities");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        bool failed = vm["sites"].as<int>() != int(dist::sites());
        std::vector<hpx::future<void>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkVolumeTubeFv_action>(id));
        auto const run = [&](auto const& fn) {
            try {
                fn();
            } catch (std::exception const& e) {
                std::fprintf(stderr, "Volume tube FV error: %s\n", e.what());
                failed = true;
            }
        };
        run(checkVolumeTubeFv);
        for (auto& f : pending) run([&] { f.get(); });
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
