// Uniform controls compare every accepted FV1 mode with the native 3D solver.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_planar_step.hpp"
#include "amr_volume_physical_mesh.hpp"
#include "amr_volume_physical_run.hpp"

namespace {
namespace fv = amr::physical;
namespace ref = problems::literature_hydro;
namespace dist = amr::distributed;

void require(bool ok, char const* message) {
    if (dist::maximum({0, 0, 0, double(!ok)})[3]) throw std::runtime_error(message);
}

template <class State>
void uniform(std::string const& name, int width, double end) {
    fv::Domains const domains{ref::Domain(name, width), ref::Domain(name, width * 2)};
    auto const& d = domains[0];
    ref::Grid<State> native(d);
    fv::Mesh<State> mesh(width, amr::volume_physical::layout(width, name));
    auto const visit = [&](auto const& fn) {
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& box = mesh.layout[p].box;
            forEach(box, [&](auto const& x) {
                fn(mesh.cells[p][box.flatten(x)], native.cells[d.index(x[0], x[1], x[2])]);
            });
        }
    };
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& box = mesh.layout[p].box;
        forEach(box, [&](auto const& x) {
            mesh.cells[p][box.flatten(x)] = fv::profile<State>(d, x);
        });
    }
    fv::Stepper<State> step(mesh, domains);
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

// Independent two-by-two quadrature of the upstream spherical solution on
// an off-centre face. Check both tangential momenta as well as normal flux.
void inflow() {
    using State = ref::VolumeMonatomic;
    ref::Domain const d("noh_3d", 10);
    constexpr double t = 0.18, pressure = 1.e-6;
    bool ok = true;
    for (int axis = 0; axis < 3; ++axis) {
        for (int sign : {-1, 1}) {
            amr::PointD<3> i{1, 6, 8};
            i[axis] = sign < 0 ? 0 : d.nx - 1;
            auto const f = fv::faceFlux(d, State{}, axis, sign, i, t, 0.001);
            std::array<double, 5> sum{};
            for (int k = 0; k < 4; ++k) {
                std::array<double, 3> x{};
                x[axis] = 0.5 * sign;
                for (int j = 0; j < 2; ++j) {
                    int const a = (axis + j + 1) % 3;
                    double const q = ((k >> j) & 1 ? 0.5 : -0.5) / std::sqrt(3.);
                    x[a] = (i[a] + 0.5 + q) / 10 - 0.5;
                }
                double const r = std::hypot(x[0], x[1], x[2]);
                double const v = -x[axis] / r;
                double const rho = (1 + t / r) * (1 + t / r);
                for (int j = 0; j < 3; ++j) sum[j] -= 0.25 * rho * v * x[j] / r;
                sum[axis] += 0.25 * pressure;
                sum[3] += 0.25 * rho * v;
                sum[4] += 0.25 * (0.5 * rho + 2.5 * pressure) * v;
            }
            for (int j = 0; j < 5; ++j) ok &= std::abs(f[j] - sum[j]) < 1.e-13;
        }
    }
    require(ok, "wrong Noh face flux");
}

void failure() {
    using State = ref::VolumeAir;
    constexpr int width = 10;
    std::string const name = "implosion_3d";
    fv::Domains const domains{ref::Domain(name, width), ref::Domain(name, 2 * width)};
    fv::Mesh<State> mesh(width, amr::volume_physical::layout(width, name));
    auto const target = dist::sites() - 1;
    auto const checkVote = [&] {
        bool rejected = false;
        try {
            fv::localPhase([&] {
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
    fv::Stepper<State> step(mesh, domains);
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
    for (auto const& b : step.boundaries) ok &= std::ranges::all_of(b.total, [](double v) { return v == 0; });
    for (int p = 0; p < int(mesh.layout.size()); ++p)
        if (mesh.part.owns(p))
            for (auto const& u : mesh.cells[p]) ok &= u == initial;
    require(ok, "partial state or budget published on rejection");
    checkVote();
    require(step.advance(0, 1.e-5) == 1.e-5, "retry failed");
    for (auto const& b : step.boundaries) ok &= b.total[b.axis] > 0 && !b.total[3] && !b.total[4];
    require(ok, "retry lost boundary flux");
}

}    // namespace

void checkVolumePhysical() {
    auto& a = globalOptions.amr;
    a.layout = "octree";
    a.levels = 0;
    a.blockSize = 4;
    a.ratio = 2;
    // Exercise an idle site and native boundary quadrature on all axes.
    uniform<ref::VolumeAir>("implosion_3d", 4, 0.012);
    a.blockSize = 2;
    uniform<ref::VolumeAir>("implosion_3d", 8, 2.5);
    uniform<ref::VolumeMonatomic>("noh_3d", 8, 0.6);
    a.levels = 1;
    a.subcycle = false;
    a.regridByFineStep = false;
    a.regridInterval = 0;
    a.batchCycles = 0;
    a.distributed = dist::sites() > 1;
    inflow();
    failure();
    if (!dist::rank()) std::puts("PASS global failure votes, rollback, retry and wall impulse");
}

HPX_PLAIN_ACTION(checkVolumePhysical, checkVolumePhysical_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    namespace po = hpx::program_options;
    po::options_description options("Physical volume FV");
    options.add_options()("sites", po::value<int>()->required(), "Required localities");
    options.add_options()("full", "Write both nominal-time volume solutions");
    options.add_options()("fine", "Write the higher-resolution Noh solution");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map& vm) {
        bool failed = vm["sites"].as<int>() != int(dist::sites());
        std::vector<hpx::future<void>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkVolumePhysical_action>(id));
        auto const run = [&](auto const& fn) {
            try {
                fn();
            } catch (std::exception const& e) {
                std::fprintf(stderr, "Physical volume FV error: %s\n", e.what());
                failed = true;
            }
        };
        run(checkVolumePhysical);
        for (auto& f : pending) run([&] { f.get(); });
        if (!failed && (vm.count("full") || vm.count("fine"))) {
            std::string const restart;
            run([&] {
                for (auto const name : {"implosion_3d", "noh_3d"}) {
                    bool const noh = std::string_view(name) == "noh_3d";
                    if (vm.count("fine") && !noh) continue;
                    int const width = vm.count("fine") ? 24 : 10;
                    problems::runAmrVolumePhysical({name, noh ? 0.6 : 2.5, width, 1, true, 0, restart, 0});
                }
            });
        }
        hpx::finalize();
        return int(failed);
    }, argc, argv, params);
}
