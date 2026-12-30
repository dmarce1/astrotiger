// Exercise the real AMR calls on one or two HPX localities. The harness
// compares numerical results and checks APEX output after HPX shutdown.
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "amr_gravity.hpp"
#include "amr_hydro.hpp"
#include "amr_layout.hpp"
#include "amr_parallel.hpp"
#include "options.hpp"

// Include every owned coefficient in the comparison, without gathering fields.
std::uint64_t fingerprint(auto const &mesh) {
    std::uint64_t hash = 14695981039346656037ULL;
    for (std::size_t p = 0; p < mesh.size(); ++p)
        if (mesh.owns(p))
            for (auto const &field : mesh.state(p))
                for (auto const &mode : field)
                    for (double value : mode)
                        hash = (hash ^ std::bit_cast<std::uint64_t>(value)) * 1099511628211ULL;
    return hash;
}

int checkApexWorker() {
    // Exercise the extra HPX task even when CTest assigns a single OS thread.
    amr::runPatches(2, 2, nullptr, [](void const *, std::size_t) {});
    using Gas = amr::Hydro3D::State;
    auto const initial = [](auto const &x) {
        double const rho = 1. + 0.1 * std::cos(2 * std::numbers::pi * x[0]);
        return Gas({0, 0, 0, rho, 1.5, Gas::entropyTracer(1.5)});
    };
    constexpr int n = 8;
    constexpr double end = 1.e-5;
    globalOptions.amr.parallel = true;
    auto const layout = amr::makeLayout<3>(n, {}, amr::LayoutMode::octree, 4);
    std::vector<std::size_t> owners(layout.size());
    for (std::size_t p = 0; p < layout.size(); ++p)
        owners[p] = p % amr::distributed::sites();
    amr::Hydro3D mesh(n, 0, layout, owners);
    mesh.initialize(initial);
    amr::distributed::Result traffic;
    amr::PeriodicGravity field(mesh, 1., 1., &traffic);
    double const dt = field.advance(0., end, amr::TimeStepping::synchronized);
    amr::AderHydro3D ader(n, 0, layout, std::move(owners));
    ader.initialize(initial);
    double const adt = ader.advance(0., end);
    auto const site = amr::distributed::rank();
    double const energy = field.potentialEnergy();
    std::printf("apex_check site=%zu dt=%a adt=%a binding=%a residual=%a "
                "bytes=%zu packets=%zu rk=%llx ader=%llx\n",
        site, dt, adt, energy, field.residual(), traffic.gravityBytes, traffic.gravityPackets,
        static_cast<unsigned long long>(fingerprint(mesh)), static_cast<unsigned long long>(fingerprint(ader)));
    // Only locality zero finishes the ordered binding-energy reduction.
    return dt != end || adt != end || (!site && !(energy < 0.)) || !(field.residual() <= 1.e-10);
}

HPX_PLAIN_ACTION(checkApexWorker, checkApexWorkerAction);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        auto const peers = hpx::find_remote_localities();
        std::vector<hpx::future<int>> results;
        for (auto const &peer : peers)
            results.push_back(hpx::async<checkApexWorkerAction>(peer));
        int errors = checkApexWorker();
        for (auto &result : results)
            errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
