// Exercise the real AMR calls on one or two HPX localities. The harness
// compares numerical results and checks APEX output after HPX shutdown.
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_gravity.hpp"
#include "amr_hydro.hpp"
#include "amr_layout.hpp"
#include "amr_parallel.hpp"
#include "amr_radiation_hydro.hpp"
#include "options.hpp"

int checkApexPhysics();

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

int runApexChecks() {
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
    auto const site = amr::distributed::rank();
    bool const distributed = amr::distributed::sites() > 1;
    // Cross the center of the octree in one accepted step. The endpoints
    // have different owners on the two-locality run.
    std::array particles{
        dark_matter::Particle{{.499999, .499999, .499999}, {.2, .2, .2}, 1.e-6},
        dark_matter::Particle{{.8, .6, .3}, {.01, .02, .03}, 2.e-6}};
    std::vector<amr::distributed::Body> owned;
    if (distributed) {
        for (std::size_t id = 0; id < particles.size(); ++id) {
            auto const p = amr::distributed::particlePatch(mesh, 1., particles[id].position);
            if (mesh.owns(p)) owned.push_back({id, particles[id]});
        }
    }
    amr::PeriodicGravity field(mesh, 1., 1., &traffic,
        std::span(particles).first(site ? 0 : particles.size()), true, distributed ? &owned : nullptr);
    double const dt = field.advance(0., end, amr::TimeStepping::synchronized);
    amr::AderHydro3D ader(n, 0, layout, std::move(owners));
    ader.initialize(initial);
    double const adt = ader.advance(0., end);
    double const energy = field.potentialEnergy();
    amr::M1Mesh light(n, 0, layout, false, false, true);
    for (std::size_t p = 0; p < light.size(); ++p)
        if (light.owns(p))
            for (auto &u : light.state(p))
                u = RadiationState<double>({0., 0., 0., 1. + .01 * p});
    double const rdt = light.advance(end, amr::TimeStepping::synchronized, 1., 1., false,
        [](auto const &u) {
            if (!u.sanityCheck()) throw std::runtime_error("Invalid APEX test radiation state");
        });
    std::uint64_t hash = 14695981039346656037ULL;
    auto const add = [&](double value) {
        hash = (hash ^ std::bit_cast<std::uint64_t>(value)) * 1099511628211ULL;
    };
    for (std::size_t p = 0; p < light.size(); ++p)
        if (light.owns(p))
            for (auto const &u : light.state(p))
                for (double value : u) add(value);
    auto const record = [&](auto const &body) {
        for (double x : body.position) add(x);
        for (double v : body.momentum) add(v);
        add(body.mass);
    };
    if (distributed) {
        for (auto const &body : owned) {
            add(double(body.id));
            record(body.particle);
        }
    } else {
        for (auto const &body : particles) record(body);
    }
    std::printf("apex_check site=%zu dt=%a adt=%a binding=%a residual=%a "
                "bytes=%zu packets=%zu rk=%llx ader=%llx fields=%llx\n",
        site, dt, adt, energy, field.residual(), traffic.gravityBytes, traffic.gravityPackets,
        static_cast<unsigned long long>(fingerprint(mesh)), static_cast<unsigned long long>(fingerprint(ader)),
        static_cast<unsigned long long>(hash));
    // Only locality zero finishes the ordered binding-energy reduction.
    return dt != end || adt != end || rdt != end || (!site && !(energy < 0.)) ||
        !(field.residual() <= 1.e-10) || (!distributed && checkApexPhysics());
}

// Only the remote action emits this label, so seeing it tests the receiver.
int checkApexWorker() {
    OCTOII_APEX_SCOPE(actionTime, "actions.check_amr_apex");
    return runApexChecks();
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
        int errors = runApexChecks();
        for (auto &result : results)
            errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
