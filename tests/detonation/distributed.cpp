// Exercise the DWD synchronization boundary without a relaxed stellar model.
// A compressive jump lies on every coarse-fine face of the locality cut.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>

#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "physical_constants.hpp"
#include "amr_gravity.hpp"
#include "detonation_amr.hpp"
#include "dwd_distributed.hpp"
#include "nuclear.hpp"

namespace {

using Mesh = dwd::OrbitMesh;
using Field = amr::PeriodicGravity<Mesh>;

void require(bool ok, char const *message) {
    if (!ok) throw std::runtime_error(message);
}

void check() {
    dwd::Settings settings;
    settings.width = 4;
    settings.levels = 1;
    settings.length = 1.e7;
    settings.fraction = 1.e-3;
    dwd::configureHydro(settings.length, settings.levels, settings.regrid);
    Mesh mesh(4, 1);
    mesh.enableDiode();
    mesh.enableDetonation({.fraction = settings.fraction});
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    auto const &options = getOptions();
    auto const &h = options.hydro;
    auto const gas = [&](double rho, double temperature, double u) {
        auto const plasma = h.composition.plasma(options.burn.initial, 0);
        auto const eos = helmholtz::Eos{}.evaluate({temperature, rho * h.densityUnit, plasma.abar, plasma.zbar});
        double const e = eos.total.energy.value / (h.velocityUnit * h.velocityUnit);
        return Mesh::State{{rho * u, 0., 0., rho, rho * (e + .5 * u * u)}};
    };
    auto const left = gas(1.2, 1.35e9, .05);
    auto const right = gas(.8, 8.e8, -.05);
    mesh.initialize([&](auto const &x) { return x[0] < .5 ? left : right; });
    auto const rates = detonation::crossingRates(mesh);
    require(std::ranges::count(rates[0], 0.) == 16 && std::ranges::count(rates[1], 0.) == 64,
        "Incorrect coarse-fine shock mask");
    double const gravityConstant = PhysicalConstants::gravitationalConstant<double>() * h.densityUnit * std::pow(options.burn.timeUnit, 2);
    Field field(mesh, 1., gravityConstant, std::span<dark_matter::Particle>{},
        gravity::Method::multigrid, true);
    auto const initial = mesh.totals();
    double const binding = field.potentialEnergy();
    // Only the hot side should reject the first trial. Compare the entire
    // recovered interval with one started at the final accepted duration.
    auto const *retry = std::getenv("OCTOII_DWD_TEST_RETRY");
    if (retry) globalOptions.burn.maxEnergyFraction = 1.e-8;
    double const until = retry ? std::stod(retry) : 1.e-6;
    auto const step = dwd::advance(mesh, field, settings, gravityConstant, 0., until);
    auto const &result = step.evolution;
    auto const sites = amr::distributed::sites();
    require(result.time > 0 && result.cycles == 1 && result.fineSteps == 2 &&
            result.sourceHeat > 0, "Missing synchronized burning or subcycling");
    if (sites > 1)
        require(result.packets && result.bytes && result.gravityPackets && result.gravityBytes &&
                result.transferPackets == 2 * (sites - 1), "Expected remote hydro and gravity work");
    auto const final = mesh.totals();
    double const mass = final[3] - initial[3] + step.escapedMass;
    double const energy = final[4] - initial[4] + field.potentialEnergy() - binding -
        result.sourceHeat + step.escapedEnergy;
    std::cout << std::setprecision(17) << "dwd_hot sites=" << sites << " dt=" << result.time
        << " heat=" << result.sourceHeat << " mass_error=" << mass << " energy_error=" << energy
        << " packets=" << result.packets << " halo_bytes=" << result.bytes
        << " field_bytes=" << result.gravityBytes << " state_bytes=" << result.transferBytes << '\n';
    require(std::abs(mass) < 2.e-12 && std::abs(energy) < 2.e-10, "DWD conservation failure");
    std::ofstream dump;
    if (auto const *path = std::getenv("OCTOII_DWD_TEST_OUTPUT")) {
        dump.exceptions(std::ios::badbit | std::ios::failbit);
        dump.open(path, std::ios::binary);
    }
    auto const record = [&](double value) {
        require(std::isfinite(value), "Nonfinite DWD result");
        if (dump.is_open()) dump.write(reinterpret_cast<char const *>(&value), sizeof(value));
    };
    for (double value : {result.time, result.sourceHeat, field.potentialEnergy(),
             step.escapedMass, step.escapedEnergy, step.escapedJ})
        record(value);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        for (auto const &component : mesh.state(p))
            for (auto const &mode : component)
                for (double value : mode) record(value);
        auto const &x = mesh.speciesField(p);
        for (double value : x.density) record(value);
        for (double value : x.higher) record(value);
        for (std::size_t i = 0; i < x.cells; ++i) {
            double total = 0;
            for (std::size_t s = 0; s < nuclear::count; ++s)
                total += x.density[s * x.cells + i];
            require(std::abs(total - mesh.state(p)[3][0][i]) < 2.e-12, "Inconsistent isotope sum");
            record(field.potential(p, i));
            for (double value : field.acceleration(p, i)) record(value);
        }
    }
    if (dump.is_open()) dump.close();
    // A thermal debit at a non-central cell flattens its density slope.
    // Reconstructing the force from a checkpoint sees the flattened modes.
    auto difference = [&](Field const &a, Field const &b) {
        double error = 0.;
        for (std::size_t p = 0; p < mesh.size(); ++p)
            for (int i = 0; i < mesh.region(p).box.volume(); ++i) {
                auto const x = a.acceleration(p, i), y = b.acceleration(p, i);
                for (int d = 0; d < 3; ++d)
                    error = std::max(error, std::abs(x[d] - y[d]));
            }
        return error;
    };
    auto rebuild = [&] {
        return Field(mesh, 1., gravityConstant, std::span<dark_matter::Particle>{},
            gravity::Method::multigrid, true);
    };
    require(difference(field, rebuild()) == 0, "Restart changed the endpoint force");
    constexpr int slope = DgModeTable<double, 3, Mesh::order, Degree::total>::pairs[0][0].high;
    auto &u = mesh.state(0);
    auto &x = mesh.speciesField(0);
    u[3][slope][0] = .1 * u[3][0][0];
    for (std::size_t s = 0; s < nuclear::count; ++s)
        x.higher[(s * (u[3].size() - 1) + slope - 1) * x.cells] = .1 * x.density[s * x.cells];
    u[4][slope][0] = 2. * u[4][0][0];
    auto endpoint = rebuild();
    mesh.limitGravityWork(0);
    require(u[3][slope][0] == 0, "Expected thermal limiter to flatten gas");
    endpoint.refitIsolated();
    require(difference(endpoint, rebuild()) == 0, "Restart changed the limited force");
}

}    // namespace

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([](int, char **) {
        int status = 0;
        try {
            check();
        } catch (std::exception const &error) {
            std::cerr << error.what() << '\n';
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
