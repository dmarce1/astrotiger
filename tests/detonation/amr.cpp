// Local production AMR coupling checks. Reverse the transport order to
// detect accidental use of native network indices as field numbers.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "physical_constants.hpp"
#include "amr_gravity.hpp"
#include "amr_hydro.hpp"
#include "detonation_amr.hpp"
#include "helmholtz_state.hpp"
#include "nuclear_dg.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"
#include "white_dwarf.hpp"

namespace {

using Mesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;

void require(bool ok, char const *message) {
    if (!ok)
        throw std::runtime_error(message);
}

void configure() {
    globalOptions = {};
    auto &h = globalOptions.hydro;
    h.eos = "helmholtz";
    h.densityUnit = 1.e7;
    h.velocityUnit = 2.e8;
    auto &b = globalOptions.burn;
    b.hydro = true;
    b.timeUnit = 1.e-4;
    b.fuel = "{{0.98,He-4},{0.02,C-12}}";
    nuclear::prepareHydro(globalOptions);
    std::string names;
    for (int i = h.species; i-- > 0;) {
        if (!names.empty())
            names += ',';
        names += h.composition[i][0].particle.symbol();
    }
    h.composition = chemistry::Composition::parse(names);
    nuclear::prepareHydro(globalOptions);
}

Mesh::State state(double t, double velocity) {
    auto const &h = getOptions().hydro;
    auto const mix = h.composition.plasma(getOptions().burn.initial, 0);
    helmholtz::Eos const eos;
    auto const gas = eos.evaluate({t, h.densityUnit, mix.abar, mix.zbar});
    double const e = gas.total.energy.value / (h.velocityUnit * h.velocityUnit);
    return {{velocity, 0, 0, 1., e + 0.5 * velocity * velocity}};
}

void shockTest() {
    Mesh mesh(4, 1);
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    auto const left = state(2.5e9, 0.05), right = state(2.e8, -0.05);
    mesh.initialize([&](auto const &x) { return x[0] < 0.5 ? left : right; });
    auto const rates = detonation::crossingRates(mesh);
    // 16 coarse and 64 fine faces compress at x=1/2. The periodic seam expands.
    require(std::ranges::count(rates[0], 0.) == 16 && std::ranges::count(rates[1], 0.) == 64,
        "Incorrect mixed-level shock mask");
    for (std::size_t p = 0; p < mesh.size(); ++p)
        for (double &m : mesh.state(p)[0][0])
            m = -m;
    auto const reversed = detonation::crossingRates(mesh);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        require(reversed[p].front() != rates[p].front(), "Periodic shock direction");
        for (std::size_t i = 0; i < reversed[p].size(); ++i)
            require(reversed[p][i] > 0 || rates[p][i] > 0, "Expansion falsely suppressed");
    }

    // Every cell now touches a compressive face. Check both native source
    // halves, not just the standalone sensor.
    Mesh train(4, 0);
    train.initialize([&](auto const &x) { return int(4 * x[0]) % 2 ? right : left; });
    auto const mask = detonation::crossingRates(train);
    require(std::ranges::all_of(mask[0], [](double value) { return value == 0; }),
        "Incomplete shock train");
    // Check bypass in isolation. A sentinel mode in an absent isotope
    // would be changed by the positivity projection on an unmasked cell.
    species::Block test;
    static_cast<species::Field &>(test) = train.speciesField(0);
    test.count = train.speciesCount();
    if (!test.higher.empty()) {
        test.higher.front() = 1.e-12;
        double const delta = nuclear::react<3, Mesh::order, Degree::total, Mesh::Grid::InvalidMean>(
            train.state(0), test, 1.e-7, false, {mask[0], 0.1});
        require(delta == 0 && test.higher.front() == 1.e-12,
            "Masked source changed a higher mode");
    }
    train.enableDetonation();
    double const step = train.advance(0., 1.e-7);
    require(step > 0 && train.lastNuclearHeat() == 0, "A captured shock burned");
}

void ignitionTest() {
    // Minimal synthetic white dwarf handoff. Isothermal 1 GK C/O should
    // stay coarse. Four slightly denser He-rich cells should trigger tags
    // solely from their transported composition. No SCF equilibrium assumed.
    auto const &o = getOptions();
    white_dwarf::Data data{};
    data.model.width = 4;
    data.model.spacing = 0.25;
    data.model.density.resize(64);
    data.densityUnit = o.hydro.densityUnit;
    data.velocityUnit = o.hydro.velocityUnit;
    data.lengthUnit = o.burn.timeUnit * data.velocityUnit;
    data.gravitationalConstant = PhysicalConstants::gravitationalConstant<double>() * data.densityUnit * o.burn.timeUnit * o.burn.timeUnit;
    std::ranges::copy(o.burn.slot, data.slot.begin());
    auto const material = [&](char const *fuel, double density) {
        auto const x = nuclear::fuel(chemistry::Composition::parse(fuel));
        white_dwarf::Material result{};
        for (std::size_t i = 0; i < x.size(); ++i)
            result.partial[data.slot[i]] = density * x[i];
        auto const plasma = o.hydro.composition.plasma(result.partial, 0);
        result.temperature = 1.e9;
        auto const gas = helmholtz::Eos{}.evaluate(
            {result.temperature, density * data.densityUnit, plasma.abar, plasma.zbar});
        double const scale = data.velocityUnit * data.velocityUnit;
        result.internal = density * gas.total.energy.value / scale;
        result.pressure = gas.total.pressure.value / (data.densityUnit * scale);
        return result;
    };
    auto const co = material("{{0.5,C-12},{0.5,O-16}}", 1.);
    data.background = {{0, 0, 0, 1., co.internal}, co};
    Mesh mesh(4, 1, amr::LayoutMode::octree, 2);
    white_dwarf::initialize(mesh, data);
    require(detonation::taggedLayout(mesh, 2.).empty(), "False C/O ignition tag");
    data.occupied.push_back({26, material(o.burn.fuel.c_str(), 1.01)});
    for (int j : {1, 2})
        for (int k : {1, 2})
            data.model.density[16 + 4 * j + k] = 1.01;
    white_dwarf::initialize(mesh, data);
    auto const layout = detonation::taggedLayout(mesh, 2.);
    require(std::ranges::any_of(layout, [](auto const &box) { return box.level == 1; }),
        "Missing hot helium refinement");
    auto const total = mesh.totals();
    detonation::Policy policy;
    policy.fraction = 1.e-5;
    mesh.enableDetonation(policy);
    amr::PeriodicGravity gravity(mesh, 1., data.gravitationalConstant,
        std::span<dark_matter::Particle>{});
    gravity.regrid(layout);
    auto const refined = mesh.totals();
    for (int k = 0; k < 5; ++k)
        require(std::abs(total[k] - refined[k]) < 2.e-12, "Nonconservative ignition regrid");
    require(mesh.cells() > 64, "No fine cells");

    double const binding = gravity.potentialEnergy();
    auto const accepted = gravity.advanceBatch(0., 1.e-5, 1, amr::TimeStepping::subcycle);
    require(accepted.time > 0 && accepted.sourceHeat > 0, "Missing reactive heat");
    auto const final = mesh.totals();
    require(std::abs(final[3] - total[3]) < 1.e-12, "Lost gas on mesh");
    require(std::abs(final.back() - refined.back() + gravity.potentialEnergy() - binding -
                accepted.sourceHeat) < 2.e-11, "Incorrect gas + gravity - heat balance");
}

void limitTest() {
    Mesh free(4, 0), limited(4, 0);
    auto const hot = state(1.e9, 0);
    auto uniform = [&](auto const &) { return hot; };
    free.initialize(uniform);
    limited.initialize(uniform);
    detonation::Policy policy;
    policy.fraction = 1.e-6;
    limited.enableDetonation(policy);
    double const dt = free.advance(0., 1.e-5);
    require(limited.advance(0., dt) == dt, "Unexpected trial rejection");
    double const heat = limited.lastNuclearHeat();
    require(heat > 0 && heat < free.lastNuclearHeat(), "Ineffective crossing limit");
    require(std::abs(limited.totals().back() - hot.back() - heat) < 2.e-12,
        "Burn accounting on uniform mesh");
}

#ifdef OCTOII_JAMES
void diodeWorkTest() {
    Mesh mesh(4, 0);
    mesh.enableDiode();
    auto const gas = state(1.e9, 0.);
    mesh.initialize([&](auto const &) { return gas; });
    auto &u = mesh.state(0);
    auto &energy = u[4];
    double const e = energy[0][0];
    // A troubled mode invalidates some nodes, while the mean can
    // supply a small debit. Gas and composition must be limited together.
    energy[1][0] = 2 * e;
    mesh.speciesField(0).higher[0] = 1.e-8;
    require(amr::gravity_work::reserve(u, 0) == 0, "Missing polynomial deficit");
    std::vector<std::vector<double>> work(1, std::vector<double>(64));
    work[0][0] = -1.e-6 * e;
    amr::gravity_work::apply(mesh, work);
    require(energy[0][0] == e - 1.e-6 * e && energy[1][0] == 0 &&
        mesh.speciesField(0).higher[0] == 0, "Diode gravity work did not limit the troubled cell");
    require(energy[0][1] == e, "Unnecessary atmospheric transfer");
    std::ranges::fill(work[0], -2 * e);
    bool rejected = false;
    try {
        amr::gravity_work::apply(mesh, work);
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && energy[0][1] == e, "Invalid gravity debit committed");
}

void diodeTest() {
    // A uniform through-flow would have zero net loss on a periodic mesh.
    // The diode blocks the inlet, with either a coarse or fine outlet.
    for (double velocity : {-0.2, 0.2}) {
        Mesh mesh(4, 1);
        mesh.enableDiode();
        mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
        auto const gas = state(2.e8, velocity);
        mesh.initialize([&](auto const &) { return gas; });
        mesh.enableDetonation();
        int crossings = 0;
        mesh.visitNeighborFaces([&](amr::Cell l, amr::Cell r, int axis) {
            if (l.patch != r.patch) {
                require(axis == 0 && l.patch == 0, "Wrapped diode neighbor");
                ++crossings;
            }
        });
        require(crossings == 64, "Missing interior mortars at diode");
        amr::PeriodicGravity gravity(mesh, 1., 0.125, std::span<dark_matter::Particle>{},
            gravity::Method::multigrid, true);
        auto const initial = mesh.totals();
        auto const step = gravity.advanceBatch(0., 1.e-5, 1, amr::TimeStepping::subcycle);
        auto const final = mesh.totals();
        auto const loss = mesh.lastOutflow();
        require(step.fineSteps == 2 && std::abs(loss[3] / step.time - 0.2) < 1.e-3,
            "Incorrect one-sided mass flux");
        require(std::abs(final[3] - initial[3] + loss[3]) < 2.e-12, "Diode mass imbalance");
        require(std::abs(mesh.lastOutflowJz()) < 2.e-12, "Asymmetric diode torque");
        require(loss[4] > 0 && loss[5] < 0 && std::abs(final[4] - initial[4] +
            step.finalPotential - step.initialPotential + loss[4] + loss[5] -
            step.sourceHeat) < 2.e-11, "Diode energy imbalance");
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &rho = mesh.state(p).getDensity()[0];
            auto const partial = mesh.species(p);
            for (std::size_t i = 0; i < rho.size(); ++i) {
                double sum = 0;
                for (int s = 0; s < mesh.speciesCount(); ++s)
                    sum += partial[s * rho.size() + i];
                require(std::abs(sum - rho[i]) < 2.e-13, "Diode species imbalance");
            }
        }
    }
}
#endif

}    // namespace

int main() {
    char name[] = "amr_detonation";
    char mask[] = "--hpx:use-process-mask";
    char *argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        configure();
        shockTest();
        ignitionTest();
        limitTest();
#ifdef OCTOII_JAMES
        diodeWorkTest();
        diodeTest();
#endif
        std::cout << "Local 3D AMR detonation checks passed\n";
        return hpx::local::finalize();
    }, 2, argv, params);
}
