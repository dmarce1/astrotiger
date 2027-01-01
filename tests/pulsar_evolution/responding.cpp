// The first interior shell contains a sparse source. Compare it against the
// same freely responding wind with the patch disabled, through t = 0.32.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "grrad.hpp"
#include "pulsar_evolution_feedback.hpp"
#include "checks.hpp"

namespace {

using namespace pulsar::v1;
using namespace pulsar::checks;
namespace gap = ffe::gr::gap;
namespace kinetic = radiation::gap;

constexpr auto metric = fo_ccz4::minkowski();

// Flat supported column, same footprint as the gap. Deposit only the
// available kinetic energy. Keep the returned rest energy separate.
struct Column {
    grmhd::Conserved gas;
    grrad::State light;

    Column(double rho, double field)
      : gas(grmhd::fromPrimitive(metric, {rho, {}, .1 * rho, {0., 0., field}, 0.}, 5. / 3))
      , light(grrad::Frame(metric).pack(1.e-4 * rho, {})) {}

    void advance(double heatDensity, grrad::Opacity const &material, double dt) {
        gas[grmhd::tau] += heatDensity;
        grrad::exchange(metric, light, gas, material, dt);
    }
};

// Partition the discrete Poynting balance across the first radial face.
// With centered differences, the two cross-node terms cancel in the full
// sum and give this flux on cutting it. The endpoint carries half weight.
// Only this validation fixture samples two planes at every accepted step.
struct Cut {
    double stored{}, power{};
};

Cut cut(gr::Magnetosphere const &shell) {
    auto const &mesh = shell.mesh();
    auto const grid = mesh.grid();
    Cut sum;
    for (int j = 0; j < grid.polar; ++j) {
        auto const &a = mesh.point(0, j), &b = mesh.point(1, j);
        for (int k = 0; k < grid.azimuth; ++k) {
            auto const u = shell.fields(0, j, k), v = shell.fields(1, j, k);
            auto const eu = a.covector(a.electric(u)), hu = a.covector(a.magnetic(u));
            auto const ev = b.covector(b.electric(v)), hv = b.covector(b.magnetic(v));
            sum.stored += a.volume() * a.killingEnergy(u);
            sum.power += cross(eu, hv).x + cross(ev, hu).x;
        }
    }
    double const weight = .5 * mesh.solidAngleStep();
    return {weight * sum.stored, weight * sum.power};
}

struct Response {
    double impulse, spin, current, voltage, heat, transfer;
    double residual, boundary, bulk;
};

Response wind(int steps, bool active, int radial = 9, bool inertia = false) {
    auto const scale = Scale::solar();
    double const q = 5. / scale.fieldGauss;
    stellar::Setup setup;
    setup.grid = {radial, 12, 12, 3};
    setup.shells = 4;
    setup.omega = .1;
    setup.surfaceInertia = inertia;
    // Preserve the magnetization of the default wind at the weak field
    // used by the returning-beam control.
    Coupled<> run(stellar::System::wind(setup, q, 16 * q * q));
    auto const &m = run.star().exterior();
    auto const before = run.balance().endpoint;
    gap::Site const site(m, {1, 0, 0}, {scale.lengthCm, scale.fieldGauss}, setup.omega, 1.e7);
    auto const &d = site.initial;
    double const count = .02 * std::abs(d.corotation) * d.area * d.length / kinetic::e;
    if (active) {
        gap::Tube tube(site, 8, 4, {{.002 * d.length, {-1.}, count, kinetic::Sign::electron},
            {.998 * d.length, {1.}, count, kinetic::Sign::positron}});
        double const charge = tube.state().inventory().charge();
        tube.supply(kinetic::Sign::electron, count, {.5});
        run.add(site, std::move(tube), charge);
    }
    double const volume = d.area / (scale.lengthCm * scale.lengthCm * scale.lengthCm);
    double const rho = 100 * count * kinetic::rest / (volume * scale.erg);
    grrad::Opacity const material{50., 0., rho, 5. / 3};
    Column hot(rho, d.magnetic / scale.fieldGauss), cold = hot;
    double const dt = .32 / steps;
    require(dt <= run.maxStep(), "Coupled CFL");
    double current = 0, voltage = 0, mismatch = 0;
    auto const initial = cut(m);
    double last = initial.power, through = 0;
    int receipts = 0;
    for (int n = 0; n < steps; ++n) {
        run.advance(dt, [&](std::size_t i, Interval step, auto const &patch) {
            require(i == 0 && step.sequence == static_cast<unsigned>(n), "Stale return");
            ++receipts;
            auto const &r = patch.result;
            current += r.current;
            voltage += r.voltage;
            mismatch = std::max(mismatch, std::abs(patch.chargeMismatch));
            hot.advance(r.heat / (scale.erg * volume), material, step.dt);
            cold.advance(0, material, step.dt);
        });
        // Independent endpoint quadrature. No RK state or extra full grid.
        double const power = cut(m).power;
        through += .5 * dt * (last + power);
        last = power;
    }
    require(receipts == (active ? steps : 0), "Missing or duplicated returns");
    auto const b = run.balance();
    auto const &t = b.total;
    auto const &p = t.patches;
    auto const &a = b.endpoint;
    double const gas = volume * (hot.gas[grmhd::tau] - cold.gas[grmhd::tau]);
    double const light = volume * (hot.light[0] - cold.light[0]);
    double const change = a.exterior.energy - before.exterior.energy;
    double const total = b.energyError(before.exterior.energy, gas, light);
    double const thermal = gas + light - p.heat;
    double const inner = cut(m).stored - initial.stored;
    double const boundary = inner + through - t.fields.injected;
    double const bulk = (change - inner) + t.fields.escaped + t.fields.killingLoss +
        p.exteriorWork - through;
    double const parts = boundary + bulk + t.surfaceError() + p.kineticError() +
        p.couplingError() + thermal;
    double const spin = run.star().omega(0);
    double const transfer = active ? p.couplingError() /
        (std::abs(p.driver - p.fieldChange) + std::abs(p.exteriorWork)) : 0;
    require(t.spin && t.spin->energy > 0 && t.spin->angularMomentum > 0, "Stellar loss");
    double const loss = t.spin->energy;
    std::cout << "torsion active=" << active << " steps=" << steps
              << " omega_cap=" << spin << " max_dOmega=" << a.maxSpinChange
              << " torque=" << t.impulse / m.time() << " spin_loss_erg=" << t.spin->energy * scale.erg
              << " injected_erg=" << t.fields.injected * scale.erg
              << " escaped_EM_erg=" << t.fields.escaped * scale.erg
              << " delta_EM_erg=" << change * scale.erg
              << " corrections_erg=" << t.fields.killingLoss * scale.erg
              << " kinetic_work_erg=" << p.exteriorWork * scale.erg
              << " supplied_erg=" << p.supply * scale.erg << " returned_erg=" << p.returned * scale.erg
              << " escaped_erg=" << p.escaped * scale.erg << " storage_erg=" << p.storage * scale.erg
              << " photons_erg=" << (p.photons + p.incident) * scale.erg
              << " heat_erg=" << p.heat * scale.erg << " gas_erg=" << gas * scale.erg
              << " M1_erg=" << light * scale.erg << " thermal_error_erg=" << thermal * scale.erg
              << " mean_I_statC_s=" << current / steps << " mean_V_statV=" << voltage / steps
              << " max_rho_mismatch_cgs=" << mismatch << " transfer_error=" << transfer
              << " charge_error_statC=" << p.chargeError() * scale.statC
              << " surface_error/loss=" << t.surfaceError() / t.spin->energy
              << " torque_error/impulse=" << t.angularMomentumError() / t.impulse
              << " J_remainder/impulse=" << b.angularRemainder(before.exterior.angular) / t.impulse
              << " residual/loss=" << total / t.spin->energy
              << " radial=" << radial << " delta_inner/loss=" << inner / loss
              << " through/loss=" << through / loss << " boundary/loss=" << boundary / loss
              << " bulk/loss=" << bulk / loss << " kinetic/loss=" << p.kineticError() / loss
              << " coupling/loss=" << p.couplingError() / loss
              << " residual/E0=" << total / before.exterior.energy
              << " divB/q=" << a.field.maxDivB / q << " maxEB=" << a.field.maxEB << '\n';
    if (inertia) {
        double const numerical = b.numericalEnergyError(before.exterior.energy, gas, light);
        double const angular = b.numericalAngularRemainder(before.exterior.angular);
        std::cout << "surface_inertia active=" << active
                  << " reaction/loss=" << b.reaction.energy / loss
                  << " reaction/impulse=" << b.reaction.angular / t.impulse
                  << " physical_escape/loss=" << t.fields.escaped / loss
                  << " numerical_escape/loss=" << b.outgoing.energy / loss
                  << " numerical_residual/loss=" << numerical / loss
                  << " numerical_J/impulse=" << angular / t.impulse << '\n';
        // Independently assemble the exterior+star result using one trace.
        double const expected = change + b.outgoing.energy + t.fields.killingLoss +
            p.netCost() + thermal - loss;
        double const expectedJ = a.exterior.angular - before.exterior.angular +
            b.outgoing.angular + b.removedAngular - t.spin->angularMomentum;
        require(std::abs(boundary) < std::abs(b.reaction.energy) && b.reaction.angular != 0 &&
                std::abs(numerical - expected) < 1.e-12 * loss &&
                std::abs(angular - expectedJ) < 1.e-12 * t.impulse,
            "Repeated conductor reaction or outgoing flux");
    } else {
        require(b.reaction.energy == 0 && b.reaction.angular == 0, "Unexpected surface reaction");
    }
    require(a.maxSpinChange > 0 && a.field.minInvariant > 0 && a.field.maxDivB < 1.e-10 * q &&
            std::abs(t.surfaceError()) < 1.e-11 * t.spin->energy &&
            std::abs(t.angularMomentumError()) < 1.e-11 * t.impulse &&
            b.surfaceWorkError < 1.e-11 * t.spin->energy &&
            std::abs(boundary + bulk - t.shellError(change)) < 1.e-12 * loss &&
            std::abs(parts - total) < 1.e-13 * before.exterior.energy &&
            std::abs(total) < .01 * before.exterior.energy, "Surface or global energy balance");
    if (active) {
        require(p.returned > p.heat && p.heat > 0 && gas > 0 && light > 0 &&
                std::abs(thermal) < 1.e-9 * p.heat &&
                std::abs(p.kineticError()) < 1.e-9 * (p.heat + std::abs(p.driver)) &&
                std::abs(p.chargeError()) < 1.e-12 * count * kinetic::e / scale.statC &&
                std::isfinite(transfer), "Charge or receiver energy balance");
    }
    return {t.impulse, spin, current / steps, voltage / steps, p.heat * scale.erg, transfer,
        total / loss, boundary / loss, bulk / loss};
}

void protocol() {
    auto const scale = Scale::solar();
    stellar::Setup s;
    s.grid = {9, 12, 12, 3};
    s.shells = 4;
    double const q = 5. / scale.fieldGauss;
    Coupled<> run(stellar::System::wind(s, q, 16 * q * q));
    auto const &shell = run.star().exterior();
    gap::Units const units{scale.lengthCm, scale.fieldGauss};
    gap::Site const site(shell, {1, 0, 0}, units, s.omega, 1.e7);
    gap::Site const wrong(shell, {1, 0, 0}, {scale.lengthCm, 2 * scale.fieldGauss}, s.omega, 1.e7);
    rejects([&] { run.add(wrong, gap::Tube(wrong, 8, 4), 0); });
    run.add(site, gap::Tube(site, 8, 4), 0);
    rejects([&] { run.add(site, gap::Tube(site, 8, 4), 0); });
    require(run.volume().size() == 1, "Duplicate site retained");
    rejects([&] { run.advance(2 * run.maxStep()); });
    require(shell.time() == 0, "Rejected CFL advanced the shell");
    // An owner throwing after the field update has advanced the clock. The
    // only safe next operation is to discard this whole synchronized state.
    rejects([&] {
        run.advance(.001, [](std::size_t, Interval, auto const &) {
            throw std::logic_error("Receiver failed");
        });
    });
    require(shell.time() == .001, "Did not reach receiver");
    rejects([&] { run.advance(.001); });
    rejects([&] { run.balance(); });
    rejects([&] {
        gap::Site const late(shell, {1, 0, 1}, units, s.omega, 1.e7);
        run.add(late, gap::Tube(late, 8, 4), 0);
    });
}

// Disabling the volume policy must reproduce the ordinary surface solver.
// Repeat with and without a responding star, and with both inclinations.
void parity(double tilt, stellar::Mode mode, bool inertia = false) {
    stellar::Setup s;
    s.grid = {9, 12, 12, 3};
    s.shells = 4;
    s.mode = mode;
    s.surfaceInertia = inertia;
    gr::Dipole const field{.05, tilt, .3};
    Coupled<> run(stellar::System::dipole(s, field));
    auto direct = stellar::System::dipole(s, field);
    stellar::Budget expected;
    double const dt = run.maxStep();
    rejects([&] { run.advance(1.1 * dt); });
    for (int i = 0; i < 8; ++i) {
        run.advance(dt);
        expected += direct.step<true>(dt);
    }
    same(run.star().exterior(), direct.exterior());
    auto const b = run.balance();
    auto const &t = b.total;
    require(t.fields.injected == expected.surface.energy && t.fields.escaped == expected.escaped.energy &&
            t.fields.killingLoss == expected.removed.energy && t.impulse == expected.surface.angular &&
            b.escapedAngular == expected.escaped.angular && b.removedAngular == expected.removed.angular &&
            b.outgoing.energy == expected.outgoing.energy && b.outgoing.angular == expected.outgoing.angular &&
            b.reaction.energy == expected.reaction.energy && b.reaction.angular == expected.reaction.angular &&
            t.spin.has_value() == (mode == stellar::Mode::live) &&
            b.endpoint.field.maxEB < 1.e-12 && b.endpoint.field.maxDivB < 1.e-11,
        "Empty kinetic volume changed the ideal solution");
    std::cout << "no_gap tilt=" << tilt << " torsion=" << t.spin.has_value()
              << " steps=" << t.steps << " impulse=" << t.impulse
              << " max_dOmega=" << b.endpoint.maxSpinChange << '\n';
}

void magnetic() {
    stellar::Setup s;
    s.omega = .01509;
    s.grid = {13, 12, 12, 42};
    s.shells = 6;
    Coupled<> run(stellar::System::magnetic(s, .005, 128, 6));
    auto const start = run.balance().endpoint.exterior;
    for (int i = 0; i < 8; ++i) {
        run.advance(.5 * run.maxStep());
    }
    auto const b = run.balance();
    auto const &a = b.endpoint;
    auto const &t = b.total;
    double const change = a.exterior.energy - start.energy;
    std::cout << "magnetic equilibrium t=" << run.star().exterior().time()
              << " injection=" << t.fields.injected << " impulse=" << t.impulse
              << " spin_loss=" << t.spin.value().energy
              << " residual/E0=" << t.energyError(change) / start.energy
              << " torque_error=" << t.angularMomentumError()
              << " dOmega=" << a.maxSpinChange << " normal_jump=" << a.maxNormalJump
              << " tangential_jump=" << a.maxTangentialJump << " divB=" << a.field.maxDivB << '\n';
    require(t.spin && t.impulse != 0 && a.maxSpinChange > 0 &&
            std::abs(t.angularMomentumError()) < 1.e-10 * std::abs(t.impulse) &&
            std::abs(t.surfaceError()) < 1.e-10 * std::abs(t.fields.injected) &&
            a.field.maxDivB < 1.e-11 && a.field.maxEB < 1.e-11,
        "Magnetic equilibrium exchange");
}

}    // namespace

int main(int argc, char **argv) try {
    std::cout << std::setprecision(15);
    if (argc == 2 && std::string_view(argv[1]) == "radial") {
        // Fix stellar cells, angular quadrature and dt. No moving kinetic site.
        auto coarse = wind(320, false);
        for (int radial : {17, 33}) {
            auto const fine = wind(320, false, radial);
            std::cout << "radial=" << radial << " residual_ratio=" << fine.residual / coarse.residual
                      << " impulse_ratio=" << fine.impulse / coarse.impulse << '\n';
            require(std::abs(fine.boundary) < std::abs(coarse.boundary) &&
                    std::abs(fine.residual) < std::abs(coarse.residual),
                "Radial refinement did not reduce conductor and global errors");
            coarse = fine;
        }
        return 0;
    }
    if (argc == 2 && std::string_view(argv[1]) == "reaction") {
        parity(0., stellar::Mode::live, true);
        auto const off = wind(320, false, 9, true), on = wind(320, true, 9, true);
        require(on.impulse != off.impulse && on.spin != off.spin, "No feedback with conductor reaction");
        std::cout << "reaction relative_impulse_change=" << (on.impulse - off.impulse) / off.impulse
                  << " delta_Omega_cap=" << on.spin - off.spin << '\n';
        return 0;
    }
    require(argc == 1, "Usage: pulsar_responding [radial|reaction]");
    protocol();
    for (auto mode : {stellar::Mode::prescribed, stellar::Mode::live}) {
        for (double tilt : {0., std::numbers::pi / 3}) {
            parity(tilt, mode);
        }
    }
    Response previous{}, previousOff{};
    double previousChange = 0;
    for (int steps : {80, 160, 320}) {
        auto const off = wind(steps, false), on = wind(steps, true);
        double const torqueChange = (on.impulse - off.impulse) / off.impulse;
        std::cout << "steps=" << steps << " relative_impulse_change=" << torqueChange
                  << " delta_Omega_cap=" << on.spin - off.spin
                  << " delta_normalized_residual=" << on.residual - off.residual;
        if (steps > 80) {
            std::cout << " dI=" << on.current - previous.current
                      << " dV=" << on.voltage - previous.voltage
                      << " dHeat=" << on.heat - previous.heat
                      << " dRelativeImpulse=" << torqueChange - previousChange;
            require(std::abs(on.transfer) < std::abs(previous.transfer), "Transfer error did not shrink");
            require(std::abs(off.bulk) < std::abs(previousOff.bulk),
                "No decrease in bulk error on the source-free control");
        }
        std::cout << '\n';
        require(std::abs(torqueChange) > 1.e-12 && std::abs(on.spin - off.spin) > 1.e-12,
            "No measurable surface response to the kinetic patch");
        previousChange = torqueChange;
        previous = on;
        previousOff = off;
    }
    magnetic();
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
