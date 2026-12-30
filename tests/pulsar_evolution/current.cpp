// An analytic Michel current drives a kinetic column. The return heats a
// stationary magnetic receiver. The ideal exterior receives no current back.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "gap_feedback.hpp"
#include "grrad.hpp"
#include "pulsar_evolution.hpp"

namespace {

using namespace pulsar::v1;
namespace gap = ffe::gr::gap;
namespace kinetic = radiation::gap;

struct Result {
    double current, voltage, heat;
};

Result run(double omega, int steps) {
    auto const scale = Scale::solar();
    gap::Units const units{scale.lengthCm, scale.fieldGauss};
    Evolution wind(gr::flatMesh({9, 12, 12, 3}, 1), omega, gr::MichelWind{5. / scale.fieldGauss});
    auto const &m = wind.shell();
    auto const &mesh = m.mesh();
    gap::Site const site(m, {1, 0, 0}, units, omega, 1.e7);
    auto const &d = site.initial;
    auto const &g = mesh.point(1, 0);
    double const count = .02 * std::abs(d.corotation) * d.area * d.length / kinetic::e;
    auto const sign = omega > 0 ? kinetic::Sign::electron : kinetic::Sign::positron;
    auto const other = omega > 0 ? kinetic::Sign::positron : kinetic::Sign::electron;
    gap::Tube tube(site, 8, 4, {{.002 * d.length, {-1.}, count, sign},
        {.998 * d.length, {1.}, count, other}});
    double charge = tube.state().inventory().charge();
    tube.supply(sign, count, {.5});

    // A supported 1 cm thick receiver with the same footprint in flat space.
    // Temperature and opacity are in code units, with initial LTE.
    auto const metric = fo_ccz4::minkowski();
    double const volume = d.area / (scale.lengthCm * scale.lengthCm * scale.lengthCm);
    double const rho = 100 * count * kinetic::rest / (volume * scale.erg);
    grrad::Opacity const material{50., 0., rho, 5. / 3};
    auto gas = grmhd::fromPrimitive(metric,
        {rho, {}, .1 * rho, {0., 0., d.magnetic / scale.fieldGauss}, 0.}, material.gamma);
    auto light = grrad::Frame(metric).pack(1.e-4 * rho, {});
    auto const oldGas = gas[grmhd::tau], oldLight = light[0];

    double const dt = .016 / steps;
    if (dt > tube.maxStep(site)) {
        throw std::invalid_argument("Kinetic CFL exceeded");
    }
    double current = 0, voltage = 0;
    Patches total;
    auto const start = sample(m);
    for (int n = 0; n < steps; ++n) {
        wind.advance(dt, [&](gr::Magnetosphere &shell, Interval w) {
            // For the stationary wind curl E vanishes and curl H is radial.
            auto const f = shell.fields(1, 0, 0);
            auto const axis = gap::Axis::from(g, f.b);
            ffe::Vector const ch{-2 * omega * std::cos(mesh.theta(0)) * f.b.x, 0, 0};
            auto const drive = site.sample(w.dt, f, axis, {}, ch);
            double const exact = d.area * kinetic::c * d.corotation * axis.s.x;
            if (w.sequence != static_cast<unsigned>(n) || drive.seconds != dt * scale.seconds ||
                std::abs(drive.requiredCurrent - exact) > 1.e-11 * std::abs(exact)) {
                throw std::logic_error("Out-of-sync driver or incorrect current convention");
            }
            auto const r = tube.advance(drive);
            total.add(scale, charge, r);
            charge = r.charge;
            current += r.current;
            voltage += r.voltage;
            gas[grmhd::tau] += r.heat / (scale.erg * volume);
            grrad::exchange(metric, light, gas, material, w.dt);

            // Keep the external driver separate from the ideal wind budget.
            auto const em = shell.step<true>(w.dt);
            return Step{w, em, {}, {}, em.injected / omega};
        });
    }

    auto const end = sample(m);
    auto const &b = wind.totals();
    double const shellError = b.energyError(end.field.killingEnergy - start.field.killingEnergy);
    double const retained = volume * (gas[grmhd::tau] - oldGas);
    double const radiation = volume * (light[0] - oldLight);
    double const residual = total.kineticError() - total.heat + retained + radiation;
    double const injectedCharge = count * kinetic::e / scale.statC;
    std::cout << "one_way spin=" << omega << " steps=" << steps
              << " mean_current_statC_s=" << current / steps << " mean_voltage_statV=" << voltage / steps
              << " mean_torque=" << b.impulse / m.time() << " shell_residual/E0="
              << shellError / start.field.killingEnergy << " driver_erg=" << total.driver * scale.erg
              << " storage_erg=" << total.storage * scale.erg << " supply_erg=" << total.supply * scale.erg
              << " escaped_erg=" << total.escaped * scale.erg << " returned_erg=" << total.returned * scale.erg
              << " heat_erg=" << total.heat * scale.erg << " M1_gain_erg=" << radiation * scale.erg
              << " residual/heat=" << residual / total.heat
              << " charge_error=" << total.chargeError() / injectedCharge << '\n';
    if (!(total.escaped > 0 && total.returned > total.heat && total.heat > 0 &&
            total.supply > 0 && total.pairs == 0 && total.photons == 0 &&
            std::abs(total.chargeError()) < 1.e-12 * injectedCharge &&
            std::abs(total.kineticError()) < 1.e-9 * total.heat &&
            retained > 0 && radiation > 0 && std::abs(residual) < 1.e-9 * total.heat &&
            std::abs(shellError) < 1.e-12 * start.field.killingEnergy)) {
        throw std::runtime_error("One-way energy or charge balance failed");
    }
    return {current / steps, voltage / steps, total.heat};
}

}    // namespace

int main() try {
    std::cout << std::setprecision(15);
    for (int steps : {8, 16, 32}) {
        auto const a = run(.1, steps), b = run(-.1, steps);
        if (!(std::abs(a.current + b.current) < 1.e-10 * std::abs(a.current) &&
                std::abs(a.voltage + b.voltage) < 1.e-10 * std::abs(a.voltage) &&
                std::abs(a.heat - b.heat) < 1.e-10 * a.heat)) {
            throw std::runtime_error("Reversing spin and charge broke symmetry");
        }
    }
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
