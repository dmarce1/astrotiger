// One redshifted return into a supported, stationary calorimeter at the
// pole. This test measures a local thermal response, not stellar dynamics.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <utility>

#include "grrad.hpp"
#include "polar_cap_gap.hpp"
#include "pulsar_evolution.hpp"

int main() try {
    using namespace pulsar::v1;
    namespace gap = radiation::gap;

    auto const unit = Scale::solar();
    tov::RotatingStar const star(0.01509, tov::gamma, 128, 6);
    auto const g = star.sample({0., 0., 0.9 * star.equilibrium().pole}).geometry;
    grrad::Frame const frame(g);
    double const alpha = frame.adm.lapse;
    if (!(alpha > 0 && alpha < 1 && grrad::dot(frame.adm.shift, frame.adm.shift) < 1.e-25)) {
        throw std::runtime_error("Expected a redshifted axial receiver");
    }

    // One square cm, four one-cm links. The particle reaches the surface
    // during this interval. No imposed current, photon or pair sources.
    auto mesh = gap::Geometry::uniform(4, 1., 1., 0.);
    std::ranges::fill(mesh.lapse, alpha);
    constexpr double count = 1.e7;
    gap::Tube tube(std::move(mesh), 0., {{.05, {-1.}, count, gap::Sign::electron}});
    auto const initial = tube.inventory();
    double const before = tube.fieldEnergy() + initial.energy;
    double const seconds = .25 / (gap::c * alpha);
    auto const x = tube.advance(seconds, 0.);
    auto const final = tube.inventory();
    double const rest = alpha * gap::rest * x.returned.electrons;
    double const heat = x.returned.energy - rest;
    if (!(x.returned.electrons == count && heat > 0 && x.escaped.energy == 0 &&
            final.charge() + x.returned.charge() == initial.charge())) {
        throw std::runtime_error("Missing signed return");
    }

    // A proper cm^3 at rest. The support absorbs momentum without work.
    // Only kinetic energy is thermalized. Rest energy has a separate sink.
    double const dV = 1 / (frame.volume * unit.lengthCm * unit.lengthCm * unit.lengthCm);
    double const conversion = alpha * dV * unit.erg;
    double const rho = 100 * rest / (conversion * frame.volume);
    auto const magnetic = frame.toCoord({0., 0., .05 * std::sqrt(rho)});
    grrad::Opacity const material{unit.lengthCm, 0., rho, 5. / 3};
    auto gas = grmhd::fromPrimitive(g, {rho, {}, .1 * rho, magnetic, 0.}, material.gamma);
    auto light = frame.pack(1.e-4 * rho, {});
    double const oldGas = gas[grmhd::tau], oldLight = light[0];
    auto unheated = gas;
    auto equilibrium = light;
    grrad::exchange(g, equilibrium, unheated, material, seconds / unit.seconds);
    if (unheated[grmhd::tau] != oldGas || equilibrium[0] != oldLight) {
        throw std::runtime_error("Unheated calorimeter drift");
    }
    gas[grmhd::tau] += heat / conversion;
    grrad::exchange(g, light, gas, material, seconds / unit.seconds);

    double const gasGain = (gas[grmhd::tau] - oldGas) * conversion;
    double const radGain = (light[0] - oldLight) * conversion;
    double const residual = tube.fieldEnergy() + final.energy - before + rest + gasGain + radGain;
    std::cout << std::setprecision(15) << "supported_receiver lapse=" << alpha
              << " returned_erg=" << x.returned.energy << " heat_erg=" << heat
              << " retained_erg=" << gasGain << " M1_gain_erg=" << radGain
              << " residual_erg=" << residual << '\n';
    if (!(radGain > 0 && gasGain > 0 && std::abs(residual) < 1.e-11 * before &&
            std::abs(gasGain + radGain - heat) < 1.e-11 * heat)) {
        throw std::runtime_error("Local heating balance failed");
    }
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
