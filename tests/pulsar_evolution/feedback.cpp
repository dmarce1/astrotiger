// Flat, prescribed weak Michel wind. Exercise the actual sparse volume
// closure with the kinetic backend, including a returning and escaping beam.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <utility>

#include "pulsar_evolution_feedback.hpp"

namespace {

using namespace pulsar::v1;
namespace gap = ffe::gr::gap;
namespace kinetic = radiation::gap;

struct Result {
    double current, voltage, torque, mismatch;
};

Result run(int steps, int coverage) {
    double const omega = 0.1;
    auto const scale = Scale::solar();
    gap::Units const units{scale.lengthCm, scale.fieldGauss};
    gr::MichelWind const wind{5. / scale.fieldGauss};
    Evolution evolution(gr::flatMesh({9, 12, 12, 3}, 1), omega, wind);
    Volume<> patches(evolution.shell());
    double totalCharge = 0;
    for (int k = 0; k < coverage; ++k) {
        gap::Site const site(evolution.shell(), {1, 0, k}, units, omega, 1.e7);
        auto const &d = site.initial;
        double const weight = 0.02 * std::abs(d.corotation) * d.area * d.length / kinetic::e;
        gap::Tube tube(site, 8, 4, {{.002 * d.length, {-1.}, weight, kinetic::Sign::electron},
            {.998 * d.length, {1.}, weight, kinetic::Sign::positron}});
        double const charge = tube.state().inventory().charge();
        tube.supply(kinetic::Sign::electron, weight, {.5});
        patches.add(site, std::move(tube), charge);
        totalCharge += weight * kinetic::e / scale.statC;
    }

    auto const initial = sample(evolution.shell());
    double const dt = 0.016 / steps;
    if (dt > patches.maxStep()) {
        throw std::invalid_argument("Kinetic or exterior CFL exceeded");
    }
    double current = 0, voltage = 0, mismatch = 0;
    for (int i = 0; i < steps; ++i) {
        patches.advance(evolution, dt, [&](std::size_t j, Interval w, auto const &p) {
            if (w.sequence != static_cast<unsigned>(i) || j >= static_cast<unsigned>(coverage)) {
                throw std::logic_error("Duplicate or missing kinetic receipt");
            }
            current += p.result.current;
            voltage += p.result.voltage;
            mismatch = std::max(mismatch, std::abs(p.chargeMismatch));
        });
    }

    auto const &b = evolution.totals();
    auto const &p = b.patches;
    auto const end = sample(evolution.shell());
    double const change = end.field.killingEnergy - initial.field.killingEnergy;
    double const energy = std::abs(p.driver) + std::abs(p.storage) + p.supply + p.returned + p.escaped;
    double const error = b.energyError(change) / initial.field.killingEnergy;
    auto const active = evolution.shell().fields(1, 0, 0);
    double const parallel = ffe::dot(active.e, active.b) / ffe::dot(active.b, active.b);
    auto const ideal = evolution.shell().fields(1, 0, coverage);
    double const outside = ffe::dot(ideal.e, ideal.b) / ffe::dot(ideal.b, ideal.b);
    double const expected = patches[0].endField /
        (scale.fieldGauss * std::sqrt(ffe::dot(active.b, active.b)));
    double const transfer = std::abs(p.couplingError()) /
        (std::abs(p.driver - p.fieldChange) + std::abs(p.exteriorWork));
    std::cout << "prescribed kinetic steps=" << steps << " patches=" << coverage
              << " I_statC_s=" << current / steps << " mean_V_statV=" << voltage / steps / coverage
              << " torque=" << end.surface.torque << " impulse=" << b.impulse
              << " pair_count=" << p.pairs << " supplied_erg=" << p.supply * scale.erg
              << " returned_erg=" << p.returned * scale.erg << " heat_erg=" << p.heat * scale.erg
              << " escaped_erg=" << p.escaped * scale.erg << " photons_erg=" << p.photons * scale.erg
              << " delta_storage_erg=" << p.storage * scale.erg
              << " delta_EM_erg=" << change * scale.erg << " injected_erg=" << b.fields.injected * scale.erg
              << " escaped_EM_erg=" << b.fields.escaped * scale.erg
              << " corrections_erg=" << b.fields.killingLoss * scale.erg
              << " max_rho_mismatch_cgs=" << mismatch
              << " charge_error=" << p.chargeError() / totalCharge
              << " kinetic_error=" << p.kineticError() / energy
              << " coupling_error=" << p.couplingError() / energy
              << " relative_transfer_error=" << transfer << " E_parallel_over_B=" << parallel
              << " inactive_E_parallel_over_B=" << outside << " delta_Q_mesh="
              << end.enclosedCharge - initial.enclosedCharge
              << " shell_error/E0=" << b.shellError(change) / initial.field.killingEnergy
              << " residual/E0=" << error << " divB=" << end.field.maxDivB << '\n';
    if (!(std::abs(p.chargeError()) < 1.e-12 * totalCharge &&
            std::abs(p.kineticError()) < 1.e-9 * energy && p.heat > 0 && p.heat < p.returned &&
            p.escaped > 0 && p.supply > 0 && p.pairs == 0 && p.photons == 0 &&
            std::abs(parallel) > 1.e-5 && std::abs(parallel - expected) < 1.e-13 &&
            std::abs(outside) < 1.e-13 && std::abs(end.field.maxDivB) < 1.e-10 * wind.flux &&
            transfer < 0.5 && end.field.minInvariant > 0 && std::abs(error) < 1.e-3)) {
        throw std::runtime_error("Kinetic transfer control failed");
    }
    return {current / steps, voltage / steps / coverage, end.surface.torque, transfer};
}

}    // namespace

int main() try {
    std::cout << std::setprecision(15);
    for (int count : {1, 2}) {
        auto const a = run(8, count), b = run(16, count), c = run(32, count);
        std::cout << "patches=" << count << " medium-coarse and fine-medium dI="
                  << b.current - a.current << ' ' << c.current - b.current
                  << " dV=" << b.voltage - a.voltage << ' ' << c.voltage - b.voltage
                  << " dT=" << b.torque - a.torque << ' ' << c.torque - b.torque
                  << " transfer=" << a.mismatch << ' ' << b.mismatch << ' ' << c.mismatch << '\n';
    }
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
