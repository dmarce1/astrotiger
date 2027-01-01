// Strong-field, short-time check. The same live surface, grid and seed
// are used with conversion on and off. The only imposed particle is the
// injected primary population. The exterior determines the required current.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <utility>

#include "checks.hpp"
#include "gap_feedback_cascade.hpp"
#include "physical_constants.hpp"
#include "pulsar_evolution_feedback.hpp"

namespace {

using namespace pulsar::v1;
using pulsar::checks::require;
namespace gap = ffe::gr::gap;
namespace kinetic = radiation::gap;
namespace cascade = radiation::cascade;

struct Result {
    double pairs, voltage, current, torque;
};

Result discharge(bool convert, unsigned ticks) {
    auto const scale = Scale::solar();
    constexpr double field = static_cast<double>(.5L * PhysicalConstants::criticalMagneticField());
    constexpr double length = 4000;
    double const dr = length / scale.lengthCm;
    double const r = 1 + dr;
    double const q = field * r * r / scale.fieldGauss;
    double const e0 = 5.e6 * kinetic::rest / (kinetic::e * length);
    stellar::Setup s;
    s.grid = {9, 12, 8, 1 + 8 * dr};
    s.shells = 4;
    s.omega = .4 * e0 / (dr * field * std::cos(std::numbers::pi / 24));
    Coupled<gap::Cascade> run(stellar::System::wind(s, q, 16 * q * q));
    auto const &shell = run.star().exterior();
    auto const before = run.balance().endpoint.exterior;
    gap::Site const site(shell, {1, 0, 0}, {scale.lengthCm, scale.fieldGauss}, s.omega, 1.e6);
    auto const &d = site.initial;
    double const dt = ticks * d.length / (64 * scale.lengthCm * site.lapse);
    cascade::Options const options{0, convert, 1.e-5, 4, 1, 1, 42};
    gap::Cascade cap(site, 32, dt, ticks, options, {}, 1.e-5);
    double const primaries = .2 * std::abs(d.corotation) * d.area * d.length / kinetic::e;
    double const start = cap.state().inventory().charge();
    cap.supply(kinetic::Sign::electron, primaries, {1.6e6});
    run.add(site, std::move(cap), start);
    unsigned const steps = 72 / ticks;
    require(steps * ticks == 72 && dt <= run.maxStep(), "Cascade source cadence");
    double current = 0, mismatch = 0, drive = 0;
    for (unsigned n = 0; n < steps; ++n) {
        run.advance(dt, [&](std::size_t patch, Interval w, auto const &p) {
            auto const &source = p.backend.discharge();
            require(w.sequence == n && patch == 0 &&
                    std::abs(source.time() - (n + 1) * p.drive.properSeconds) <
                        1.e-12 * (n + 1) * p.drive.properSeconds, "Unsynchronized particle source");
            current += p.result.current;
            drive += p.drive.requiredCurrent;
            mismatch = std::max(mismatch, std::abs(p.chargeMismatch));
        });
    }
    auto const b = run.balance();
    auto const &t = b.total;
    auto const &p = t.patches;
    auto const &patch = run.volume()[0];
    auto const &source = patch.backend.discharge();
    auto const &record = source.record();
    double const photons = source.inFlight().energy;
    double const count = record.curvature.number + record.cyclotron.number;
    double residual = source.inFlight().number + record.absorbed.number - count;
    for (auto const &bin : record.upward) {
        residual += bin.number;
    }
    for (auto const &bin : record.downward) {
        residual += bin.number;
    }
    double const charge = primaries * kinetic::e / scale.statC;
    double const energy = p.supply + std::abs(p.driver);
    double const em = b.endpoint.exterior.energy - before.energy;
    std::cout << "cascade convert=" << convert << " ticks_per_step=" << ticks
              << " pairs_per_primary=" << p.pairs / primaries << " current_statC_s=" << current / steps
              << " demanded_statC_s=" << drive / steps << " voltage_statV=" << patch.result.voltage
              << " max_rho_mismatch_cgs=" << mismatch << " max_E_ratio=" << record.maxRatio
              << " torque=" << t.impulse / shell.time() << " spin_loss_erg=" << t.spin.value().energy * scale.erg
              << " escaped_EM_erg=" << t.fields.escaped * scale.erg << " delta_EM_erg=" << em * scale.erg
              << " corrections_erg=" << t.fields.killingLoss * scale.erg
              << " delta_storage_erg=" << p.storage * scale.erg << " supply_erg=" << p.supply * scale.erg
              << " return_erg=" << p.returned * scale.erg << " heat_erg=" << p.heat * scale.erg
              << " escape_erg=" << p.escaped * scale.erg << " outgoing_photons_erg=" << p.photons * scale.erg
              << " incident_photons_erg=" << p.incident * scale.erg << " pending_photons_erg=" << photons
              << " photon_count_error=" << residual / count << " charge_error=" << p.chargeError() / charge
              << " kinetic_error=" << p.kineticError() / energy
              << " coupling_error=" << p.couplingError() / energy
              << " residual/E0=" << t.energyError(em) / before.energy
              << " residual/loss=" << t.energyError(em) / t.spin->energy << '\n';
    require(t.spin->energy > 0 && t.impulse > 0 && p.supply > 0 && count > 0 &&
            std::abs(t.surfaceError()) < 1.e-10 * t.spin->energy &&
            std::abs(t.angularMomentumError()) < 1.e-10 * t.impulse &&
            std::abs(residual) < 1.e-8 * count && std::abs(p.chargeError()) < 1.e-8 * charge &&
            std::abs(p.kineticError()) < 1.e-7 * energy &&
            (convert ? p.pairs > 0 : p.pairs == 0) && b.endpoint.field.minInvariant > 0,
        "Integrated discharge balance");
    return {p.pairs / primaries, patch.result.voltage, current / steps, t.impulse / shell.time()};
}

}    // namespace

int main() try {
    std::cout << std::setprecision(15);
    auto const disabled = discharge(false, 2);
    auto const active = discharge(true, 2);
    auto const fine = discharge(true, 1);
    require(active.voltage != disabled.voltage && active.current != disabled.current,
        "No current or voltage response to pair creation");
    std::cout << "fixed_source_cadence dPairs=" << fine.pairs - active.pairs
              << " dV=" << fine.voltage - active.voltage << " dI=" << fine.current - active.current
              << " dTorque=" << fine.torque - active.torque << '\n';
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
