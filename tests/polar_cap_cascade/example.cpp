#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "physical_constants.hpp"
#include "polar_cap_cascade.hpp"

using namespace radiation;

namespace {

constexpr double length = 4000, radius = 1.e6, gauss = .5 * PhysicalConstants::criticalMagneticField<double>();
constexpr double fieldScale = 5.e6 * gap::rest / (gap::e * length);
struct Run {
    int links = 32, steps = 64, bands = 4, angles = 1;
    double scale = 1;
    bool convert = true;
    bool returning = false;
    bool reverseB = false;
    double field = gauss;
    double drive = 1.5;
    std::uint64_t seed = 42;
};

struct Result {
    double voltage, pairs;
};

Result pilot(Run r, bool history = false) {
    double const unit = fieldScale * r.field / gauss;
    double const rho = -unit / (4 * std::numbers::pi * length);
    double const primaries = -.2 * rho * length / gap::e;
    double const ds = length / r.links, dt = length / (gap::c * r.steps);
    cascade::FieldLine line{gap::Geometry::uniform(r.links, ds, 1, rho),
        std::vector<double>(r.links, r.field), std::vector<double>(r.links, ds / radius),
        !r.reverseB};
    std::vector<gap::Particle> initial;
    if (r.returning) {
        initial.push_back({length * .99, {-2}, primaries, gap::Sign::electron});
    }
    cascade::Options opt{dt, r.convert, .0001, r.bands, r.angles, r.scale, r.seed};
    cascade::Discharge run(std::move(line), r.returning ? -.15 * unit : -.85 * unit,
        opt, std::move(initial));
    auto const &tube = run.tube();
    auto const &d = run.record();
    double const field0 = tube.fieldEnergy();
    double const start = field0 + tube.inventory().energy;
    double const initialCharge = tube.inventory().charge();
    if (!r.returning) {
        run.supply(gap::Sign::electron, primaries, 2);
    }
    double const current = rho * gap::c * r.drive;
    double minimum = 1.e30, crossing = -1;
    double old = tube.voltage();
    for (int step = 0; step < 9 * r.steps / 8; ++step) {
        try {
            run.advance(current);
        } catch (...) {
            std::cerr << "failed at step " << step << " t=" << run.time()
                      << " V=" << tube.voltage() << " N=" << tube.particles().size()
                      << " pairs/primary=" << d.absorbed.number / primaries << '\n';
            throw;
        }
        double const v = tube.voltage();
        minimum = std::min(minimum, std::abs(v));
        if (old * v <= 0 && crossing < 0) {
            crossing = (step + old / (old - v)) / r.steps;
        }
        old = v;
        if (history) {
            std::cout << run.time() << ',' << v << ',' << tube.fieldEnergy() << ',' << d.driver
                      << ',' << d.absorbed.number / primaries << ',' << tube.particles().size()
                      << ',' << run.inFlight().energy << '\n';
        }
    }
    auto const inventory = tube.inventory();
    auto const pending = run.inFlight();
    double photons = pending.energy;
    double count = pending.number;
    double upward = 0;
    for (std::size_t i = 0; i < cascade::lower.size(); ++i) {
        count += d.downward[i].number + d.upward[i].number;
        upward += d.upward[i].energy;
        photons += d.downward[i].energy + d.upward[i].energy;
    }
    double const emitted = d.curvature.number + d.cyclotron.number;
    double const countError = (count + d.absorbed.number - emitted) / emitted;
    double const electronError = (inventory.electrons + d.returned.electrons + d.escaped.electrons
        - d.absorbed.number - primaries) / primaries;
    double const positronError = (inventory.positrons + d.returned.positrons + d.escaped.positrons
        - d.absorbed.number) / primaries;
    auto const q = tube.nodalCharge();
    auto const flux = tube.electricFlux();
    double gaussError = 0;
    for (std::size_t i = 0; i < q.size(); ++i) {
        double const background = rho * ds * (i == 0 || i + 1 == q.size() ? .5 : 1);
        gaussError = std::max(gaussError, std::abs(flux[i + 1] - flux[i] - q[i] + background));
    }
    gaussError /= gap::e * primaries;
    double const fieldError = (tube.fieldEnergy() - field0 + d.work - d.driver) /
        (field0 + std::abs(d.driver));
    double const net = start + d.driver + d.supply.energy;
    double const losses = d.escaped.energy + d.returned.energy;
    double const budget = (inventory.energy + tube.fieldEnergy() + losses + photons - net) /
        (start + std::abs(d.driver) + d.supply.energy);
    double const charge = (inventory.charge() + d.returned.charge() + d.escaped.charge()
        - initialCharge - d.supply.charge()) / (gap::e * primaries);
    double const balance = (d.absorbed.energy - d.injected - d.cyclotron.energy) /
        std::max(d.absorbed.energy, 1.);
    double const v = tube.voltage() / (unit * length);
    double const multiplicity = d.absorbed.number / primaries;
    if (!history) {
        std::cout << r.links << ',' << r.steps << ',' << r.bands << ',' << r.angles
                  << ',' << r.scale << ',' << r.drive << ',' << r.field << ',' << r.convert
                  << ',' << r.reverseB << ',' << (d.firstTime < 0 ? -1 : d.firstTime * gap::c / length)
                  << ',' << d.firstFlight << ',' << crossing << ',' << v
                  << ',' << minimum / (unit * length) << ',' << multiplicity
                  << ',' << d.cyclotron.number / primaries << ',' << d.fromDecay / primaries
                  << ',' << d.returned.energy << ',' << d.escaped.energy << ',' << upward;
        for (auto const &bin : d.upward) {
            std::cout << ',' << bin.energy;
        }
        std::cout << ',' << d.maxRatio << ',' << d.maxDelta << ','
                  << std::pow(d.maxElectric / PhysicalConstants::criticalMagneticField<double>(), 2. / 3) << ',' << d.retries
                  << ',' << charge << ',' << budget << ',' << balance << ',' << electronError
                  << ',' << positronError << ',' << countError << ',' << d.cyclotron.energy
                  << ',' << d.absorbed.energy << ',' << fieldError << ',' << gaussError
                  << ',' << r.seed << std::endl;
    }
    if (!(std::abs(charge) < 2.e-9 && std::abs(budget) < 2.e-10 &&
            std::abs(balance) < 2.e-10 && std::abs(electronError) < 2.e-9 &&
            std::abs(positronError) < 2.e-9 && std::abs(countError) < 2.e-10 &&
            gaussError < 2.e-9 && std::abs(fieldError) < 2.e-10)) {
        throw std::runtime_error("Pilot charge, energy or conversion imbalance");
    }
    if (r.convert && r.field == gauss &&
        !(multiplicity > 0 && d.cyclotron.number > 0 && d.firstFlight > 0 &&
            d.firstTime >= d.firstFlight / gap::c && d.returned.energy > 0)) {
        throw std::runtime_error("No delayed cascade, decay or return");
    }
    return {v, multiplicity};
}

}    // namespace

int main(int argc, char **argv) try {
    std::cout << std::setprecision(12);
    std::string_view const mode = argc == 1 ? "controls" : argv[1];
    if (mode == "history") {
        std::cout << "seconds,statvolt,field_erg,driver_erg,pairs_per_primary,packets,photons_erg\n";
        pilot({}, true);
        return 0;
    }
    std::cout << "links,steps,bands,angles,scale,j_over_jGJ,B,convert,reverseB,first_ct_L,"
                 "flight_cm,zero_ct_L,V_V0,min_abs_V_V0,pairs,decays,reconverted,return_erg,"
                 "escape_erg,up_erg,up0,up1,up10,up100,up300,up1000,up3000,up10000,"
                 "max_ratio,max_delta,width,retries,charge_error,energy_error,conversion_error,"
                 "electron_error,positron_error,photon_error,decay_erg,absorbed_erg,field_error,gauss_error,seed\n";
    if (mode == "samples") {
        for (std::uint64_t seed = 42; seed < 58; ++seed) {
            pilot({.seed = seed});
        }
        return 0;
    }
    if (mode == "refine") {
        for (int k : {1, 2, 4}) {
            pilot({.links = 16 * k, .steps = 64});
            pilot({.steps = 32 * k});
            pilot({.bands = 2 * k});
            pilot({.angles = k});
        }
        for (double scale : {.9998, 1.0002}) {
            pilot({.scale = scale});
        }
        return 0;
    }
    if (mode != "controls") {
        throw std::invalid_argument("Expected controls, refine, samples or history");
    }
    auto const off = pilot({.convert = false});
    auto const on = pilot({});
    auto const flipped = pilot({.reverseB = true});
    // Same spin, pulse fraction and geometry, scale rho_GJ and I with B.
    auto const weak = pilot({.field = 8.e10});
    auto const back = pilot({.returning = true, .drive = -.5});
    auto const backOff = pilot({.convert = false, .returning = true, .drive = -.5});
    if (!(off.pairs == 0 && weak.pairs == 0 && backOff.pairs == 0 &&
            std::abs(on.voltage) < std::abs(off.voltage) &&
            std::abs(back.voltage) < std::abs(backOff.voltage) &&
            std::abs(flipped.pairs - on.pairs) < .01 * on.pairs)) {
        throw std::runtime_error("Unexpected screening or control");
    }
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
