#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "physical_constants.hpp"
#include "curvature_synchrotron.hpp"
#include "polar_cap_cascade.hpp"

using namespace radiation;

namespace {

void require(bool condition, char const *reason) {
    if (!condition) {
        throw std::runtime_error(reason);
    }
}

template <class Error, class F>
void reject(F f) {
    try {
        f();
    } catch (Error const &) {
        return;
    }
    throw std::runtime_error("Missing cascade rejection");
}

cascade::FieldLine line(int n, double ds, double rho = 0) {
    return {gap::Geometry::uniform(n, ds, 1, rho), std::vector<double>(n, 1.e13),
        std::vector<double>(n, ds / 1.e6)};
}

void controls() {
    double const dt = .5 / gap::c;
    reject<std::domain_error>([&] { cascade::Discharge run(line(4, 1), 1, {dt}); });
    reject<std::domain_error>([&] {
        cascade::Discharge run(line(4, 1), 1.e8, {dt, true, 1.e-6});
    });
    reject<std::invalid_argument>([&] {
        auto input = line(4, 1);
        input.geometry.lapse[1] = .99;
        cascade::Discharge run(std::move(input), 0, {dt});
    });
    reject<std::invalid_argument>([&] { cascade::Discharge run(line(4, 1), 0, {3 * dt}); });
    reject<std::domain_error>([&] {
        cascade::Discharge run(line(4, 1), 0, {dt, false});
        run.supply(gap::Sign::electron, 1, 1.e8);
        run.advance(0);
    });
    cascade::Discharge vacuum(line(4, 1), 0, {dt, true, 1.e-6});
    vacuum.advance(-1.e10);
    require(vacuum.tube().inventory().energy == 0 && vacuum.inFlight().energy == 0 &&
        std::abs(vacuum.tube().voltage() + 16 * std::numbers::pi * 1.e10 * dt) < 1.e-12,
        "Vacuum driver");
    require(std::abs(vacuum.tube().fieldEnergy() - vacuum.record().driver) < 1.e-12,
        "Vacuum energy");
}

// Uniform beta=1/2 lattice translating one packet spacing per step.
// Initial half-packet deficit at the first node sets the boundary flux.
void subcritical() {
    constexpr double rho = -.01, dx = .25, ds = 1;
    double const dt = 2 * dx / gap::c, weight = -rho * dx / gap::e;
    double const u = 1 / std::sqrt(3.);
    std::vector<gap::Particle> initial;
    for (int j = 1; j < 32; ++j) {
        initial.push_back({j * dx, {u}, weight, gap::Sign::electron});
    }
    cascade::Discharge run(line(8, ds, rho), 2 * std::numbers::pi * rho * dx,
        {dt, true, 1.e-9}, std::move(initial));
    for (int j = 0; j < 48; ++j) {
        run.supply(gap::Sign::electron, weight, u);
        run.advance(.5 * gap::c * rho);
        require(std::abs(run.tube().voltage()) < 1.e-11, "Subcritical beam voltage");
    }
    require(run.record().absorbed.number == 0 && run.record().curvature.energy == 0 &&
        run.record().escaped.electrons > 46 * weight, "Subcritical surface beam");
}

void delayed() {
    // Dilute, field-aligned primary. A fixed-radius cooling characteristic
    // independently predicts the source energy before the first flight.
    double const gamma = 2.e6, dt = 50 / gap::c;
    cascade::Discharge run(line(10, 100), 0, {dt, false});
    run.supply(gap::Sign::positron, 1, std::sqrt(gamma * gamma - 1));
    run.advance(0);
    double const edges[] = {0, 1};
    emission::Rate rates[1];
    auto const spec = emission::Orbit::curvature(1.e6).spectrum(gamma, edges, rates);
    double const target = gamma * (1 - std::pow(1 + 3 * spec.loss * dt / gamma, -1. / 3));
    require(std::abs(run.inFlight().energy / (gap::rest * target) - 1) < 2.e-9,
        "Fixed-radius integrated cooling");
    for (int j = 1; j < 19; ++j) {
        run.advance(0);
    }
    for (auto bin : run.record().upward) {
        require(bin.energy == 0, "Early escape");
    }
    run.advance(0);
    double arrived = 0;
    for (auto bin : run.record().upward) {
        arrived += bin.energy;
    }
    require(arrived >= (1 - 2.e-9) * gap::rest * target, "Missing first light");
    for (int j = 0; j < 3; ++j) {
        run.advance(0);
    }
    require(run.inFlight().energy == 0 && run.record().escaped.positrons == 1, "Flight drain");
    double energy = 0, count = 0;
    for (auto bin : run.record().upward) {
        energy += bin.energy;
        count += bin.number;
    }
    require(std::abs(energy / run.record().curvature.energy - 1) < 1.e-12 &&
        std::abs(count / run.record().curvature.number - 1) < 1.e-12, "Escaped spectrum");
}

// A dilute monoenergetic electron in a guide field. The hardest tangent
// packet has mean x < 34, so no pair can appear before 2R/(34 epsilon_c).
void front() {
    double const gamma = 3.e6, path = 10;
    double const earliest = 2.e6 / (34 * 1.5 * gamma * gamma * gamma * (1.e-6 * PhysicalConstants::electronReducedComptonWavelength<double>()));
    auto input = line(20, 50);
    std::ranges::fill(input.gauss, .5 * PhysicalConstants::criticalMagneticField<double>());
    cascade::Discharge run(std::move(input), 0, {path / gap::c, true, 1.e-6});
    run.supply(gap::Sign::electron, 1, std::sqrt(gamma * gamma - 1));
    for (int i = 1; i <= 50; ++i) {
        run.advance(0);
        if (i * path < earliest) {
            require(run.record().absorbed.number == 0, "Acausal conversion");
        }
    }
    auto const &d = run.record();
    require(d.firstTime * gap::c >= earliest && d.firstTime <= run.time() &&
        std::abs(d.firstPosition - d.firstTime * gap::c) < 1.e-7 &&
        d.absorbed.number > 0 && d.cyclotron.number > 0, "Moving conversion front");
    require(std::abs(d.absorbed.energy - d.injected - d.cyclotron.energy)
        < 1.e-11 * d.absorbed.energy, "Daughter energy");
    require(d.normalImpulse < 0 && d.curvatureImpulse > 0, "Support impulses");
}

}    // namespace

int main() try {
    controls();
    subcritical();
    delayed();
    front();
    std::cout << "Vacuum, source limits, sub-GJ beam, delayed spectrum, conversion front and recoil passed\n";
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
