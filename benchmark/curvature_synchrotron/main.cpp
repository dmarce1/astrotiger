// Two counterstreaming beams cool for 0.1 initial cooling times.
// Print integrated photons per background ion in a finite observation window.
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

#include "compton_gas.hpp"
#include "curvature_synchrotron.hpp"
#include "lepton_transport.hpp"

namespace {

using namespace radiation;
using namespace radiation::emission;

void run(std::string_view name, Orbit orbit, double gamma) {
    std::array<Rate, 1> all;
    auto const initial =
        orbit.spectrum(gamma, std::array{0., std::numeric_limits<double>::infinity()}, all);
    auto const c = getCodeConstants();
    double const rest = electronMass() * c.c * c.c / c.kB;
    double const density = 1., mu = .5, unit = density * pairMassUnit(mu, c) * c.c * c.c;
    constexpr int n = 48, steps = 32;
    auto const edge = [&](int j) { return initial.critical * std::pow(10., j / 8. - 5.); };
    std::array<FrequencyGroup, n> groups{};
    for (int j = 0; j < n; ++j) {
        groups[j].upper = rest * edge(j + 1);
    }
    PairModel model{{1.}};
    model.leptonTransport = true;
    for (int k = 0; k <= 64; ++k) {
        model.gammas.push_back(gamma * (1 - (64 - k) / 128.));
    }
    Cooling<1> source(model, groups, edge(0) * rest);
    std::array<Cooling<1>::Moments, n> photons{};
    std::array<double, n> count{};
    std::vector<double> electrons(model.bins()), positrons(model.bins());
    auto const top = model.freeBins() - 1;
    electrons[top] = electrons[model.index(top, 1)] = 1.;
    positrons[top] = .5;
    positrons[model.index(top, 1)] = -.5;
    Cooling<1>::Gas gas{.5 * unit * leptons::momentum(gamma) / c.c, 0, 0, 1.5 * unit * gamma};
    double const dt = .1 * gamma / initial.loss / steps * getUnits().s2code();
    Escape low, high;
    for (int i = 0; i < steps; ++i) {
        auto const change =
            source.advance(photons, gas, density, mu, electrons, positrons, orbit, dt, count);
        low.energy += change.below.energy;
        low.photons += change.below.photons;
        high.energy += change.above.energy;
        high.photons += change.above.photons;
    }
    auto const row = [&](double a, double b, double energy, double number) {
        std::cout << name << ',' << a << ',' << b << ',' << energy / unit << ',' << number << '\n';
    };
    row(0., edge(0), low.energy, low.photons);
    for (int j = 0; j < n; ++j) {
        row(edge(j), edge(j + 1), photons[j][0], count[j]);
    }
    row(edge(n), std::numeric_limits<double>::infinity(), high.energy, high.photons);
}

}    // namespace

int main() {
    setLengthScale(1.e6);
    std::cout << std::setprecision(16)
              << "orbit,epsilon_lo,epsilon_hi,energy_per_ion,photons_per_ion\n";
    run("curvature", Orbit::curvature(1.e8), 1.e7);
    run("synchrotron", Orbit::synchrotron(1.e7, .02), 1.e4);
    run("mixed", Orbit::mixed(1.e7, 1.e4, .002), 1.e5);
}
