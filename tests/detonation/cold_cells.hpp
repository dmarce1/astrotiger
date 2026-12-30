// Reduced DG patches using the Double_Det unit conversions and native fuel.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <valarray>
#include <vector>

#include <helmholtz/eos.hpp>

#include "nuclear.hpp"
#include "nuclear_dg.hpp"

namespace cold {

using nuclear::Fractions;
static_assert(nuclear::name == "aprox13");
constexpr Fractions he{1.}, co{0., .5, .5}, mixed{.5, .25, .25};
constexpr double densityUnit = 1.e6, v2 = 1.e16, timeUnit = 80.;
inline helmholtz::Eos const eos;

inline void setup() {
    auto &o = globalOptions;
    o.hydro.eos = "helmholtz";
    o.hydro.densityUnit = densityUnit;
    o.hydro.velocityUnit = 1.e8;
    o.burn.timeUnit = timeUnit;
    o.burn.hydro = true;
    nuclear::prepareHydro(o);
    std::ranges::reverse(o.burn.slot); // independent of native network order
}

inline helmholtz::Composition mixture(Fractions const &x) {
    double ions = 0;
    for (std::size_t s = 0; s < x.size(); ++s)
        ions += x[s] / nuclear::isotopes()[s].A;
    return {1 / ions, .5 / ions};
}

inline double energy(double rho, double t, Fractions const &x) {
    auto const mix = mixture(x);
    return eos.evaluate({t, rho, mix.abar, mix.zbar}).total.energy.value;
}

struct Reject : std::runtime_error {
    explicit Reject(char const *why = "invalid density") : std::runtime_error(why) {}
};

struct Patch {
    using Modes = std::array<double, 2>;
    using Field = std::array<std::valarray<double>, 2>;
    std::array<Field, 3> gas;
    species::Block species;
    std::vector<double> rates;

    explicit Patch(std::size_t cells) : rates(cells, 80.) {
        for (auto &field : gas)
            for (auto &mode : field)
                mode.resize(cells);
        species.resize(nuclear::count, cells, 2);
    }
    Field &operator[](int i) { return gas[i]; }
    Field const &getDensity() const { return gas[1]; }

    void set(std::size_t i, double density, double left, double right,
        Fractions const &a, Fractions const &b) {
        double const rho = density / densityUnit;
        double const e0 = energy(density, left, a) * rho / v2;
        double const e1 = energy(density, right, b) * rho / v2;
        gas[0][0][i] = .25 * rho;
        gas[1][0][i] = rho;
        gas[2][0][i] = .5 * (e0 + e1) + .03125 * rho;
        gas[2][1][i] = .5 * (e1 - e0);
        for (std::size_t s = 0; s < nuclear::count; ++s)
            species.store(getOptions().burn.slot[s], i,
                Modes{.5 * rho * (a[s] + b[s]), .5 * rho * (b[s] - a[s])});
    }
};

}    // namespace cold
