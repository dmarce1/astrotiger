#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>

#include "burn.hpp"
#include "nuclear.hpp"
#include "physical_constants.hpp"

namespace manufactured {
namespace {

    std::size_t slot(chemistry::Nuclide isotope) {
        auto const& nuclei = nuclear::isotopes();
        auto const it = std::ranges::find(nuclei, isotope);
        if (it == nuclei.end()) {
            throw std::logic_error("MMS requires He-4 and C-12 in the nuclear network");
        }
        return it - nuclei.begin();
    }

    struct Fuel {
        std::size_t helium = slot({2, 4});
        std::size_t carbon = slot({6, 12});
    };

    Fuel const& fuel() {
        static Fuel const indices;
        return indices;
    }

    void checkSize(std::span<double const> x, std::span<double> derivative) {
        if (x.size() != nuclear::count || derivative.size() != nuclear::count) {
            throw std::invalid_argument("MMS nuclear state has the wrong species count");
        }
    }

}    // namespace

int nuclides() {
    return static_cast<int>(nuclear::count);
}

void composition(double phase, std::span<double> x, std::span<double> dx) {
    checkSize(x, dx);
    auto const [he, c] = fuel();
    constexpr double trace = 1.e-5;
    std::ranges::fill(x, trace);
    std::ranges::fill(dx, 0.);
    x[he] = 0.94 + 0.01 * std::sin(phase);
    x[c] = 1 - x[he] - (nuclear::count - 2) * trace;
    dx[he] = 0.01 * std::cos(phase);
    dx[c] = -dx[he];
}

double reaction(double rho, double temperature, std::span<double const> x, std::span<double> dxdt) {
    checkSize(x, dxdt);
    double const sum = std::accumulate(x.begin(), x.end(), 0.);
    if (!(std::abs(sum - 1) <= 1.e-10)) {
        throw std::domain_error("MMS nuclear fractions do not sum to one");
    }
    // Normalize roundoff before the burn and subtract that same initial state.
    // Network::burn checks positivity and the thermodynamic domain.
    nuclear::Fractions burned;
    for (std::size_t i = 0; i < nuclear::count; ++i) {
        burned[i] = x[i] / sum;
    }

    // The production interface exposes a time-integrated burn. Use a fixed
    // probe so that refining the outer timestep leaves the source unchanged.
    constexpr double probe = 1.e-8;
    constexpr double secondsPerUnit = 1.e-5;
    constexpr double scale = secondsPerUnit / probe;
    static nuclear::Network const network;
    auto const result = network.burn(1.e7 * rho, 1.e9 * temperature, probe, burned);
    for (std::size_t i = 0; i < nuclear::count; ++i) {
        dxdt[i] = scale * (burned[i] - x[i] / sum);
    }
    return scale * result.specificHeatRelease;
}

void checkReaction() {
    auto const [he, c] = fuel();
    nuclear::Fractions x{}, rate;
    x[he] = 1;
    double const heat = reaction(1, 1, x, rate);
    // For a short pure-He burn, compare the heat per gram of helium consumed
    // with 7.275 MeV per C-12 nucleus, allowing secondary reactions and losses.
    constexpr double q = 7.275 * PhysicalConstants::molarEnergyPerMev<double>() / 12;
    if (!(rate[he] < 0 && rate[c] > 0 && heat > 0 &&
            std::abs(std::accumulate(rate.begin(), rate.end(), 0.)) <= 2.e-9 &&
            std::abs(heat / -rate[he] - q) <= 0.05 * q)) {
        throw std::runtime_error("MMS triple-alpha sign, mass or heat check failed");
    }
}

}    // namespace manufactured
