// Periodic gas and grains with an initial slip and a smooth dust concentration.
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

#include "dust.hpp"

namespace {

template <class T>
T positive(std::string_view s) {
    T value{};
    auto const end = s.data() + s.size();
    auto const [last, error] = std::from_chars(s.data(), end, value);
    if (error != std::errc{} || last != end || !(value > 0 && std::isfinite(value)))
        throw std::invalid_argument("Expected a finite positive number");
    return value;
}

struct Totals {
    std::array<long double, 5> system;
    std::vector<std::array<long double, 2>> dust;
};

Totals totals(amr::Hydro3D const& gas, dust::Mesh const& grains) {
    auto const u = gas.totals();
    Totals result{{u[3], 0, u[0], u[1], u[2]}, {}};
    result.dust.resize(grains.bins());
    double const volume = 1. / grains.size();
    for (std::size_t i = 0; i < grains.size(); ++i)
        for (std::size_t k = 0; k < grains.bins(); ++k) {
            auto const& cell = grains(i, k);
            result.dust[k][0] += volume * cell.rho;
            result.dust[k][1] += volume * cell.momentum[2];
            for (int d = 0; d < 3; ++d)
                result.system[2 + d] += volume * cell.momentum[d];
        }
    for (auto const& bin : result.dust) result.system[1] += bin[0];
    return result;
}

}    // namespace

int main(int argc, char** argv) try {
    if (argc != 1 && (argc < 6 || argc > 8))
        throw std::invalid_argument(
            "usage: dust_hydro [gas_width dust_width radius material_density final_time [bins [max_radius]]]");
    int const width = argc == 1 ? 4 : positive<int>(argv[1]);
    int const n = argc == 1 ? 8 : positive<int>(argv[2]);
    dust::Grain const grain = argc == 1 ?
        dust::Grain{.001, 2.} :
        dust::Grain{positive<double>(argv[3]), positive<double>(argv[4])};
    double const stop = argc == 1 ? .05 : positive<double>(argv[5]);
    std::size_t const bins = argc >= 7 ? positive<std::size_t>(argv[6]) : 1;
    double const hi = argc == 8 ? positive<double>(argv[7]) :
        (bins == 1 ? grain.radius : 50 * grain.radius);
    if (!std::isfinite(hi) || (bins == 1 ? hi != grain.radius : hi <= grain.radius))
        throw std::invalid_argument("Expected increasing radius bounds for multiple dust bins");
    dust::Mesh grains(n, bins);
    std::vector<dust::Grain> sizes(bins, grain);
    std::vector<double> mass(bins);
    // For dn/da proportional to a^(-3.5), the mass integral over equal
    // logarithmic bins is proportional to the square root of the midpoint.
    double const logMin = std::log(grain.radius);
    double const step = (std::log(hi) - logMin) / bins;
    double total = 0.;
    for (std::size_t k = 0; k < bins; ++k) {
        if (bins > 1) sizes[k].radius = std::exp(std::fma(k + .5, step, logMin));
        mass[k] = std::sqrt(sizes[k].radius);
        total += mass[k];
    }
    for (double& m : mass) m /= total;
    amr::Hydro3D gas(width, 0, amr::LayoutMode::patch, 2);
    gas.initialize([](auto const&) {
        amr::Hydro3D::State u;
        u.setDensity(1.);
        u.setEnergy(.015);
        u.setTau(u.entropyTracer(.015));
        return u;
    });
    for (std::size_t i = 0; i < grains.size(); ++i) {
        double const rho = .1 + .05 * std::cos(2 * std::numbers::pi * (i % n + .5) / n);
        for (std::size_t k = 0; k < bins; ++k) {
            double const density = rho * mass[k];
            grains(i, k) = {density, {0, 0, .025 * density}};
        }
    }
    dust::Hydro solver(gas, grains, sizes);
    auto const initial = totals(gas, grains);
    double time = 0;
    std::size_t steps = 0;
    while (time < stop) {
        time += solver.advance(time, stop);
        ++steps;
    }
    auto const result = totals(gas, grains);
    auto const& final = result.system;
    auto const g = gas.totals();
    std::printf("time=%.12g steps=%zu gas_width=%d dust_width=%d gas_vz=%.12Lg dust_vz=%.12Lg\n",
        time, steps, width, n, static_cast<long double>(g[2]) / g[3], (final[4] - g[2]) / final[1]);
    for (int f = 0; f < 5; ++f)
        if (!(std::abs(final[f] - initial.system[f]) < 1.e-11))
            throw std::runtime_error("Dust or gas mass or total momentum changed");
    for (std::size_t k = 0; k < bins; ++k) {
        auto const [m, p] = result.dust[k];
        if (!(std::abs(m - initial.dust[k][0]) < 1.e-11 * initial.dust[k][0]))
            throw std::runtime_error("Dust bin mass changed");
        if (bins > 1)
            std::printf("bin=%zu radius=%.12g mass=%.12Lg vz=%.12Lg\n", k, sizes[k].radius, m, p / m);
    }
    return 0;
} catch (std::exception const& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
