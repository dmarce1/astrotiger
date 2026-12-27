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

auto totals(amr::Hydro3D const& gas, dust::Mesh const& grains) {
    auto const u = gas.totals();
    std::array<long double, 5> sum{u[3], 0, u[0], u[1], u[2]};
    for (std::size_t i = 0; i < grains.size(); ++i) {
        sum[1] += grains[i].rho;
        for (int d = 0; d < 3; ++d)
            sum[2 + d] += grains[i].momentum[d] / grains.size();
    }
    sum[1] /= grains.size();
    return sum;
}

}    // namespace

int main(int argc, char** argv) try {
    if (argc != 1 && argc != 6)
        throw std::invalid_argument(
            "usage: dust_hydro [gas_width dust_width radius material_density final_time]");
    int const width = argc == 1 ? 4 : positive<int>(argv[1]);
    int const n = argc == 1 ? 8 : positive<int>(argv[2]);
    dust::Grain const grain = argc == 1 ?
        dust::Grain{.001, 2.} :
        dust::Grain{positive<double>(argv[3]), positive<double>(argv[4])};
    double const stop = argc == 1 ? .05 : positive<double>(argv[5]);
    amr::Hydro3D gas(width, 0, amr::LayoutMode::patch, 2);
    gas.initialize([](auto const&) {
        amr::Hydro3D::State u;
        u.setDensity(1.);
        u.setEnergy(.015);
        u.setTau(u.entropyTracer(.015));
        return u;
    });
    dust::Mesh grains(n);
    for (std::size_t i = 0; i < grains.size(); ++i) {
        double const rho = .1 + .05 * std::cos(2 * std::numbers::pi * (i % n + .5) / n);
        grains[i] = {rho, {0, 0, .025 * rho}};
    }
    dust::Hydro solver(gas, grains, grain);
    auto const initial = totals(gas, grains);
    double time = 0;
    std::size_t steps = 0;
    while (time < stop) {
        time += solver.advance(time, stop);
        ++steps;
    }
    auto const final = totals(gas, grains);
    auto const g = gas.totals();
    std::printf("time=%.12g steps=%zu gas_width=%d dust_width=%d gas_vz=%.12Lg dust_vz=%.12Lg\n",
        time, steps, width, n, static_cast<long double>(g[2]) / g[3], (final[4] - g[2]) / final[1]);
    for (int f = 0; f < 5; ++f)
        if (!(std::abs(final[f] - initial[f]) < 1.e-11))
            throw std::runtime_error("Dust or gas mass or total momentum changed");
    return 0;
} catch (std::exception const& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
