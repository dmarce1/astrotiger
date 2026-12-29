// Uniform periodic illumination. Initially only the M1 field carries momentum.
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

#include "constants.hpp"
#include "dust_radiation.hpp"

namespace {

template <class T>
T number(std::string_view s) {
    T value{};
    auto const end = s.data() + s.size();
    auto const [last, error] = std::from_chars(s.data(), end, value);
    if (error != std::errc{} || last != end || !std::isfinite(value))
        throw std::invalid_argument("Expected a finite number");
    return value;
}

}    // namespace

int main(int argc, char **argv) try {
    if (argc < 7 || (argc - 5) % 2)
        throw std::invalid_argument(
            "usage: dust_radiation gas_width dust_width light_width end_time radius Qpr [radius Qpr ...]");
    int const ng = number<int>(argv[1]), nd = number<int>(argv[2]), nr = number<int>(argv[3]);
    double const stop = number<double>(argv[4]);
    if (!(stop > 0)) throw std::invalid_argument("Expected a positive end time");
    std::vector<dust::Grain> sizes;
    std::vector<dust::Optics> optics;
    for (int i = 5; i < argc; i += 2) {
        sizes.push_back({number<double>(argv[i]), 2.});
        optics.push_back({number<double>(argv[i + 1])});
    }

    constexpr auto patch = amr::LayoutMode::patch;
    constexpr double ratio = 2., flux = .0001, energy = .001, thermal = .015;
    amr::Hydro3D gas(ng, 0, patch, 2);
    gas.initialize([=](auto const &) {
        amr::Hydro3D::State u;
        u.setDensity(1.);
        u.setMomentum({0., 0., 0.});
        u.setEnergy(thermal);
        u.setTau(u.entropyTracer(thermal));
        return u;
    });
    dust::Mesh mesh(nd, sizes.size());
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (auto &u : mesh.cell(i)) u.rho = .01 / mesh.bins();
    amr::M1Mesh light(nr, 0, patch, 2);
    light.initialize([=](auto) { return RadiationState<double>({0., 0., flux, energy}); });

    dust::RadiationHydro solver(gas, mesh, sizes, light, optics, 1., Opacities{}, ratio);
    double time = 0;
    while (time < stop) time += solver.advance(time, stop);

    auto const result = gas.totals();
    double const c = getCodeConstants().c;
    long double dp = result[2] - ratio * flux / c;
    long double de = result[4] - thermal - ratio * energy;
    long double radiation = 0;
    double const volume = 1. / (double(nr) * nr * nr);
    for (std::size_t p = 0; p < light.size(); ++p)
        for (auto const &u : light.state(p)) {
            dp += ratio * volume * u[2] / c;
            de += ratio * volume * u[3];
            radiation += volume * u[2];
        }
    std::printf("gas=%d dust=%d radiation=%d time=%.12g gas_vz=%.12Lg H_z=%.12Lg\n",
        ng, nd, nr, time, static_cast<long double>(result[2]) / result[3], radiation);
    for (std::size_t k = 0; k < mesh.bins(); ++k) {
        long double mass = 0, momentum = 0;
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            auto const &u = mesh(i, k);
            mass += u.rho;
            momentum += u.momentum[2];
            de += .5L * u.momentum[2] * u.momentum[2] / u.rho / mesh.size();
        }
        dp += momentum / mesh.size();
        std::printf("bin=%zu radius=%.12g Qpr=%.12g vz=%.12Lg\n", k, sizes[k].radius,
            optics[k].scattering, momentum / mass);
    }
    std::printf("momentum_error=%.5Lg energy_error=%.5Lg\n", dp, de);
    if (!(std::abs(dp) < 1.e-12 && std::abs(de) < 1.e-12))
        throw std::runtime_error("Dust radiation budget changed");
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
