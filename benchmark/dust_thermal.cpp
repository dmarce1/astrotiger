// Closed unit cube. The highest frequency band illuminates initially cold dust.
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "dust_thermal_hydro.hpp"

namespace {

template <class T>
T positive(std::string_view arg) {
    T value{};
    auto const end = arg.data() + arg.size();
    auto const [last, error] = std::from_chars(arg.data(), end, value);
    if (error != std::errc{} || last != end || !(value > 0 && std::isfinite(value)))
        throw std::invalid_argument("Expected positive finite arguments");
    return value;
}

dust::ThermalModel material(std::size_t bins, std::size_t groups, char const *path) {
    if (bins > std::vector<dust::Optics>().max_size() / groups)
        throw std::length_error("Oversized grain opacity table");
    std::vector<dust::Grain> grains(bins);
    std::vector<double> cv(bins), upper(groups);
    std::vector<dust::Optics> optics(bins * groups);
    if (path) {
        std::ifstream file(path);
        for (std::size_t g = 0; g + 1 < groups; ++g) file >> upper[g];
        for (std::size_t k = 0; k < bins; ++k) {
            file >> grains[k].radius >> grains[k].materialDensity >> cv[k];
            for (std::size_t g = 0; g < groups; ++g) {
                auto &o = optics[k * groups + g];
                file >> o.absorption >> o.scattering >> o.asymmetry;
            }
        }
        std::string extra;
        if (!file || (file >> extra)) throw std::invalid_argument("Invalid thermal material table");
    } else {
        // Illustrative coefficients in code units, not a specific composition.
        double const unit = std::pow(.001 / getCodeConstants().aR, .25);
        for (std::size_t g = 0; g < groups; ++g) upper[g] = 8. * unit * (g + 1.) / groups;
        for (std::size_t k = 0; k < bins; ++k) {
            grains[k] = {.005 * (1. + k), 2.};
            cv[k] = .02 / unit;
            for (std::size_t g = 0; g < groups; ++g)
                optics[k * groups + g] = {.1, .2, (g + 1.) / groups};
        }
    }
    upper.back() = std::numeric_limits<double>::infinity();
    return {grains, cv, upper, optics, 2.};
}

}    // namespace

int main(int argc, char **argv) try {
    if (argc != 7 && argc != 8)
        throw std::invalid_argument(
            "usage: dust_thermal_demo gas_width dust_width light_width bins groups end_time [table]");
    int const ng = positive<int>(argv[1]), nd = positive<int>(argv[2]), nr = positive<int>(argv[3]);
    auto const bins = positive<std::size_t>(argv[4]), groups = positive<std::size_t>(argv[5]);
    double const stop = positive<double>(argv[6]);
    auto const model = material(bins, groups, argv[7]);

    constexpr auto patch = amr::LayoutMode::patch;
    amr::Hydro3D gas(ng, 0, patch, 2);
    gas.initialize([](auto const &) {
        amr::Hydro3D::State u;
        u.setDensity(1.);
        u.setMomentum({0., 0., 0.});
        u.setEnergy(.015);
        u.setTau(u.entropyTracer(.015));
        return u;
    });
    dust::Mesh mesh(nd, bins);
    for (std::size_t i = 0; i < mesh.size(); ++i)
        for (auto &u : mesh.cell(i)) u.rho = .01 / bins;
    std::vector<amr::M1Mesh> light;
    light.reserve(groups);
    for (std::size_t g = 0; g < groups; ++g) {
        light.emplace_back(nr, 0, patch, 2);
        light.back().initialize([g, groups](auto) {
            double const incident = g + 1 == groups ? .001 : 0.;
            return RadiationState<double>({0., 0., .1 * incident, incident + 1.e-9 / groups});
        });
    }
    dust::ThermalHydro solver(gas, mesh, light, model);
    double time = 0;
    while (time < stop) time += solver.advance(time, stop);

    auto const hydro = gas.totals();
    long double energy = hydro[4] - .015 - model.ratio() * (.001 + 1.e-9);
    long double momentum = hydro[2] - model.ratio() * .0001 / model.c();
    for (std::size_t k = 0; k < bins; ++k) {
        long double mass = 0, heat = 0;
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            auto const &u = mesh(i, k);
            mass += u.rho;
            heat += u.thermal;
            momentum += u.momentum[2] / mesh.size();
            energy += (u.thermal + .5L * u.momentum[2] * u.momentum[2] / u.rho) / mesh.size();
        }
        std::printf("bin=%zu radius=%.12g temperature=%.12Lg\n", k, model.grains()[k].radius,
            heat / mass / model.cv(k));
    }
    double const volume = 1. / (double(nr) * nr * nr);
    for (std::size_t g = 0; g < groups; ++g) {
        long double photons = 0;
        for (std::size_t p = 0; p < light[g].size(); ++p)
            for (auto const &u : light[g].state(p)) {
                photons += volume * u[3];
                momentum += model.ratio() * volume * u[2] / model.c();
            }
        energy += model.ratio() * photons;
        std::printf("group=%zu upper=%.12g energy=%.12Lg\n", g, model.upper(g), photons);
    }
    std::printf("time=%.12g momentum_error=%.5Lg energy_error=%.5Lg\n", time, momentum, energy);
    if (!(std::abs(energy) < 1.e-12 && std::abs(momentum) < 1.e-12))
        throw std::runtime_error("Dust thermal budget changed");
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
