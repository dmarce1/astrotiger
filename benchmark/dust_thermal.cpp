// Closed unit cube. The highest frequency band illuminates initially cold dust.
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "dust_phase_hydro.hpp"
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

dust::ThermalModel readMaterial(std::size_t bins, std::size_t groups, char const *path) {
    std::ifstream file(path);
    auto const read = [&](auto &&...values) {
        if (!(file >> ... >> values)) throw std::invalid_argument("Invalid thermal material table");
    };
    bool const variable = (file >> std::ws).peek() == 't';
    if (variable) {
        std::string version;
        read(std::setw(11), version);
        if (version != "thermal_v2") throw std::invalid_argument("Unknown thermal table version");
    }

    std::vector<double> upper, cv;
    std::vector<dust::Grain> grains;
    std::vector<dust::Optics> optics;
    std::vector<dust::MaterialTable> tables;
    for (std::size_t g = 1; g < groups; ++g) read(upper.emplace_back());
    upper.push_back(std::numeric_limits<double>::infinity());
    auto const readBands = [&](auto &row) {
        for (std::size_t g = 0; g < groups; ++g) {
            auto &o = row.emplace_back();
            read(o.absorption, o.scattering, o.asymmetry);
        }
    };
    for (std::size_t k = 0; k < bins; ++k) {
        auto &grain = grains.emplace_back();
        read(grain.radius, grain.materialDensity);
        if (!variable) {
            read(cv.emplace_back());
            readBands(optics);
            continue;
        }
        std::string count;
        read(std::setw(std::numeric_limits<std::size_t>::digits10 + 2), count);
        if (count.size() > std::numeric_limits<std::size_t>::digits10 + 1)
            throw std::length_error("Oversized knot count");
        auto const knots = positive<std::size_t>(count);
        auto &table = tables.emplace_back();
        if (knots > table.optics.max_size() / groups)
            throw std::length_error("Oversized thermal material table");
        // Grow only as rows arrive, even for a truncated file with a large count.
        for (std::size_t j = 0; j < knots; ++j) {
            read(table.temperature.emplace_back(), table.cv.emplace_back());
            readBands(table.optics);
        }
    }
    if (!(file >> std::ws).eof()) throw std::invalid_argument("Extra thermal material data");
    if (variable) return {grains, upper, tables, 2.};
    return {grains, cv, upper, optics, 2.};
}

dust::ThermalModel material(std::size_t bins, std::size_t groups, char const *path) {
    if (bins > std::vector<dust::Optics>().max_size() / groups)
        throw std::length_error("Oversized grain opacity table");
    if (path) return readMaterial(bins, groups, path);

    // Illustrative coefficients in code units.
    double const unit = std::pow(.001 / getCodeConstants().aR, .25);
    std::vector<dust::Grain> grains(bins);
    std::vector<double> cv(bins, .02 / unit), upper(groups);
    std::vector<dust::Optics> optics(bins * groups);
    for (std::size_t g = 0; g + 1 < groups; ++g) upper[g] = 8. * unit * (g + 1.) / groups;
    upper.back() = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < bins; ++k) {
        grains[k] = {.005 * (1. + k), 2.};
        for (std::size_t g = 0; g < groups; ++g)
            optics[k * groups + g] = {.1, .2, (g + 1.) / groups};
    }
    return {grains, cv, upper, optics, 2.};
}

}    // namespace

int main(int argc, char **argv) try {
    if (argc < 7 || argc > 9)
        throw std::invalid_argument(
            "usage: dust_thermal_demo gas_width dust_width light_width bins groups end_time [table [phase]]");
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
    std::optional<dust::PhaseHydro<amr::Hydro3D>> phase;
    dust::PhaseMaterial m;
    double initialVapor = 0;
    double time = 0;
    if (argc == 9) {
        std::ifstream file(argv[8]);
        std::string format;
        if (!(file >> std::setw(10) >> format >> initialVapor >> m.gasConstant >> m.vaporConstant
                >> m.latentHeat >> m.referenceTemperature >> m.referencePressure
                >> m.activationTemperature >> m.sticking >> m.accommodation >> m.interpolateRadii) ||
            format != "phase_v1" || !(initialVapor >= 0 && initialVapor < 1))
            throw std::invalid_argument("Invalid phase parameters");
        if (!(file >> std::ws).eof()) {
            m.core.resize(bins);
            for (double &v : m.core)
                if (!(file >> v)) throw std::invalid_argument("Expected a core ratio per size");
            if (!(file >> std::ws).eof()) throw std::invalid_argument("Extra core data");
        }
        gas.initializeSpecies(2, [&](auto const &, std::span<double> f) {
            f[0] = 1 - initialVapor;
            f[1] = initialVapor;
        });
        phase.emplace(gas, mesh, light, model, m, 1);
        while (time < stop) time += phase->advance(time, stop);
    } else {
        dust::ThermalHydro solver(gas, mesh, light, model);
        while (time < stop) time += solver.advance(time, stop);
    }

    auto const hydro = gas.totals();
    long double energy = hydro[4] - .015 - model.ratio() * (.001 + 1.e-9);
    long double momentum = hydro[2] - model.ratio() * .0001 / model.c();
    long double vapor = 0, solids = 0;
    if (phase) {
        for (std::size_t p = 0; p < gas.size(); ++p) {
            auto const &f = gas.speciesField(p);
            for (std::size_t i = 0; i < f.cells; ++i)
                vapor += f.density[f.cells + i] / (double(ng) * ng * ng);
        }
        energy += m.latentHeat * (vapor - initialVapor);
    }
    for (std::size_t k = 0; k < bins; ++k) {
        long double mass = 0, weightedTemperature = 0, radius = 0;
        for (std::size_t i = 0; i < mesh.size(); ++i) {
            auto const &u = mesh(i, k);
            if (!u.rho) continue;
            mass += u.rho;
            if (phase) radius += u.rho * phase->radius(i, k);
            weightedTemperature += static_cast<long double>(u.rho) * model.temperature(u, k);
            momentum += u.momentum[2] / mesh.size();
            energy += (u.thermal + .5L * u.momentum[2] * u.momentum[2] / u.rho) / mesh.size();
        }
        std::printf("bin=%zu radius=%.12g temperature=%.12Lg\n", k,
            phase ? (mass ? double(radius / mass) : 0.) : model.grains()[k].radius,
            mass ? weightedTemperature / mass : 0.L);
        solids += mass / mesh.size();
    }
    if (phase) {
        long double const error = vapor + solids - initialVapor - .01L;
        std::printf("vapor=%.12Lg solids=%.12Lg material_error=%.5Lg\n", vapor, solids, error);
        if (!(std::abs(error) < 1.e-12 && std::abs(hydro[3] + solids - 1.01L) < 1.e-12))
            throw std::runtime_error("Dust phase mass budget changed");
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
