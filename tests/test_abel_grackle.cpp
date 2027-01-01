// Cross-check isochoric primordial gas parcels against the Grackle 3.4 local C API.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <numeric>
#include <stdexcept>

#include <grackle.h>

#include "physical_constants.hpp"
#include "abel_modern.hpp"

namespace {
namespace modern = abel::modern;

constexpr double hydrogenFraction = 0.76;
constexpr double deuteriumRatio = 2.5e-5;    // D nuclei per H nucleus
constexpr double gammaGas = 5. / 3.;
constexpr double boltzmann = PhysicalConstants::boltzmann<double>();
constexpr double year = PhysicalConstants::julianYear<double>();
constexpr int steps = 128;

enum class Signal { formH2, formHD, coolHD, recombine };

// All abundances are particles per initial hydrogen nucleus, including H2.
struct Parcel {
    char const* name;
    Signal signal;
    double nH, kelvin, ionized, h2, hd, years;
};

struct Result {
    double kelvin, electrons, h2, hd;
};

modern::Densities initial(Parcel const& p) {
    modern::Densities n{};
    n[abel::Hp] = p.nH * p.ionized;
    n[abel::H2] = p.nH * p.h2;
    n[modern::HD] = p.nH * p.hd;
    n[abel::H] = p.nH - n[abel::Hp] - 2. * n[abel::H2] - n[modern::HD];
    n[abel::He] = p.nH * (1. - hydrogenFraction) / (4. * hydrogenFraction);
    double const atomicD = deuteriumRatio * p.nH - n[modern::HD];
    n[modern::Dp] = atomicD * p.ionized;
    n[modern::D] = atomicD - n[modern::Dp];
    n[abel::electron] = n[abel::Hp] + n[modern::Dp];
    return n;
}

double heatCapacity(modern::Densities const& n) {
    return boltzmann * std::accumulate(n.begin(), n.end(), 0.) / (gammaGas - 1.);
}

Result evolveAbel(Parcel const& p) {
    auto n = initial(p);
    double energy = p.kelvin * heatCapacity(n);
    for (int i = 0; i < steps; ++i)
        modern::advanceThermal(n, energy, gammaGas, p.years * year / steps);
    return {energy / heatCapacity(n), n[abel::electron] / p.nH, n[abel::H2] / p.nH,
        n[modern::HD] / p.nH};
}

void require(int status, char const* routine) {
    if (status != GR_SUCCESS)
        throw std::runtime_error(routine);
}

struct Grackle {
    code_units units{};
    chemistry_data model{};
    chemistry_data_storage rates{};

    explicit Grackle(double timeUnit = 1.e12) {
        require(gr_check_consistency(), "gr_check_consistency");
        units.comoving_coordinates = 0;
        units.a_units = units.a_value = 1.;      // z = 0
        units.density_units = PhysicalConstants::protonMass<double>();    // Density unit for the Grackle comparison.
        units.length_units = 1.e5 * timeUnit;
        units.time_units = timeUnit;
        set_velocity_units(&units);
        require(
            local_initialize_chemistry_parameters(&model), "local_initialize_chemistry_parameters");
        model.use_grackle = 1;
        model.with_radiative_cooling = 1;
        model.primordial_chemistry = 3;
        model.dust_chemistry = model.metal_cooling = model.UVbackground = 0;
        model.Gamma = gammaGas;
        model.HydrogenFractionByMass = hydrogenFraction;
        model.DeuteriumToHydrogenRatio = 2. * deuteriumRatio;    // mass ratio
        model.three_body_rate = 5;                               // Forrey (2013)
        model.h2_h_cooling_rate = 1;                             // Lique (2015)
        model.exit_after_iterations_exceeded = 1;
        model.omp_nthreads = 1;
        require(local_initialize_chemistry_data(&model, &rates, &units),
            "local_initialize_chemistry_data");
    }

    Grackle(Grackle const&) = delete;
    Grackle& operator=(Grackle const&) = delete;

    ~Grackle() {
        local_free_chemistry_data(&model, &rates);
    }

    double temperature(grackle_field_data& fields) {
        gr_float kelvin{};
        require(local_calculate_temperature(&model, &rates, &units, &fields, &kelvin),
            "local_calculate_temperature");
        return kelvin;
    }

    Result evolve(Parcel const& p) {
        grackle_field_data f{};
        require(gr_initialize_field_data(&f), "gr_initialize_field_data");
        int dimensions[3] = {1, 1, 1};
        int start[3]{}, end[3]{};
        f.grid_rank = 3;
        f.grid_dimension = dimensions;
        f.grid_start = start;
        f.grid_end = end;
        f.grid_dx = 0.;

        // Grackle normalizes H + He separate from its D tracer in
        // solve_rate_cool_g.F. HD counts toward D alone, and D+ is
        // omitted from charge balance. Keep the same H and D targets.
        auto n = initial(p);
        n[abel::H] += n[modern::HD];
        n[abel::electron] = n[abel::Hp];
        gr_float density = static_cast<gr_float>(p.nH / hydrogenFraction);
        constexpr int weights[] = {1, 1, 1, 2, 2, 4, 4, 4, 1, 2, 2, 3};
        std::array<gr_float, modern::count> mass{};
        for (std::size_t i = 0; i < n.size(); ++i)
            mass[i] = static_cast<gr_float>(n[i] * weights[i]);
        f.density = &density;
        f.HI_density = &mass[abel::H];
        f.HII_density = &mass[abel::Hp];
        f.HM_density = &mass[abel::Hm];
        f.H2I_density = &mass[abel::H2];
        f.H2II_density = &mass[abel::H2p];
        f.HeI_density = &mass[abel::He];
        f.HeII_density = &mass[abel::Hep];
        f.HeIII_density = &mass[abel::Hepp];
        f.e_density = &mass[abel::electron];
        f.DI_density = &mass[modern::D];
        f.DII_density = &mass[modern::Dp];
        f.HDI_density = &mass[modern::HD];
        gr_float velocity[3]{};
        f.x_velocity = &velocity[0];
        f.y_velocity = &velocity[1];
        f.z_velocity = &velocity[2];

        // Match initial temperature through the library's own EOS,
        // which accounts for molecular heat capacity and ignores D.
        gr_float specific = static_cast<gr_float>(p.kelvin / get_temperature_units(&units));
        f.internal_energy = &specific;
        for (int i = 0; i < 4; ++i)
            specific = static_cast<gr_float>(specific * p.kelvin / temperature(f));
        if (!(std::abs(temperature(f) / p.kelvin - 1.) < 1.e-6))
            throw std::runtime_error("Grackle initial temperature mismatch");

        double const dt = p.years * year / (steps * units.time_units);
        for (int i = 0; i < steps; ++i)
            require(local_solve_chemistry(&model, &rates, &units, &f, dt), "local_solve_chemistry");
        double const d = 0.5 * (mass[modern::D] + mass[modern::Dp]) + mass[modern::HD] / 3.;
        if (!(std::abs(d / (deuteriumRatio * p.nH) - 1.) < 1.e-5))
            throw std::runtime_error("Grackle D tracer normalization mismatch");
        return {temperature(f), mass[abel::electron] / p.nH, mass[abel::H2] / (2. * p.nH),
            mass[modern::HD] / (3. * p.nH)};
    }
};

bool compare(Parcel const& p, Result const& a, Result const& g, bool seconds = false) {
    std::printf("\n%s  nH=%g cm^-3  T0=%g K  duration=%g yr\n", p.name, p.nH, p.kelvin, p.years);
    std::printf("%-12s %15s %15s %15s\n", "quantity", "Abel modern", "Grackle", "rel. diff.");
    bool ok = true;
    auto report = [&](char const* name, double value, double reference, double tolerance,
                      double absolute = 0.) {
        double const error = std::abs(value - reference) / reference;
        bool const valid = reference > 0. && value >= 0. && std::isfinite(error) &&
            (error <= tolerance || std::abs(value - reference) <= absolute);
        std::printf("%-12s %15.7e %15.7e %15.7e%s%s\n", name, value, reference, error,
            absolute > 0. ? "  absolute bound" : "", valid ? "" : "  FAILED");
        ok = ok && valid;
    };
    // Test T and electrons in all parcels. Molecular abundances in the
    // hot ionized parcel are trace diagnostics. Check the change in the
    // target observable so an unevolved parcel also fails.
    report("T [K]", a.kelvin, g.kelvin, 0.05);
    report("e/H", a.electrons, g.electrons, 0.03);
    bool const hot = p.signal == Signal::recombine;
    report("H2/H", a.h2, g.h2, 0.20, hot ? 1.e-7 : 0.);
    // The Grackle 3.4.1 k54 fit has no code-unit conversion. Bound warm
    // trace HD absolutely here and check it relatively in the seconds run.
    bool const warm = p.signal == Signal::formH2 && !seconds;
    report("HD/H", a.hd, g.hd, p.signal == Signal::coolHD ? 0.01 : 0.20,
        hot      ? 1.e-11 :
            warm ? 1.e-8 :
                   0.);
    switch (p.signal) {
    case Signal::formH2:
        report("H2 gain", a.h2 - p.h2, g.h2 - p.h2, 0.20);
        break;
    case Signal::formHD:
        report("HD gain", a.hd - p.hd, g.hd - p.hd, 0.20);
        break;
    case Signal::coolHD:
        report("T drop [K]", p.kelvin - a.kelvin, p.kelvin - g.kelvin, 0.01);
        break;
    case Signal::recombine:
        report("e/H loss", initial(p)[abel::electron] / p.nH - a.electrons, p.ionized - g.electrons,
            0.02);
        break;
    }
    return ok;
}
}    // namespace

int main() {
    constexpr Parcel parcels[] = {
        //                              nH      T0    H+/H   H2/H    HD/H   years
        {"H2 formation", Signal::formH2, 10., 2000., 2.e-4, 1.e-6, 1.e-11, 1.e6},
        {"HD formation", Signal::formHD, 1.e3, 150., 1.e-4, 1.e-3, 1.e-10, 3.e3},
        {"HD cooling", Signal::coolHD, 1.e4, 90., 1.e-8, 1.e-3, 8.e-6, 3.e4},
        {"Ionized gas", Signal::recombine, 1., 15000., 0.98, 1.e-10, 1.e-15, 1.e4},
    };
    try {
        Grackle grackle;
        std::printf("Grackle %s, %d-bit fields, %d isochoric steps\n",
            get_grackle_version().version, static_cast<int>(8 * sizeof(gr_float)), steps);
        bool ok = true;
        for (auto const& p : parcels) {
            auto const reference = grackle.evolve(p);
            auto const actual = evolveAbel(p);
            ok = compare(p, actual, reference) && ok;
        }
        // Independent run of the unmodified library. With one second as
        // time unit and density unit m_H, the two-body unit is unity.
        Grackle seconds(1.);
        auto const& warm = parcels[0];
        std::puts("\nUnit sensitivity check with Grackle time unit 1 s");
        ok = compare(warm, evolveAbel(warm), seconds.evolve(warm), true) && ok;
        return ok ? EXIT_SUCCESS : EXIT_FAILURE;
    } catch (std::exception const& e) {
        std::fprintf(stderr, "Parcel comparison failed in %s\n", e.what());
        return EXIT_FAILURE;
    }
}
