#pragma once

#include <array>

#include "abel.hpp"
#include "abel_modern.hpp"
#include "chemistry.hpp"

// One reaction per node, alternating the original and shielded networks.
// Network layout is fixed across calls, and step parameters are shared by the patch.
inline auto abelBench(int n) -> double {
    static abel::Network const original(
        chemistry::Composition::parse("H,H+,H-,H2,H2+,He,He+,He++"));
    static abel::modern::Network const modern(
        chemistry::Composition::parse("H,H+,H-,H2,H2+,He,He+,He++,D,D+,HD"));
    abel::Environment field{};
    field.shieldingLength = 1.e18;
    field.photo[7] = 1.e-10;
    field.heating[3] = 6.4e-13 * field.photo[7];
    constexpr double gamma = 5. / 3., seconds = 1.e3, tolerance = 1.e-4;
#ifndef FPE_BEFORE
    abel::detail::ThermalStep const step(gamma, seconds, field, tolerance);
#endif
    double sum = 0.;
    for (int i = 0; i < n; ++i) {
        double const rho = 1.e-24 * (1. + (i % 31) * .003);
        double const heat = 5.e-13 * (1. + (i % 23) * .007);
        auto const react = [&](auto const& network, auto mass) {
#ifdef FPE_BEFORE
            double const delta = network.react(mass, heat, gamma, seconds, field, tolerance);
#else
            double const delta = network.react(mass, heat, step);
#endif
            return delta * 1.e23 + (mass[1] + mass[3]) * 1.e27;
        };
        if (i % 2)
            sum += react(modern, std::array<double, abel::modern::massive>{
                rho, 1.e-27, 1.e-32, 2.e-27, 1.e-34, 3.e-25, 1.e-29, 1.e-34,
                5.e-29, 2.e-32, 1.e-32});
        else
            sum += react(original, std::array<double, abel::electron>{
                rho, 1.e-27, 1.e-32, 2.e-27, 1.e-34, 3.e-25, 1.e-29, 1.e-34});
    }
    return sum;
}
