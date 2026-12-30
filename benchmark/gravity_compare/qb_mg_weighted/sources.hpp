#pragma once

#include <array>
#include <cmath>
#include <numbers>

#include "../problem.hpp"

namespace gravity_benchmark {

inline char const *family(bool periodic, int id) {
    constexpr char const *waves[]{"wave", "axial", "oblique", "mixed"};
    constexpr char const *spheres[]{"sphere", "core", "offset", "binary"};
    return periodic ? waves[id] : spheres[id];
}

inline problems::GravitySample analytic(bool periodic, int id, std::array<double, 3> x) {
    if (!id)
        return periodic ? problems::gravityWave(x, length, mass, G) :
                          problems::gravitySphere(x, .375 * length, mass, G);
    if (periodic) {
        // The background drops out of Poisson's equation. Each perturbation
        // contributes -4 pi G delta_rho / |k|^2 to the potential.
        double constexpr mean = mass / (length * length * length);
        problems::GravitySample field{mean, 0., {}};
        auto const wave = [&](double a, double b, double c, double phase, double amplitude) {
            double constexpr k = 2 * std::numbers::pi / length;
            double const angle = k * (a * x[0] + b * x[1] + c * x[2]) + phase;
            double const strength = 4 * std::numbers::pi * G * mean * amplitude /
                (k * k * (a * a + b * b + c * c));
            double const cosine = std::cos(angle);
            field.density += mean * amplitude * cosine;
            field.potential -= strength * cosine;
            double const force = -strength * k * std::sin(angle);
            field.acceleration[0] += a * force;
            field.acceleration[1] += b * force;
            field.acceleration[2] += c * force;
        };
        if (id == 1)
            wave(1, 0, 0, .27, .9);
        else if (id == 2)
            wave(7, -4, 3, .52, .8);
        else {
            wave(0, 1, 0, .12, .31);
            wave(2, 1, -3, .45, .28);
            wave(7, -4, 3, -.3, .21);
            wave(-6, 11, 5, .5, .17);
        }
        return field;
    }
    // Keep the full support inside the inscribed sphere, including both
    // components of the unequal-mass binary. All radii use a box of side 2.
    if (id == 1)
        return problems::gravitySphere(x, .25, mass, G);
    if (id == 2)
        return problems::gravitySphere({x[0] - .21, x[1] + .12, x[2] - .08}, .45, mass, G);
    auto a = problems::gravitySphere({x[0] + .17, x[1] - .04, x[2]}, .28, 2 * mass / 3, G);
    auto const b = problems::gravitySphere({x[0] - .34, x[1] + .08, x[2]}, .19, mass / 3, G);
    a.density += b.density;
    a.potential += b.potential;
    for (int d = 0; d < 3; ++d)
        a.acceleration[d] += b.acceleration[d];
    return a;
}

}    // namespace gravity_benchmark
