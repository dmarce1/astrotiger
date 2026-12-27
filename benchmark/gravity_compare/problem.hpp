#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "gravity.hpp"
#include "gravity_problem.hpp"

namespace gravity_benchmark {

using gravity::Boundary;
using gravity::Method;
constexpr double length = 2, mass = .75, G = 1;

struct Problem {
    int n;
    bool periodic;
    std::vector<double> rho;

    Problem(int width, bool wave)
      : n(width)
      , periodic(wave)
      , rho(std::size_t(n) * n * n) {
        std::size_t p = 0;
        each([&](int i, int j, int k) { rho[p++] = exact(i, j, k).density; });
    }

    void each(auto const& visit) const {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k)
                    visit(i, j, k);
    }

    problems::GravitySample exact(int i, int j, int k) const {
        double const h = length / n;
        std::array<double, 3> const x{
            (i + .5 - n / 2) * h, (j + .5 - n / 2) * h, (k + .5 - n / 2) * h};
        return periodic ? problems::gravityWave(x, length, mass, G) :
                          problems::gravitySphere(x, .375 * length, mass, G);
    }
};

struct Error {
    long double difference = 0, reference = 0;

    void add(double actual, long double expected) {
        long double const delta = actual - expected;
        difference += delta * delta;
        reference += expected * expected;
    }

    double relative() const {
        double const value = std::sqrt(difference / reference);
        if (!std::isfinite(value))
            throw std::runtime_error("Invalid relative L2 error");
        return value;
    }
};

}    // namespace gravity_benchmark
