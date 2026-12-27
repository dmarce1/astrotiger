#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "mms_study.hpp"

namespace manufactured::dg {

struct Norm {
    std::string name;
    double l1{}, l2{}, linf{}, ref1{}, ref2{}, refInf{};

    void add(double numerical, double exact, double weight) {
        double const error = std::abs(numerical - exact);
        if (!std::isfinite(error) || !(weight > 0))
            throw std::runtime_error("Invalid sample in " + name);
        l1 += weight * error;
        l2 += weight * error * error;
        linf = std::max(linf, error);
        ref1 += weight * std::abs(exact);
        ref2 += weight * exact * exact;
        refInf = std::max(refInf, std::abs(exact));
    }

    std::array<double, 3> relative() const {
        if (!(ref1 > 0 && ref2 > 0 && refInf > 0 && std::isfinite(ref2)))
            throw std::runtime_error("Invalid reference in " + name);
        return {l1 / ref1, std::sqrt(l2 / ref2), linf / refInf};
    }
};

struct Result {
    int steps{};
    std::vector<Norm> blocks;
};

// Use the same independent 5 x 5 x 5 rule as the original Euler/M1 DG study.
template <int P>
void integrate(int width, auto const& callback, int cells) {
    auto const& [x, w, basis] = mms::measurementRule<P>();
    double const scale = 0.5 / width;
    for (int cell = 0; cell < cells; ++cell) {
        int const i = cell / width / width, j = cell / width % width, k = cell % width;
        for (int q = 0; q < 125; ++q) {
            int const a = q / 25, b = q / 5 % 5, c = q % 5;
            std::array const position{scale * (2 * i + 1 + x[a]), scale * (2 * j + 1 + x[b]),
                scale * (2 * k + 1 + x[c])};
            callback(cell, position, basis[q], scale * scale * scale * w[a] * w[b] * w[c]);
        }
    }
}

template <int P>
void integrate(int width, auto const& callback) {
    integrate<P>(width, callback, width * width * width);
}

template <int P>
Result magnetic(mms::Profile const& profile, int width, double finalTime, double cfl,
    mms::GasSource<P>* extra);

Result newtonian(mms::Profile const& profile, std::string const& physics, int order, int width,
    double finalTime, double cfl);
#ifdef ASTROTIGER_REACTIVE_HYDRO
Result burning(int order, int width);
struct DensityRate {
    double initial, rate, mean, highest, volume, lift, difference;
};
template <int P>
Result reactingHydro(int width, double time, double cfl, bool burn, DensityRate* diagnostic);
#endif
Result relativity(std::string const& physics, int order, int width, double finalTime, double cfl);

}    // namespace manufactured::dg
