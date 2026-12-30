// Validate the fixed medium and stage duration once per sweep.
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

#include "radiation.hpp"

namespace radiation::detail {
// A hydrodynamic sweep varies density and opacity, but all cells use
// the same material law, stage duration and reduced light speed.
struct GrayStage {
    double const mu, gamma, dt, ratio;

    static bool valid(double weight, double index, double step, double lightRatio) {
        return weight > 0 && index > 1 && step >= 0 && lightRatio >= 1 &&
            std::isfinite(lightRatio) && std::isfinite(weight) && std::isfinite(index) &&
            std::isfinite(step);
    }

    GrayStage(double weight, double index, double step, double lightRatio)
      : mu(weight), gamma(index), dt(step), ratio(lightRatio) {
        if (!valid(mu, gamma, dt, ratio))
            throw std::invalid_argument("Invalid radiation material parameters");
    }
};

class MomentStep {
public:
    MomentStep(double density, Opacities coefficients, GrayStage const& stage);
    MomentStep(double density, double weight, Opacities coefficients, double index,
        double step, double ratio);

    template <class Moments>
    int solve(Moments& u, std::array<double, 4>& gas, double* tau, bool slab) const;

    template <class Moments>
    Moments rate(Moments const& u, std::array<double, 4> const& gas, bool slab) const;

private:
    double const rho, mu;
    Opacities const opacity;
    double const gamma, dt, clight_rsla;
};

class M1Step {
public:
    M1Step(double density, Opacities coefficients, GrayStage const& stage);
    M1Step(double density, double weight, Opacities coefficients, double index,
        double step, double ratio);

    int solve(std::array<double, 4>& u, std::array<double, 4>& gas, double* tau) const;

private:
    double const rho, mu;
    Opacities const opacity;
    double const gamma, dt, clight_rsla;
};
}    // namespace radiation::detail
