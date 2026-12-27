#pragma once

#include <cmath>
#include <numbers>

#include "linear_gr.hpp"

namespace linear_gr {

// Two exact, unit-period-in-space solutions. The second is a manufactured
// density perturbation of zero mean, not an isolated positive-mass source.
struct PlaneWave {
    static constexpr double k = 2 * std::numbers::pi;
    static constexpr double amplitude = 1.e-6;
    bool sourced;

    constexpr double speed() const {
        return sourced ? 0.5 : 1;
    }

    constexpr Tensor polarization(double a) const {
        Tensor h{};
        if (sourced) {
            // w_mu = (-1,v,0,0). hbar proportional to w_mu w_nu has zero
            // four-divergence for any function of x-vt.
            double const v = speed();
            h[index(0, 0)] = a;
            h[index(0, 1)] = -v * a;
            h[index(1, 1)] = v * v * a;
        } else {
            h[index(2, 2)] = a;
            h[index(3, 3)] = -a;
        }
        return h;
    }

    State exact(Position const &x, double t) const {
        double const theta = k * (x[0] - speed() * t);
        double const derivative = -k * amplitude * std::sin(theta);
        State u;
        u.h = polarization(amplitude * std::cos(theta));
        u.pi = polarization(-speed() * derivative);
        u.phi[0] = polarization(derivative);
        return u;
    }

    Tensor operator()(Position const &x, double t) const {
        if (!sourced) {
            return {};
        }
        double const v = speed();
        return polarization(
            k * k * (1 - v * v) * amplitude / coupling * std::cos(k * (x[0] - v * t)));
    }
};

}    // namespace linear_gr
