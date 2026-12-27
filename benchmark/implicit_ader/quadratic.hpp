// A nonlinear test of the endpoint equation, with exact characteristics.
#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "implicit_ader.hpp"

namespace experiment {

struct Advection : std::array<double, 1> {
    static constexpr int fieldCount() {
        return 1;
    }

    Advection flux(int) const {
        return *this;
    }

    friend Advection solveRiemannProblem(Advection const& left, Advection const&, int) {
        return left;
    }
};

// u_t + u_x = -chi*u^2, z = chi*dt. Restrict the experiment to positive smooth data.
template <int N>
struct QuadraticLoss {
    double z;

    struct History {
        std::array<double, N - 1> old{}, forcing{};
    };

    double forward(History& h, int k, double u, double transport) const {
        h.old[k] = u;
        double square = 0;
        for (int j = 0; j <= k; ++j) {
            square += h.old[j] * h.old[k - j];
            h.forcing[j] += implicit_ader::shiftFactor(k, j) * transport;
        }
        return -z * square;
    }

    double solve(double rhs, History const& h) const {
        // Start from the positive backward Euler root. Differentiate the
        // endpoint recurrence w.r.t. its unknown v[0] for Newton's method.
        double y = 2 * rhs / (1 + std::sqrt(1 + 4 * z * rhs));
        for (int iteration = 0; iteration < 16; ++iteration) {
            std::array<double, N> v, dv;
            v[0] = y;
            dv[0] = 1;
            double residual = y - rhs, derivative = 1;
            for (int j = 0; j < N; ++j) {
                double square = 0, tangent = 0;
                for (int i = 0; i <= j; ++i) {
                    square += v[i] * v[j - i];
                    tangent += 2 * v[i] * dv[j - i];
                }
                residual += z * square / (j + 1);
                derivative += z * tangent / (j + 1);
                if (j + 1 < N) {
                    v[j + 1] = (z * square - h.forcing[j]) / (j + 1);
                    dv[j + 1] = z * tangent / (j + 1);
                }
            }
            if (std::abs(residual) <= 8 * std::numeric_limits<double>::epsilon() * std::abs(rhs) &&
                y > 0) {
                return y;
            }
            y -= residual / derivative;
        }
        throw std::runtime_error("Quadratic endpoint solve failed");
    }
};

}    // namespace experiment
