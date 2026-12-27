// Two angular moments per lab-frame Lorentz-factor shell. Both charges
// share one distribution. Material conserved variables include both.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "compton_gas.hpp"
#include "multigroup.hpp"

namespace radiation::leptons {

using State = std::array<double, 4>;    // Number N and dipole H = integral n f dOmega.
using Vector = std::array<double, 3>;

inline double momentum(double g) {
    return std::sqrt((g - 1) * (g + 1));
}

inline double norm(std::span<double const> h) {
    return std::hypot(h[0], h[1], h[2]);
}

inline bool admissible(std::span<double const> bins, PairModel const& model) {
    if (bins.size() != model.bins()) {
        return false;
    }
    for (double z : bins.first(model.counts())) {
        if (!(z >= 0 && std::isfinite(z))) {
            return false;
        }
    }
    if (model.leptonTransport) {
        auto const h = bins.subspan(model.counts());
        for (std::size_t k = 0; k < model.freeBins(); ++k) {
            double const limit = k == 0 ? 0. : (1 + 1.e-12) * bins[k];
            if (!(norm(h.subspan(3 * k, 3)) <= limit)) {
                return false;
            }
        }
    }
    return true;
}

// Lab kinetic shells carry their own stress. Only cold atoms contribute
// to the background mass used for the SRHD pressure inversion.
inline PairMaterial mixture(std::span<double const> z, PairModel const& model, double b, double gamma) {
    if (!model.leptonTransport) {
        return pairMaterial(z, model.gammas, b, gamma);
    }
    return {b * boundMass(z.subspan(model.freeBins(), model.boundBins())), 0., 0.};
}

// Dimensionless kinetic four-momentum per lab background rest mass,
// in material order (Sx,Sy,Sz,E). A rest bin has no dipole.
inline State stress(std::span<double const> z, std::span<double const> h,
    PairModel const& model, double b) {
    State result{};
    for (std::size_t k = 0; k < model.gammas.size(); ++k) {
        double const g = model.gammas[k], p = momentum(g);
        result[3] += g * z[k];
        for (int d = 0; d < 3; ++d) {
            result[d] += p * h[3 * k + d];
        }
    }
    for (double& v : result) {
        v *= 2 * b;
    }
    return result;
}

inline void subtract(auto& material, State const& u) {
    for (int d = 0; d < 3; ++d) {
        material[d] -= u[d];
    }
    material[4] -= u[3];
}

inline auto background(State const& gas, double rho, double c, PairMaterial mix,
    PairModel const& model, std::span<double const> z, double b) {
    auto fluid = comptonGas(gas, rho, c, mix.mass);
    if (model.leptonTransport) {
        subtract(fluid, stress(z, z.subspan(model.counts()), model, b));
    }
    return fluid;
}

// Levermore M1 pressure applied to the direction on a fixed speed sphere.
// Return U + sign * F_d / speed. Evaluate (3 chi - 1)/(2 f²) without
// subtracting nearly equal numbers at small flux.
inline State upwind(State const& u, int d, double sign) {
    if (u[0] == 0) {
        return {};
    }
    double const x = u[1] / u[0], y = u[2] / u[0], z = u[3] / u[0];
    double const root = std::sqrt(std::max(1., 4 - 3 * (x * x + y * y + z * z)));
    double const longitudinal = sign * (3 / (2 + root)) * (u[1 + d] / u[0]);
    State result = u;
    result[0] += sign * u[1 + d];
    for (int j = 1; j < 4; ++j) {
        result[j] += longitudinal * u[j];
    }
    result[d + 1] += sign * u[0] * ((root - 1) / 3);
    return result;
}

// One conservative periodic finite-volume sweep. Use the same positive
// split states for both faces. Each shell streams at c p/gamma, even
// when a reduced light speed is used for the radiation.
template <int dimensions>
inline void stream(std::span<State const> initial, std::span<State> next, std::size_t width,
    double courant) {
    if (initial.size() != next.size() || width == 0 ||
        !(courant >= 0 && dimensions * courant <= 1 + 1e-13)) {
        throw std::invalid_argument("Invalid lepton transport grid or time step");
    }
    std::size_t count = 1;
    for (int d = 0; d < dimensions; ++d) {
        count *= width;
    }
    if (count != initial.size()) {
        throw std::invalid_argument("Expected a Cartesian lepton grid");
    }
    double const center = std::max(0., 1 - dimensions * courant);
    for (std::size_t i = 0; i < count; ++i) {
        State u = initial[i];
        for (double& v : u) {
            v *= center;
        }
        // Box::flatten is row-major. The last dimension varies fastest.
        std::size_t stride = 1;
        for (int d = dimensions - 1; d >= 0; --d) {
            auto const x = i / stride % width;
            auto const lo = x ? i - stride : i + (width - 1) * stride;
            auto const hi = x + 1 < width ? i + stride : i - (width - 1) * stride;
            auto const left = upwind(initial[lo], d, 1.);
            auto const right = upwind(initial[hi], d, -1.);
            for (int j = 0; j < 4; ++j) {
                u[j] += .5 * courant * (left[j] + right[j]);
            }
            stride *= width;
        }
        next[i] = u;
    }
}

}    // namespace radiation::leptons
