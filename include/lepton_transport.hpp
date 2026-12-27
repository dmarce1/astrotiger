// Radiation-order angular moments per lab-frame Lorentz-factor shell. Both charges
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
#include "lepton_faces.hpp"
#include "m4_closure.hpp"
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

// A positive mixture of an x pencil and an isotropic shell. Scattering
// relaxes all raw moments toward the isotropic values, including traces.
inline double initialMoment(int field, double dipole) {
    double const beam = std::abs(dipole), diffuse = 1 - beam;
    switch (field) {
    case 0: return 1.;
    case 1:
    case 9: return dipole;
    case 4: return beam + diffuse / 3;
    case 7: return diffuse / 3;
    case 16: return beam + diffuse / 5;
    case 19: return diffuse / 15;
    case 23: return diffuse / 5;
    default: return 0.;
    }
}

inline bool admissible(std::span<double const> bins, PairModel const& model, bool slab = false) {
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
            if (model.leptonOrder == 1) {
                continue;
            }
            auto const valid = [&](auto u) {
                u[0] = k == 0 ? 0. : bins[k];
                for (std::size_t f = 1; f < u.size(); ++f) {
                    u[f] = bins[model.index(k, f)];
                    if (!(std::abs(u[f]) <= limit)) {
                        return false;
                    }
                }
                if constexpr (u.size() == 25) {
                    return m4Realizable(u, slab);
                } else if constexpr (u.size() == 16) {
                    return m3Realizable(u, slab);
                } else {
                    // The covariance P/N - (H/N)(H/N)^T must be positive
                    // semidefinite. Check its principal minors without an
                    // additional entropy solve on every IMEX predictor.
                    if (u[0] == 0) {
                        return true;
                    }
                    for (int f = 1; f < 9; ++f) {
                        u[f] /= u[0];
                    }
                    double const a = u[4] - u[1] * u[1], b = u[7] - u[2] * u[2];
                    double const c = 1 - u[4] - u[7] - u[3] * u[3];
                    double const d = u[5] - u[1] * u[2], e = u[6] - u[1] * u[3];
                    double const g = u[8] - u[2] * u[3];
                    constexpr double tol = -2.e-13;
                    return a >= tol && b >= tol && c >= tol && a*b - d*d >= tol &&
                        a*c - e*e >= tol && b*c - g*g >= tol &&
                        a*(b*c - g*g) + d*(2*e*g - c*d) - b*e*e >= tol;
                }
            };
            if (!(model.leptonOrder == 2 ? valid(M2{}) :
                    model.leptonOrder == 3 ? valid(M3{}) : valid(M4{}))) {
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
        return pairMaterial(z, model.gammas, b, gamma, model.relativisticPositronium);
    }
    return {b * boundMass(z.subspan(model.freeBins(), model.boundBins()),
        model.relativisticPositronium), 0., 0.};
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
            auto left = initial[lo], right = initial[hi];
            double const leftWeight = prepareFace(left.data(), courant);
            double const rightWeight = prepareFace(right.data(), courant);
            left = upwind(left, d, 1.);
            right = upwind(right, d, -1.);
            for (int j = 0; j < 4; ++j) {
                u[j] += weightedPair(leftWeight, rightWeight, left[j], right[j]);
            }
            stride *= width;
        }
        next[i] = u;
    }
}

}    // namespace radiation::leptons
