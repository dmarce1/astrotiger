// Map a continuous star to the existing uniform Valencia GRMHD state.
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

#include "grmhd_coupled.hpp"
#include "rotating_grmhd.hpp"

namespace tov {

// The electrovac E is not an ideal-MHD primitive. Put the exterior at
// Eulerian rest and let the existing floor treatment set its gas energy.
inline grmhd::State magneticState(MagneticSample const &p, valencia::Eos eos,
    valencia::Atmosphere const &floor) {
    auto const &g = p.geometry;
    if (p.rho > floor.cutoff * floor.density) {
        return {g, grmhd::fromPrimitive(g, {p.rho, p.velocity, p.pressure, p.magnetic, 0}, eos)};
    }
    if (!floor.enabled()) {
        throw std::invalid_argument("A surface-crossing magnetic field needs an atmosphere");
    }
    grmhd::Conserved u{};
    double const volume = std::exp(-3 * g[fo_ccz4::logPhi]);
    for (int k = 0; k < 3; ++k) {
        u[grmhd::magnetic + k] = volume * p.magnetic[k];
    }
    valencia::applyAtmosphere(g, u, eos, floor);
    return {g, u};
}

// Initialize a matching uniform, nonperiodic box. Interpolate A_i on
// Lobatto nodes, then use the same commuting strong derivatives as Dg.
// Only the current element's primitives and two nonzero A_i are needed.
template <int N, class Star, class System = grmhd::Coupled>
void initializeMagnetic(fo_ccz4::Dg<3, N, System> &grid, Star const &star, int cells,
    double length, grmhd::Parameters const &p) {
    static_assert(N >= 2);
    if (!(cells > 0 && length > 0 && std::isfinite(length) && p.atmosphere.enabled())) {
        throw std::invalid_argument("Expected a finite uniform box and a magnetic atmosphere");
    }
    using Basis = dg_detail::NodalMatrices<N, Quadrature::gaussLobatto>;
    struct Node {
        double rho, pressure;
        grmhd::Vector velocity;
        std::array<double, 2> a;
    };
    constexpr int points = N * N * N;
    std::array<Node, points> nodes;
    double const scale = 2 * cells / length;
    int index = 0;
    grid.initialize([&](grmhd::Vector x) {
        for (double &v : x) {
            v -= .5 * length;
        }
        auto const s = star.sample(x);
        nodes[index++] = {s.rho, s.pressure, s.velocity, {-x[1] * s.potential, x[0] * s.potential}};
        return grmhd::State{s.geometry, {}};
    }, [&](auto &element) {
        index = 0;
        for (int i = 0; i < points; ++i) {
            auto const &q = nodes[i];
            auto derivative = [&](int stride, int component) {
                int const row = (i / stride) % N;
                double value = 0;
                for (int j = 0; j < N; ++j) {
                    if (j != row) {
                        value += double(Basis::strong[row][j]) *
                            (nodes[i + (j - row) * stride].a[component] - q.a[component]);
                    }
                }
                return scale * value;
            };
            grmhd::Vector field{-derivative(1, 1), derivative(1, 0),
                derivative(N * N, 1) - derivative(N, 0)};
            auto &u = element[i];
            if (q.rho > p.atmosphere.cutoff * p.atmosphere.density) {
                double const inv = std::exp(3 * u.geometry[fo_ccz4::logPhi]);
                for (auto &v : field) {
                    v *= inv;
                }
                u.fluid = grmhd::fromPrimitive(u.geometry,
                    {q.rho, q.velocity, q.pressure, field, 0}, p.eos());
            } else {
                // Dg::initialize applies the atmosphere after this callback.
                for (int k = 0; k < 3; ++k) {
                    u.fluid[grmhd::magnetic + k] = field[k];
                }
            }
        }
    });
}

} // namespace tov
