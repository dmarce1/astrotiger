// Constant-pressure entropy wave advecting through two periodic refinement cuts.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include "nodal_amr.hpp"

namespace nodal::adaptive::accuracy {

// The fine cells contribute wave speeds but the spacing in the CFL
// condition is that of the coarsest active grid on this hierarchy.
inline double contactStep(Mesh const &mesh, int width, int cycle, bool ader, double remaining,
    double &peakPressureError) {
    std::array<double, 2> speed{};
    for (auto const &cell : mesh.state) {
        for (auto const &u : cell) {
            double const rho = u.getDensity(), pressure = u.getPressure();
            if (!(rho > 0 && std::abs(pressure - 1) < 1.e-10))
                throw std::runtime_error("Lost pressure equilibrium during contact advection");
            peakPressureError = std::max(peakPressureError, std::abs(pressure - 1));
            double const sound = std::sqrt(Gas::kGamma * pressure / rho);
            for (int d = 0; d < 2; ++d)
                speed[d] = std::max(speed[d], sound + std::abs(u[d] / rho));
        }
    }
    double const courant = (ader ? 1. : cycle ? 6. : 3.) / 7;
    return std::min(remaining, courant / (width * (speed[0] + speed[1])));
}

inline double density(double x, double t) {
    return 1 + 0.2 * std::sin(2 * std::numbers::pi * (x - t));
}

inline void visit(Mesh const &mesh, int width, int axis, bool oblique, double phase, auto f) {
    using Lgl = detail::Line<order>;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const &[level, box] = mesh.layout[p];
        int const n = width * amr::refinementPower(level);
        forEach(box, [&](amr::Point x) {
            auto const i = mesh.offset[p] + box.flatten(x);
            bool const edge = x[axis] == box.lowerBound(axis) || x[axis] + 1 == box.upperBound(axis);
            for (int j = 0; j < order * order; ++j) {
                auto const point = [&](int d) {
                    return (x[d] + 0.5 * (1 + Lgl::nodes[d ? j % order : j / order])) / n;
                };
                double const z = phase + point(axis) + (oblique ? point(1 - axis) : 0.);
                double const weight = 0.25 * Lgl::weights[j / order] * Lgl::weights[j % order] / (n * n);
                f(i, j, z, weight, edge, level);
            }
        });
    }
}

inline Mesh contact(int width, int axis, bool oblique, double phase) {
    int const fine = width * amr::refinementRatio();
    amr::Point end{width, width}, begin{};
    end[axis] = width / 2;
    begin[axis] = fine / 2;
    Mesh mesh(width, {{0, amr::Region<2>({0, 0}, end)}, {1, amr::Region<2>(begin, {fine, fine})}});
    std::array<double, 2> velocity{};
    velocity[axis] = oblique ? 0.75 : 1.;
    velocity[1 - axis] = oblique ? 0.25 : 0.;
    visit(mesh, width, axis, oblique, phase, [&](auto i, int j, double z, double, bool, int) {
        auto &u = mesh.state[i][j];
        double const rho = density(z, 0.);
        u.setDensity(rho);
        double energy = Gas::kInverseGammaMinusOne;
        for (int d = 0; d < 2; ++d) {
            u.setMomentum(d, rho * velocity[d]);
            energy += 0.5 * rho * velocity[d] * velocity[d];
        }
        u.setEnergy(energy);
        u.setTau(std::pow(Gas::kInverseGammaMinusOne, 1. / Gas::kGamma));
    });
    return mesh;
}

}    // namespace nodal::adaptive::accuracy
