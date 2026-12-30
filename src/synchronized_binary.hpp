// Corotating n=3/2 binary, a Cartesian version of Marcello et al. (2021), §4.1.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "gravity.hpp"
#include "literature_gravity.hpp"

namespace problems::self_gravity {

struct Binary {
    double axis = 0, omega = 0, l1 = 0, entropy = 0;
    double period() const {
        return omega ? 2 * pi / omega : 1;
    }
    double centrifugal(Vec const& x) const {
        return -0.5 * omega * omega * ((x[0] - axis) * (x[0] - axis) + x[1] * x[1]);
    }
};

// Set the enthalpy constant of the donor at L1. The same K must support
// the prescribed mass of the other star. Solve for its constant by bisection.
// G=M=a_initial=1. The orbital angular momentum per reduced mass stays 1.
inline Binary equilibrium(Mesh3 const& mesh, gravity::Solver& solver, std::vector<double>& rho) {
    Binary frame;
    double const h = mesh.h, dv = h * h * h;
    int const n = mesh.n;
    std::array<double, 2> const mass{2. / 3, 1. / 3};
    std::array<double, 2> center{-1. / 3, 2. / 3};
    std::array<double, 2> normal{};
    frame.l1 = 0.25;
    // Compact starter profiles, discarded by the field iteration.
    mesh.each([&](std::size_t p, int i, int j, int k) {
        Vec x = mesh.point(i, j, k);
        int const s = x[0] > frame.l1;
        x[0] -= center[s];
        double const r = s ? 0.285 : 0.225;
        double const z = std::max(0., 1 - norm2(x) / (r * r));
        rho[p] = z * z * z;
        normal[s] += dv * rho[p];
    });
    mesh.each([&](std::size_t p, int i, int j, int k) {
        int const s = mesh.point(i, j, k)[0] > frame.l1;
        rho[p] *= mass[s] / normal[s];
    });

    std::vector<double> potential(mesh.size());
    auto const power = [](double u) {
        // The density vanishes outside the star. Only take roots of bound enthalpy.
        double const enthalpy = std::max(0., u);
        return enthalpy * std::sqrt(enthalpy);
    };
    std::vector<std::size_t> accretor;
    for (int iter = 1; iter <= 300; ++iter) {
        center = {};
        normal = {};
        mesh.each([&](std::size_t p, int i, int j, int k) {
            double const x = mesh.point(i, j, k)[0];
            int const s = x > frame.l1;
            center[s] += x * rho[p];
            normal[s] += rho[p];
        });
        for (int s = 0; s < 2; ++s)
            center[s] /= normal[s];
        double const separation = center[1] - center[0];
        if (!(separation > 0.65 && separation < 1.3))
            throw std::runtime_error("Binary SCF lost the orbital separation");
        // Recenter the rotating coordinates instead of remapping both
        // stellar profiles through a diffusive cell interpolation.
        frame.axis = mass[0] * center[0] + mass[1] * center[1];
        frame.omega = 1 / (separation * separation);
        solver.solve(rho);
        auto const onAxis = [&](int i) {
            int const j = n / 2;
            // Even extrapolation to y=z=0 from half-integer coordinates.
            double const phi = (10 * solver.potential(i, j, j) - solver.potential(i, j + 1, j) -
                                   solver.potential(i, j, j + 1)) /
                8;
            return phi + frame.centrifugal({mesh.point(i, j, j)[0], 0, 0});
        };
        int peak = n / 2;
        double b = onAxis(peak);
        for (int i = 1; i < n - 1; ++i) {
            double const x = mesh.point(i, 0, 0)[0];
            if (x > center[0] && x < center[1] && i != peak) {
                double const value = onAxis(i);
                if (value > b) {
                    peak = i;
                    b = value;
                }
            }
        }
        double const a = onAxis(peak - 1), c = onAxis(peak + 1);
        if (!(b >= a && b >= c && 2 * b > a + c))
            throw std::runtime_error("Binary SCF could not bracket L1");
        double const delta = (c - a) / (2 * (2 * b - a - c));
        frame.l1 = mesh.point(peak, 0, 0)[0] + delta * h;
        double const c2 = b + 0.25 * (c - a) * delta;
        double donor = 0, minimum = c2;
        accretor.clear();
        double const r1 = .61 * separation, r2 = .49 * separation;
        std::array<double, 2> const limit2{r1 * r1, r2 * r2};
        mesh.each([&](std::size_t p, int i, int j, int k) {
            Vec const x = mesh.point(i, j, k);
            int const s = x[0] > frame.l1;
            // Exclude disconnected external lobes past L2 and L3.
            if (norm2({x[0] - center[s], x[1], x[2]}) > limit2[s]) {
                potential[p] = 0;
                return;
            }
            double const phi = solver.potential(i, j, k) + frame.centrifugal(x);
            potential[p] = phi;
            if (s) {
                donor += power(c2 - phi);
            } else {
                accretor.push_back(p);
                minimum = std::min(minimum, phi);
            }
        });
        if (!(donor > 0 && c2 < 0))
            throw std::runtime_error("Binary SCF donor has no bound cells");
        double const scale = mass[1] / (dv * donor);
        frame.entropy = std::pow(scale, -2. / 3) / 2.5;
        double lower = minimum, upper = 0;
        for (int step = 0; step < 44; ++step) {
            double const trial = (lower + upper) / 2;
            double sum = 0;
            for (auto p : accretor)
                sum += power(trial - potential[p]);
            if (sum * scale * dv > mass[0])
                upper = trial;
            else
                lower = trial;
        }
        double const c1 = (lower + upper) / 2;
        double defect = 0;
        mesh.each([&](std::size_t p, int i, int j, int k) {
            double const constant = mesh.point(i, j, k)[0] > frame.l1 ? c2 : c1;
            double const change = scale * power(constant - potential[p]) - rho[p];
            defect += std::abs(change) * dv;
            rho[p] += 0.6 * change;
        });
        if (defect < std::min(3.e-4, 0.05 * h * h) && c1 < c2) {
            std::printf("scf_iterations=%d scf_l1=%.9g separation=%.9g omega=%.9g L1=%.9g "
                        "K=%.9g donor_fill=1\n",
                iter, defect, separation, frame.omega, frame.l1, frame.entropy);
            return frame;
        }
        if (iter == 300)
            std::printf("scf_l1=%.9g separation=%.9g axis=%.9g C1=%.9g C2=%.9g\n", defect,
                separation, frame.axis, c1, c2);
    }
    throw std::runtime_error("Synchronized binary SCF did not converge");
}

}    // namespace problems::self_gravity
