// Homogeneous control for the GRMHD, M1 and FO-CCZ4 source update.
// There are no spatial derivatives and no stellar boundary in this test.
#pragma once

#include <cmath>
#include <cstddef>
#include <numbers>

#include "grmhd_coupled.hpp"
#include "grrad.hpp"
#include "pulsar_evolution.hpp"

namespace pulsar::v1 {

namespace fo = fo_ccz4;

struct Uniform {
    fo::State g;
    grmhd::Conserved gas;
    grrad::State light;
    double geometricWork{}, absorbed{};

    static constexpr grrad::Opacity material{2., 0.4, 0.1, 5. / 3};

    static Uniform expanding() {
        auto g = fo::minkowski();
        auto const gas = grmhd::fromPrimitive(
            g, {0.001, {}, 0.0001, {0.008, 0.01, 0}, 0}, material.gamma);
        auto const light = grrad::Frame(g).pack(0.0001, {});
        // Initially spatially flat, K_ij = K gamma_ij / 3 and S_i = 0.
        double const e = grmhd::Point(g, gas, material.gamma).energy + light[0];
        g[fo::K] = -std::sqrt(24 * std::numbers::pi * e);
        return {g, gas, light};
    }

    fo::Constraints residual() const {
        grmhd::Point const p(g, gas, material.gamma);
        auto c = grmhd::constraints(g, {}, p);
        c.hamiltonian -= 16 * std::numbers::pi * light[0] / p.volume;
        for (int i = 0; i < 3; ++i) {
            c.momentum[i] -= 8 * std::numbers::pi * light[i + 1] / p.volume;
        }
        return c;
    }

    void advance(double dt) {
        // One common old slice for every explicit source. The implicit
        // exchange operates on the projected new slice exactly once.
        grmhd::Point const p(g, gas, material.gamma);
        grrad::Frame const frame(g);
        auto const m = frame.m1(light);
        auto dg = fo::rhs(g, {});
        grmhd::addMatter(dg, p, {});
        grrad::addMatter(dg, g, frame, m);
        auto const du = grmhd::sources(g, p, 1);
        auto const dr = frame.geometry(m);
        auto update = [dt](auto &u, auto const &rate) {
            for (std::size_t i = 0; i < u.size(); ++i) {
                u[i] += dt * rate[i];
            }
        };
        update(g, dg);
        update(gas, du);
        update(light, dr);
        fo::project(g);
        geometricWork += dt * (du[grmhd::tau] + dr[0]);
        double const before = light[0];
        grrad::exchange(g, light, gas, material, dt);
        absorbed += before - light[0];
    }

    double balance(Uniform const &initial) const {
        return (gas[grmhd::tau] - initial.gas[grmhd::tau]) + (light[0] - initial.light[0]) -
            (geometricWork - initial.geometricWork);
    }
};

}    // namespace pulsar::v1
