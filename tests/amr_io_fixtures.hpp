#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <valarray>

#include <gtest/gtest.h>

#include "amr_hydro.hpp"
#include "euler_state.hpp"
#include "species.hpp"

namespace {

amr::Hydro3D::Layout split3D() {
    return {{0, {{0, 0, 0}, {6, 8, 8}}}, {1, {{12, 0, 0}, {16, 16, 6}}},
        {1, {{12, 0, 6}, {16, 16, 16}}}};
}

// A smooth density wave with nonzero motion and gradients along every axis.
auto wave3D(std::array<double, 3> const& x) {
    using Gas = EulerStateHLLC<double, 3>;
    double const rho = 1 + 0.08 * std::sin(2 * std::numbers::pi * (x[0] + x[1] + x[2]));
    constexpr std::array velocity{0.15, -0.2, 0.25};
    double energy = 1.5;
    Gas u;
    u.setDensity(rho);
    for (int d = 0; d < 3; ++d) {
        u.setMomentum(d, rho * velocity[d]);
        energy += 0.5 * rho * velocity[d] * velocity[d];
    }
    u.setEnergy(energy);
    u.setTau(Gas::entropyTracer(1.5));
    return u;
}

template <typename Mesh>
void checkFields(Mesh const& mesh, Mesh const& restored) {
    ASSERT_EQ(restored.size(), mesh.size());
    for (size_t p = 0; p < restored.size(); ++p) {
        EXPECT_EQ(restored.region(p).level, mesh.region(p).level);
        EXPECT_EQ(restored.region(p).box, mesh.region(p).box);
        auto const& fields = mesh.state(p);
        for (size_t f = 0; f < fields.size(); ++f) {
            for (size_t m = 0; m < fields[f].size(); ++m) {
                auto const& values = restored.state(p)[f][m];
                ASSERT_EQ(values.size(), fields[f][m].size());
                EXPECT_TRUE((values == fields[f][m]).min());
            }
        }
    }
}

struct StagedGas : amr::Hydro3D {
    using amr::Hydro3D::Hydro3D;
    size_t accepted = 0, discarded = 0;
    size_t size() const { return accepted; }
    void beginGasRead(Layout const &layout, int) { reset(layout); }
    void acceptGas(size_t p, Fields const &fields, species::Block const *) {
        ASSERT_EQ(p, accepted);
        state(p) = fields;
        ++accepted;
    }
    void finishGasRead(bool advancing) { checkOwnedRestart(advancing); }
    void cancelGasRead() noexcept {
        discarded += accepted;
        accepted = 0;
    }
};

}    // namespace
