#include <cmath>
#include <cstddef>

#include <gtest/gtest.h>

#include "nodal_amr_step.hpp"

namespace nodal::adaptive {
namespace {

using Box2 = amr::Region<2>;
using Lgl = nodal::detail::Line<order>;

Gas profile(double x, double y) {
    Gas u;
    u.setDensity(1 + x * x * x * (0.4 + y * y * y));
    u.setMomentum(0, 0.25 + x * x * y * y * y);
    u.setMomentum(1, 0.1 * x - y * y);
    u.setEnergy(4 + x * x * x * y);
    u.setTau(2 - x * y);
    return u;
}

void compare(Gas const &actual, Gas const &expected) {
    for (int f = 0; f < Gas::kFields; ++f)
        EXPECT_NEAR(actual[f], expected[f], 2.e-13 * (1 + std::abs(expected[f]))) << f;
}

TEST(NodalAmrTransfer, MortarCubicIntegralAndReconstruction) {
    Transfer const transfer;
    Face parent, back{};
    for (int i = 0; i < order; ++i)
        parent[i] = profile(0.75, 0.5 * (1 + Lgl::nodes[i]));
    int const r = amr::refinementRatio();
    for (int child = 0; child < r; ++child) {
        auto const fine = transfer.prolong(parent, child);
        auto const contribution = transfer.restrictChild(fine, child);
        Gas integral, projected;
        for (int i = 0; i < order; ++i) {
            compare(fine[i], profile(0.75, (child + 0.5 * (1 + Lgl::nodes[i])) / r));
            integral += (0.5 * Lgl::weights[i] / r) * fine[i];
            projected += (0.5 * Lgl::weights[i]) * contribution[i];
        }
        compare(projected, integral);
        back += contribution;
    }
    for (int i = 0; i < order; ++i)
        compare(back[i], parent[i]);
}

constexpr int width = 4;

void polynomial(Mesh &mesh, bool initialize) {
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const &[level, box] = mesh.layout[p];
        double const h = 1. / (width * amr::refinementPower(level));
        forEach(box, [&](amr::Point x) {
            auto &cell = mesh.state[mesh.offset[p] + box.flatten(x)];
            for (int i = 0; i < order; ++i) {
                for (int j = 0; j < order; ++j) {
                    Gas const expected = profile(h * (x[0] + 0.5 * (1 + Lgl::nodes[i])),
                        h * (x[1] + 0.5 * (1 + Lgl::nodes[j])));
                    if (initialize)
                        cell[i * order + j] = expected;
                    else
                        compare(cell[i * order + j], expected);
                }
            }
        });
    }
}

TEST(NodalAmrTransfer, TensorCubicMixedLevelsAndReorderedPatches) {
    Transfer const transfer;
    int const r = amr::refinementRatio();
    int const n = width * r;
    // Split the children of the first coarse row across levels and patches.
    Mesh coarse(width, {{0, Box2(width)}});
    Mesh fine(width, {{2, Box2({r, 0}, {n * r, n * r})}, {1, Box2({0, 0}, {1, n})}});
    Mesh back(width, {{0, Box2({2, 0}, {width, width})}, {0, Box2({0, 0}, {2, width})}});
    polynomial(coarse, true);
    transfer.remap(coarse, fine);
    polynomial(fine, false);
    transfer.remap(fine, back);
    polynomial(back, false);
    transfer.remap(back, coarse);
    polynomial(coarse, false);
}

Gas gas(double rho) {
    Gas u;
    u.setDensity(rho);
    u.setEnergy(1.5);
    u.setTau(Gas::entropyTracer(1.5));
    return u;
}

TEST(NodalAmrTransfer, InvalidChildMeanUsesOneConservativeSiblingRepair) {
    Transfer const transfer;
    // The right endpoint basis integrates to -1/96 on the left half.
    // These positive parent nodes would give mean density -1 there.
    Mesh coarse(width, {{0, Box2(width)}});
    int const n = width * 2;
    Mesh fine(width, {{1, Box2({1, 0}, {n, n})}, {1, Box2({0, 0}, {1, n})}});
    for (auto &cell : coarse.state)
        for (int i = 0; i < order * order; ++i)
            cell[i] = gas(i / order == order - 1 ? 193. : 1.);
    transfer.remap(coarse, fine);
    forEach(Box2(width), [&](amr::Point x) {
        Gas average;
        for (int c = 0; c < 4; ++c) {
            auto const dst = fine.plan.locate(fine.layout, 1, amr::childPoint(x, c));
            auto const &cell = fine.state[fine.index(dst)];
            for (auto const &u : cell)
                ASSERT_TRUE(admissible(u));
            average += 0.25 * mean(cell);
        }
        compare(average, gas(17.));
    });
}

TEST(NodalAmrTransfer, RestrictionLimitsOvershootWithoutChangingTheMean) {
    Transfer const transfer;
    Mesh fine(width, {{1, Box2(2 * width)}});
    Mesh coarse(width, {{0, Box2(width)}});
    forEach(fine.layout.front().box, [&](amr::Point x) {
        auto const i = fine.layout.front().box.flatten(x);
        fine.state[i].fill(gas(x[1] % 2 ? 1. : 0.001));
    });
    transfer.remap(fine, coarse);
    for (auto const &cell : coarse.state) {
        for (auto const &u : cell)
            ASSERT_TRUE(admissible(u));
        compare(mean(cell), gas(0.5005));
    }
}

// Both orientations and the periodic seam cross refinement boundaries.
Mesh split(int axis) {
    return axis == 0 ?
        Mesh(width, {{0, Box2({0, 0}, {2, 4})}, {1, Box2({4, 0}, {8, 8})}}) :
        Mesh(width, {{0, Box2({0, 0}, {4, 2})}, {1, Box2({0, 4}, {8, 8})}});
}

Gas integral(Mesh const &mesh) {
    Gas sum;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        double const h = 1. / (width * amr::refinementPower(mesh.layout[p].level));
        for (auto i = mesh.offset[p]; i < mesh.offset[p + 1]; ++i)
            sum += (h * h) * mean(mesh.state[i]);
    }
    return sum;
}

TEST(NodalAmrTransfer, CommonFluxPreservesConstantsAndConservesBothDirections) {
    Transfer const transfer;
    for (int axis : {0, 1}) {
        for (bool ader : {false, true}) {
            auto mesh = split(axis);
            Stepper stepper;
            Gas const constant = profile(.2, .3);
            for (auto &cell : mesh.state)
                cell.fill(constant);
            stepper.step(mesh, transfer, width, ader, .01, 1. / 7);
            for (auto const &cell : mesh.state)
                for (auto const &u : cell)
                    compare(u, constant);
            polynomial(mesh, true);
            auto const initial = integral(mesh);
            for (int i = 0; i < 3; ++i)
                stepper.step(mesh, transfer, width, ader, .002, 1. / 7);
            compare(integral(mesh), initial);
        }
    }
}

TEST(NodalAmrTransfer, FailedPredictorDoesNotCommitOrCount) {
    Transfer const transfer;
    auto mesh = split(0);
    for (std::size_t i = 0; i < mesh.state.size(); ++i)
        mesh.state[i].fill(gas(i < mesh.offset[1] ? 1. : .125));
    for (auto &u : mesh.state.front())
        u.setEnergy(15.);
    Stepper stepper;
    auto const original = mesh.state;
    auto const initial = integral(mesh);
    EXPECT_THROW(stepper.step(mesh, transfer, width, false, 1., 100.), std::domain_error);
    EXPECT_EQ(stepper.statistics().interfaces, 0u);
    EXPECT_EQ(mesh.state, original);
    stepper.step(mesh, transfer, width, false, .0001, 1. / 7);
    compare(integral(mesh), initial);
}

}    // namespace
}    // namespace nodal::adaptive
