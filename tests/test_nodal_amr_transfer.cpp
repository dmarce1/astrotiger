#include <cmath>
#include <cstddef>
#include <new>
#include <stdexcept>

#include <gtest/gtest.h>

#include "hydro_problems.hpp"
#include "nodal_amr_step.hpp"
#include "nodal_simd.hpp"

namespace nodal::adaptive {
namespace {

using Box2 = amr::Region<2>;
using Lgl = nodal::detail::Line<order>;

TEST(NodalAmrTransfer, SingleLevelGreshoMatchesUniformCubicCorrection) {
    constexpr int n = 16;
    using Grid = SimdHydro<2, order, DensityBounds::cubic>;
    for (bool ader : {false, true}) {
        SCOPED_TRACE(ader);
        Mesh mesh(n, {{0, Box2(n)}});
        auto const at = [&](std::size_t i) -> Gas & {
            auto const x = i / (order * n), y = i % (order * n);
            return mesh.state[x / order * n + y / order][x % order * order + y % order];
        };
        Grid grid(n, RiemannSolver::hllc, ader ? Integrator::ader : Integrator::ssprk104);
        grid.initialize([&](auto const &p, std::size_t i) {
            return at(i) = problems::gresho(p);
        });
        Stepper stepper;
        double const cfl = ader ? 1. / 7 : .5 / 7;
        double const dt = grid.advance(.5, cfl);
        ASSERT_DOUBLE_EQ(stepper.step(mesh, Transfer{}, n, ader, .5, cfl), dt);
        // The two predictors accumulate face contributions in different orders.
        double const tolerance = ader ? 1.e-10 : 1.e-7;
        for (std::size_t i = 0; i < grid.state().size(); ++i) {
            auto const u = grid.state()[i];
            for (int f = 0; f < Gas::kFields; ++f)
                ASSERT_NEAR(u[f], at(i)[f], tolerance) << "node " << i << " field " << f;
        }
    }
}

TEST(NodalAmrTransfer, CubicRetainsShearAtRoundoffButLimitsRealMassTransfers) {
    using Correction = detail::FluxCorrection<2, order, DensityBounds::cubic>;
    auto const state = problems::gresho({.5, .5});
    auto const node = [&](int) -> Gas const & { return state; };
    auto const bounds = [](int, double rho) { return std::pair{rho, rho}; };
    for (double sign : {-1., 1.}) {
        for (bool jump : {false, true}) {
            Cell delta{};
            Statistics trial;
            auto const flux = [&](int edge) {
                Gas f{};
                if (edge == 0) {
                    f.setDensity(sign * (jump ? .125 : 1.e-16));
                    f.setMomentum(0, .25);
                }
                // The other axis can exhaust the same node's density budget.
                if (edge == 12) f.setDensity(sign * .125);
                return f;
            };
            ASSERT_EQ(Correction::apply<true>(node, node, bounds, {1., 1., 1., 1.},
                          delta, trial, 0., flux), 1.);
            EXPECT_EQ(trial.limited, jump ? 2u : 1u);
            EXPECT_EQ(delta[0][0], jump ? 0. : -.25);
            EXPECT_EQ(delta[1][0], -delta[0][0]);
            EXPECT_EQ(delta[4].getDensity(), 0.);
        }
    }
}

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

TEST(NodalAmrTransfer, CoarseStagesPreserveFineMeanAndResidualSlope) {
    // Give the parent a nonlinear history and independent target moments.
    // Integrate its stage fluxes with the actual RK quadrature.
    rk::History history{};
    Face meanFlux, slope;
    for (int k = 0; k < order; ++k) {
        double const x = 0.5 * (1 + Lgl::nodes[k]);
        history[0][k] = profile(x, 0.25);
        history[1][k] = 0.1 * profile(0.7, x);
        history[2][k] = 0.05 * profile(x, 0.4);
        meanFlux[k] = profile(0.1, x).flux(0);
        slope[k] = profile(x, 0.8).flux(1);
    }
    auto average = meanFlux;
    Face sum{}, first{};
    Statistics trial;
    for (int i = 0; i < rk::Method::stageCount(); ++i) {
        auto const flux = rk::parentFlux(history, 0, i + 1, average, slope, trial);
        auto const predicted = rk::evaluate(history, rk::stages[i], trial);
        double const b = rk::Method::b(i);
        for (int k = 0; k < order; ++k) {
            sum[k] += b * flux[k];
            first[k] += (3 * b * (2 * rk::Method::c(i) - 1)) * (flux[k] - predicted[k].flux(0));
        }
    }
    EXPECT_EQ(trial.predictorFallbacks, 0u);
    for (int k = 0; k < order; ++k) {
        compare(sum[k], meanFlux[k]);
        compare(first[k], slope[k]);
    }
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

// Each orientation has eight coarse and 32 fine elements. Count the
// actual limiter applications, independently of the mesh's work estimate.
std::size_t corrections(bool ader, bool subcycle) {
    return 24u * (ader ? 1u : 10u) * (8u + (subcycle ? 2u : 1u) * 32u);
}

TEST(NodalAmrTransfer, CommonFluxPreservesConstantsAndConservesBothDirections) {
    Transfer const transfer;
    for (int axis : {0, 1}) {
        for (bool ader : {false, true}) {
            for (bool subcycle : {false, true}) {
                SCOPED_TRACE(::testing::Message() << "axis=" << axis << " ader=" << ader
                                                  << " subcycle=" << subcycle);
                auto mesh = split(axis);
                EXPECT_EQ(mesh.fineSteps(subcycle), subcycle ? 2u : 1u);
                EXPECT_EQ(mesh.updates(subcycle), subcycle ? 72u : 40u);
                Stepper stepper;
                Gas const constant = profile(.2, .3);
                for (auto &cell : mesh.state)
                    cell.fill(constant);
                double const dt = stepper.step(mesh, transfer, width, ader, .001, 1. / 7, subcycle);
                EXPECT_EQ(dt, .001);
                EXPECT_EQ(stepper.statistics().interfaces, corrections(ader, subcycle));
                for (auto const &cell : mesh.state)
                    for (auto const &u : cell)
                        compare(u, constant);
                polynomial(mesh, true);
                auto const initial = integral(mesh);
                for (int i = 0; i < 3; ++i) {
                    stepper.step(mesh, transfer, width, ader, .002, 1. / 7, subcycle);
                    compare(integral(mesh), initial);
                }
                EXPECT_EQ(stepper.statistics().interfaces, 4 * corrections(ader, subcycle));
                for (auto const &cell : mesh.state)
                    for (auto const &u : cell)
                        ASSERT_TRUE(admissible(u));
            }
        }
    }
}

void transverseContact(int axis, bool mixed, bool subcycle, bool ader, Subcells policy, int source) {
    SCOPED_TRACE(::testing::Message() << "axis=" << axis << " mixed=" << mixed
        << " subcycle=" << subcycle << " ader=" << ader
        << " source=" << source << " policy=" << int(policy));
    amr::Point cut{}, end{width, width};
    cut[axis] = end[axis] = width / 2;
    auto mesh = mixed ? split(axis) :
        Mesh(width, {{0, Box2({0, 0}, end)}, {0, Box2(cut, {width, width})}});
    int const tangent = 1 - axis;
    // Only one side of the density contact sees compression. In the
    // negative control both sides see the pressure rise at constant speed.
    for (int p = 0; p < 2; ++p) {
        auto const &box = mesh.layout[p].box;
        int const n = width * amr::refinementPower(mesh.layout[p].level);
        forEach(box, [&](amr::Point x) {
            double const rho = p + 1.;
            bool const high = x[tangent] >= n / 2 && (p == source || source < 0);
            double const v = high && source >= 0 ? 0. : 1.;
            double const thermal = high ? 6. : 1.5;
            auto u = gas(rho);
            u.setMomentum(tangent, rho * v);
            u.setEnergy(thermal + 0.5 * rho * v * v);
            u.setTau(Gas::entropyTracer(thermal));
            mesh.state[mesh.offset[p] + box.flatten(x)].fill(u);
        });
    }
    auto const initial = integral(mesh);
    Stepper stepper;
    stepper.setSubcells(policy);
    constexpr double dt = 1.e-7;
    ASSERT_EQ(stepper.step(mesh, Transfer{}, width, ader, dt, 1. / 7, subcycle), dt);
    compare(integral(mesh), initial);
    auto const density = [&](int y) {
        amr::Point x{};
        x[axis] = mixed ? 4 : 2;
        x[tangent] = y;
        auto const i = mesh.offset[1] + mesh.layout[1].box.flatten(x);
        return mesh.state[i][endpoint(axis, 0, 1)].getDensity();
    };
    // Sample an interior tangential node to avoid the direct normal
    // Riemann update at the jump. Check the far contact independently.
    double const near = density(mixed ? 3 : 1);
    if (source >= 0) {
        EXPECT_LT(near, 2. - 1.e-7);
    } else {
        EXPECT_NEAR(near, 2., 1.e-8);
    }
    EXPECT_NEAR(density(0), 2., 1.e-8);
}

TEST(NodalAmrTransfer, TransverseContactAtPatchAndMortarFaces) {
    for (int axis : {0, 1})
        for (bool ader : {false, true})
            for (auto policy : {Subcells::llf, Subcells::hllc})
                for (int source : {0, 1, -1}) {
                    transverseContact(axis, false, false, ader, policy, source);
                    transverseContact(axis, true, false, ader, policy, source);
                    transverseContact(axis, true, true, ader, policy, source);
                }
}

TEST(NodalAmrTransfer, FaceErrorsWaitForTheVote) {
    FaceExchange rows;
    rows.resize(1);
    Serial local;
    auto const pack = [](Buffers &out) { out[0].push_back(42.); };
    auto const read = [](FaceExchange &in) { EXPECT_EQ(in.read(0, 1)[0], 42.); };
    // A failed pack cannot skip the exchange or be hidden by its empty reply.
    rows.transfer(local, [](Buffers &) { throw std::bad_alloc(); }, read);
    EXPECT_THROW(rows.check(), std::bad_alloc);
    rows.transfer(local, pack, [](FaceExchange &in) { in.read(0, 2); });
    EXPECT_THROW(rows.check(), std::runtime_error);
    rows.transfer(local, pack, [](FaceExchange &) {});
    EXPECT_THROW(rows.check(), std::runtime_error);
    rows.transfer(local, pack, read);
    EXPECT_NO_THROW(rows.check());
}

TEST(NodalAmrTransfer, PeerVetoAfterFirstChildRollsBackEveryLevel) {
    // Inject the result of a failed global vote without invalidating any
    // local nodes. The first child has already updated the working copy.
    struct Veto : Serial {
        std::size_t size = 2;
        int remaining;
        Vote maximum(Vote local) {
            if (!--remaining) local[3] = 1;
            return local;
        }
    };
    Transfer const transfer;
    for (bool ader : {true, false}) {
        auto mesh = split(0);
        polynomial(mesh, true);
        auto reference = mesh;
        Stepper stepper;
        // CFL vote, then one ADER vote or ten RK votes per completed step.
        // Veto the first stage of the second child, before the parent.
        Veto peer{{}, 2, ader ? 3 : 12};
        EXPECT_THROW(stepper.step(mesh, transfer, width, ader, .001, 1. / 7, true, peer),
            std::domain_error);
        EXPECT_EQ(peer.remaining, 0);
        EXPECT_EQ(mesh.state, reference.state);
        EXPECT_EQ(stepper.statistics().interfaces, 0u);
        stepper.step(mesh, transfer, width, ader, .0005, 0.5 / 7, true);
        Stepper{}.step(reference, transfer, width, ader, .0005, 0.5 / 7, true);
        EXPECT_EQ(mesh.state, reference.state);
        EXPECT_EQ(stepper.statistics().interfaces, corrections(ader, true));
    }
}

TEST(NodalAmrTransfer, FailedPredictorDoesNotCommitOrCount) {
    Transfer const transfer;
    for (int axis : {0, 1}) {
        for (bool ader : {false, true}) {
            for (bool subcycle : {false, true}) {
                SCOPED_TRACE(::testing::Message() << "axis=" << axis << " ader=" << ader
                                                  << " subcycle=" << subcycle);
                auto mesh = split(axis);
                for (std::size_t i = 0; i < mesh.state.size(); ++i)
                    mesh.state[i].fill(gas(i < mesh.offset[1] ? 1. : .125));
                for (auto &u : mesh.state.front())
                    u.setEnergy(15.);
                Stepper stepper;
                auto const original = mesh.state;
                auto const initial = integral(mesh);
                EXPECT_THROW(stepper.step(mesh, transfer, width, ader, 1., 100., subcycle),
                    std::domain_error);
                EXPECT_EQ(stepper.statistics().interfaces, 0u);
                EXPECT_EQ(mesh.state, original);
                stepper.step(mesh, transfer, width, ader, .0001, 1. / 7, subcycle);
                EXPECT_EQ(stepper.statistics().interfaces, corrections(ader, subcycle));
                compare(integral(mesh), initial);
            }
        }
    }
}

}    // namespace
}    // namespace nodal::adaptive
