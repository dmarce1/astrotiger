#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include <gtest/gtest.h>

#include "linear_gr_dg.hpp"
#include "linear_gr_wave.hpp"

namespace linear_gr {
namespace {

    template <int N>
    double waveError(int cells, PlaneWave wave) {
        Dg<1, N> mesh(cells);
        mesh.initialize([&](Position const &x) { return wave.exact(x, 0); });
        double time = 0;
        while (time < 0.375) {
            double const dt = std::min(mesh.stableStep(), 0.375 - time);
            if (wave.sourced) {
                mesh.step(dt, time, wave);
            } else {
                mesh.step(dt, time);
            }
            time += dt;
        }
        double error = 0, norm = 0;
        mesh.forEachNode([&](auto const &x, State const &u, double w) {
            auto const exact = wave.exact(x, time);
            auto compare = [&](Tensor const &a, Tensor const &b) {
                for (int i = 0; i < 10; ++i) {
                    error += w * (a[i] - b[i]) * (a[i] - b[i]);
                    norm += w * b[i] * b[i];
                }
            };
            compare(u.h, exact.h);
            compare(u.pi, exact.pi);
            compare(u.phi[0], exact.phi[0]);
        });
        return std::sqrt(error / norm);
    }

    template <int N>
    void convergence() {
        for (bool sourced : {false, true}) {
            SCOPED_TRACE(::testing::Message() << "order=" << N << " sourced=" << sourced);
            double const a = waveError<N>(16, {sourced});
            double const b = waveError<N>(32, {sourced});
            EXPECT_GT(b, 0);
            EXPECT_LT(b, std::exp2(0.5 - N) * a);
            EXPECT_LT(b, std::pow(0.3, N));
        }
    }

    TEST(LinearGr, PeriodicVacuumAndMovingSourceConverge) {
        convergence<1>();
        convergence<2>();
        convergence<3>();
        convergence<4>();
    }

    TEST(LinearGr, TimeDependentStressAcceleratesMetric) {
        // Uniform spatial stress is conserved for any time dependence. Check the
        // separate integrals contributing to the metric and its time derivative.
        Dg<2, 4> mesh(2, 3);
        mesh.initialize([](auto const &) { return State{}; });
        auto source = [](Position const &, double t) {
            Tensor stress{};
            stress[index(1, 2)] = t * t / coupling;
            return stress;
        };
        double const t = 0.5, dt = 0.03125;
        mesh.step(dt, t, source);
        double integral = 0;
        mesh.forEachNodeWithGradient(
            [&](auto const &, State const &u, double w, Gradient const &du) {
                int const f = index(1, 2);
                EXPECT_NEAR(u.pi[f], dt * (t * t + dt * (t + dt / 3)), 1.e-16);
                EXPECT_NEAR(u.h[f], dt * dt * (t * t / 2 + dt * (t / 3 + dt / 12)), 1.e-17);
                EXPECT_EQ(u.phi, State{}.phi);
                EXPECT_EQ(constraints(u, du).harmonic, Constraints{}.harmonic);
                integral += w;
            });
        EXPECT_NEAR(integral, 9, 1.e-13);
    }

    TEST(LinearGr, ExtremePrescribedSourceMoment) {
        Dg<1, 3> mesh(2);
        mesh.initialize([](auto const &) { return State{}; });
        constexpr double dt = 0x1p-10;
        mesh.step(dt, 0., [](auto const &, double) { return Tensor{0x1p1023}; });
        mesh.forEachNode([](auto const &, State const &u, double) {
            EXPECT_NEAR(u.pi[0] / 0x1p1023, dt * coupling, 1.e-16);
            EXPECT_NEAR(u.h[0] / 0x1p1023, 0.5 * dt * dt * coupling, 1.e-18);
        });
    }

    TEST(LinearGr, ThreeDimensionalFaceOrientationAndPeriodicWrap) {
        // Superpose three distinct, axis-aligned cross polarizations with both
        // directions of propagation on a box of length two.
        auto exact = [](Position const &x, double time) {
            State u;
            for (int d = 0; d < 3; ++d) {
                double const v = d == 1 ? -1 : 1;
                double const phase = std::numbers::pi * (x[d] - v * time);
                int const f = index(1 + (d + 1) % 3, 1 + (d + 2) % 3);
                u.h[f] = (d + 1) * std::sin(phase);
                u.phi[d][f] = (d + 1) * std::numbers::pi * std::cos(phase);
                u.pi[f] = -v * u.phi[d][f];
            }
            return u;
        };
        Dg<3, 3> mesh(6, 2);
        mesh.initialize([&](auto const &x) { return exact(x, 0); });
        double const dt = mesh.stableStep();
        for (int i = 0; i < 9; ++i) {
            mesh.step(dt);
        }
        double maximum = 0, gauge = 0;
        mesh.forEachNodeWithGradient(
            [&](auto const &x, State const &u, double, Gradient const &du) {
                auto const ref = exact(x, 9 * dt);
                for (int f = 0; f < 10; ++f) {
                    maximum = std::max(maximum, std::abs(u.pi[f] - ref.pi[f]));
                }
                auto const c = constraints(u, du);
                for (double v : c.harmonic) {
                    gauge = std::max(gauge, std::abs(v));
                }
            });
        EXPECT_LT(maximum, 0.35);
        EXPECT_LT(gauge, 1.e-12);
    }

    TEST(LinearGr, ObliqueWaveCouplesTangentialNodes) {
        // k = 2 pi (1,-1,1). A pure residual harmonic gauge wave hbar = k k F
        // exercises every component with tangentially varying interface data.
        auto exact = [](Position const &x, double time) {
            double const root = std::sqrt(3.);
            std::array<double, 4> const k{-root, 1, -1, 1};
            double const phase = 2 * std::numbers::pi * (x[0] - x[1] + x[2] - root * time);
            double const g = 2 * std::numbers::pi * std::cos(phase);
            State u;
            for (int i = 0; i < 4; ++i) {
                for (int j = i; j < 4; ++j) {
                    int const f = index(i, j);
                    double const a = k[i] * k[j];
                    u.h[f] = a * std::sin(phase);
                    u.pi[f] = a * k[0] * g;
                    for (int d = 0; d < 3; ++d) {
                        u.phi[d][f] = a * k[d + 1] * g;
                    }
                }
            }
            return u;
        };
        Dg<3, 3> mesh(5);
        mesh.initialize([&](auto const &x) { return exact(x, 0); });
        double const dt = mesh.stableStep();
        for (int step = 0; step < 5; ++step) {
            mesh.step(dt);
        }
        double error = 0, norm = 0;
        mesh.forEachNode([&](Position const &x, State const &u, double w) {
            auto const ref = exact(x, 5 * dt);
            for (int f = 0; f < 10; ++f) {
                double const delta = u.pi[f] - ref.pi[f];
                error += w * delta * delta;
                norm += w * ref.pi[f] * ref.pi[f];
            }
        });
        EXPECT_LT(std::sqrt(error / norm), 0.04);
    }

    TEST(LinearGr, SingleCellAndStepGuards) {
        using Mesh = Dg<1, 1>;
        EXPECT_THROW(Mesh(0), std::invalid_argument);
        EXPECT_THROW(Mesh(1, std::numeric_limits<double>::infinity()), std::invalid_argument);
        Mesh mesh(1);
        EXPECT_THROW(mesh.step(0.1), std::logic_error);
        EXPECT_THROW(mesh.stableStep(0), std::invalid_argument);
        State init;
        init.pi.fill(2);
        mesh.initialize([&](auto const &) { return init; });
        EXPECT_THROW(mesh.step(-1), std::invalid_argument);
        mesh.step(0.125);
        mesh.forEachNodeWithGradient(
            [](auto const &, State const &u, double w, Gradient const &du) {
                EXPECT_EQ(w, 1);
                EXPECT_EQ(u.h[0], 0.25);
                EXPECT_EQ(u.pi[0], 2);
                EXPECT_EQ(du[0].h, Tensor{});
            });
        EXPECT_THROW(
            mesh.step(0.1, 0,
                [](auto const &, double) -> Tensor { throw std::runtime_error("missing stress"); }),
            std::runtime_error);
        EXPECT_THROW(mesh.step(0.1), std::logic_error);
    }

}    // namespace
}    // namespace linear_gr
