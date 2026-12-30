#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <experimental/simd>
#include <stdexcept>
#include <valarray>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "euler_moments.hpp"
#include "hydro_problems.hpp"
#include "simd.hpp"

namespace {

// Integrate independently of the correction. In total-degree storage the first
// D slopes run from the last coordinate to the first, and <xi P1(xi)> = 1/3.
template <int D>
struct Integrals {
    std::array<double, D + 2> total{};
    std::array<double, D> first{};
    std::array<double, D * (D - 1) / 2> angular{};

    void add(auto const &u, amr::Region<D> const &box, double h) {
        double const volume = D == 2 ? h * h : h * h * h;
        forEach(box, [&](auto const &x) {
            auto const i = box.flatten(x);
            auto const moment = [&](int d, int field) {
                return volume * h * ((x[d] + .5) * u[field][0][i] + u[field][D - d][i] / 6);
            };
            for (int f = 0; f < D + 2; ++f) {
                total[f] += volume * u[f][0][i];
            }
            int k = 0;
            for (int d = 0; d < D; ++d) {
                first[d] += moment(d, D);
                for (int e = d + 1; e < D; ++e) {
                    angular[k++] += moment(d, e) - moment(e, d);
                }
            }
        });
    }

    void check(Integrals const &after, double drift = 0) const {
        for (int f = 0; f < D + 2; ++f) {
            EXPECT_NEAR(after.total[f], total[f], 1.e-12) << "field " << f;
        }
        for (int d = 0; d < D; ++d) {
            EXPECT_NEAR(after.first[d] - first[d], drift * total[d], 1.e-12) << "axis " << d;
        }
        for (std::size_t k = 0; k < angular.size(); ++k) {
            EXPECT_NEAR(after.angular[k], angular[k], 1.e-12) << "pair " << k;
        }
    }
};

template <typename Mesh>
auto integrate(Mesh const &mesh) {
    Integrals<Mesh::dimensions> result;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        result.add(mesh.state(p), box, 1. / (mesh.baseWidth() << level));
    }
    return result;
}

// This packet touches the x=1/2 mortar. The surrounding gas is at rest and
// remains uniform at the periodic seams for the duration of the short step.
constexpr double kStep = 2.e-4;
template <bool varying>
auto packet(std::array<double, 2> const &x) {
    double const a = 32 * x[0] - 15, b = 32 * x[1] - 17;
    if (std::abs(a) > 1 || std::abs(b) > 1) {
        return problems::hydroState(1, 0, 0, 1);
    }
    // Unsupported quadratics trigger the hierarchical limiter's slope sweep.
    double const change = varying ? .1 * a - .05 * b + .07 * (3 * (a * a + b * b) - 2) : 0;
    return problems::hydroState(1.25 + change, .25, .125, 1);
}

template <typename Method, bool patchFlux>
void checkUniform() {
    HyperSubgrid<double, 2, 16, 3, Method, EulerStateHLLC, Degree::total, void,
        TransverseShocks<2>, PeriodicDomain, patchFlux> grid;
    auto const measure = [&] {
        Integrals<2> result;
        result.add(grid.state(), amr::Region<2>(16), 1. / 16);
        return result;
    };

    grid.initialize(packet<true>);
    auto const before = measure();
    grid.template applyLimiter<false>();
    auto const raw = measure();
    EXPECT_GT(std::abs(raw.first[0] - before.first[0]), 1.e-7);
    EXPECT_GT(std::abs(raw.first[1] - before.first[1]), 1.e-7);
    EXPECT_GT(std::abs(raw.angular[0] - before.angular[0]), 1.e-7);
    grid.initialize(packet<true>);
    grid.applyLimiter();
    before.check(measure());

    grid.initialize(packet<false>);
    grid.applyLimiter();
    auto const start = measure();
    ASSERT_EQ(grid.advanceHydro(0, kStep), kStep);
    start.check(measure(), kStep);

    // With nonzero y velocity a planar contact exports x momentum
    // through the y seam. Holding box angular momentum fixed is wrong.
    grid.initialize([](auto const &x) {
        double const rho = x[0] >= .375 && x[0] < .625 ? 1.5 : 1.;
        return problems::hydroState(rho, .5, .25, 1.);
    });
    grid.applyLimiter();
    auto const slab = measure();
    ASSERT_EQ(grid.advanceHydro(0, kStep), kStep);
    auto const shifted = measure();
    double const displacement = .5 * kStep * (slab.total[2] - 1.);
    EXPECT_NEAR(shifted.first[0] - slab.first[0], displacement, 1.e-12);
    EXPECT_NEAR(shifted.first[1], slab.first[1], 1.e-12);
    EXPECT_NEAR(shifted.angular[0] - slab.angular[0], .25 * displacement, 1.e-12);
}

TEST(EulerMoments, ReductionsFollowCellOrderAcrossPackWidths) {
    using Table = DgModeTable<double, 2, 2, Degree::total>;
    using Repair = euler::Moments<double, 2, Table>;
    // The first 24 cells reproduce the first density-slope discrepancy in
    // r=2 Sod. The remainder gives different scalar tails at widths 4 and 8.
    std::array<double, 29> loss;
    loss.fill(-0x1.306a313b7c11ap-15);
    for (std::size_t i = 24; i < loss.size(); ++i)
        loss[i] *= 1. - (i - 23) * .25;

    auto const reduce = [&]<int width>() {
        Repair result;
        std::array<std::array<std::valarray<double>, 1>, 2> scratch;
        for (auto &slot : scratch)
            slot[0].resize(loss.size());
        auto const visit = [&]<typename V>(std::size_t i) {
            V const x = cell_simd::load<V>(loss.data() + i);
            result.accumulateLoss([&](int f, int m) { return (f == 2 ? m * .5 : f + 2.) * x; });
            EulerStateHLLC<V, 2> mean(V(0.));
            mean[0] = x;
            mean[1] = -x;
            mean.setDensity(1. + x);
            mean.setEnergy(1.5 - x);
            result.capacity(scratch, i, mean, V(.75), V(1.), .1);
        };
        std::size_t i = 0;
        if constexpr (width > 1) {
            for (; i + width <= loss.size(); i += width)
                visit.template operator()<std::experimental::fixed_size_simd<double, width>>(i);
        }
        for (; i < loss.size(); ++i)
            visit.template operator()<double>(i);
        return result.sums;
    };
    auto const scalar = reduce.template operator()<1>();
    auto const check = [&](auto const &sums) {
        for (std::size_t i = 0; i < sums.size(); ++i)
            EXPECT_EQ(std::bit_cast<std::uint64_t>(sums[i]),
                std::bit_cast<std::uint64_t>(scalar[i])) << "moment " << i;
    };
    check(reduce.template operator()<2>());
    check(reduce.template operator()<4>());
    check(reduce.template operator()<8>());
}

TEST(EulerMoments, ProjectionPreservesKineticAndSpinModesAcrossDensityUnits) {
    using Table = DgModeTable<double, 2, 2, Degree::total>;
    using Repair = euler::Moments<double, 2, Table>;
    for (double s : {0x1p-600, 1., 0x1p600}) {
        std::array<std::array<std::valarray<double>, 3>, 4> fields;
        for (auto &field : fields)
            for (auto &mode : field)
                mode.resize(1);
        std::array<std::array<std::valarray<double>, 1>, 2> scratch;
        for (auto &slot : scratch)
            slot[0].resize(1);
        EulerStateHLLC<double, 2> mean(0.);
        fields[0][0][0] = mean[0] = .5 * s;
        fields[2][0][0] = mean[2] = s;
        fields[3][0][0] = mean[3] = s;
        Repair m;
        m.capacity(scratch, 0, mean, .75 * s, .75 * s, .1);
        m.sums[0] = s / 8;
        m.sums[2] = s / 8;
        Repair::Projection a;
        ASSERT_TRUE(m.project(a));
        a.apply<double>(fields, scratch, 0);
        int const x = Table::pairs[0][0].high, y = Table::pairs[1][0].high;
        EXPECT_DOUBLE_EQ(fields[2][x][0] / s, 1. / 8);
        EXPECT_DOUBLE_EQ(fields[3][x][0] / s, 1. / 64);
        EXPECT_DOUBLE_EQ(fields[1][x][0] / s, 1. / 16);
        EXPECT_DOUBLE_EQ(fields[0][y][0] / s, -1. / 16);
    }
    Repair m;
    m.sums[2] = m.sums.back() = 0x1p-1030;
    m.sums[Repair::count] = m.sums[Repair::all] = 1.;
    Repair::Projection a;
    ASSERT_TRUE(m.project(a));
    EXPECT_EQ(a.coefficient[2], .5);
}

TEST(EulerMoments, UniformLimitingAndTransport) {
    char name[] = "euler_moments";
    char mask[] = "--hpx:use-process-mask";
    char *argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto const run = [](int, char **) {
        checkUniform<Rk3Stage3<double>, false>();
        checkUniform<Rk3Stage3<double>, true>();
        checkUniform<Ader, true>();
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

template <typename Mesh>
void checkMixedFaces() {
    using amr::TimeStepping;
    for (auto stepping : {TimeStepping::synchronized, TimeStepping::subcycle}) {
        SCOPED_TRACE(stepping == TimeStepping::subcycle ? "subcycled" : "synchronized");
        Mesh mesh(16, 1);
        mesh.reset({{0, {{0, 0}, {8, 16}}}, {1, {{16, 0}, {32, 32}}}});
        mesh.initialize(packet<false>);
        auto const start = integrate(mesh);
        ASSERT_EQ(mesh.advance(0, kStep, stepping), kStep);
        EXPECT_EQ(mesh.lastFineSteps(), stepping == TimeStepping::subcycle ? 2 : 1);
        start.check(integrate(mesh), kStep);
        EXPECT_GT(mesh.state(1).getDensity()[0].max(), 1.00001);

        // Uniform flow has nonzero momentum but the seam flux cancels all drift.
        mesh.initialize([](auto const &) { return problems::hydroState(1.5, .5, -.25, 1); });
        auto const moving = integrate(mesh);
        ASSERT_EQ(mesh.advance(0, kStep, stepping), kStep);
        moving.check(integrate(mesh));
    }
}

TEST(EulerMoments, MixedFacesRungeKutta) {
    checkMixedFaces<amr::Hydro>();
}

TEST(EulerMoments, MixedFacesAder) {
    checkMixedFaces<amr::AderHydro>();
}

template <typename Mesh>
void checkKickedPacket() {
    // A split gravity kick can change both P and L. The subsequent drift
    // uses the kicked momentum, including when fine RK states are swapped.
    Mesh mesh(12, 1);
    using Box = amr::Region<3>;
    Box const middle({6, 5, 5}, {8, 7, 7});
    typename Mesh::Layout layout{{1, amr::refine(middle)}};
    for (auto const &box : amr::subtract(Box(12), middle)) {
        layout.push_back({0, box});
    }
    mesh.reset(layout);
    auto const initial = [](auto const &) {
        typename Mesh::State gas(0.);
        gas.setDensity(1.);
        gas.setEnergy(1.5);
        gas.setTau(gas.entropyTracer(1.5));
        return gas;
    };
    mesh.initialize(initial);
    auto const kick = [&](size_t p, auto &fields, double dt) {
        auto const &[level, box] = mesh.region(p);
        forEach(box, [&](auto const &x) {
            if ((x[0] >> level) != 5 + level || (x[1] >> level) != 5 ||
                (x[2] >> level) != 6) {
                return;
            }
            auto const i = box.flatten(x);
            for (int d = 0; d < 3; ++d) {
                double const dv = dt * (d == 1 ? -2. : d + 1.);
                fields[4][0][i] += dv * (fields[d][0][i] + .5 * dv);
                fields[d][0][i] += dv;
            }
        });
    };
    // Reference the exact state just after the kick, then redo it via advance.
    for (size_t p = 0; p < mesh.size(); ++p) {
        kick(p, mesh.state(p), .5 * kStep);
    }
    auto const before = integrate(mesh);
    mesh.initialize(initial);
    ASSERT_EQ(mesh.advance(0., kStep, amr::TimeStepping::subcycle, {kick, 6.}), kStep);
    before.check(integrate(mesh), kStep);
}

TEST(EulerMoments, SubcycledDriftStartsAfterExternalKick) {
    checkKickedPacket<amr::Hydro3D>();
    checkKickedPacket<amr::AderHydro3D>();
}

TEST(EulerMoments, TransverseShearWithUniformDensity) {
    amr::Hydro mesh(8, 0);
    // A repeated transverse slope has no minmod support. A single small
    // energy gradient must not attract the whole angular correction.
    mesh.initialize([](auto const &) { return problems::hydroState(1., 0., 0., 1.); });
    auto &u = mesh.state(0);
    u[1][2] = .1;
    u[1][5] = .01;
    u[3][2][0] = .002;
    auto const before = integrate(mesh);
    double const dt = mesh.advance(0, 1.e-10);
    ASSERT_EQ(dt, 1.e-10);
    auto const after = integrate(mesh);
    // The periodic x seam can carry shear stress over this short step.
    EXPECT_NEAR(after.angular[0], before.angular[0], 2.e-10);
    for (double slope : u[1][2]) {
        EXPECT_LT(std::abs(slope), .2);
    }
}

TEST(EulerMoments, CoarseningWithDensitySafeguard) {
    amr::Hydro3D mesh(4, 1);
    mesh.reset({{1, amr::Region<3>(8)}});
    mesh.initialize([](auto const &x) {
        amr::Hydro3D::State state(0.);
        state.setDensity(1.);
        // Three distinct parents, each with a density jump and transverse shear.
        // Their unrestricted projections reach rho=1e-6 at a face.
        int const d = int(4 * x[0]);
        if (d < 3 && int(4 * x[1]) == d && int(4 * x[2]) == d) {
            double const sign = int(8 * x[d]) % 2 ? 1. : -1.;
            state.setDensity(1 + sign * (1. - 1.e-6) * 2 / 3);
            state[(d + 1) % 3] = .05 * sign;
        }
        state.setEnergy(1.5);
        state.setTau(state.entropyTracer(state.energyResidual(1. / state.getDensity())));
        return state;
    });
    auto const before = integrate(mesh);
    mesh.regrid({{0, amr::Region<3>(4)}});
    before.check(integrate(mesh));
    auto const &rho = mesh.state(0).getDensity();
    for (std::size_t i = 0; i < rho[0].size(); ++i) {
        auto const modes = cell_simd::load<double>(rho, i);
        for (double value : dgLegendre2Bernstein<double, 3, 3>(modes)) {
            EXPECT_GE(value, .1 * rho[0][i] - 1.e-13);
        }
    }
}

TEST(EulerMoments, InfeasibleCoarseningKeepsChildren) {
    amr::Hydro3D mesh(4, 1);
    mesh.reset({{1, amr::Region<3>(8)}});
    mesh.initialize([](auto const &x) {
        amr::Hydro3D::State state(0.);
        // Every prospective parent needs the same nearly unit slope.
        state.setDensity(1 + (int(8 * x[0]) % 2 ? 1. : -1.) * (1. - 1.e-6) * 2 / 3);
        state.setEnergy(1.5);
        state.setTau(state.entropyTracer(1.5));
        return state;
    });
    auto const before = integrate(mesh);
    EXPECT_FALSE(mesh.adapt(10.));
    EXPECT_THROW(mesh.regrid({{0, amr::Region<3>(4)}}), std::domain_error);
    EXPECT_EQ(mesh.cells(), 512u);
    before.check(integrate(mesh));
}

}    // namespace
