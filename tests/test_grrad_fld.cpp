#include <array>
#include <cmath>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_fld.hpp"

namespace {
using namespace grrad;

TEST(GrRadImplicitFLD, ExactDiscreteThickMode) {
    auto const g = fo_ccz4::minkowski();
    Material const m{{}, 0, 20, 0};
    double constexpr dt = 2;
    int constexpr n = 16;
    std::array<double, n> u{};
    for (int i = 0; i < n; ++i) {
        u[i] = 1 + 0.2 * std::sin(i * 2 * std::numbers::pi / n);
    }
    auto const before = u;
    implicitDiffusion({1, n, 1}, {1, 1. / n, 1}, dt, {&g, 1}, {&m, 1}, u, false);
    double const wave = 2 * n * std::sin(std::numbers::pi / n);
    for (int i = 0; i < n; ++i) {
        EXPECT_NEAR(u[i], 1 + (before[i] - 1) / (1 + dt * wave * wave / 60), 2.e-13);
    }
}

TEST(GrRadImplicitFLD, TolmanAndKillingEnergy) {
    std::vector<fo_ccz4::State> geometry;
    std::vector<double> u;
    Material const m{{}, 0, 0.6, 0};
    for (int i = 0; i < 60; ++i) {
        fo_ccz4::AdmData a;
        a.lapse = 1 + 0.2 * std::sin(0.5 * i);
        a.spatial[0] = 1 + 0.03 * i;
        a.spatial[5] = 1 + 0.15 * std::cos(i);
        u.push_back(std::pow(a.lapse, -4));
        geometry.push_back(fo_ccz4::fromAdm(a));
    }
    Shape const shape{5, 3, 4};
    Vec const width{0.2, 0.3, 0.25};
    auto const exact = u;
    implicitDiffusion(shape, width, 0.2, geometry, {&m, 1}, u);
    for (int i = 0; i < 60; ++i) {
        EXPECT_NEAR(u[i], exact[i], 2.e-12);
    }
    auto const killing = [&] {
        double sum = 0;
        for (std::size_t i = 0; i < u.size(); ++i) {
            Frame const f(geometry[i]);
            sum += f.volume * f.adm.lapse * u[i];
        }
        return sum;
    };
    u[23] *= 5;
    double const initial = killing();
    EXPECT_GT(implicitDiffusion(shape, width, 0.1, geometry, {&m, 1}, u), 0);
    EXPECT_NEAR(killing(), initial, 2.e-10);
    EXPECT_LT(u[23], 5 * exact[23]);
}

TEST(GrRadImplicitFLD, ProperAbsorptionTimeAndRejection) {
    fo_ccz4::AdmData a;
    a.lapse = 0.4;
    auto g = fo_ccz4::fromAdm(a);
    Material m{{}, 2, 0, 3};
    std::array<double, 1> u{1};
    auto const step = [&] { implicitDiffusion({1, 1, 1}, {}, 0.5, {&g, 1}, {&m, 1}, u); };
    step();
    EXPECT_NEAR(u[0], (1 + 0.4 * 3) / 1.4, 3.e-15);
    auto const accepted = u;
    m.velocity[0] = 0.01;
    EXPECT_THROW(step(), std::domain_error);
    EXPECT_EQ(u, accepted);
    m.velocity = {};
    g[fo_ccz4::beta] = 0.1;
    EXPECT_THROW(step(), std::invalid_argument);
    EXPECT_EQ(u, accepted);
}
} // namespace
