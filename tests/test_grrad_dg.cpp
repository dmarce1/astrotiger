#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_dg.hpp"

namespace {
using namespace grrad;

TEST(GrRadDG, FiniteVolumeLimit) {
    Transport tr(2, true, 6);
    Shape const shape{3, 2, 4};
    Vec const dx{0.1, 0.25, 0.4};
    Nodal dg(tr, shape, {1, 1, 1}, dx);
    std::vector<double> u(dg.size() * tr.fields()), rate(u.size()), out(u.size());
    std::vector<fo_ccz4::State> g(dg.size());
    for (std::size_t i = 0; i < dg.size(); ++i) {
        auto const x = dg.position(i);
        fo_ccz4::AdmData adm;
        adm.lapse = 0.7 + 0.1 * x[1];
        adm.shift = {-0.2, 0.1, 0};
        adm.dLapse[1] = 0.1;
        g[i] = fo_ccz4::fromAdm(adm);
        tr.isotropic(Frame(g[i]), 1 + x[0] - x[1] + x[2],
            std::span(u).subspan(i * tr.fields(), tr.fields()));
    }
    double const dt = 0.4 * dg.rhs(g, u, rate);
    tr.advance(shape, dx, dt, g, u, out);
    for (std::size_t i = 0; i < u.size(); ++i) {
        EXPECT_NEAR(out[i], u[i] + dt * rate[i], 3.e-14);
    }
}

TEST(GrRadDG, ThreeAxisPeriodicConservation) {
    Transport tr(1, false, 6);
    Nodal dg(tr, {2, 1, 3}, {4, 3, 2}, {0.5, 1, 1. / 3});
    auto const g = fo_ccz4::minkowski();
    std::vector<double> u(dg.size() * 4), rate(u.size());
    for (std::size_t i = 0; i < dg.size(); ++i) {
        // Intentionally discontinuous across every periodic seam.
        auto const x = dg.position(i);
        u[4 * i] = 1 + x[0] + x[1] * x[2];
        for (int j = 0; j < 3; ++j) {
            u[4 * i + 1 + j] = 0.3 * x[j];
        }
    }
    dg.rhs({&g, 1}, u, rate);
    State sum{};
    double volume = 0;
    for (std::size_t i = 0; i < dg.size(); ++i) {
        volume += dg.volume(i);
        for (int k = 0; k < 4; ++k) {
            sum[k] += rate[4 * i + k] * dg.volume(i);
        }
    }
    EXPECT_NEAR(volume, 1, 2.e-14);
    for (double entry : sum) {
        EXPECT_NEAR(entry, 0, 2.e-13);
    }
}

double derivativeError(std::size_t cells) {
    Transport tr(1, false);
    Nodal dg(tr, {cells, 1, 1}, {4, 1, 1}, {1. / cells, 1, 1});
    std::vector<double> u(4 * dg.size()), du(u.size());
    fo_ccz4::AdmData adm;
    adm.lapse = 0.65;
    adm.shift[0] = -0.3;
    adm.spatial[0] = 1.21;
    auto const g = fo_ccz4::fromAdm(adm);
    double constexpr wave = 2 * std::numbers::pi;
    for (std::size_t i = 0; i < dg.size(); ++i) {
        double const x = dg.position(i)[0];
        tr.beam(Frame(g), 1 + 0.4 * std::cos(wave * x), {1, 0, 0}, std::span(u).subspan(4 * i, 4));
    }
    dg.rhs({&g, 1}, u, du);
    double sum = 0;
    for (std::size_t i = 0; i < dg.size(); ++i) {
        double const exact = (adm.lapse - 1.1 * adm.shift[0]) * 0.4 * wave *
            std::sin(wave * dg.position(i)[0]);
        sum += dg.volume(i) * (du[4 * i] - exact) * (du[4 * i] - exact);
    }
    return std::sqrt(sum);
}

TEST(GrRadDG, CubicSpatialDerivativeConvergesAtThirdOrder) {
    EXPECT_GT(derivativeError(8) / derivativeError(16), 7.7);
    EXPECT_GT(derivativeError(16) / derivativeError(32), 7.9);
}

TEST(GrRadDG, TolmanAtmosphereBalancesLapseForce) {
    Transport tr(1, false);
    std::vector<double> errors;
    for (std::size_t n : {8, 16, 32}) {
        Nodal dg(tr, {n, 1, 1}, {4, 1, 1}, {1. / n, 1, 1});
        std::vector<fo_ccz4::State> g(dg.size());
        std::vector<double> u(4 * dg.size()), rate(u.size());
        double constexpr wave = 2 * std::numbers::pi;
        for (std::size_t i = 0; i < dg.size(); ++i) {
            double const x = dg.position(i)[0];
            fo_ccz4::AdmData adm;
            adm.lapse = 1 + 0.1 * std::sin(wave * x);
            adm.dLapse[0] = 0.1 * wave * std::cos(wave * x);
            g[i] = fo_ccz4::fromAdm(adm);
            u[4 * i] = std::pow(adm.lapse, -4);
        }
        dg.rhs(g, u, rate);
        double error = 0;
        for (std::size_t i = 0; i < dg.size(); ++i) {
            EXPECT_NEAR(rate[4 * i], 0, 2.e-12);
            error += dg.volume(i) * std::abs(rate[4 * i + 1]);
        }
        errors.push_back(error);
    }
    EXPECT_GT(errors[0] / errors[1], 6.);
    EXPECT_GT(errors[1] / errors[2], 7.);
}
} // namespace
