#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <gtest/gtest.h>

#include "constants.hpp"
#include "ensman.hpp"
#include "m3_closure.hpp"
#include "volume_radiation.hpp"
#include "volume_radiation_setup.hpp"

namespace {

using problems::volume::Boundary;
using problems::volume::Material;
using VolumeConfig = problems::volume::Setup;

TEST(VolumeSetup, PlanarFieldsAndBoundariesAreTransverselyInvariant) {
    for (int rank : {1, 2, 3}) {
        for (auto name : {"subcritical_shock", "supercritical_shock", "su_olson",
                 "advected_pulse", "pressure_tube", "radiative_acoustic", "marshak",
                 "gaussian_pulse", "radiation_front", "radiation"}) {
            SCOPED_TRACE(name);
            SCOPED_TRACE(rank);
            VolumeConfig const p(name, rank, 8);
            EXPECT_FALSE(p.radial);
            for (int d : {1, 2})
                for (int side : {-1, 1})
                    EXPECT_EQ(p.boundary(d, side), Boundary::periodic);
            auto const a = p.initial(3, 0, 7);
            auto const b = p.initial(3, 4, 2);
            EXPECT_EQ(a.radiation, b.radiation);
            EXPECT_EQ(a.velocity, b.velocity);
            EXPECT_EQ(a.rho, b.rho);
            EXPECT_EQ(a.heat, b.heat);
            EXPECT_GT(a.radiation[0], 0.);
            EXPECT_LT(std::abs(a.radiation[1]), a.radiation[0]);
            if (p.material == Material::hydro || p.material == Material::exchange) {
                EXPECT_GT(a.rho, 0.);
                EXPECT_GT(a.heat, 0.);
            }
        }
    }
}

TEST(VolumeSetup, MaterialAndReservoirLaws) {
    VolumeConfig const shock("supercritical_shock", 3, 8);
    EXPECT_EQ(shock.boundary(0, -1), Boundary::reflect);
    EXPECT_EQ(shock.boundary(0, 1), Boundary::fixed);
    auto const reservoir = shock.initial(8, 3, 2);
    EXPECT_NEAR(reservoir.heat / (shock.cv * reservoir.rho), 10., 1e-13);
    EXPECT_NEAR(reservoir.velocity[0] / shock.speedUnit, -2e6, 1e-9);
    EXPECT_NEAR(shock.opacity(reservoir.rho).chi * shock.lengthUnit / 3.115e-10, 1., 1e-14);
    VolumeConfig const tube("pressure_tube", 3, 8);
    EXPECT_GT(tube.initial(-1, 0, 0).radiation[0], tube.initial(8, 0, 0).radiation[0]);
    VolumeConfig const marshak("marshak", 1, 8);
    EXPECT_EQ(marshak.boundary(0, -1), Boundary::marshak);
    EXPECT_EQ(marshak.bath(-1), 4.);
    EXPECT_EQ(marshak.bath(1), 1.e-12);
    EXPECT_EQ(marshak.opacity(0).chi, 100.);
    VolumeConfig const su("su_olson", 2, 8);
    EXPECT_EQ(su.boundary(0, 1), Boundary::reflect);
    EXPECT_DOUBLE_EQ(su.initial(0, 0, 0).source * su.length / su.width, 0.5);
    EXPECT_EQ(su.sourceEnd, 10.);
    VolumeConfig const exchange("radiation", 3, 8);
    auto const material = exchange.initial(1, 2, 3);
    EXPECT_EQ(exchange.material, Material::exchange);
    EXPECT_EQ(material.velocity[0], 0.01);
    EXPECT_NEAR(exchange.aR * std::pow(material.heat / (exchange.cv * material.rho), 4),
        1e-4, 2e-18);
    EXPECT_NEAR(VolumeConfig("advected_pulse", 1, 8, "rest").initial(4, 0, 0).velocity[0], 0., 0.);
    EXPECT_THROW(VolumeConfig("dusty_shell", 3, 8, "thick"), std::invalid_argument);
}

TEST(VolumeSetup, PeriodicSlabsGiveThePrescribedCellIntegrals) {
    for (int n : {7, 16}) {
        VolumeConfig const pulse("gaussian_pulse", 1, n);
        VolumeConfig const front("radiation_front", 2, n);
        VolumeConfig const gas("radiation", 3, n);
        double e = 0, h = 0, background = 0;
        for (int i = 0; i < n; ++i) {
            e += pulse.initial(i, 0, 0).radiation[0] / n;
            h += front.initial(i, 0, 0).radiation[1] / n;
            background += gas.initial(i, 0, 0).radiation[0] / n;
        }
        EXPECT_NEAR(e, 1.e-4 + 0.05 * std::sqrt(2 * std::numbers::pi), 1.e-14);
        EXPECT_NEAR(h / (getCodeConstants().aR * std::pow(5000., 4)), 0.45, 1.e-14);
        EXPECT_NEAR(background, 1.e-4, 1.e-18);
    }
}

TEST(VolumeSetup, RadialMomentsRotateWithPosition) {
    for (auto name : {"ensman_heating", "ensman_cooling", "radiating_blast",
             "equilibrium_sphere", "dusty_shell"}) {
        SCOPED_TRACE(name);
        VolumeConfig const p(name, 3, 8);
        EXPECT_TRUE(p.radial);
        auto const a = p.initial(5, 6, 7).radiation;
        auto const b = p.initial(2, 1, 0).radiation;
        EXPECT_GT(a[0], 0.);
        EXPECT_GT(a[1], 0.);
        EXPECT_LE(std::hypot(a[1], a[2], a[3]) / a[0], .95 + 1.e-14);
        for (int f = 0; f < 16; ++f) {
            bool const odd = (f >= 1 && f <= 3) || f >= 9;
            EXPECT_NEAR(a[f] / a[0], (odd ? -1 : 1) * b[f] / b[0], 3.e-13);
        }
        EXPECT_NEAR(a[1] / a[3], 3. / 7, 1.e-14);
        EXPECT_NEAR(a[2] / a[3], 5. / 7, 1.e-14);
        EXPECT_NO_THROW(radiation::closeM3(a));
    }
}

TEST(VolumeSetup, CoarseCubesNormalizePowerSeparatelyFromBlastHeat) {
    for (int n : {5, 8}) {
        for (auto name : {"ensman_heating", "equilibrium_sphere", "dusty_shell"}) {
            SCOPED_TRACE(name);
            VolumeConfig const p(name, 1, n);
            double power = 0;
            double const dx = p.length / n;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k)
                        power += p.initial(i, j, k).source * dx * dx * dx;
            if (p.material == Material::thermal)
                EXPECT_NEAR(power * p.timeUnit / p.energyUnit / 1.e38, 1., 2.e-14);
            else if (p.material == Material::hydro)
                EXPECT_NEAR(power * getCgsConstants().c / p.energyUnit / 2.e42, 1., 2.e-14);
            else
                EXPECT_NEAR(power, 0.01, 2.e-16);
        }
        VolumeConfig const blast("radiating_blast", 1, n);
        EXPECT_EQ(blast.initial(n / 2, n / 2, n / 2).source, 0.);
        EXPECT_GT(blast.initial(n / 2, n / 2, n / 2).heat, 0.);
    }
}

TEST(VolumeSetup, EmitterTurnsOnInVacuum) {
    for (int rank : {1, 2, 3, 4}) {
        VolumeConfig const p("emitting_sphere", rank, 8);
        auto const core = p.initial(3, 3, 3);
        auto const corner = p.initial(7, 7, 7);
        EXPECT_EQ(p.opacity(core.rho).chi, 8);
        EXPECT_EQ(p.opacity(corner.rho).chi, 0);
        EXPECT_EQ(core.radiation, (std::array<double, 16>{}));
        EXPECT_EQ(corner.radiation, core.radiation);
    }
    EXPECT_THROW(VolumeConfig("marshak", 4, 8), std::invalid_argument);
    EXPECT_THROW(VolumeConfig("emitting_sphere", 5, 8), std::invalid_argument);
}

using namespace problems::volume;

template <class U>
void checkPulse() {
    Box const box({4, 4, 4}, {1, 1, 1});
    std::vector<U> u(box.size()), next(box.size());
    isotropic(u[0], 1);
    auto const vacuum = [](int, Index, int, int sign, U const& a, U const& f) {
        U out{};
        add(out, .5, a);
        add(out, .5 * sign, f);
        return out;
    };
    // A corner cell sends identical pulses in x,y,z with opposite fluxes
    // at the wrapped neighbors. A slab hint must not suppress z transport.
    auto const dt = .125;
    EXPECT_EQ(transport(box, u, next, {}, {true, true, true}, dt, 2, true, vacuum), 0);
    EXPECT_NEAR(next[0][0], .25, 1.e-14);
    for (int d = 0; d < 3; ++d) {
        auto const& plus = next[box.stride[d]];
        auto const& minus = next[3 * box.stride[d]];
        EXPECT_NEAR(plus[0], .125, 1.e-14);
        EXPECT_NEAR(minus[0], .125, 1.e-14);
        EXPECT_NEAR(plus[d + 1], .125 / 3, 1.e-13);
        EXPECT_NEAR(minus[d + 1], -.125 / 3, 1.e-13);
    }
    double const net = transport(box, u, next, {}, {}, dt, 2, false, vacuum);
    double sum = 0;
    for (auto const& a : next)
        sum += a[0];
    EXPECT_NEAR(net, -.75, 1.e-14);
    EXPECT_NEAR(2 * (sum - 1), net, 1.e-14);
}

TEST(VolumeTransport, ShadowOpacityAtDistantCorners) {
    EXPECT_EQ(problems::plane::cloud(.5, std::hypot(.3, .3)), 1.);
    EXPECT_NEAR(problems::plane::cloud(.1, 0.), std::pow(5.5, 5.5), 1.e-9);
}

TEST(VolumeTransport, PeriodicPulseAndVacuumLoss) {
    checkPulse<M1>();
    checkPulse<M2>();
    checkPulse<M3>();
    checkPulse<M4>();
}

TEST(VolumeTransport, M4IsotropicSourceAndScattering) {
    M4 source{};
    isotropic(source, 3.);
    EXPECT_DOUBLE_EQ(source[16], 3. / 5);
    EXPECT_DOUBLE_EQ(source[19], 3. / 15);
    EXPECT_DOUBLE_EQ(source[23], 3. / 5);
    EXPECT_TRUE(admissible(source, false));
    auto scattered = source;
    problems::plane::scatter(scattered, 2.);
    for (std::size_t k = 0; k < source.size(); ++k)
        EXPECT_NEAR(scattered[k], source[k], 1.e-14);
}

TEST(VolumeTransport, M4TwoRayFluxInAllDirections) {
    for (double degrees : {45., 14.}) {
        auto const angle = degrees * std::numbers::pi / 180;
        double const c = std::cos(angle), s = std::sin(angle);
        auto const a = problems::plane::beam<M4>(c, s);
        auto const b = degrees == 45. ? problems::plane::beam<M4>(-c, s) :
                                        problems::plane::beam<M4>(c, -s);
        auto u = a;
        add(u, .5, b);
        auto const f = fluxes(u, false);
        for (int d = 0; d < 3; ++d)
            for (std::size_t k = 0; k < u.size(); ++k)
                EXPECT_NEAR(f[d][k], a[d + 1] * a[k] + .5 * b[d + 1] * b[k], 2.e-12);
    }
}

TEST(VolumeTransport, ReflectionOfMixedMoments) {
    M4 u{};
    u.fill(1.);
    for (int d = 0; d < 3; ++d) {
        auto const v = mirror(u, d);
        EXPECT_EQ(mirror(v, d), u);
        EXPECT_EQ(v[0], 1.);
        EXPECT_EQ(v[d + 1], -1.);
        EXPECT_EQ(v[5], d == 2 ? 1. : -1.);     // xy
        EXPECT_EQ(v[11], d == 2 ? -1. : 1.);    // xxz
        EXPECT_EQ(v[13], -1.);                  // xyz
        EXPECT_EQ(v[16], 1.);                   // xxxx
        EXPECT_EQ(v[17], d == 2 ? 1. : -1.);    // xxxy
        EXPECT_EQ(v[20], d == 0 ? 1. : -1.);    // xxyz
        EXPECT_EQ(v[22], d == 1 ? 1. : -1.);    // xyyz
    }
}

}    // namespace
