#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include <gtest/gtest.h>

#include "grrad_transport.hpp"

namespace {
using namespace grrad;
using fo_ccz4::metric;

fo_ccz4::AdmData skew() {
    fo_ccz4::AdmData a;
    a.lapse = 0.72;
    a.shift = {-0.1, 0.2, 0.06};
    a.dLapse = {0.03, -0.02, 0.07};
    a.spatial = {1.5, -0.4, 0.3, 2.1, 0.2, 0.9};
    a.extrinsic = {0.1, 0.04, -0.02, 0.07, -0.08, 0.01};
    for (int i = 0; i < 3; ++i) {
        for (int k = 0; k < 6; ++k) {
            a.dSpatial[i][k] = 0.03 * (2 * i - k + 1);
        }
        a.dShift[i] = {0.1 * i, -0.09 * (i + 1), 0.15};
    }
    return a;
}

void near(Vec const &a, Vec const &b, double tol = 2.e-14) {
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(a[i], b[i], tol);
    }
}

TEST(GrRad, FramesAndFoData) {
    auto const a = skew();
    Frame const f(a), g(fo_ccz4::fromAdm(a));
    Vec const l{0.1, -0.6, 0.8};
    near(f.toCoord(f.toLocal(l)), l);
    near(f.fromCov(f.lower(l)), l);
    near(g.toLocal(l), f.toLocal(l));
    near(g.adm.dLapse, a.dLapse);
    EXPECT_NEAR(f.volume, g.volume, 2.e-14);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(f.lower(f.toLocal(l))[i], dot(f.metric[i], l), 1.e-14);
        near(g.adm.dShift[i], a.dShift[i]);
        for (int j = 0; j < 6; ++j) {
            EXPECT_NEAR(g.adm.dSpatial[i][j], a.dSpatial[i][j], 1.e-14);
            EXPECT_NEAR(g.adm.extrinsic[j], a.extrinsic[j], 1.e-14);
        }
    }
}

TEST(GrRad, MetricHamiltonianAndAngularRate) {
    auto a = skew();
    // Choose K so the metric really is stationary, with a nonzero shift.
    Frame const base(a);
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            double lie = dot(base.metric[i], a.dShift[j]) + dot(base.metric[j], a.dShift[i]);
            for (int k = 0; k < 3; ++k) {
                lie += a.shift[k] * a.dSpatial[k][metric(i, j)];
            }
            a.extrinsic[metric(i, j)] = lie / (2 * a.lapse);
        }
    }
    Frame const f(a);
    auto const offset = [&](Vec const &dx) {
        auto b = a;
        b.lapse += dot(a.dLapse, dx);
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                b.shift[j] += dx[i] * a.dShift[i][j];
            }
            for (int k = 0; k < 6; ++k) {
                b.spatial[k] += dx[i] * a.dSpatial[i][k];
            }
        }
        return Frame(b);
    };
    auto const hamiltonian = [&](Vec const &x, Vec const &p) {
        Frame const frame = offset(x);
        Vec const q = frame.fromCov(p);
        return frame.adm.lapse * std::sqrt(dot(q, q)) - dot(frame.adm.shift, p);
    };
    Vec const n{0.36, 0.48, -0.8}, p = f.lower(n);
    Ray const ray = f.ray(n);
    EXPECT_NEAR(dot(n, ray.angular), 0, 2.e-15);
    double constexpr h = 2.e-5;
    Vec dp{};
    for (int i = 0; i < 3; ++i) {
        Vec plus{}, minus{}, pp = p, pm = p;
        plus[i] = h;
        minus[i] = -h;
        pp[i] += h;
        pm[i] -= h;
        dp[i] = (hamiltonian(minus, p) - hamiltonian(plus, p)) / (2 * h);
        EXPECT_NEAR((hamiltonian({}, pp) - hamiltonian({}, pm)) / (2 * h), ray.velocity[i], 3.e-10);
    }
    Vec x{}, plus = p, minus = p;
    for (int i = 0; i < 3; ++i) {
        x[i] = ray.velocity[i] * h;
        plus[i] += h * dp[i];
        minus[i] -= h * dp[i];
    }
    auto const up = offset(x).fromCov(plus);
    auto const down = offset({-x[0], -x[1], -x[2]}).fromCov(minus);
    EXPECT_NEAR((std::sqrt(dot(up, up)) - std::sqrt(dot(down, down))) / (2 * h), ray.drift, 1.e-9);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR((up[i] - down[i]) / (2 * h), ray.angular[i] + n[i] * ray.drift, 1.e-9);
    }
    // A delta beam carries coordinate momentum p_i, so its geometric
    // sources are exactly the two Hamiltonian rates measured above.
    auto const beam = m1(1, n);
    auto const s = f.geometry(beam);
    EXPECT_NEAR(s[0], f.volume * ray.drift, 1.e-14);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(s[1 + i], f.volume * dp[i], 1.e-9);
        auto const flux = f.flux(beam, i);
        auto const u = f.pack(1, n);
        for (int j = 0; j < 4; ++j) {
            EXPECT_NEAR(flux[j], u[j] * ray.velocity[i], 1.e-14);
        }
    }
}

TEST(GrRad, BoostedLTEAndM1) {
    Vec const v{0.81, -0.31, 0.2};
    Moments const rest = m1(1.7, {}), lab = boost(rest, v);
    auto const recovered = boost(lab, {-v[0], -v[1], -v[2]});
    auto const closure = m1(lab.energy, lab.flux);
    EXPECT_NEAR(recovered.energy, rest.energy, 1.e-13);
    near(recovered.flux, {}, 1.e-13);
    near(m0(lab.energy, v).flux, lab.flux);
    for (int i = 0; i < 3; ++i) {
        near(lab.pressure[i], closure.pressure[i]);
        near(recovered.pressure[i], rest.pressure[i], 1.e-13);
    }
    auto const eq = interaction(closure, {v, 2, 3, rest.energy});
    EXPECT_NEAR(eq.energy, 0, 1.e-12);
    near(eq.momentum, {}, 1.e-12);
    auto const drag = interaction(rest, {v, 0, 4, 0});
    EXPECT_GT(drag.energy, 0);
    EXPECT_NEAR(drag.energy, dot(v, drag.momentum), 1.e-13);
}

#ifndef NDEBUG
TEST(GrRad, DebugChecksAllMetricDerivatives) {
    auto g = skew();
    g.dSpatial[2][5] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW((void)Frame(g), std::domain_error);
}
#endif

TEST(GrRad, InvalidStates) {
    auto g = skew();
    g.spatial[5] = -0.1;
    EXPECT_THROW((void)Frame(g), std::domain_error);
    EXPECT_THROW(m1(1, {0.1, 1, 0}), std::domain_error);
    EXPECT_THROW(m0(1, {1, 0, 0}), std::domain_error);
    EXPECT_THROW(interaction({}, {{}, -1, 1, 0}), std::domain_error);
    for (int d = 0; d < 3; ++d) {
        Vec invalid{};
        invalid[d] = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(m1(1, invalid), std::domain_error);
        invalid[d] = std::numeric_limits<double>::infinity();
        EXPECT_THROW(m1(1, invalid), std::domain_error);
    }
    EXPECT_EQ(m1(0, {}).pressure, Mat{});
}

template <class Gas>
void checkExchange(Gas gas, double opacity) {
    auto const g = fo_ccz4::fromAdm(skew());
    Frame const frame(g);
    State u = frame.pack(0.17, {0.08, -0.12, 0.01});
    State const before = u;
    Gas const old = gas;
    Opacity const material{opacity, 0.4 * opacity, 1, 1.4};
    int const steps = exchange(g, u, gas, material, 0.08);
    EXPECT_GT(steps, 0);
    EXPECT_EQ(gas[valencia::mass], old[valencia::mass]);
    EXPECT_NEAR(gas[valencia::tau] + u[0], old[valencia::tau] + before[0], 2.e-15);
    for (int i = 0; i < 3; ++i) {
        EXPECT_NEAR(gas[i] + u[i + 1], old[i] + before[i + 1], 2.e-15);
    }
    auto const v = [&] {
        if constexpr (Gas{}.size() == 5) {
            return valencia::Point(g, gas, 1.4).primitive;
        } else {
            for (int i = 5; i < 9; ++i) {
                EXPECT_EQ(gas[i], old[i]);
            }
            auto const p = grmhd::Point(g, gas, 1.4).primitive;
            return valencia::Primitive{p.rho, p.velocity, p.pressure};
        }
    }();
    auto const s = frame.source(interaction(frame.m1(u), material.at(frame, v)));
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(u[i] - before[i], 0.08 * s[i], 1.e-12 * (1 + opacity));
    }
    auto const accepted = gas;
    auto const final = u;
    EXPECT_THROW(exchange(g, u, gas, material, -1), std::invalid_argument);
    EXPECT_EQ(gas, accepted);
    EXPECT_EQ(u, final);
}

TEST(GrRad, ImplicitValenciaAndMagnetic) {
    auto const g = fo_ccz4::fromAdm(skew());
    Vec const velocity = Frame(g).toCoord({-0.42, 0.3, 0.25});
    for (double const opacity : {2., 4.e4}) {
        checkExchange(valencia::fromPrimitive(g, {1, velocity, 0.3}, 1.4), opacity);
        checkExchange(grmhd::fromPrimitive(g, {1, velocity, 0.3, {0.2, 0.03, -0.4}, 0}, 1.4), opacity);
    }
}

TEST(GrRad, StiffAbsorptionFromVacuum) {
    auto const g = fo_ccz4::minkowski();
    auto gas = valencia::fromPrimitive(g, {1, {}, 1}, 1.5);
    State u{};
    exchange(g, u, gas, {1.e6, 30., 1, 1.5}, 1.);
    double const t = gas[valencia::tau] / 2;
    EXPECT_GT(u[0], 0);
    EXPECT_NEAR(std::pow(t, 4) - u[0], 1.e-6 * u[0], 1.e-12);
    EXPECT_NEAR(u[0] + gas[valencia::tau], 2., 1.e-15);
}

TEST(GrRad, StiffScatteringInsideCone) {
    auto const g = fo_ccz4::minkowski();
    // Independent 1D roots: q = F_old - F, E = E_old - v q,
    // q = W^2 v (1.25 + p) = dt kappa_s W^3 [(1 + v^2) F - v (E + Pxx)],
    // p = 0.1 + 0.4 (1 - 1/W). Bisect in v with the Levermore Pxx.
    auto const check = [&](double energy, double flux, double scattering, double eRef, double fRef) {
        Opacity const opacity{0, scattering, 1, 1.4};
        auto gas = valencia::fromPrimitive(g, {1, {}, 0.1}, opacity.gamma);
        auto const before = gas;
        State u{energy, flux};
        State const old = u;
        double constexpr dt = 0.1;
        EXPECT_GT(exchange(g, u, gas, opacity, dt), 0);
        auto const v = valencia::Point(g, gas, opacity.gamma).primitive;
        EXPECT_GT(v.pressure, 0.);
        EXPECT_GT(v.rho, 0.);
        EXPECT_LT(dot(v.velocity, v.velocity), 1.);
        EXPECT_LT(std::hypot(u[1], u[2], u[3]), u[0]);
        EXPECT_EQ(gas[valencia::mass], before[valencia::mass]);
        double constexpr eps = std::numeric_limits<double>::epsilon();
        EXPECT_NEAR(u[0], eRef, 128 * eps);
        EXPECT_NEAR(u[1], fRef, 128 * eps);
        auto const source = interaction(m1(u[0], {u[1], u[2], u[3]}), opacity.at(Frame(g), v));
        double const tol = 128 * eps * (before[valencia::tau] + dt * scattering * u[0]);
        for (int i = 0; i < 4; ++i) {
            int const j = i == 0 ? valencia::tau : i - 1;
            EXPECT_NEAR(gas[j] + u[i], before[j] + old[i], 2 * eps);
            EXPECT_NEAR(u[i] - old[i], dt * (i == 0 ? source.energy : source.momentum[i - 1]), tol);
        }
    };
    check(0.01, 0.0095, 3000, 0.0099348751956154505, 0.00012325453774396725);
    check(0.001, 0.0005, 3.e5, 0.00099981519234163365, 5.0988197134950091e-7);
}

TEST(GrRad, RadiationDominatedAbsorption) {
    auto const g = fo_ccz4::minkowski();
    Opacity const opacity{100, 0, 1.e4, 1.4};
    auto gas = valencia::fromPrimitive(g, {1, {}, 0.001}, opacity.gamma);
    auto const before = gas;
    State u{100};
    EXPECT_GT(exchange(g, u, gas, opacity, 1.), 0);
    // High-precision scalar root for the binary64 inputs, with
    // E = 100 - (tau - tau_old), E - 100 + 100 (E - 10^4 ((gamma - 1) tau)^4) = 0.
    EXPECT_EQ(u[0], 99.213505274668442631588888529);
    EXPECT_NEAR(gas[valencia::tau], 0.788994725331557368896834044, 2.e-15);
    EXPECT_EQ(gas[valencia::mass], before[valencia::mass]);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(u[i + 1], 0.);
        EXPECT_EQ(gas[i], 0.);
    }
    long double const t = (opacity.gamma - 1) * static_cast<long double>(gas[valencia::tau]);
    long double const residual = u[0] - 100 + 100 * (u[0] - 1.e4L * t * t * t * t);
    double constexpr eps = std::numeric_limits<double>::epsilon();
    double const tol = 128 * eps * (100 + 100 * u[0]);
    EXPECT_LE(std::abs(residual), tol);
    auto const v = valencia::Point(g, gas, opacity.gamma).primitive;
    auto const force = interaction(m1(u[0], {}), opacity.at(Frame(g), v));
    EXPECT_NEAR(u[0] - 100, force.energy, tol);
    EXPECT_LE(std::abs((u[0] - 100) + (gas[valencia::tau] - before[valencia::tau])), 100 * eps);
}

TEST(GrRad, ExtremeFoLoweredBeamStress) {
    // gamma_ij = 4 delta_ij. Lowering both pressure indices multiplies
    // by four before the conformal factor returns the stress to scale.
    constexpr double unit = 0x1p1023;
    namespace gr = fo_ccz4;
    auto g = gr::minkowski();
    g[gr::logAlpha] = std::log(1. / 64);
    g[gr::logPhi] = std::log(0.5);
    Moments m{};
    m.energy = m.flux[0] = m.pressure[0][0] = 1.125 * unit;
    gr::State rate{};
    addMatter(rate, g, Frame(g), m, {.frozenShift = false});
    double const a = std::numbers::pi * 1.125 / 8;
    EXPECT_NEAR(rate[gr::K] / unit, -a, 1.e-14);
    EXPECT_NEAR(rate[gr::gammaHat] / unit, -4 * a, 1.e-14);
    EXPECT_EQ(rate[gr::driver], rate[gr::gammaHat]);
    EXPECT_NEAR(rate[gr::at(0, 0)] / unit, -2 * a / 3, 1.e-14);
    EXPECT_NEAR(rate[gr::at(2, 2)] / unit, a / 3, 1.e-14);
}

TEST(GrRad, ExtremeFoRadiationCancelsIncomingRate) {
    constexpr double unit = 0x1p1023;
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::logAlpha] = std::log(0.125);
    Moments m{};
    m.energy = 0.75 * unit;
    for (int i = 0; i < 3; ++i) {
        m.pressure[i][i] = m.energy / 3;
    }
    fo_ccz4::State rate{};
    rate[fo_ccz4::K] = rate[fo_ccz4::theta] = unit;
    addMatter(rate, g, Frame(g), m);
    EXPECT_NEAR(rate[fo_ccz4::K] / unit, 1 - 0.75 * std::numbers::pi, 1.e-14);
    EXPECT_EQ(rate[fo_ccz4::K], rate[fo_ccz4::theta]);
}

TEST(GrRad, DynamicRadiationStress) {
    auto const g = fo_ccz4::minkowski();
    auto const m = m1(0.25, {0, 0.25, 0});
    fo_ccz4::State rate{};
    fo_ccz4::Parameters options;
    options.frozenShift = false;
    addMatter(rate, g, Frame(g), m, options);
    double constexpr a = 2 * std::numbers::pi;
    EXPECT_DOUBLE_EQ(rate[fo_ccz4::K], -a);
    EXPECT_DOUBLE_EQ(rate[fo_ccz4::theta], -a);
    EXPECT_DOUBLE_EQ(rate[fo_ccz4::gammaHat + 1], -2 * a);
    EXPECT_DOUBLE_EQ(rate[fo_ccz4::driver + 1], -2 * a);
    EXPECT_DOUBLE_EQ(rate[fo_ccz4::at(0, 0)], a / 3);
    EXPECT_NEAR(rate[fo_ccz4::at(1, 1)], -2 * a / 3, 2.e-15);
}

TEST(GrRad, FLRWAllOrders) {
    // For ds^2 = -dt^2 + a(t)^2 dx^2, sqrt(gamma) times every comoving
    // angular moment decays as 1/a. Isotropy is preserved on the full sphere.
    fo_ccz4::AdmData adm;
    double constexpr hubble = 0.2;
    for (int i = 0; i < 3; ++i) {
        adm.spatial[metric(i, i)] = 4;
        adm.extrinsic[metric(i, i)] = -4 * hubble;
    }
    auto const g = fo_ccz4::fromAdm(adm);
    Frame const frame(g);
    for (bool const pn : {false, true}) {
        for (int order = 0; order <= (pn ? 5 : 4); ++order) {
            SCOPED_TRACE(order);
            Transport tr(order, pn, 10);
            std::vector<double> u(tr.fields()), out(u.size());
            tr.isotropic(frame, 1.7, u);
            tr.advance({1, 1, 1}, {}, 0.1, {&g, 1}, u, out);
            for (std::size_t k = 0; k < u.size(); ++k) {
                EXPECT_NEAR(out[k], u[k] * (1 - 0.1 * hubble), 2.e-12);
            }
            if (order > 0 && !pn) {
                // An off-grid beam also redshifts. The densitized *covariant*
                // momentum is constant under spatially uniform expansion.
                tr.beam(frame, 0.8, {0.36, 0.48, -0.8}, u);
                tr.advance({1, 1, 1}, {}, 0.1, {&g, 1}, u, out);
                for (std::size_t k = 0; k < u.size(); ++k) {
                    double const factor = k >= 1 && k <= 3 ? 1 : 1 - 0.1 * hubble;
                    EXPECT_NEAR(out[k], u[k] * factor, 3.e-13);
                }
            }
        }
    }
}

TEST(GrRad, BendingOfQuarticBeam) {
    fo_ccz4::AdmData adm;
    adm.dLapse[0] = 0.2;
    Frame const f(adm);
    Transport tr(4, false);
    std::vector<double> u(tr.fields()), rhs(u.size()), flux(3 * u.size());
    tr.beam(f, 1, {0.6, 0.8, 0}, u);
    tr.evaluate(f, u, rhs, flux);
    double const q = -0.2 * 0.6;
    double const xdot = -0.2 - q * 0.6;
    EXPECT_NEAR(rhs[0], q, 1.e-14);
    EXPECT_NEAR(rhs[1], -0.2, 1.e-14);
    EXPECT_NEAR(rhs[16], q * std::pow(0.6, 4) + xdot * 4 * std::pow(0.6, 3), 1.e-14);
    EXPECT_NEAR(flux[u.size() + 16], 0.8 * std::pow(0.6, 4), 1.e-14);
}

TEST(GrRad, SpectralFluxTelescopesToGray) {
    auto a = skew();
    a.dLapse = {};
    for (int ij = 0; ij < 6; ++ij) {
        a.extrinsic[ij] = -0.2 * a.spatial[ij];
    }
    auto const g = fo_ccz4::fromAdm(a);
    Frame const frame(g);
    radiation::FrequencyGroup const bands[]{{1, 0, 0}, {2, 0, 0}, {INFINITY, 0, 0}};
    for (bool pn : {false, true}) {
        for (int r = 0; r <= 4; ++r) {
            Transport tr(r, pn, 8);
            std::size_t const n = tr.fields();
            std::vector<double> u(3 * n), v(u.size()), gray(n), result(n);
            tr.isotropic(frame, 1, gray);
            std::ranges::copy(gray, u.begin() + n);
            tr.advance({1, 1, 1}, {}, 0.1, {&g, 1}, u, v, {}, bands);
            tr.advance({1, 1, 1}, {}, 0.1, {&g, 1}, gray, result);
            EXPECT_NEAR(v[0], frame.volume * 0.1 * 0.2 * a.lapse, 1.e-13);
            EXPECT_NEAR(v[2 * n], 0, 1.e-13);
            for (std::size_t k = 0; k < n; ++k) {
                EXPECT_NEAR(v[k] + v[n + k] + v[2 * n + k], result[k], 1.e-13);
            }
        }
    }
}

TEST(GrRad, CoupledExchangeAndTransportInThreeDimensions) {
    Shape const shape{4, 3, 2};
    Vec const dx{0.25, 0.3, 0.5};
    std::size_t constexpr cells = 24;
    for (bool const pn : {false, true}) {
        for (int order = 1; order <= 4; ++order) {
            SCOPED_TRACE(order);
            Transport tr(order, pn, 8);
            std::size_t const nf = tr.fields();
            std::vector<Cell> old(cells), next(cells);
            std::vector<double> u(cells * nf), updated(u.size());
            auto adm = skew();
            adm.dShift = {};
            adm.dSpatial = {};
            adm.dLapse = {};
            adm.extrinsic = {};
            Frame const frame(adm);
            for (std::size_t i = 0; i < cells; ++i) {
                old[i].geometry = fo_ccz4::fromAdm(adm);
                old[i].gas = valencia::fromPrimitive(old[i].geometry,
                    {1., frame.toCoord({0.6, 0.1, 0.2}), 0.2 + 0.01 * i}, 1.4);
                tr.isotropic(frame, i ? 0.1 : 0.3, std::span(u).subspan(i * nf, nf));
            }
            advanceCoupled(tr, shape, dx, 0.01, old, u, next, updated, {1, 2, 1, 1.4});
            auto total = [&](auto const &gas, auto const &rad) {
                std::array<double, 5> sum{};
                for (std::size_t i = 0; i < cells; ++i) {
                    for (int k = 0; k < 5; ++k) {
                        sum[k] += gas[i].gas[k];
                    }
                    sum[4] += rad[nf * i];
                    for (int k = 0; k < 3; ++k) {
                        sum[k] += rad[nf * i + k + 1];
                    }
                }
                return sum;
            };
            auto const before = total(old, u), after = total(next, updated);
            EXPECT_LT(updated[0], u[0]);
            for (int k = 0; k < 5; ++k) {
                EXPECT_NEAR(after[k], before[k], 1.e-12);
            }
            // The updated angular state must still admit another step.
            advanceCoupled(tr, shape, dx, 0.01, next, updated, old, u, {1, 2, 1, 1.4});
        }
    }
}

TEST(GrRad, EvolvingMetricSeesRadiation) {
    Transport tr(1, false);
    Cell current, next, control;
    current.gas = valencia::fromPrimitive(current.geometry, {0.001, {}, 0.0002}, 1.4);
    State const field{0.0003, 0, 0, 0}, vacuum{};
    State u{};
    for (bool withRadiation : {true, false}) {
        advanceCoupled(tr, {1, 1, 1}, {}, 0.01, {&current, 1}, withRadiation ? field : vacuum,
            {withRadiation ? &next : &control, 1}, u, {0, 0, 1, 1.4}, false);
    }
    EXPECT_NEAR(next.geometry[fo_ccz4::K] - control.geometry[fo_ccz4::K],
        -8 * std::numbers::pi * field[0] * 0.01, 2.e-17);
}

double advectionError(int n) {
    // A right moving beam on a skew stationary slicing travels at alpha/a-beta.
    fo_ccz4::AdmData adm;
    adm.lapse = 0.8;
    adm.spatial[0] = 4;
    adm.shift[0] = 0.1;
    auto const g = fo_ccz4::fromAdm(adm);
    Frame const frame(g);
    Transport tr(1, false);
    auto const exact = [](double x) {
        return 1 + 0.2 * std::sin(2 * std::numbers::pi * x);
    };
    std::vector<double> u(4 * n), out(u.size());
    for (int i = 0; i < n; ++i) {
        tr.beam(frame, exact((i + 0.5) / n), {1, 0, 0}, std::span(u).subspan(4 * i, 4));
    }
    Shape const shape{static_cast<std::size_t>(n), 1, 1};
    Vec const dx{1. / n, 0, 0};
    EXPECT_THROW(tr.advance(shape, dx, 3. / n, {&g, 1}, u, out), std::domain_error);
    for (int k = 0; k < n; ++k) {
        tr.advance(shape, dx, 0.5 / n, {&g, 1}, u, out);
        u.swap(out);
    }
    double error = 0;
    for (int i = 0; i < n; ++i) {
        error += std::abs(u[4 * i] / frame.volume - exact((i + 0.5) / n - 0.15));
    }
    return error / n;
}

TEST(GrRad, SlabProjectionAndLegendreRecurrence) {
    Frame const f(fo_ccz4::minkowski());
    for (bool pn : {false, true}) {
        Transport tr(4, pn);
        std::array<double, 5> const a = pn ? std::array<double, 5>{1, 0.1, 0.02, 0.01, 0.003}
                                            : std::array<double, 5>{1, 0.1, 1./3, 0.06, 0.2};
        std::array<double, 5> axial{};
        std::array<double, 25> u{}, rate{};
        std::array<double, 75> flux{};
        tr.packSlab(f, a, u);
        tr.unpackSlab(f, u, axial);
        for (int l = 0; l <= 4; ++l) {
            EXPECT_NEAR(axial[l], a[l], 1.e-14);
        }
        tr.evaluate(f, u, rate, flux);
        tr.unpackSlab(f, std::span(flux).first(25), axial);
        for (int l = 0; l <= (pn ? 4 : 3); ++l) {
            double const lower = l > 0 ? a[l - 1] : 0;
            double const upper = l < 4 ? a[l + 1] : 0;
            double const expected = pn ? (l * lower + (l + 1) * upper) / (2 * l + 1) : upper;
            EXPECT_NEAR(axial[l], expected, 1.e-11);
        }
    }
}

TEST(GrRad, ShiftedBeamConvergesAtTheCoordinateLightSpeed) {
    double const coarse = advectionError(32);
    double const medium = advectionError(64);
    double const fine = advectionError(128);
    EXPECT_LT(fine, 0.006);
    EXPECT_GT(coarse / medium, 1.84);
    EXPECT_GT(medium / fine, 1.9);
}

} // namespace
