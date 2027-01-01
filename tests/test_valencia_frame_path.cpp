// BSk24 GRHD regression: metric-consistent limited Lobatto volume.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "relativistic_faces.hpp"
#include "valencia_coupled.hpp"

namespace {
namespace v = valencia;
namespace fp = valencia::detail::framePath;
namespace amrrel = amr::relativistic;
using Element = std::array<v::State, 27>;
using Fluid = fp::Fluid;
using Space = DgNodal<double, 1, 3, Quadrature::gaussLobatto>;
using Time = DgNodal<double, 1, 3, Quadrature::gaussLegendre>;
using Fluxes = std::array<std::array<v::Conserved, 3>, 27>;
using Face = amrrel::Faces<3, v::Coupled, 3>;

struct Legacy : v::Coupling<v::Conserved, v::Parameters, v::Point> {
    static Fluctuations fluctuations(State const& l, State const& r, int d, Parameters const& p) {
        return v::Coupled::fluctuations(l, r, d, p);
    }
};

void need(bool condition, char const* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

long double weight(int p) {
    long double result = 1;
    for (int d = 0; d < 3; ++d, p /= 3) {
        result *= .5L * Space::weights[p % 3];
    }
    return result;
}

long double maxNorm(v::Conserved const& u) {
    long double result = 0;
    for (auto x : u) {
        result = std::max(result, std::abs(static_cast<long double>(x)));
    }
    return result;
}

v::State sample(double x, v::Parameters const& p, bool smooth, double sign = 1, double W = 1.4,
    bool exponential = false, double jump = 0) {
    // X=f(x), Y=y+g(x), Z=z+j(x). With constant physical gas, static
    // unit lapse, frozen zero shift this is exact flat-space stationary
    // hydrodynamics. Smooth case intentionally varies gas and lapse.
    double const a =
        exponential ? std::exp(sign * .8 * x) : 1 + sign * .4 * x + (smooth ? .07 * x * x : 0);
    double const da = exponential ? sign * .8 * a : sign * .4 + (smooth ? .14 * x : 0);
    double const s = .3 + sign * .35 * x, t = -.1 + .15 * x;
    double const ds = sign * .35, dt = .15;
    fo_ccz4::AdmData g{};
    g.spatial = {a * a + s * s + t * t, s, t, 1, 0, 1};
    g.dSpatial[0] = {2 * (a * da + s * ds + t * dt), ds, dt, 0, 0, 0};
    g.lapse = smooth ? 1 + .03 * x + .01 * x * x : 1;
    g.dLapse[0] = smooth ? .03 + .02 * x : 0;
    double const rho = smooth ? 1e-5 * (1 + .17 * x + .08 * x * x + jump) : 1e-5;
    double const press = v::cold(rho).pressure * (smooth ? 5 + .2 * x : 2);
    double const vx = (smooth ? .22 + .05 * x + .06 * jump : sign * std::sqrt(1 - 1 / (W * W))) / a;
    double const vy = (smooth ? .12 - .03 * x : 0) - s * vx;
    double const vz = (smooth ? -.08 + .02 * x : 0) - t * vx;
    v::State result{};
    result.geometry = fo_ccz4::fromAdm(g);
    result.fluid = v::fromPrimitive(result.geometry, {rho, {vx, vy, vz}, press}, p.eos());
    need(v::admissible(result.geometry, result.fluid, p.eos()), "non-strict fixture");
    return result;
}

Element element(double center, double h, v::Parameters const& p, bool smooth, double sign = 1,
    double W = 1.4, bool exponential = false, double jump = 0) {
    Element u{};
    for (int n = 0; n < 27; ++n) {
        u[n] = sample(center + .5 * h * Space::nodes[n / 9], p, smooth, sign, W, exponential, jump);
    }
    return u;
}

template <class Model = v::Coupled>
Element rates(Element const& u, double h, v::Parameters const& p) {
    Element rate{};
    Fluxes flux{};
    auto gradient = [](int) { return fo_ccz4::Gradient{}; };
    v::Coupled::Limiter<3, 3>::template subcells<Model>(u, rate, flux, p, 1 / h, gradient);
    return rate;
}

void stationary(v::Parameters const& p) {
    for (double sign : {-1., 1.}) {
        for (double h : {1., .5, .25, .125}) {
            for (double W : {2., 5., 10., 20.}) {
                for (bool exponential : {false, true}) {
                    auto const u = element(0, h, p, false, sign, W, exponential);
                    auto const actual = rates(u, h, p);
                    long double scale = 0, err = 0;
                    for (int n = 0; n < 27; ++n) {
                        std::array<v::Conserved, 0> unused;
                        auto const geo = v::Coupled::rhs<0>(u[n], {}, p, unused);
                        need(actual[n].geometry == geo.geometry, "gravity RHS differs");
                        scale = std::max(scale, maxNorm(u[n].fluid));
                        for (int k = 0; k < 5; ++k) {
                            err = std::max(
                                err, std::abs(static_cast<long double>(h) * actual[n].fluid[k]));
                        }
                        auto const f = v::Coupled::fluctuations(u[n], u[n], 0, p);
                        need(f.left.fluid == v::Conserved{} && f.right.fluid == v::Conserved{},
                            "matching exterior no longer has zero fluctuations");
                    }
                    need(err / scale < 2e-10L, "stationary overlay residual");
                    // Small finite step with immutable flat geometry:
                    // all real nodes must still strictly recover.
                    for (int n = 0; n < 27; ++n) {
                        auto trial = u[n].fluid;
                        for (int k = 0; k < 5; ++k) {
                            trial[k] += .02 * h * actual[n].fluid[k];
                        }
                        ASSERT_TRUE(v::admissible(u[n].geometry, trial, p.eos()));
                    }
                }
            }
        }
    }
}

Fluid mean(Element const& u) {
    Fluid result{};
    for (int n = 0; n < 27; ++n) {
        for (int k = 0; k < 5; ++k) {
            result[k] += weight(n) * u[n].fluid[k];
        }
    }
    return result;
}

void smooth(v::Parameters const& p) {
    long double preceding = 0;
    for (double h : {1., .5, .25, .125, .0625}) {
        auto const u = element(0, h, p, true);
        auto const rate = rates(u, h, p);
        auto const got = mean(rate);
        auto const lo = sample(-.5 * h, p, true), hi = sample(.5 * h, p, true);
        auto const fl = v::Point(lo.geometry, lo.fluid, p.eos()).flux(lo.geometry, lo.fluid, 0);
        auto const fr = v::Point(hi.geometry, hi.fluid, p.eos()).flux(hi.geometry, hi.fluid, 0);
        Fluid exact{}, src{}, pred{};
        // Independent composite Simpson quadrature for the source in the
        // smooth analytic metric and primitive; its error is O(h^4/128^4).
        constexpr int samples = 128;
        for (int i = 0; i <= samples; ++i) {
            double const x = h * (double(i) / samples - .5);
            auto const state = sample(x, p, true);
            auto const source =
                v::sources(state.geometry, v::Point(state.geometry, state.fluid, p.eos()));
            long double const w = (i == 0 || i == samples ? 1 : i % 2 ? 4 : 2) / (3.L * samples);
            for (int k = 0; k < 5; ++k) {
                src[k] += w * source[k];
            }
        }
        // Independently telescope the signed path source ledger by
        // ray and physical subcell widths, not by the updated nodal rate.
        for (int d = 2, stride = 1; d >= 0; --d, stride *= 3) {
            for (int n = 0; n < 27; ++n) {
                int const i = n / stride % 3;
                if (i == 2) {
                    continue;
                }
                int const r = n + stride;
                v::Point const left(u[n].geometry, u[n].fluid, p.eos());
                v::Point const right(u[r].geometry, u[r].fluid, p.eos());
                auto const a = fp::local(u[n].geometry, left, d);
                auto const b = fp::local(u[r].geometry, right, d);
                auto const face = fp::interpolate(a.f, b.f, (i + 1) / 3.L);
                auto const l = fp::spatialIntegral(a, a.f, face, d);
                auto const rr = fp::spatialIntegral(b, face, b.f, d);
                long double const w = weight(n) / (.5L * Space::weights[i] * h);
                for (int k = 0; k < 5; ++k) {
                    pred[k] += w * (l[k] + rr[k]);
                }
            }
        }
        long double scale = 0, err = 0, ledgerErr = 0;
        for (int k = 0; k < 5; ++k) {
            long double const b = (static_cast<long double>(fl[k]) - fr[k]) / h;
            exact[k] = src[k] + b;
            scale = std::max({scale, std::abs(exact[k]), std::abs(src[k]), std::abs(b)});
            err = std::max(err, std::abs(got[k] - exact[k]));
            ledgerErr = std::max(ledgerErr, std::abs(got[k] - (pred[k] + b)));
        }
        need(src[v::mass] == 0 && pred[v::mass] == 0, "introduced baryon source");
        need(ledgerErr / scale < 4096 * std::numeric_limits<double>::epsilon(),
            "smooth independent physical-boundary budget mismatch");
        // Bounded low-order method: mean consistency at least first order.
        // Pointwise nodal truncation is not claimed high order.
        if (preceding) {
            need(preceding / err > 1.7L, "smooth cell mean consistency lost");
        }
        preceding = err;
    }
}

double stepSize(Element const& u, double h, v::Parameters const& p) {
    double maxSpeed = 0;
    for (auto const& node : u) {
        double speed = 0;
        for (int d = 0; d < 3; ++d) {
            speed += v::Coupled::maxSpeed(node, d, p);
        }
        maxSpeed = std::max(maxSpeed, speed);
    }
    return .11 * h / maxSpeed;
}

void fullStep(v::Parameters const& p) {
    auto const input = element(0, .5, p, true);
    auto modified = input, legacy = input;
    double const dt = stepSize(input, .5, p);
    for (bool limited : {false, true}) {
        modified = legacy = input;
        fo_ccz4::ElementSolver<3, 3, v::Coupled> solver(p);
        fo_ccz4::ElementSolver<3, 3, Legacy> old(p);
        auto const q = solver.advance(modified, 2, dt, limited, nullptr);
        auto const r = old.advance(legacy, 2, dt, limited, nullptr);
        for (int t = 0; t < 3; ++t) {
            for (int n = 0; n < 27; ++n) {
                need((*q[t])[n].fluid == (*r[t])[n].fluid &&
                        (*q[t])[n].geometry == (*r[t])[n].geometry,
                    "predictor trace changed by internal-only overlay");
            }
        }
        need(solver.statistics().predictorFallbacks == old.statistics().predictorFallbacks,
            "predictor fallback policy changed");
        long double err = 0, scale = 0;
        std::array<Element, 3> replay{};
        int const slices = q.front() == q.back() ? 1 : 3;
        for (int t = 0; t < slices; ++t) {
            replay[t] = rates(*q[t], .5, p);
        }
        for (int n = 0; n < 27; ++n) {
            need(modified[n].geometry == legacy[n].geometry, "corrector geometry changed");
            if (!limited) {
                need(modified[n].fluid == legacy[n].fluid, "unlimited corrector changed");
            }
            auto expected = input[n].fluid;
            for (int t = 0; t < slices; ++t) {
                double const w = slices == 1 ? dt : .5 * dt * Time::weights[t];
                for (int k = 0; k < 5; ++k) {
                    expected[k] += w * replay[t][n].fluid[k];
                }
            }
            for (int k = 0; k < 5; ++k) {
                err = std::max(
                    err, std::abs(static_cast<long double>(expected[k]) - modified[n].fluid[k]));
            }
            scale = std::max(scale, maxNorm(input[n].fluid));
            need(v::admissible(modified[n].geometry, modified[n].fluid, p.eos()),
                "synthetic updated volume not strict");
        }
        if (limited) {
            need(err / scale < 2048 * std::numeric_limits<double>::epsilon(),
                "limited time corrector reference replay mismatch");
        }
    }
}

Element traces(auto const& q, int sign) {
    Element trace{};
    for (int i = 0; i < 9; ++i) {
        int const n = Face::node(0, sign, i);
        for (int t = 0; t < 3; ++t) {
            trace[i * 3 + t] = (*q[t])[n];
        }
    }
    return trace;
}

Fluid physicalFace(Element const& trace, double area, v::Parameters const& p) {
    Fluid integral{};
    for (int i = 0; i < 9; ++i) {
        long double const w = .25L * Space::weights[i / 3] * Space::weights[i % 3] * area;
        for (int t = 0; t < 3; ++t) {
            auto const& n = trace[i * 3 + t];
            auto const f = v::Point(n.geometry, n.fluid, p.eos()).flux(n.geometry, n.fluid, 0);
            for (int k = 0; k < 5; ++k) {
                integral[k] += w * .5L * Time::weights[t] * f[k];
            }
        }
    }
    return integral;
}

void mortar(v::Parameters const& p, bool coarseLeft) {
    // One coarse and four independent fine cells. Deliberately different
    // predictor traces and mixed limited/unlimited volumes, with all
    // subfaces solved by the unchanged production mortar.
    constexpr double h = .5;
    double const sign = coarseLeft ? 1 : -1;
    std::array<Element, 5> u{};
    u[0] = element(-sign * h / 2, h, p, true, 1, 1.4, false, 0);
    for (int i = 1; i < 5; ++i) {
        u[i] = element(sign * h / 4, h / 2, p, true, 1, 1.4, false, .06 * i);
    }
    double dt = stepSize(u[0], h, p);
    for (int i = 1; i < 5; ++i) {
        dt = std::min(dt, stepSize(u[i], h / 2, p));
    }
    std::array<Element, 5> trace{};
    for (int i = 0; i < 5; ++i) {
        fo_ccz4::ElementSolver<3, 3, v::Coupled> solver(p);
        auto const q = solver.advance(u[i], (i == 0 ? 1. : 2.) / h, dt, i % 2 == 0, nullptr);
        trace[i] = traces(q, i == 0 ? int(sign) : -int(sign));
    }
    auto const before = u;
    Face face(p);
    for (int i = 1; i < 5; ++i) {
        if (coarseLeft) {
            face.apply(
                0, i - 1, dt, 1 / h, 2 / h, trace[0], trace[i], &u[0], &u[i], nullptr, nullptr);
        } else {
            face.apply(
                0, i - 1, dt, 2 / h, 1 / h, trace[i], trace[0], &u[i], &u[0], nullptr, nullptr);
        }
    }
    Fluid delta{}, ledger{}, scale{};
    for (int i = 0; i < 5; ++i) {
        double const width = i == 0 ? h : h / 2;
        auto const f = physicalFace(trace[i], width * width, p);
        long double const vol = width * width * width;
        for (int n = 0; n < 27; ++n) {
            for (int k = 0; k < 5; ++k) {
                delta[k] += vol * weight(n) *
                    (static_cast<long double>(u[i][n].fluid[k]) - before[i][n].fluid[k]);
                scale[k] += vol * weight(n) *
                    (std::abs(static_cast<long double>(u[i][n].fluid[k])) +
                        std::abs(static_cast<long double>(before[i][n].fluid[k])));
            }
            need(v::admissible(u[i][n].geometry, u[i][n].fluid, p.eos()),
                "synthetic mixed mortar result not strict");
        }
        for (int k = 0; k < 5; ++k) {
            ledger[k] += (i == 0 ? sign : -sign) * dt * f[k];
        }
    }
    long double maxError = 0;
    for (int k = 0; k < 5; ++k) {
        maxError = std::max(maxError,
            std::abs(delta[k] - ledger[k]) /
                std::max(scale[k], std::numeric_limits<long double>::min()));
    }
    need(
        maxError < 4096 * std::numeric_limits<double>::epsilon(), "mixed mortar conservation lost");
}

void reject(v::Parameters const& p) {
    auto bad = element(0, .5, p, true);
    bad[13].fluid[0] *= 1e6;
    auto const original = bad;
    bool rejected = false;
    try {
        (void) rates(bad, .5, p);
    } catch (std::domain_error const&) {
        rejected = true;
    } catch (std::runtime_error const&) {
        rejected = true;
    }
    need(rejected, "invalid state accepted");
    for (int i = 0; i < 27; ++i) {
        need(original[i].geometry == bad[i].geometry && original[i].fluid == bad[i].fluid,
            "invalid trial mutated input");
    }
}
}    // namespace

namespace {
v::Parameters parameters() {
    v::Parameters p{};
    p.hybrid = true;
    p.gamma = 1.75;
    p.limiter = true;
    p.fixedMetric = false;
    p.gravity.frozenShift = true;
    p.gravity.harmonic = false;
    p.validate();
    return p;
}

TEST(ValenciaFramePath, StationaryStretchedAndShearedCoordinates) {
    stationary(parameters());
}

TEST(ValenciaFramePath, SmoothMeanConsistencyAndBudget) {
    smooth(parameters());
}

TEST(ValenciaFramePath, PredictorGeometryAndUnlimitedUnchanged) {
    fullStep(parameters());
}

TEST(ValenciaFramePath, MixedCoarseFineConservation) {
    auto const p = parameters();
    mortar(p, true);
    mortar(p, false);
}

TEST(ValenciaFramePath, RejectsInvalidRealInput) {
    auto const p = parameters();
    reject(p);
    auto bad = element(0, .5, p, true);
    bad[0].geometry[fo_ccz4::metric(0, 0)] = -1;
    EXPECT_THROW(rates(bad, .5, p), std::domain_error);
    bad = element(0, .5, p, true);
    bad[0].fluid[v::tau] = 0;
    EXPECT_THROW(rates(bad, .5, p), std::domain_error);
    // At rest the real BSk24 density above the last knot is forbidden.
    bad[0].fluid = v::fromPrimitive(bad[0].geometry,
        {.9 * v::maxDensity(), {}, 2 * v::cold(.9 * v::maxDensity()).pressure}, p.eos());
    bad[0].fluid[v::mass] *= 2;
    EXPECT_THROW(rates(bad, .5, p), std::domain_error);
}

// Exact table endpoint representation: real states recover, but a
// rounded virtual coordinate remap can fail the static table bound.
// The flux is evaluated on the already recovered thermodynamics and
// transported conserved components: no extra EOS inversion is needed.
TEST(ValenciaFramePath, CausalTableEndpointVirtualFace) {
    auto const p = parameters();
    auto const eos = p.eos();
    double const density = std::nextafter(v::maxDensity(), 0.);
    double const pressure = v::cold(density).pressure;
    v::State l{}, r{};
    fo_ccz4::AdmData left{}, right{};
    right.spatial = {.1 * .1 + 1.5 * 1.5 + .8 * .8, 1.5 * 2, -.8 * .5, 4, 0, .25};
    l.geometry = fo_ccz4::fromAdm(left);
    r.geometry = fo_ccz4::fromAdm(right);
    l.fluid = v::fromPrimitive(l.geometry, {density, {}, pressure}, eos);
    r.fluid = v::fromPrimitive(r.geometry, {density, {}, pressure}, eos);
    ASSERT_TRUE(v::admissible(l.geometry, l.fluid, eos));
    ASSERT_TRUE(v::admissible(r.geometry, r.fluid, eos));
    v::Point const gl(l.geometry, l.fluid, eos), gr(r.geometry, r.fluid, eos);
    auto const a = fp::local(l.geometry, gl, 0), b = fp::local(r.geometry, gr, 0);
    auto const face = fp::interpolate(a.f, b.f, 1.L / 3);
    auto const virt = fp::faceState(l.fluid, gl, a, face);
    auto const volume = face.volume();
    EXPECT_NEAR(virt.state[v::mass] / volume, l.fluid[v::mass] / a.f.volume(), 1e-18);
    EXPECT_NEAR(virt.state[v::tau] / volume, l.fluid[v::tau] / a.f.volume(), 1e-18);
    EXPECT_EQ(virt.flux[v::mass], 0);
    EXPECT_EQ(virt.flux[v::tau], 0);
    EXPECT_NEAR(virt.flux[0], face.alpha * volume * pressure, 1e-16);
    // Static Eulerian fluid: lambda_pm = +/- alpha c_s/n.
    auto const c = v::cold(gl.primitive.rho);
    auto const cs = std::sqrt(c.derivative / (1 + c.epsilon + c.pressure / gl.primitive.rho));
    EXPECT_NEAR(virt.lower, -face.alpha * cs / face.C[0][0], 1e-11);
    EXPECT_NEAR(virt.upper, face.alpha * cs / face.C[0][0], 1e-11);
    auto const numerical = fp::commonFlux(l.fluid, r.fluid, gl, gr, a, b, 0, 1.L / 3);
    for (auto value : numerical.flux) {
        EXPECT_TRUE(std::isfinite(value));
    }
    EXPECT_EQ(numerical.leftSource[v::mass], 0);
    EXPECT_EQ(numerical.rightSource[v::mass], 0);
}

}    // namespace
