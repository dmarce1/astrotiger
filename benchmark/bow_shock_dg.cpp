// Modal P1 DG on a spherical forebody. SIMD lanes are Gauss points.
#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "bow_shock_sensor.hpp"
#include "euler_state.hpp"

namespace {
namespace sx = std::experimental;
using V = sx::fixed_size_simd<double, 4>;
using State = EulerStateHLLC<double, 3>;
using Gas = EulerStateHLLC<V, 3>;
using Vec = std::array<double, 3>;
using Pack = std::array<V, 3>;
using Poly = std::array<State, 4>;    // mean, angular slopes, radial slope
constexpr double gauss = 0.57735026918962576451;
constexpr double pin = 0.0015, extent = 1.25, angle = std::numbers::pi / 3;
V const a([](auto l) { return l < 2 ? -gauss : gauss; });
V const b([](auto l) { return l % 2 ? gauss : -gauss; });

template <class T>
T dot3(std::array<T, 3> const& x, std::array<T, 3> const& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}
template <class T>
std::array<T, 3> cross3(std::array<T, 3> const& x, std::array<T, 3> const& y) {
    return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
Vec unit(Vec const& v) {
    return (1 / std::sqrt(dot3(v, v))) * v;
}
Pack pack(Vec const& v) {
    return {V(v[0]), V(v[1]), V(v[2])};
}
double sum(V const& x) {
    return sx::reduce(x);
}
State incoming(double rho) {
    State u;
    u[0] = -rho;
    u[3] = rho;
    u[4] = 0.5 * rho + pin * State::kInverseGammaMinusOne;
    u[5] = State::entropyTracer(pin * State::kInverseGammaMinusOne);
    return u;
}
Gas exact(Pack const& x, double t, double amplitude) {
    Gas u;
    V const rho = 1 + amplitude * sx::sin(2 * std::numbers::pi * (x[0] + t));
    u[0] = -rho;
    u[3] = rho;
    u[4] = 0.5 * rho + pin * State::kInverseGammaMinusOne;
    u[5] = State::entropyTracer(pin * State::kInverseGammaMinusOne);
    return u;
}

struct Rotation {
    Pack h;
    V area;
    void set(Pack const& s) {
        area = sx::sqrt(dot3(s, s));
        h = (1 / area) * s;
        h[0] += 1;
        h = (1 / sx::sqrt(dot3(h, h))) * h;
    }
    void apply(Gas& u) const {
        V const t = 2 * (h[0] * u[0] + h[1] * u[1] + h[2] * u[2]);
        for (int d = 0; d < 3; ++d)
            u[d] = t * h[d] - u[d];
    }
    Gas flux(Gas l, Gas r, bool transverse, bool wall) const {
        apply(r);
        if (wall) {
            l = r;
            l[0] = -r[0];
        } else
            apply(l);
#ifdef ORIGINAL_HLLC
        (void) transverse;
        Gas f = solveRiemannProblem(l, r, 0);
#else
        Gas f = solveRiemannProblem(l, r, 0, transverse);
#endif
        if (wall)
            for (int f0 = 1; f0 < 6; ++f0)
                f[f0] = 0;
        apply(f);
        return f;
    }
};

// Angular coefficients in the radial pressure bound. Both profiles
// use one set per stage for all columns. See bow_shock_shaped.md.
struct PressureProfile {
    double band = 12., flank = 6., nose = 1.;

    static PressureProfile shaped(double level, bool tail) {
        // First ramp the bound up, then apply a pulse with zero endpoints.
        double const weight = tail ? level * (1 - level) : 1 - level;
        return {14.0 + weight * (tail ? 10.0 : 159.0),
            7.0 + weight * (tail ? 0.0 : 97.0),
            2.0 + weight * (tail ? 26.0 : -113.0)};
    }
};

// Shock treatment for the body-fitted forebody. See bow_shock_directional.md.
// Compare pressures at the inner and outer ends of this radial column.
struct ColumnWeights {
    double slope = 1.;
    double nose = 1.;
    double angular = 0.;
    double radial = 0.;
    double angularViscosity = 0.;
    double contact = 0.;
    double radialPressure = 1.;

    void set(double nx, double inner, double outer, bool relaxed = false,
        bool oblique = false, double level = 0., PressureProfile const &profile = {}) {
        double const compression = std::clamp(2 - 2 * outer / inner, 0., 1.);
        double const nx2 = nx * nx;
        double const z = 16 * (1 - nx2);
        double const alignment = 1 / (1 + z * z);
        slope = 1 - compression * (1 - alignment);
        angular = nx2 * nx2 * compression;
        double const s = 1 - nx2;
        // Rebalance the radial pressure bound between the nose and flanks.
        // Reuse the alignment taper at the nose. The extra freedom on the
        // flanks increases from zero at 30 degrees to full at 45.
        radialPressure = 0.5 + 0.5 * slope;
        if (oblique) {
            double const f = std::clamp(4 * s - 1., 0., 1.);
            double const flank = compression * f;
            radialPressure += 0.25 * flank;
            radialPressure -= 0.125 * (alignment * compression);
            // The settled and shaped options share the same angular basis.
            if (level > 0.) {
                double const band = 4 * f * (1 - f);
                radialPressure += (level * compression / 8192) *
                    (profile.band * band - (profile.flank * f + profile.nose * alignment));
            }
        }
        if (!relaxed) {
            radial = 0.25 * compression * s;
            angularViscosity = 0.75 * angular;
            return;
        }
        // On the flanks, return to the tighter transverse velocity bound
        // and switch on radial diffusion over the same 45–60 degree band.
        // See bow_shock_relaxation.md for the pressure and angular weights.
        nose = std::clamp(3 - 4 * s, 0., 1.);
        double const flank = 1 - nose;
        // The angular mass correction has a broader taper than the
        // jump penalty on the full state.
        contact = 1.5 * compression * nx2;
        radial = 0.5 * compression * s * flank;
        double const axial = nx2 * nx2 * nx2;
        double const blend = axial + (1 - axial) * flank;
        angularViscosity = 0.75 * angular * blend;
    }
};

// X = r q(xi,eta), q bilinear. Angular metric factors only depend on
// the column. Each of the two side normals is constant on its face.
struct Column {
    Pack q, metric[3], edge[2];
    Rotation lo[3];
    Vec normal;
    double integral, mu, nu, aa, ab, bb;
    ColumnWeights weights;
    void init(Vec x00, Vec x10, Vec x01, Vec x11) {
        Pack const q0 = pack(x00), da = pack(0.5 * (x10 - x00)), db = pack(0.5 * (x01 - x00));
        Pack const dab = pack(0.25 * (x11 - x10 - x01 + x00));
        auto map = [&](V s, V t) {
            return q0 + (1 + s) * da + (1 + t) * db + ((1 + s) * (1 + t)) * dab;
        };
        q = map(a, b);
        edge[0] = map(V(-1), a);
        edge[1] = map(b, V(-1));
        Pack const qa = da + (1 + b) * dab, qb = db + (1 + a) * dab;
        metric[0] = cross3(qb, q);
        metric[1] = cross3(q, qa);
        metric[2] = cross3(qa, qb);
        lo[0].set(cross3(db, q0));
        lo[1].set(cross3(q0, da));
        lo[2].set(metric[2]);
        for (int d = 0; d < 3; ++d)
            normal[d] = sum(metric[2][d]);
        normal = unit(normal);
        V const jac = dot3(q, metric[2]);
        if (!(sx::hmin(jac) > 0))
            throw std::runtime_error("invalid Jacobian");
        integral = sum(jac);
        mu = sum(a * jac) / integral;
        nu = sum(b * jac) / integral;
        double const xx = 1. / 3 - mu * mu, yy = 1. / 3 - nu * nu,
                     xy = sum(a * b * jac) / integral - mu * nu;
        double const idet = 1 / (xx * yy - xy * xy);
        aa = yy * idet;
        ab = -xy * idet;
        bb = xx * idet;
    }
};
struct Layer {
    double r, h, mu, inv, integral;
    void init(double radius, double half) {
        r = radius;
        h = half;
        double const m = r * r + h * h / 3;
        integral = 2 * h * m;
        mu = 2 * r * h / (3 * m);
        inv = 1 / ((r * r / 3 + h * h / 5) / m - mu * mu);
    }
};

inline Gas evaluate(Poly const& u, Column const& c, Layer const& l, Pack const& p) {
    Gas v;
    V const x = p[0] - c.mu, y = p[1] - c.nu, z = p[2] - l.mu;
    for (int f = 0; f < 6; ++f)
        v[f] = u[0][f] + x * u[1][f] + y * u[2][f] + z * u[3][f];
    return v;
}
// Subtract the Jacobian-weighted mean from the three raw moment
// integrals. The centered angular mass block and radial variance
// decouple because J = h r^2 q dot (q_xi cross q_eta).
inline void inverse(Poly& m, Column const& c, Layer const& l) {
    double const w = 1 / (c.integral * l.integral);
    for (int f = 0; f < 6; ++f) {
        double const x = m[1][f] - c.mu * m[0][f], y = m[2][f] - c.nu * m[0][f];
        m[1][f] = w * (c.aa * x + c.ab * y);
        m[2][f] = w * (c.ab * x + c.bb * y);
        m[3][f] = w * l.inv * (m[3][f] - l.mu * m[0][f]);
        m[0][f] *= w;
    }
}
inline void volume(Poly& m, Poly const& u, Column const& c, Layer const& l) {
    m = {};
    for (double z : {-gauss, gauss}) {
        double const r = l.r + l.h * z;
        Gas const g = evaluate(u, c, l, {a, b, V(z)});
        V const irho = 1 / g[3], p = g.getPressure(irho);
        for (int d = 0; d < 3; ++d) {
            Pack const& s = c.metric[d];
            V const w(d == 2 ? r * r : r * l.h);
            V const speed = w * irho * (g[0] * s[0] + g[1] * s[1] + g[2] * s[2]);
            for (int f = 0; f < 3; ++f)
                m[d + 1][f] += sum(speed * g[f] + (w * p) * s[f]);
            m[d + 1][3] += sum(speed * g[3]);
            m[d + 1][4] += sum(speed * (g[4] + p));
            m[d + 1][5] += sum(speed * g[5]);
        }
    }
}
// Bound the three directional half-cell variations with two one-sided
// mean differences, then rescale all slopes together for admissibility.
inline double minmod(double x, double dl, double dr, double bound) {
    if (x > 0)
        return std::max(0., std::min(x, bound * std::min(dl, dr)));
    return std::min(0., std::max(x, bound * std::max(dl, dr)));
}
inline bool admissible(State const& u) {
    return u[3] > 0 && u[5] > 0 && u[4] > 0 &&
        u.energyResidual(1 / u[3]) > bowPressureSwitch(getOptions()) * u[4];
}
// Coarse slope increments can turn a tiny reflection error into a flux jump.
constexpr int cornerBisections = 36;
constexpr double cornerIncrement = 1. / (1ULL << cornerBisections);

// Measure a forward Euler residual against the new mean, even on the
// averaged RK stage. A relative change of 1/32 gives half strength.
inline double dampingWeight(State const& mean, State const& rhs, double dt) {
    // Linearize thermal energy in the direction of the stage RHS.
    // The pressure ratio cancels gamma - 1 for an admissible mean.
    double const invRho = 1 / mean[3];
    double thermalRate = rhs[4];
    for (int d = 0; d < 3; ++d) {
        double const v = invRho * mean[d];
        thermalRate -= v * (rhs[d] - 0.5 * v * rhs[3]);
    }
    double const z = 32 * (dt * thermalRate) / mean.energyResidual(invRho);
    if (std::abs(z) > 1) {
        double const inv = 1 / z;
        return 1 / (1 + inv * inv);
    }
    double const z2 = z * z;
    return z2 / (1 + z2);
}

struct SlopeBounds {
    double velocity = 0.5;
    double density = 0.5;
    double radialPressure = 0.5;
    double axialVelocity = velocity;    // Streamwise component, along x.
};
// Empirical values for the body-fitted sphere. See bow_shock_bounds.md.
constexpr SlopeBounds fieldBounds{2. / 3, 9. / 16, 1.};

inline int limit(
    Poly& u, Column const& c, Layer const& l, std::array<int, 3> const& s, bool skipMinmod,
    State const& rhs, double dt, SlopeBounds const &bounds = {},
    double angularViscosity = 0.) {
    if (!skipMinmod) {
        // Freeze the velocity at the mean so a density slope can carry its
        // momentum and kinetic energy without creating a pressure slope.
        State::PrimitiveJumps const basis(u[0]);
        // During a pressure transient, attenuate angular slopes before
        // checking corners. Keep the radial slope and mean intact.
        double const retain = angularViscosity > 0. ?
            1. - angularViscosity * dampingWeight(u[0], rhs, dt) : 1.;
        for (int d = 0; d < 3; ++d) {
            State const left = basis.decompose(u[0] - (&u)[-s[d]][0]);
            State const right = basis.decompose((&u)[s[d]][0] - u[0]);
            State slope = basis.decompose(u[d + 1]);
            for (int f = 0; f < 3; ++f)
                slope[f] = minmod(slope[f], left[f], right[f],
                    f == 0 ? bounds.axialVelocity : bounds.velocity);
            slope[3] = minmod(slope[3], left[3], right[3], bounds.density);
            // Only the radial pressure slope gets the wider shock bound.
            double const pressure = d == 2 ? bounds.radialPressure : 0.5;
            slope[4] = minmod(slope[4], left[4], right[4], pressure);
            slope[5] = minmod(slope[5], left[5], right[5], 0.5);
            u[d + 1] = basis.recompose(slope);
            if (retain != 1. && d < 2)
                u[d + 1] = retain * u[d + 1];
        }
    }
    // Convex admissible set and affine polynomials: eight corners suffice.
    double theta = 1;
    for (int side : {-1, 1}) {
        Gas const v = evaluate(u, c, l, {a / gauss, b / gauss, V(side)});
        V const m2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        auto const ok = v[3] > 0 && v[5] > 0 && v[4] > 0 &&
            2 * (1 - bowPressureSwitch(getOptions())) * v[4] * v[3] > m2;
        if (!sx::all_of(ok))
            for (int q = 0; q < 4; ++q)
                if (!ok[q]) {
                    State diff;
                    for (int f = 0; f < 6; ++f)
                        diff[f] = v[f][q] - u[0][f];
                    // Use the same bisection interval for every corner. Reusing theta
                    // as the upper bound makes the result depend on the lane order.
                    double low = 0, high = 1;
                    for (int j = 0; j < cornerBisections; ++j) {
                        double const t = 0.5 * (low + high);
                        if (admissible(u[0] + t * diff))
                            low = t;
                        else
                            high = t;
                    }
                    theta = std::min(theta, low);
                }
    }
    if (theta == 1)
        return 0;
    // Dampen evolving limited cells, retaining the plain guard at rest.
    theta -= (1. / 64) * dampingWeight(u[0], rhs, dt) * theta * (1 - theta);
    // Reconstructing scaled slopes rounds differently from the line search.
    // Leave one increment inside the admissible interval.
    theta = std::max(0., theta - cornerIncrement);
    for (int d = 1; d < 4; ++d)
        u[d] = theta * u[d];
    return 1;
}

// Limit the additional slope freedom near oblique parts of the shock.
// The column normal is a unit vector and the inflow is along the x axis.
SlopeBounds taperedBounds(ColumnWeights const &weights, bool relaxed = false) {
    double const w = weights.slope, a = weights.angular;
    if (relaxed) {
        // Allow more transverse slope around the nose. Restore three
        // quarters of this additional freedom along the incident stream.
        double const transverse = w + (1 - w) * weights.nose;
        double const axial = w + (1 - w) * 0.75 * weights.nose;
        double const extra = w * a / 48;
        return {0.5 + transverse / 6 + extra, 0.5 + w * (1 - 0.5 * a) / 16,
            weights.radialPressure, 0.5 + axial / 6 + extra};
    }
    // Near the compressed nose, allow more velocity slope while
    // tightening density back to the uniform primitive bound.
    return {0.5 + w / 6 + w * a / 24, 0.5 + w * (1 - a) / 16, weights.radialPressure};
}

// Face viscosity uses a single speed for all four Gauss points.
// Total velocity lets a fast radial stream damp transverse trace jumps.
double signalSpeedSquared(State const &g, double pressure) {
    double const ir = 1. / g[3];
    double const c2 = State::kGamma * pressure * ir;
    return c2 + (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]) * ir * ir;
}

double addViscosity(
    Gas &flux, Gas const &left, Gas const &right, double speed2Left, double speed2Right,
    double weight) {
    double const halfSpeed = 0.5 * std::sqrt(std::max(speed2Left, speed2Right));
    double const diffusion = weight * halfSpeed;
    for (int j = 0; j < 6; ++j)
        flux[j] += diffusion * (left[j] - right[j]);
    return halfSpeed;
}

// Couple extra angular mass transport to the mean momenta so that the
// contact term leaves both thermal energy rates unchanged. The separate
// pressure term converts the original energy jump into an enthalpy jump.
// See bow_shock_selective.md for the derivation and measured limits.
void angularCorrection(Gas &flux, Gas const &left, Gas const &right, State const &meanL,
    State const &meanR, double halfSpeed, double contact, double weight, double projection = 0.) {
    V const pL = left.getPressure(), pR = right.getPressure();
    V mass = (halfSpeed * contact) * (left[3] - right[3]);
    if (projection != 0.) {
        // Near the axis, remove the pressure response that the two
        // viscosity terms would induce in the linearized entropy mode.
        // See bow_shock_projected.md for the linearization and taper.
        V const sound2 = State::kGamma * (pL + pR) / (left[3] + right[3]);
        double const acoustic = contact - (State::kGamma - 1) * weight;
        mass -= halfSpeed * acoustic * ((pL - pR) / sound2) * (weight / 0.75) * projection;
    }
    double product = 0.;
    for (int j = 0; j < 3; ++j) {
        double const vL = meanL[j] / meanL[3], vR = meanR[j] / meanR[3];
        flux[j] += 0.5 * (vL + vR) * mass;
        product += vL * vR;
    }
    flux[3] += mass;
    flux[4] += 0.5 * product * mass;
    flux[4] += (halfSpeed * weight) * (pL - pR);
}

// A steady-flow continuation. In units of the incident density and
// one flow time, track the largest completed RK density update rate.
// Use the same coefficient throughout both stages and on both sides
// of every face. Continue once started even if the residual rebounds.
struct Startup {
    static constexpr double settlingRate = 0.0035;
    static constexpr double shapedRate = 1. / 64;
    double fraction = 0.;

    void finishStep(double change, double dt, double rate = 0.4, bool shaped = false) {
        if (fraction > 0. || change <= rate * dt)
            fraction = shaped ? std::min(2., fraction + 0.5 * dt) : std::min(1., fraction + dt);
    }

    double projection() const {
        // The shaped option has two consecutive smooth ramps.
        double const y = fraction > 1. ? fraction - 1. : fraction;
        return y * y * (3. - 2. * y);
    }
};

// Supply the missing acoustic diffusion with pressure and normal
// velocity jumps. Use the average mean velocity for the work term.
// See bow_shock_acoustic_startup.md for the linearization.
void acousticPenalty(Gas &flux, Gas const &left, Gas const &right, State const &meanL,
    State const &meanR, Rotation const &rot, double k) {
    flux[4] += (k / (State::kGamma - 1.)) * (left.getPressure() - right.getPressure());
    Pack normal = (2 * rot.h[0]) * rot.h;
    normal[0] -= 1.;
    V jump = 0.;
    for (int j = 0; j < 3; ++j)
        jump += normal[j] * (left[j] * right[3] - right[j] * left[3]);
    V const v = (2 * k) * jump / (left[3] + right[3]);
    for (int j = 0; j < 3; ++j) {
        V const delta = v * normal[j];
        flux[j] += delta;
        flux[4] += 0.5 * (meanL[j] / meanL[3] + meanR[j] / meanR[3]) * delta;
    }
}

void checkCorners() {
    ColumnWeights weights;
    weights.set(0.5, 1., 1.);
    if (weights.slope != 1. || weights.angular != 0. || weights.radial != 0.)
        throw std::runtime_error("viscosity on a constant-pressure column");
    auto const smooth = taperedBounds(weights);
    if (smooth.velocity != fieldBounds.velocity || smooth.density != fieldBounds.density ||
        smooth.radialPressure != fieldBounds.radialPressure)
        throw std::runtime_error("incorrect smooth bounds");
    weights.set(1., 2., 1.);
    auto const nose = taperedBounds(weights);
    if (weights.angular != 1. || weights.radial != 0.)
        throw std::runtime_error("missing nose viscosity");
    weights.set(0., 2., 1.);
    auto const flank = taperedBounds(weights);
    if (weights.radial != 0.25 || weights.angular != 0.)
        throw std::runtime_error("incorrect flank viscosity");
    weights.set(0.5, 4., 3.);
    if (weights.radial != 3. / 32 || weights.angular != 1. / 32)
        throw std::runtime_error("incorrect pressure response");
    if (nose.velocity != fieldBounds.velocity + 1. / 24 || nose.density != 0.5 ||
        nose.radialPressure != fieldBounds.radialPressure ||
        flank.radialPressure != 0.5 + 0.5 / 257)
        throw std::runtime_error("incorrect slope taper");
    weights.set(0.625, 1., 1., true);
    auto const constant = taperedBounds(weights, true);
    if (weights.angularViscosity != 0. || weights.radial != 0. || weights.contact != 0. ||
        constant.velocity != fieldBounds.velocity ||
        constant.axialVelocity != fieldBounds.velocity ||
        constant.density != fieldBounds.density || constant.radialPressure != 1.)
        throw std::runtime_error("incorrect constant-pressure limit");
    weights.set(1., 2., 1., true);
    auto const axis = taperedBounds(weights, true);
    if (weights.radial != 0. || weights.angularViscosity != 0.75 ||
        axis.velocity != fieldBounds.velocity + 1. / 48 ||
        axis.axialVelocity != axis.velocity || axis.density != 0.53125)
        throw std::runtime_error("incorrect axial limit");
    weights.set(0.625, 2., 1., true);
    auto const oblique = taperedBounds(weights, true);
    double const s = 1 - 0.625 * 0.625;
    double const blend = 4 * s - 2;
    if (weights.radial != 0.5 * s * blend ||
        oblique.velocity != 0.5 + (weights.slope + (1 - weights.slope) * (1 - blend)) / 6 +
                weights.slope * weights.angular / 48 ||
        !(oblique.velocity > oblique.axialVelocity && oblique.axialVelocity > 0.5))
        throw std::runtime_error("incorrect oblique bounds");
    ColumnWeights check;
    // Exercise the two endpoints and a partially compressed flank.
    check.set(1., 2., 1., true, true);
    if (taperedBounds(check, true).radialPressure != axis.radialPressure - 0.125)
        throw std::runtime_error("incorrect axial pressure reduction");
    check.set(0.5, 1., 1., true, true);
    if (taperedBounds(check, true).radialPressure != 1.)
        throw std::runtime_error("oblique pressure gain at constant pressure");
    for (double nx : {0.5, 0.75}) {
        check.set(nx, 4., 3., true);
        auto const before = taperedBounds(check, true);
        check.set(nx, 4., 3., true, true);
        auto const after = taperedBounds(check, true);
        double const den = nx == 0.5 ? 145. : 50.;
        double const gain = 0.25 * 0.5 * (nx == 0.5 ? 1. : 0.75);
        if (after.radialPressure != before.radialPressure + gain - 0.125 * (0.5 / den) ||
            after.velocity != before.velocity || after.axialVelocity != before.axialVelocity ||
            after.density != before.density)
            throw std::runtime_error("incorrect oblique pressure gain");
    }
    State const stream = incoming(1.);
    if (signalSpeedSquared(stream, pin) != 1. + State::kGamma * pin)
        throw std::runtime_error("incorrect viscosity speed");
    Gas left{}, right{}, flux{}, reverse{};
    for (int j = 0; j < 6; ++j) {
        left[j] = double(j + 1) * a;
        right[j] = double(j + 1) * b;
    }
    addViscosity(flux, left, right, 1., 4., 0.75);
    addViscosity(reverse, right, left, 4., 1., 0.75);
    for (int j = 0; j < 6; ++j)
        if (!sx::all_of(flux[j] == 0.75 * (left[j] - right[j]) && flux[j] == -reverse[j]))
            throw std::runtime_error("incorrect directional viscosity");

    // Check mean thermal energy under mass transport and a separate pressure jump.
    State const ml = incoming(1.), mr = incoming(2.);
    State probe = ml;
    probe[0] = 0.5;
    probe[1] = 0.25;
    Gas l{}, r{}, forward{}, backward{};
    for (int f = 0; f < 6; ++f) {
        l[f] = ml[f];
        r[f] = mr[f];
    }
    angularCorrection(forward, l, r, probe, mr, 0.5, 1., 0.);
    angularCorrection(backward, r, l, mr, probe, 0.5, 1., 0.);
    if (!sx::all_of(forward[3] == -0.5 && forward[5] == 0.))
        throw std::runtime_error("incorrect angular mass diffusion");
    for (int f = 0; f < 6; ++f)
        if (!sx::all_of(forward[f] == -backward[f]))
            throw std::runtime_error("asymmetric angular correction");
    for (State const &g : {probe, mr}) {
        V energyRate = forward[4];
        for (int j = 0; j < 3; ++j) {
            double const v = g[j] / g[3];
            energyRate -= v * (forward[j] - 0.5 * v * forward[3]);
        }
        if (!sx::all_of(energyRate == 0.))
            throw std::runtime_error("contact diffusion changed internal energy");
    }
    r = l;
    r[4] += 0.75;
    Gas thermal{};
    angularCorrection(thermal, l, r, ml, ml, 0.5, 1., 0.5);
    if (!sx::all_of(sx::abs(thermal[4] + 0.125) < 1e-14 && thermal[3] == 0.))
        throw std::runtime_error("incorrect pressure correction");
    if (weights.contact != 1.5 * 0.625 * 0.625)
        throw std::runtime_error("incorrect selective bounds");

    // Check the contact strength for a pressure jump at fixed density
    // using both viscosity terms at full projection. Both velocities
    // are identical here, so the mean kinetic coupling is exact.
    Gas coupled{}, swapped{};
    double const d = 0.75;
    addViscosity(coupled, l, r, 1., 1., d);
    angularCorrection(coupled, l, r, ml, ml, 0.5, 1.5, d, 1.);
    addViscosity(swapped, r, l, 1., 1., d);
    angularCorrection(swapped, r, l, ml, ml, 0.5, 1.5, d, 1.);
    V const sound2 = State::kGamma * (l.getPressure() + r.getPressure()) / (l[3] + r[3]);
    V const pressureFlux = (State::kGamma - 1) * (coupled[4] + coupled[0] + 0.5 * coupled[3]);
    V const residual = coupled[3] - pressureFlux / sound2 +
        0.5 * (1.5 + d) * ((l.getPressure() - r.getPressure()) / sound2);
    if (!sx::all_of(sx::abs(residual) < 1e-14))
        throw std::runtime_error("incorrect angular entropy projection");
    for (int f = 0; f < 6; ++f)
        if (!sx::all_of(coupled[f] == -swapped[f]))
            throw std::runtime_error("asymmetric projected correction");

    Startup ramp;
    ramp.finishStep(1., 0.125);
    if (ramp.projection() != 0.)
        throw std::runtime_error("early continuation");
    for (int i = 0; i < 4; ++i)
        ramp.finishStep(i == 0 ? 0. : 1., 1.0 / 8.);
    if (ramp.projection() != 0.5)
        throw std::runtime_error("interrupted continuation");
    ramp.finishStep(1., 1.0);
    if (ramp.projection() != 1.)
        throw std::runtime_error("missing settled projection");

    Startup late;
    late.finishStep(0.125, 0.25, Startup::settlingRate);
    if (late.projection() != 0.)
        throw std::runtime_error("premature pressure adjustment");
    late.finishStep(0.5 * Startup::settlingRate, 0.5, Startup::settlingRate);
    if (late.projection() != 0.5)
        throw std::runtime_error("incorrect pressure ramp");
    for (double nx : {1., 0.75, 0.5}) {
        check.set(nx, 1., 1., true, true, 1.);
        if (check.radialPressure != 1.)
            throw std::runtime_error("settling correction without compression");
        check.set(nx, 4., 3., true, true);
        double const initial = check.radialPressure;
        check.set(nx, 4., 3., true, true, 1.);
        double const delta = (0.5 / 8192) *
            (nx == 1. ? -1. : (nx == 0.75 ? 4.5 - 1. / 50. : -6. - 1. / 145.));
        if (std::abs(check.radialPressure - initial - delta) > 2e-16)
            throw std::runtime_error("incorrect settled pressure bound");
        check.set(nx, 4., 3., true, true, late.projection());
        if (std::abs(check.radialPressure - initial - 0.5 * delta) > 2e-16)
            throw std::runtime_error("incorrect partial pressure bound");
    }

    Startup shaped;
    shaped.finishStep(1., 1., Startup::shapedRate, true);
    if (shaped.projection() != 0.)
        throw std::runtime_error("premature shaped ramp");
    for (int i = 1; i <= 5; ++i) {
        shaped.finishStep(i == 1 ? Startup::shapedRate : 1., 1., Startup::shapedRate, true);
        if (shaped.fraction != std::min(2., i * 0.5) ||
            shaped.projection() != (i == 1 || i == 3 ? 0.5 : 1.))
            throw std::runtime_error("incorrect shaped ramp");
    }
    struct Expected {
        double level;
        bool tail;
        PressureProfile values;
    };
    for (auto const &[level, tail, expected] : {
        Expected{0.0, false, {173.0, 104.0, -111.0}},
        Expected{0.25, false, {133.25, 79.75, -82.75}},
        Expected{0.5, false, {93.5, 55.5, -54.5}},
        Expected{1.0, false, {14.0, 7.0, 2.0}},
        Expected{0.0, true, {14.0, 7.0, 2.0}},
        Expected{0.25, true, {15.875, 7.0, 6.875}},
        Expected{0.5, true, {16.5, 7.0, 8.5}},
        Expected{1.0, true, {14.0, 7.0, 2.0}}}) {
        auto const profile = PressureProfile::shaped(level, tail);
        if (profile.band != expected.band || profile.flank != expected.flank ||
            profile.nose != expected.nose)
            throw std::runtime_error("incorrect shaped profile");
        double const scale = tail ? 1. : level;
        for (double nx : {1., 0.75, 0.5}) {
            check.set(nx, 1., 1., true, true, scale, profile);
            if (check.radialPressure != 1.)
                throw std::runtime_error("shaped pressure change without compression");
            check.set(nx, 4., 3., true, true);
            double const initial = check.radialPressure;
            check.set(nx, 4., 3., true, true, scale, profile);
            double const delta = (0.5 * scale / 8192) * (nx == 1. ? -expected.nose :
                (nx == 0.75 ? 0.75 * (expected.band - expected.flank) - expected.nose / 50 :
                    -expected.flank - expected.nose / 145));
            if (std::abs(check.radialPressure - initial - delta) > 2e-16)
                throw std::runtime_error("incorrect shaped pressure bound");
        }
    }

    Rotation rot;
    rot.h = {V(1.), V(0.), V(0.)};
    Gas momentum{}, opposite{};
    Gas moving = l;
    moving[0] = 1.;
    acousticPenalty(momentum, moving, l, probe, ml, rot, 0.5);
    acousticPenalty(opposite, l, moving, ml, probe, rot, 0.5);
    for (int f = 0; f < 6; ++f)
        if (!sx::all_of(momentum[f] == -opposite[f]))
            throw std::runtime_error("asymmetric acoustic penalty");
    if (!sx::all_of(momentum[0] == 1. && momentum[1] == 0. && momentum[2] == 0. &&
            momentum[3] == 0. && momentum[4] == -0.25 && momentum[5] == 0.))
        throw std::runtime_error("incorrect normal momentum or work");

    for (double blend : {0., 0.5, 1.}) {
        Gas f{};
        addViscosity(f, l, r, 1., 1., d);
        angularCorrection(f, l, r, ml, ml, 0.5, 1.5, d, blend);
        acousticPenalty(f, l, r, ml, ml, rot, 0.5 * (1. - blend));
        V const dp = (State::kGamma - 1) * (f[4] + f[0] + 0.5 * f[3]);
        V const defect = f[3] - dp / sound2 +
            0.5 * (1.5 + d) * ((l.getPressure() - r.getPressure()) / sound2);
        if (!sx::all_of(sx::abs(defect) < 1e-14))
            throw std::runtime_error("incorrect acoustic entropy response");
    }

    // At half weight the projection removes half the pressure response.
    Gas tapered{};
    angularCorrection(tapered, l, r, ml, ml, 0.5, 0.75, 0.375, 1.);
    if (!sx::all_of(sx::abs(tapered[3] * sound2 - 0.0625) < 1e-14))
        throw std::runtime_error("incorrect angular projection taper");

    // A half-strength nose weight scales only the acoustic subtraction.
    Gas partial{};
    weights.set(std::sqrt(0.375), 2., 1., true);
    angularCorrection(partial, l, r, ml, ml, 0.5, 1.5, d, weights.nose);
    if (!sx::all_of(sx::abs(partial[3] * sound2 - 0.125) < 1e-14) ||
        !sx::all_of(sx::abs(partial[4] - 0.5 * partial[3] -
            0.5 * d * (l.getPressure() - r.getPressure())) < 1e-14))
        throw std::runtime_error("incorrect projection at half focus");

    // Reflect a tracer with two failing corners. The common scale bounds
    // 1/2 and 2/3 are encountered in opposite orders.
    for (double sign : {-1., 1.}) {
        Poly u{};
        u[0][3] = u[0][4] = u[0][5] = 1;
        u[1][5] = sign * 0.25;
        u[2][5] = 0.75;
        u[3][5] = 1;
        auto const original = u;
        State rhs;
        rhs[4] = sign / 8;
        limit(u, Column{}, Layer{}, {}, true, rhs, 0.25);
        // Half damping at half scale removes 1/512.
        // The strict bound and reconstruction cost one increment each.
        constexpr double scale = 0.5 - 1. / 512 - 2 * cornerIncrement;
        for (int m = 0; m < 4; ++m)
            if (u[m] != (m == 0 ? 1. : scale) * original[m])
                throw std::runtime_error("incorrect reflected corner bound");

        u = original;
        limit(u, Column{}, Layer{}, {}, true, State{}, 0.25);
        if (u[0] != original[0] || u[3][5] != 0.5 - 2 * cornerIncrement)
            throw std::runtime_error("damping a stationary cell");

        // A translating constant-pressure contact has no thermal residual.
        State contact = u[0], rate;
        contact[0] = sign;
        rate[3] = 0.25;
        rate[0] = sign * rate[3];
        rate[4] = 0.5 * rate[3];
        if (dampingWeight(contact, rate, 0.25) != 0)
            throw std::runtime_error("damping a constant-pressure contact");

        // Limit a density overshoot between moving constant-pressure
        // neighbors. The initially missing momentum and energy slopes
        // must follow the clipped density slope.
        std::array<Poly, 3> cells{};
        cells[0][0] = contact - 2 * rate;
        cells[2][0] = contact + 2 * rate;
        Poly &center = cells[1];
        center[0] = contact;
        center[1][3] = 0.375;
        if (limit(center, Column{}, Layer{}, {1, 0, 0}, false, State{}, 0.25) ||
            center[0] != contact || center[1] != rate || center[2] != State{} ||
            center[3] != State{})
            throw std::runtime_error("incorrect translating contact slopes");

        center[1] = {};
        center[1][3] = 0.5;
        if (limit(center, Column{}, Layer{}, {1, 0, 0}, false, State{}, 0.25, fieldBounds) ||
            center[0] != contact || center[1] != (9. / 8) * rate ||
            center[2] != State{} || center[3] != State{})
            throw std::runtime_error("incorrect field-limited contact slopes");

        // At rest the primitive velocity and thermal increments are
        // just the momentum and energy increments. Exercise both signs.
        for (int axis : {0, 1, 2}) {
            cells = {};
            center[0] = original[0];
            State step;
            step[0] = step[4] = step[5] = sign / 8;
            cells[0][0] = center[0] - step;
            cells[2][0] = center[0] + step;
            center[axis + 1] = 2 * step;
            std::array<int, 3> strides{};
            strides[axis] = 1;
            State expected;
            expected[0] = step[0] * (2. / 3);
            expected[4] = step[4] * (axis == 2 ? 1. : 0.5);
            expected[5] = step[5] * 0.5;
            if (limit(center, Column{}, Layer{}, strides, false, State{}, 0.25, fieldBounds) ||
                center[0] != original[0] || center[axis + 1] != expected)
                throw std::runtime_error("incorrect primitive slope bounds");

            // At half activation the maximum angular weight retains 5/8.
            for (double activation : {0., 1.}) {
                center[axis + 1] = 2 * step;
                double const keep = axis == 2 ? 1. : 1. - activation * 0.375;
                if (limit(center, Column{}, Layer{}, strides, false, activation * rhs,
                        0.25, fieldBounds, 0.75) ||
                    center[0] != original[0] || center[axis + 1] != keep * expected)
                    throw std::runtime_error("incorrect angular slope attenuation");
            }
        }

        // Straddle an old 16-bit grid boundary with nearly reflected states.
        double const bound = std::sqrt(1 - bowPressureSwitch(getOptions()));
        Poly v{};
        v[0][3] = v[0][5] = 1;
        v[0][4] = 0.5;
        v[0][0] = bound - 0.5 + sign * 0x1p-32;
        v[1][0] = sign;
        auto const mean = v[0];
        rhs[4] = sign * 0x1p30;
        limit(v, Column{}, Layer{}, {}, true, rhs, 0.25);
        State const corner = v[0] + sign * v[1];
        if (v[0] != mean || !admissible(corner) ||
            std::abs(bound - corner[0] - 1. / 256) > 0x1p-33)
            throw std::runtime_error("incorrect near-threshold thermal corner");

        // A barely failing tracer must approach its unlimited slope continuously.
        Poly w{};
        w[0][3] = w[0][4] = w[0][5] = 1;
        w[1][5] = 1 + sign * 0x1p-32;
        double const slope = w[1][5];
        bool const changed = limit(w, Column{}, Layer{}, {}, true, rhs, 0.25);
        if (changed != (sign > 0) || w[1][5] >= 1 || 1 - w[1][5] > 0x1p-31 ||
            (!changed && w[1][5] != slope))
            throw std::runtime_error("discontinuous corner limiter activation");
    }
}

enum class Viscosity { none, directional, relaxed, selective, projected, focused, oblique, acoustic, settled, shaped };

using Grid = std::vector<Poly>;
class Solver {
    int n, w;
    std::array<int, 3> stride;
    double dr, dt, noise;
    bool test, unlimited;
    Viscosity viscosity;
    Startup startup, settling;
    SlopeBounds bounds;
    std::vector<Column> col;
    std::vector<Layer> layer;
    Grid u, stage, rhs;
    State initial, exchange;
    double minFraction = 1;
    long long rescaled = 0;
#ifndef ORIGINAL_HLLC
    TransverseShocks<3> shocks;
    std::vector<double> pressure;    // Reused for speed squared after detection.
    void detect(Grid const& in) {
        for (int i = 1; i <= n; ++i)
            for (int j = 1; j <= n; ++j)
                for (int k = 1; k <= n; ++k) {
                    int const x = (i * w + j) * w + k;
                    pressure[x] = in[x][0].getPressure();
                }
        for (int d = 0; d < 3; ++d)
            for (int i = 1; i <= n; ++i)
                for (int j = 1; j <= n; ++j) {
                    int const x = i * stride[(d + 1) % 3] + j * stride[(d + 2) % 3], s = stride[d];
                    pressure[x] = pressure[x + s];
                    pressure[x + (n + 1) * s] = pressure[x + n * s];
                }
        auto const velocity = [&](size_t x, int d) {
            State const& g = in[x][0];
            // Copied pressures can jump between two halo cells. Their unused
            // zero means must never enter the velocity division.
            if (g[3] == 0)
                return 0.;
            auto const& r = col[x / w].normal;
            if (d == 2)
                return dot3(g.getMomentum(), r) / g[3];
            return (r[0] * g[d + 1] - r[d + 1] * g[0]) / (std::hypot(r[0], r[d + 1]) * g[3]);
        };
        auto const sound = [&](size_t x) {
            double const rho = in[x][0].getDensity();
            return rho ? std::sqrt(State::kGamma * pressure[x] / rho) : 0.;
        };
        detectBowShocks(shocks, w, u.size(), pressure, velocity, sound);
    }
#endif
    // Apply a single quadrature rule to both sides, testing with the
    // unshifted basis. Centering is handled in the inverse mass operation.
    template <int d>
    inline void face(Grid const& in, int row, int k, int pos, double t, State& boundary) {
        constexpr int e = (d + 1) % 3, f = (d + 2) % 3;
        auto const& c = col[row];
        auto const& l = layer[k];
        int const x = row * w + k, y = x - stride[d];
        Pack xi;
        xi[e] = a;
        xi[f] = b;
        xi[d] = 1;
        Gas left, right;
        if (pos > 0)
            left = evaluate(in[y], col[y / w], layer[d == 2 ? k - 1 : k], xi);
        xi[d] = -1;
        if (pos < n)
            right = evaluate(in[x], c, l, xi);
        auto const& rot = c.lo[d];
        V const r = d == 2 ? V(l.r - l.h) : l.r + l.h * xi[2];
        V const scale = rot.area * (d == 2 ? r * r : l.h * r);
        bool transverse = false;
        if (pos == 0 || pos == n) {
            if (test) {
                Gas const exterior = exact(d == 2 ? r * c.q : r * c.edge[d], t, noise);
                if (pos == 0)
                    left = exterior;
                else
                    right = exterior;
            } else if (pos == 0)
                left = right;
            else if (d == 2)
                right = exact(c.q, 0, 0);
            else
                right = left;
        }
#ifndef ORIGINAL_HLLC
        else
            transverse = shocks.face<double>(y, d);
#endif
        Gas flux = rot.flux(left, right, transverse, !test && d == 2 && pos == 0);
#ifndef ORIGINAL_HLLC
        if (viscosity != Viscosity::none && pos > 0 && pos < n) {
            double const weight = d == 2 ? c.weights.radial :
                std::max(col[y / w].weights.angularViscosity, c.weights.angularViscosity);
            double const halfSpeed =
                addViscosity(flux, left, right, pressure[y], pressure[x], weight);
            if (viscosity >= Viscosity::selective && d != 2) {
                auto const &other = col[y / w].weights;
                double const contact = std::max(other.contact, c.weights.contact);
                // Fade the pressure projection over 45–60 degrees using the
                // column farther from the axis. See bow_shock_focused.md.
                double const projection = viscosity >= Viscosity::focused ?
                    std::min(other.nose, c.weights.nose) : double(viscosity == Viscosity::projected);
                double const blend = viscosity >= Viscosity::acoustic ? startup.projection() : 1.;
                angularCorrection(flux, left, right, in[y][0], in[x][0], halfSpeed, contact,
                    weight, blend * projection);
                if (blend < 1. && projection * weight > 0.) {
                    double const k = ((1. - blend) * halfSpeed) * (weight / 0.75) * projection *
                        (contact - (State::kGamma - 1.) * weight);
                    acousticPenalty(flux, left, right, in[y][0], in[x][0], rot, k);
                }
            }
        }
#endif
        for (int j = 0; j < 6; ++j) {
            V const z = scale * flux[j];
            double const value = sum(z), p = sum(a * z), q = sum(b * z);
            if (pos > 0) {
                auto& m = rhs[y];
                m[0][j] -= value;
                m[d + 1][j] -= value;
                m[e + 1][j] -= p;
                m[f + 1][j] -= q;
            } else
                boundary[j] += value;
            if (pos < n) {
                auto& m = rhs[x];
                m[0][j] += value;
                m[d + 1][j] -= value;
                m[e + 1][j] += p;
                m[f + 1][j] += q;
            } else
                boundary[j] -= value;
        }
    }
    template <int d>
    void sweep(Grid const& in, double t, State& boundary) {
// Each worker owns complete, disjoint lines.
#pragma omp for schedule(static)
        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n + (d != 2); ++i) {
                int const row = d == 0 ? i * w + j : j * w + i;
                for (int k = 1; k <= n + (d == 2); ++k)
                    face<d>(in, row, k, d == 2 ? k - 1 : i - 1, t, boundary);
            }
    }
    void advance(Grid const& in, Grid& out, double t, bool last) {
#ifndef ORIGINAL_HLLC
        detect(in);
#endif
        double fraction = 1;
        int count = 0, bad = 0;
        double change = 0.;
        // Both stages use the same ramp level. Only monitor the
        // second threshold after the acoustic transition has ended.
        bool const first = viscosity >= Viscosity::acoustic && startup.fraction < 1.;
        bool const shaped = viscosity == Viscosity::shaped;
        bool const second = viscosity >= Viscosity::settled && !first &&
            settling.fraction < (shaped ? 2. : 1.);
        bool const monitor = last && ((first && startup.fraction == 0.) ||
            (second && settling.fraction == 0.));
        double const rate = shaped ? Startup::shapedRate : Startup::settlingRate;
        bool const tail = settling.fraction > 1.;
        double const level = settling.projection();
        auto const profile = shaped ? PressureProfile::shaped(level, tail) : PressureProfile{};
#pragma omp parallel reduction(min : fraction) reduction(+ : count, bad) reduction(max : change)
        {
            State boundary;
#pragma omp for schedule(static)
            for (int i = 1; i <= n; ++i)
                for (int j = 1; j <= n; ++j) {
                    int const row = i * w + j;
#ifndef ORIGINAL_HLLC
                    if (viscosity != Viscosity::none)
                        col[row].weights.set(col[row].normal[0], pressure[row * w + 1],
                            pressure[row * w + n], viscosity >= Viscosity::relaxed,
                            viscosity >= Viscosity::oblique, tail ? 1. : level, profile);
#endif
                    for (int k = 1; k <= n; ++k) {
                        int const x = row * w + k;
                        volume(rhs[x], in[x], col[row], layer[k]);
#ifndef ORIGINAL_HLLC
                        // Detection is complete. Reuse the pressure buffer for
                        // the speed squared until the next RK stage.
                        if (viscosity != Viscosity::none)
                            pressure[x] = signalSpeedSquared(in[x][0], pressure[x]);
#endif
                    }
                }
            sweep<0>(in, t, boundary);
            sweep<1>(in, t, boundary);
            sweep<2>(in, t, boundary);
#pragma omp critical
            exchange += (0.5 * dt) * boundary;
#pragma omp for schedule(static)
            for (int i = 1; i <= n; ++i)
                for (int j = 1; j <= n; ++j) {
                    int const row = i * w + j;
                    for (int k = 1; k <= n; ++k) {
                        int const x = row * w + k;
                        inverse(rhs[x], col[row], layer[k]);
                        double const oldDensity = monitor ? u[x][0][3] : 0.;
                        for (int m = 0; m < 4; ++m)
                            for (int f = 0; f < 6; ++f) {
                                double const pred = in[x][m][f] + dt * rhs[x][m][f];
                                out[x][m][f] = last ? 0.5 * (u[x][m][f] + pred) : pred;
                            }
                        auto const& g = out[x][0];
                        if (monitor)
                            change = std::max(change, std::abs(g[3] - oldDensity));
                        if (!admissible(g))
                            ++bad;
                        fraction = std::min(fraction, g.energyResidual(1 / g[3]) / g[4]);
                    }
                }
#pragma omp for schedule(static)
            for (int i = 1; i <= n; ++i)
                for (int j = 1; j <= n; ++j) {
                    int const row = i * w + j;
                    auto const limits = viscosity == Viscosity::none ? bounds :
                        taperedBounds(col[row].weights, viscosity >= Viscosity::relaxed);
                    double const angularViscosity = viscosity >= Viscosity::focused ?
                        col[row].weights.angularViscosity : 0.;
                    for (int k = 1; k <= n; ++k) {
                        int const x = row * w + k;
                        std::array<int, 3> const s{i == 1 || i == n ? 0 : w * w,
                            j == 1 || j == n ? 0 : w, k == 1 || k == n ? 0 : 1};
                        count += limit(
                            out[x], col[row], layer[k], s, unlimited, rhs[x][0], dt, limits,
                            angularViscosity);
                    }
                }
        }
        if (bad)
            throw std::runtime_error("inadmissible mean, t=" + std::to_string(t));
        minFraction = std::min(minFraction, fraction);
        rescaled += count;
        if (last && first)
            startup.finishStep(change, dt);
        else if (last && second)
            settling.finishStep(change, dt, rate, shaped);
    }
    template <class F>
    void each(F f) const {
        for (int i = 1; i <= n; ++i)
            for (int j = 1; j <= n; ++j)
                for (int k = 1; k <= n; ++k)
                    f((i * w + j) * w + k, col[i * w + j], layer[k]);
    }
    State total() const {
        State s;
        each([&](int x, Column const& c, Layer const& l) {
            s += (c.integral * l.integral) * u[x][0];
        });
        return s;
    }
    void report(double t, std::ostream& out) const {
        int const axis = (w + 1) * (w / 2) * w;
        State const balance = total() - initial - exchange;
        double const target = 0.5 * (pin + 0.749625);
        double stand = 0, err = 0, norm = 0, variation = 0;
        for (int k = 1; k < n; ++k) {
            double const p = u[axis + k][0].getPressure(), q = u[axis + k + 1][0].getPressure();
            if (p >= target && q < target)
                stand = dr * (k - 0.5 + (p - target) / (p - q));
        }
        each([&](int x, Column const& c, Layer const& l) {
            if (c.normal[0] < std::cos(std::numbers::pi / 12) || l.r > 1.35)
                return;
            int const i = x / (w * w), j = x / w % w;
            double const r = u[x][0][3], p = r - u[x + (n + 1 - 2 * i) * w * w][0][3],
                         q = r - u[x + (n + 1 - 2 * j) * w][0][3];
            err += p * p + q * q;
            norm += 2 * r * r;
            for (int d = 1; d <= 3; ++d)
                variation += u[x][d][3] * u[x][d][3];
        });
        out << t << ',' << stand << ',' << u[axis + 1][0].getPressure() << ','
            << std::sqrt(err / norm) << ',' << balance[3] / initial[3] << ','
            << balance[4] / initial[4] << ',' << minFraction << ','
            << std::sqrt(2 * variation / norm) << ',' << rescaled << std::endl;
    }
    void verify(double t) const {
        double err = 0, vol = 0, worst = 0;
        each([&](int x, Column const& c, Layer const& l) {
            for (double z : {-gauss, gauss}) {
                double const r = l.r + l.h * z;
                Gas const v = evaluate(u[x], c, l, {a, b, V(z)}), ref = exact(r * c.q, t, noise);
                V const weights = (l.h * r * r) * dot3(c.q, c.metric[2]);
                err += sum(weights * sx::abs(v[3] - ref[3]));
                vol += sum(weights);
                for (int f = 0; f < 6; ++f)
                    worst = std::max(worst, sx::hmax(sx::abs(v[f] - ref[f])));
            }
        });
        std::cout << "n=" << n << " t=" << t << " density_L1=" << err / vol << " Linf=" << worst
                  << std::endl;
    }

public:
    Solver(int size, int rate, double amplitude, bool smooth, bool raw, SlopeBounds limits,
        Viscosity correction)
      : n(size)
      , w(n + 2)
      , stride{w * w, w, 1}
      , dr(extent / n)
      , dt(1. / (rate * n))
      , noise(amplitude)
      , test(smooth)
      , unlimited(raw)
      , viscosity(correction)
      , bounds(limits)
      , col(w * w)
      , layer(w)
      , u(w * w * w)
      , stage(u.size())
      , rhs(u.size()) {
#ifndef ORIGINAL_HLLC
        pressure.resize(u.size(), pin);
#endif
        auto const vertex = [&](int i, int j) {
            auto t = [&](int k) { return std::tan(angle * ((2. * k - n) / n)); };
            return unit({1, t(i), t(j)});
        };
        for (int i = 0; i < w; ++i)
            for (int j = 0; j < w; ++j) {
                int const y = std::max(i - 1, 0), z = std::max(j - 1, 0);
                col[i * w + j].init(
                    vertex(y, z), vertex(y + 1, z), vertex(y, z + 1), vertex(y + 1, z + 1));
            }
        for (int k = 0; k < w; ++k)
            layer[k].init(1 + (k - 0.5) * dr, dr / 2);
        std::mt19937 rng(12345);
        each([&](int x, Column const& c, Layer const& l) {
            if (test) {
                for (double z : {-gauss, gauss}) {
                    double const r = l.r + z * l.h;
                    Gas const v = exact(r * c.q, 0, noise);
                    V const weights = (l.h * r * r) * dot3(c.q, c.metric[2]);
                    for (int f = 0; f < 6; ++f) {
                        V const p = weights * v[f];
                        u[x][0][f] += sum(p);
                        u[x][1][f] += sum(a * p);
                        u[x][2][f] += sum(b * p);
                        u[x][3][f] += z * sum(p);
                    }
                }
                inverse(u[x], c, l);
            } else
                u[x][0] = incoming(1 + noise * (2. * rng() / rng.max() - 1));
        });
        initial = total();
    }
    void run(double duration, std::string const& prefix) {
        int const steps = std::lround(duration / dt);
        std::ofstream trace(prefix + ".csv");
        trace.exceptions(std::ios::badbit | std::ios::failbit);
        trace << "time,standoff,nose_p,mirror_rms,mass_error,energy_error,min_thermal_fraction,"
                 "slope_rms,rescaled\n"
              << std::setprecision(15);
        report(0, trace);
        for (int step = 0; step < steps; ++step) {
            advance(u, stage, step * dt, false);
            advance(stage, u, (step + 1) * dt, true);
            if ((step + 1) % int(std::lround(0.25 / dt)) == 0 || step + 1 == steps)
                report((step + 1) * dt, trace);
        }
        if (test) {
            verify(steps * dt);
            return;
        }
        std::ofstream out(prefix + ".bin", std::ios::binary);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        each([&](int x, Column const&, Layer const&) {
            out.write(reinterpret_cast<char const*>(u[x][0].data()), 6 * sizeof(double));
        });
    }
};
}    // namespace
int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--check-corners") {
        checkCorners();
        return 0;
    }
    std::string_view const option = argc > 1 ? argv[argc - 1] : "";
    Viscosity viscosity = Viscosity::none;
    if (option == "--shaped-viscosity")
        viscosity = Viscosity::shaped;
    else if (option == "--settled-viscosity")
        viscosity = Viscosity::settled;
    else if (option == "--acoustic-viscosity")
        viscosity = Viscosity::acoustic;
    else if (option == "--oblique-viscosity")
        viscosity = Viscosity::oblique;
    else if (option == "--focused-viscosity")
        viscosity = Viscosity::focused;
    else if (option == "--projected-viscosity")
        viscosity = Viscosity::projected;
    else if (option == "--selective-viscosity")
        viscosity = Viscosity::selective;
    else if (option == "--relaxed-viscosity")
        viscosity = Viscosity::relaxed;
    else if (option == "--directional-viscosity")
        viscosity = Viscosity::directional;
    bool const directional = viscosity != Viscosity::none;
#ifdef ORIGINAL_HLLC
    if (directional)
        return 1;
#endif
    bool const byField = option == "--field-bounds";
    if (directional || byField)
        --argc;
    if (argc < 6 || argc > 7) {
        std::cerr << "Usage: dg N flow_times amplitude prefix steps_per_N [bow|wave|limited]\n"
                     "          [--field-bounds|--directional-viscosity|"
                     "--relaxed-viscosity|--selective-viscosity|--projected-viscosity|"
                     "--focused-viscosity|--oblique-viscosity|--acoustic-viscosity|"
                     "--settled-viscosity|--shaped-viscosity]\n"
                     "       dg --check-corners\n";
        return 1;
    }
    int const n = std::stoi(argv[1]), rate = std::stoi(argv[5]);
    double const duration = std::stod(argv[2]);
    std::string const mode = argc == 7 ? argv[6] : "bow";
    if (n < 9 || n % 2 == 0 || n > 511 || rate < 4 || rate % 4 || !(duration > 0) ||
        (mode != "wave" && mode != "limited" && mode != "bow"))
        return 1;
    Solver(n, rate, std::stod(argv[3]), mode != "bow", mode == "wave",
        byField ? fieldBounds : SlopeBounds{}, viscosity)
        .run(duration, argv[4]);
}
