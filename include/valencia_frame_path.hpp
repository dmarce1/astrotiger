// Geometry-consistent spatial Valencia source and HLL fluxes in a
// face-normal orthonormal frame. Used only by 3D LGL3 limited GRHD.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "valencia.hpp"

namespace valencia::detail::framePath {

using Vec = std::array<long double, 3>;
using Mat = std::array<Vec, 3>;
using Fluid = std::array<long double, 5>;

struct Frame {
    // Physical gamma = C^T C. In normal-first ordering C=[[n,0],[z,R]]
    // with n>0 and symmetric positive definite tangential R.
    Mat C{};
    long double alpha = 0;
    Vec beta{};
    int axis = 0;
    bool operator==(Frame const&) const = default;
    int t0() const {
        return (axis + 1) % 3;
    }
    int t1() const {
        return (axis + 2) % 3;
    }
    long double tangentDet() const {
        int const a = t0(), b = t1();
        return C[a][a] * C[b][b] - C[a][b] * C[b][a];
    }
    long double volume() const {
        return C[axis][axis] * tangentDet();
    }
};

inline long double dot(Vec const& a, Vec const& b) {
    long double r = 0;
    for (int i = 0; i < 3; ++i) {
        r += a[i] * b[i];
    }
    return r;
}
inline Vec product(Mat const& c, Vec const& v) {
    Vec r{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            r[i] += c[i][j] * v[j];
        }
    }
    return r;
}
inline Vec transposeProduct(Mat const& c, Vec const& v) {
    Vec r{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            r[i] += c[j][i] * v[j];
        }
    }
    return r;
}
inline Vec solve(Frame const& f, Vec v) {
    int const n = f.axis, a = f.t0(), b = f.t1();
    auto const& c = f.C;
    v[n] /= c[n][n];
    auto const x = v[a] - c[a][n] * v[n], y = v[b] - c[b][n] * v[n];
    auto const det = f.tangentDet();
    v[a] = (c[b][b] * x - c[a][b] * y) / det;
    v[b] = (c[a][a] * y - c[b][a] * x) / det;
    return v;
}
inline Vec solveTranspose(Frame const& f, Vec v) {
    int const n = f.axis, a = f.t0(), b = f.t1();
    auto const& c = f.C;
    auto const x = v[a], y = v[b], det = f.tangentDet();
    v[a] = (c[b][b] * x - c[b][a] * y) / det;
    v[b] = (c[a][a] * y - c[a][b] * x) / det;
    v[n] = (v[n] - c[a][n] * v[a] - c[b][n] * v[b]) / c[n][n];
    return v;
}
inline Frame frame(fo_ccz4::State const& g, int axis) {
    assert(axis >= 0 && axis < 3);
    Frame f;
    f.axis = axis;
    f.alpha = std::exp(static_cast<long double>(g[fo_ccz4::logAlpha]));
    auto const scale = std::exp(-2.L * g[fo_ccz4::logPhi]);
    if (!(f.alpha > 0 && scale > 0 && std::isfinite(f.alpha) && std::isfinite(scale))) {
        throw std::domain_error("Valencia frame path: invalid gauge");
    }
    for (int i = 0; i < 3; ++i) {
        f.beta[i] = g[fo_ccz4::beta + i];
        if (!std::isfinite(f.beta[i])) {
            throw std::domain_error("Valencia frame path: invalid shift");
        }
    }
    int const n = axis, a = f.t0(), b = f.t1();
    auto metric = [&](int i, int j) { return scale * g[fo_ccz4::metric(i, j)]; };
    auto const haa = metric(a, a), hab = metric(a, b), hbb = metric(b, b);
    auto const det = haa * hbb - hab * hab;
    if (!(haa > 0 && hbb > 0 && det > 0 && std::isfinite(det))) {
        throw std::domain_error("Valencia frame path: tangent metric not SPD");
    }
    // Unique symmetric positive square root of the 2x2 tangent metric.
    // Unlike global upper Cholesky, this normal-anchored frame keeps any
    // constant tangent columns fixed under variation of the normal column.
    auto const rootDet = std::sqrt(det);
    auto const denom = std::sqrt(haa + hbb + 2 * rootDet);
    f.C[a][a] = (haa + rootDet) / denom;
    f.C[a][b] = f.C[b][a] = hab / denom;
    f.C[b][b] = (hbb + rootDet) / denom;
    auto const detR = f.tangentDet();
    auto const ga = metric(a, n), gb = metric(b, n);
    f.C[a][n] = (f.C[b][b] * ga - f.C[a][b] * gb) / detR;
    f.C[b][n] = (f.C[a][a] * gb - f.C[b][a] * ga) / detR;
    auto const n2 = metric(n, n) - f.C[a][n] * f.C[a][n] - f.C[b][n] * f.C[b][n];
    if (!(n2 > 0 && std::isfinite(n2))) {
        throw std::domain_error("Valencia frame path: metric Schur complement not SPD");
    }
    f.C[n][n] = std::sqrt(n2);
    if (!(f.volume() > 0 && std::isfinite(f.volume()))) {
        throw std::domain_error("Valencia frame path: volume invalid");
    }
    return f;
}

inline Frame interpolate(Frame const& a, Frame const& b, long double s) {
    assert(a.axis == b.axis && s >= 0 && s <= 1);
    if (a == b) {
        return a;
    }
    Frame f;
    f.axis = a.axis;
    f.alpha = std::lerp(a.alpha, b.alpha, s);
    for (int i = 0; i < 3; ++i) {
        f.beta[i] = std::lerp(a.beta[i], b.beta[i], s);
        for (int j = 0; j < 3; ++j) {
            f.C[i][j] = std::lerp(a.C[i][j], b.C[i][j], s);
        }
    }
    if (!(f.C[f.axis][f.axis] > 0 && f.tangentDet() > 0 && f.alpha > 0 && std::isfinite(f.alpha) &&
            f.volume() > 0 && std::isfinite(f.volume()))) {
        throw std::domain_error("Valencia frame path: invalid interpolated frame");
    }
    return f;
}

struct Local {
    Frame f{};
    Vec vhat{};
    long double H = 0, p = 0;    // H=rho h W^2, p rest-frame pressure
};
inline Local local(fo_ccz4::State const& g, Point const& gas, int d) {
    Local l;
    l.f = frame(g, d);
    l.vhat = product(
        l.f.C, {gas.primitive.velocity[0], gas.primitive.velocity[1], gas.primitive.velocity[2]});
    l.p = gas.primitive.pressure;
    l.H = static_cast<long double>(gas.energy) + l.p;
    return l;
}

// For a path in face-normal physical frames, lapse and shift, integrate the
// spatial Valencia source with the primitive held constant in the local
// orthonormal frame. Derivatives are with respect to this path parameter.
// V C^-1 is the adjugate, so all integrands are polynomials of degree <=4;
// 3-point Gauss quadrature on [0,1] integrates them exactly in exact math.
inline Fluid spatialIntegral(Local const& local, Frame const& a, Frame const& b, int d) {
    assert(d >= 0 && d < 3 && a.axis == d && b.axis == d && local.f.axis == d);
    Fluid result{};
    if (a == b) {
        return result;
    }
    Mat cd{};
    Vec bd{};
    for (int i = 0; i < 3; ++i) {
        bd[i] = b.beta[i] - a.beta[i];
        for (int j = 0; j < 3; ++j) {
            cd[i][j] = b.C[i][j] - a.C[i][j];
        }
    }
    auto const ad = b.alpha - a.alpha;
    long double const r = std::sqrt(3.L / 5) / 2;
    std::array<long double, 3> const point{.5L - r, .5L, .5L + r};
    std::array<long double, 3> const weight{5.L / 18, 4.L / 9, 5.L / 18};
    for (int q = 0; q < 3; ++q) {
        auto const f = interpolate(a, b, point[q]);
        auto const V = f.volume();
        auto const v = solve(f, local.vhat);
        auto const Cdv = product(cd, v);
        auto const Cdb = product(f.C, bd);
        long double trace = 0;
        for (int i = 0; i < 3; ++i) {
            Vec e{};
            e[i] = 1;
            trace += dot(cd[i], solve(f, e));
        }
        result[d] += weight[q] * V *
            (-(local.H - local.p) * ad + local.H * dot(local.vhat, Cdb) +
                f.alpha * (local.H * dot(local.vhat, Cdv) + local.p * trace));
        result[valencia::tau] -= weight[q] * V * local.H * v[d] * ad;
    }
    return result;
}

struct Pair {
    Fluid flux{}, leftSource{}, rightSource{};
};

// An already strictly recovered physical fluid at a virtual common
// face. This is NOT an evolved/recovered face state: the exact chart
// map preserves its physical thermodynamics, so a second EOS inversion
// would be redundant and can wrongly reject a last-knot state after
// narrowing a reconstructed metric and conserved vector to doubles.
// Keep the algebraic mapped state, flux, and waves in one wide frame.
struct FaceState {
    Fluid state{}, flux{};
    long double lower = 0, upper = 0;
};

inline FaceState faceState(
    Conserved const& u, Point const& gas, Local const& local, Frame const& face) {
    FaceState r;
    // D/V, tau/V, C^(-T) S/V are invariant under this spatial
    // coordinate map. These use the original conserved values, not
    // a new primitive-to-conserved reconstruction of those values.
    auto const momentum = solveTranspose(local.f, {u[0], u[1], u[2]});
    auto const mapped = transposeProduct(face.C, momentum);
    auto const volume = face.volume();
    auto const ratio = volume / local.f.volume();
    r.state = {ratio * mapped[0], ratio * mapped[1], ratio * mapped[2], ratio * u[valencia::mass],
        ratio * u[valencia::tau]};
    int const d = face.axis;
    auto const invNormal = 1.L / face.C[d][d];
    auto const vd = invNormal * local.vhat[d];
    auto const transport = face.alpha * vd - face.beta[d];
    auto const pressure = face.alpha * volume * local.p;
    for (int k = 0; k < 5; ++k) {
        r.flux[k] = transport * r.state[k];
    }
    r.flux[d] += pressure;
    r.flux[valencia::tau] = std::fma(pressure, vd, r.flux[valencia::tau]);

    // In the normal-anchored frame gamma^{dd}=1/n^2 and
    // v^d=vhat_d/n. The Eulerian acoustic waves transform to the
    // coordinate characteristic with alpha/n and the normal shift.
    auto const wave = gas.normalEigenvalues(local.vhat[d]);
    auto const factor = face.alpha * invNormal;
    r.lower = factor * wave.lower() - face.beta[d];
    r.upper = factor * wave.upper() - face.beta[d];
    return r;
}

// The caller uses the original HLL arithmetic for identical frames. Here
// there is one common physical flux and two signed spatial-source paths.
inline Pair commonFlux(Conserved const& left, Conserved const& right, Point const& l,
    Point const& r, Local const& a, Local const& b, int d, long double fraction) {
    Pair p;
    auto const face = interpolate(a.f, b.f, fraction);
    // Endpoints l,r are strictly recovered before this map. There is
    // no unknown EOS state at this virtual face. Evaluate the local
    // Riemann flux without narrowing/rebuilding a metric or invoking
    // the EOS a second time. One shared wide HLL flux.
    auto const ul = faceState(left, l, a, face), ur = faceState(right, r, b, face);
    valencia::detail::applyHll<long double>(ul.state, ur.state, ul.flux, ur.flux,
        std::min(ul.lower, ur.lower), std::max(ul.upper, ur.upper),
        [&](std::size_t k, long double f) { p.flux[k] = f; });
    p.leftSource = spatialIntegral(a, a.f, face, d);
    p.rightSource = spatialIntegral(b, face, b.f, d);
    return p;
}

}    // namespace valencia::detail::framePath
