// Conservative physical polynomials on affinely oriented and curved donor cells.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "coord/weno.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace cw = coord::weno;
using cf::Index;
using Scalar = std::array<double, 1>;
template <int D>
using Op = cw::Operator<D, 3, cm::Advection<D>>;

template <int D>
Scalar quadratic(Point<D> const &x) {
    double y = 1;
    for (int a = 0; a < D; ++a) {
        y += (a + 1) * x[a];
        for (int b = 0; b <= a; ++b) y += (a + b + 2) * x[a] * x[b];
    }
    return {y};
}

// Deliberately different rule and accumulator from the moment fitter.
template <int D>
double reference(Root<D> const &root, cf::Leaf<D> const &leaf, auto const &field) {
    auto const box = cf::bounds(leaf);
    long double sum = 0, vol = 0;
    quadrature<D, dg_detail::Rule<12, Quadrature::gaussLegendre>>(
        [&](Point<D> const &s, double w) {
            auto const g = evaluate(root, box, s);
            sum += w * g.J * field(g.x)[0];
            vol += w * g.J;
        });
    return sum / vol;
}

template <int D>
void check(Op<D> const &op, char const *label) {
    typename Op<D>::Field means(op.size());
    for (Index i = 0; i < op.size(); ++i)
        means[i][0] = reference(op.root(i), op.leaf(i), quadratic<D>);
    double condition = 0, peak = 0, meanError = 0;
    int reversed = 0, hanging = 0;
    for (auto const &m : op.faces()) {
        if (!m.rootSeam) continue;
        hanging += m.tile >= 0;
        for (auto axis : m.orientation.axis) reversed += axis < 0;
    }
    for (Index i = 0; i < op.size(); ++i) {
        auto const &fit = op.fit(i);
        require(!fit.fallback() && fit.rank() == cw::Moments<D>::count, "unexpected fallback");
        condition = std::max(condition, fit.condition());
        auto const p = op.polynomial(i, means);
        auto const value = [&](auto const &x) { return p.value(op.moments(i), x); };
        auto const center = position(op.root(i), cf::bounds(op.leaf(i)), {});
        near(value(center)[0], quadratic<D>(center)[0], 2.e-12, "physical center");
        auto const avg = reference(op.root(i), op.leaf(i), value);
        meanError = std::max(meanError, std::abs(avg - means[i][0]));
        for (int b = 0; b < (1 << D); ++b) {
            Point<D> t;
            for (int a = 0; a < D; ++a) t[a] = b & (1 << a) ? 1. : -1.;
            auto const x = position(op.root(i), cf::bounds(op.leaf(i)), t);
            peak = std::max(peak, std::abs(value(x)[0] - quadratic<D>(x)[0]));
        }
        typename Op<D>::Modes v;
        require(op.reconstruct(i, means, v) == 1, "scalar limiter");
        near(op.cell(i).mean(v)[0], means[i][0], 128 * eps, "modal mean");
    }
    std::cout << label << " cells=" << op.size() << " reversed=" << reversed
              << " hanging=" << hanging << " maxCond=" << condition << " meanError=" << meanError
              << " maxCornerError=" << peak << std::endl;
    require(peak < 2.e-11 && meanError < 2.e-12 && condition < 1.e4, "physical P2 agreement");
}

void annulus() {
    // Quarter sector r in [1,1.25], theta in [0,pi/2].
    auto const root = Root<2>::annulus(0, 1., 2.);
    auto const m = cw::Moments<2>::cell(root, {0, 2, {0, 0}});
    constexpr double pi = std::numbers::pi, b = 1.25;
    double const v = pi * (b * b - 1) / 4;
    near(m.volume, v, 8 * eps, "sector area");
    for (double c : m.center) near(c, (b * b * b - 1) / (3 * v), 8 * eps, "sector centroid");
    double const xy = m.center[0] * m.center[1] + m.covariance[1];
    near(xy, (b * b * b * b - 1) / (8 * v), 8 * eps, "sector xy");
    require(std::abs(xy - m.center[0] * m.center[1]) > 0.05, "point average control");
    check(Op<2>(cf::polar<2>(), {root}, cf::uniform<2>(std::array{3})), "annulus");
}

void rotatedAffine() {
    using Fit = cw::Fit<2>;
    std::vector<Fit::Donor> donors;
    std::array<Scalar, 9> u;
    cw::Moments<2> target{};
    // Rectangle half-axes a,b in physical coordinates. Reparameterize the
    // upper neighbors with (b,-a), a signed permutation of positive determinant.
    constexpr Point<2> a{0.075, 0.1}, b{-0.2, 0.15};
    double const xx = (a[0] * a[0] + b[0] * b[0]) / 3;
    double const xy = (a[0] * a[1] + b[0] * b[1]) / 3;
    double const yy = (a[1] * a[1] + b[1] * b[1]) / 3;
    for (int j = -1; j <= 1; ++j)
        for (int i = -1; i <= 1; ++i) {
            Index const n = 4 + i + 3 * j;
            Point<2> const c{2 * (i * a[0] + j * b[0]), 2 * (i * a[1] + j * b[1])};
            u[n] = {quadratic<2>(c)[0] + 2 * xx + 3 * xy + 4 * yy};
            auto const m = cw::Moments<2>::integrate(cm::detail::gauss<3>(), [&](Point<2> t) {
                if (j > 0) t = {-t[1], t[0]};
                return Metric<2>{{c[0] + a[0] * t[0] + b[0] * t[1],
                                     c[1] + a[1] * t[0] + b[1] * t[1]},
                    {}, 1. / 32, {}};
            });
            near(m.covariance[1], xy, 4 * eps, "rotated covariance");
            if (n == 4) target = m;
            else donors.push_back({n, m, i && j ? -1 : i ? int(i > 0) : 2 + (j > 0)});
        }
    auto const p = Fit(target, donors, 0.25).reconstruct(u[4], [&](Index i) { return u[i]; });
    near(p.value(target, {})[0], 1., 32 * eps, "rotated center");
    near(p.value(target, b)[0], quadratic<2>(b)[0], 32 * eps, "rotated trace");
    require(std::abs(u[4][0] - 1.) > 0.01, "center vs mean control");
}

void translations() {
    cf::Connectivity<2> mesh;
    mesh.periodic({0, 0}, {0, 1}, {1., 0.});
    mesh.periodic({0, 2}, {0, 3}, {0., 1.});
    Op<2> const op(mesh, {Root<2>::affine(0, {}, {1., 1.})}, cf::uniform<2>(std::array{3}));
    // In the stencil of the first leaf, the opposite corner lies at (-h/2,-h/2).
    auto const u = op.project([](Point<2> x) {
        for (double &v : x)
            if (v > 0.5) v -= 1;
        return quadratic<2>(x);
    });
    near(op.polynomial(0, u).value(op.moments(0), {})[0], 1., 64 * eps, "translated corner");
}

// Orthogonal radial reduction: exact r dr averages, independently from the 2D fit.
void radial() {
    using Fit = cw::Fit<1>;
    auto const geometry = [](int k) {
        return cw::Moments<1>::integrate(cm::detail::gauss<3>(), [&](Point<1> const &t) {
            double const r = 2 + 0.25 * k + 0.125 * t[0];
            return Metric<1>{{r}, {}, 0.125 * r, {}};
        });
    };
    auto const exact = [](int k) {
        double const r = 2 + 0.25 * k;
        return Scalar{r * r + 0.125 * 0.125};
    };
    std::vector<Fit::Donor> donors;
    for (int k : {-2, -1, 1, 2})
        donors.push_back({Index(k + 2), geometry(k), std::abs(k) == 1 ? int(k > 0) : -1});
    auto const m = geometry(0);
    Fit const fit(m, donors, 0.125);
    auto const p = fit.reconstruct(exact(0), [&](Index i) { return exact(int(i) - 2); });
    near(p.value(m, {2.125})[0], 2.125 * 2.125, 32 * eps, "radial weighted fit");
    require(std::abs(m.center[0] - 2) > 0.002, "radial arithmetic control");
    // A jump on the right must favor the smooth left-biased candidate.
    Fit const sharp(m, donors, 1. / 64);
    auto const step = sharp.reconstruct(Scalar{1}, [](Index i) { return Scalar{i > 2 ? 2. : 1.}; });
    near(step.value(m, {2.125})[0], 1., 1.e-4, "CWENO nonlinear suppression");
}

// Manufactured x=u+u^2 v w/4, y=v, z=w. The volume factor 1+u v w/2
// cannot be separated. Use a second rule for the polynomial averages.
void warp3() {
    using Fit = cw::Fit<3>;
    std::vector<Fit::Donor> donors;
    std::vector<Scalar> u;
    cw::Moments<3> target{};
    Index center = 0;
    for (int i = -1; i <= 1; ++i)
        for (int j = -1; j <= 1; ++j)
            for (int k = -1; k <= 1; ++k) {
                auto const sample = [&](Point<3> const &t) {
                    double const a = (2 * i + t[0]) / 3;
                    double const b = (2 * j + t[1]) / 3;
                    double const c = (2 * k + t[2]) / 3;
                    return Metric<3>{{a + a * a * b * c / 4, b, c}, {}, (1 + a * b * c / 2) / 27, {}};
                };
                auto const m = cw::Moments<3>::integrate(cm::detail::gauss<4>(), sample);
                Index const n = u.size();
                if (i || j || k) {
                    int face = -1;
                    if (std::abs(i) + std::abs(j) + std::abs(k) == 1)
                        face = i ? (i > 0) : j ? 2 + (j > 0) : 4 + (k > 0);
                    donors.push_back({n, m, face});
                } else {
                    target = m;
                    center = n;
                }
                long double sum = 0, vol = 0;
                quadrature<3, dg_detail::Rule<7, Quadrature::gaussLegendre>>(
                    [&](Point<3> const &t, double w) {
                        auto const g = sample(t);
                        sum += w * g.J * quadratic<3>(g.x)[0];
                        vol += w * g.J;
                    });
                u.push_back({double(sum / vol)});
            }
    Fit const fit(target, donors, 1. / 3);
    require(fit.rank() == 9 && !fit.fallback(), "warped rank");
    auto const p = fit.reconstruct(u[center], [&](Index n) { return u[n]; });
    for (auto x : {Point<3>{0.3, 0.2, -0.1}, Point<3>{-0.1, 0.2, 0.3}})
        near(p.value(target, x)[0], quadratic<3>(x)[0], 128 * eps, "3D warp");
}

void fallback() {
    using Fit = cw::Fit<2>;
    cw::Moments<2> const m{{}, {}, 1};
    for (double ratio : {0., 1.e-4}) {
        std::vector<Fit::Donor> donors;
        for (int j = -1; j <= 1; ++j)
            for (int i = -1; i <= 1; ++i) {
                if (!(i || j)) continue;
                donors.push_back({Index(donors.size()), {{double(i), j * ratio}, {}, 1},
                    i && j ? -1 : i ? int(i > 0) : 2 + (j > 0)});
            }
        Fit const fit(m, donors, 0.1);
        std::cout << "ratio=" << ratio << " rank=" << fit.rank()
                  << " cond=" << fit.condition() << std::endl;
        require(fit.fallback(), "unsafe fit accepted");
        require(ratio == 0 ? fit.rank() < 5 : fit.rank() == 5 && fit.condition() > 1.e6,
            "rank vs condition control");
        auto const p = fit.reconstruct(Scalar{3}, [](Index) -> Scalar {
            throw std::runtime_error("fallback read");
        });
        require(p.value(m, {0.25, 0.5})[0] == 3, "fallback mean");
    }

    Op<2> const tiny(cf::Connectivity<2>{}, {Root<2>::warp(0)}, cf::uniform<2>(std::array{0}));
    require(tiny.fit(0).fallback(), "missing donors");
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(),
             std::numeric_limits<double>::infinity()}) {
        bool rejected = false;
        try {
            tiny.project([&](auto const &) { return Scalar{invalid}; });
        } catch (std::domain_error const &) {
            rejected = true;
        }
        require(rejected, "nonfinite initial data");
    }
    cw::Operator<2, 1> const gasOp(cf::Connectivity<2>{}, {Root<2>::warp(0)},
        cf::uniform<2>(std::array{0}));
    require(!gasOp.admissible(0, gas<2>(-1., {})), "negative mean");
}

void seam() {
    auto const mesh = cf::coreWedges<2>();
    auto const oldLeaves = cf::uniform<2>(std::array{2, 2, 2, 2, 2});
    Op<2> const old(mesh, wedges<2>(), oldLeaves);
    check(old, "disk");
    auto const leaves = cf::uniform<2>(std::array{2, 2, 2, 3, 2});
    Op<2> const next(mesh, wedges<2>(), leaves);
    check(next, "disk 2:1");
    auto const u = old.project(quadratic<2>);
    cw::Transfer const policy(old, u);
    Op<2>::Field refined(next.size());
    double flat = 0;
    for (Index i = 0, j = 0; i < old.size(); ++i) {
        if (old.leaf(i).root != 3) {
            refined[j++] = u[i];
            continue;
        }
        double arithmetic = 0;
        for (int k = 0; k < 4; ++k) {
            auto const q = policy.prolong(old, i, u[i], next, j + k, k);
            refined[j + k] = q;
            near(q[0], reference(next.root(j + k), next.leaf(j + k), quadratic<2>), 2.e-12,
                "physical child means");
            arithmetic += 0.25 * q[0];
        }
        flat = std::max(flat, std::abs(arithmetic - u[i][0]));
        auto const roundTrip = cw::Transfer{next, refined}.restrict(next, j, refined, old, i);
        near(roundTrip[0], u[i][0], 2.e-12, "physical 2:1 roundtrip");
        j += 4;
    }
    require(flat > 1.e-2, "unweighted restriction control");
    bool reversed = false;
    for (auto m : next.faces()) {
        if (!m.rootSeam || m.tile < 0 || m.orientation.axis[0] != -1) continue;
        Point<1> const t{0.6};
        auto const a = cf::ownerPoint(m, next.leaf(m.owner), next.root(m.owner), t);
        auto const peer = [&] { return cf::peerPoint(m, next.leaf(m.peer), next.root(m.peer), t); };
        auto const b = peer();
        near(a.x[0], b.x[0], 16 * eps, "reversed physical x");
        near(a.x[1], b.x[1], 16 * eps, "reversed physical y");
        near(a.measure(), b.measure(), 16 * eps, "tile area");
        require(std::abs(a.measure() / m.ownerScale() - b.measure()) > 0.01, "missing area factor");
        m.orientation.axis[0] = 1;
        require(std::abs(quadratic<2>(peer().x)[0] - quadratic<2>(a.x)[0]) > 0.01,
            "unreversed trace control");
        reversed = true;
        break;
    }
    require(reversed, "no reversed hanging face");
}

}    // namespace

int main() {
    radial();
    annulus();
    rotatedAffine();
    translations();
    warp3();
    fallback();
    seam();
    check(Op<3>(cf::coreWedges<3>(), wedges<3>(),
        cf::uniform<3>(std::array{2, 2, 2, 2, 2, 2, 3})), "ball 2:1");
}
