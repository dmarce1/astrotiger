// CPU reference for the static, synchronized finite-volume path.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <ratio>
#include <string_view>
#include <vector>

#include "coord/weno.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace cw = coord::weno;
using cf::Index;

using Scalar = cm::Advection<2>::State;

Scalar wave(Point<2> const &x, double t) {
    return {1 + 0.2 * std::sin(2.7 * (x[0] - 0.8 * t) + 0.3) *
        std::cos(2.4 * (x[1] - 0.35 * t) - 0.17)};
}

struct Norm {
    long double volume = 0, l1 = 0, l2 = 0;
    void add(double dv, double e) {
        volume += dv;
        l1 += dv * std::abs(e);
        l2 += dv * e * e;
    }
    double one() const { return l1 / volume; }
    double two() const { return std::sqrt(l2 / volume); }
};

struct Errors {
    Norm global, seam;
    void report(Errors const &previous, double threshold) const {
        std::cout << " L1=" << global.one() << " L2=" << global.two()
                  << " seamL1=" << seam.one() << " seamL2=" << seam.two() << std::endl;
        if (!previous.global.volume) return;
        std::array const rates{std::log2(previous.global.one() / global.one()),
            std::log2(previous.global.two() / global.two()),
            std::log2(previous.seam.one() / seam.one()), std::log2(previous.seam.two() / seam.two())};
        std::cout << "  rates";
        for (double p : rates) std::cout << ' ' << p;
        std::cout << std::endl;
        for (double p : rates) require(p > threshold, "mapped convergence");
    }
};

template <class Op>
auto band(Op const &op) {
    std::vector<bool> seam(op.size());
    for (auto const &m : op.faces())
        if (m.rootSeam) seam[m.owner] = seam[m.peer] = true;
    int fallback = 0, seamFallback = 0;
    double condition = 0;
    if constexpr (Op::order == 3) {
        for (Index i = 0; i < op.size(); ++i) {
            condition = std::max(condition, op.fit(i).condition());
            fallback += op.fit(i).fallback();
            seamFallback += seam[i] && op.fit(i).fallback();
        }
        std::cout << " cond=" << condition << " fallback=" << fallback << '/' << op.size()
                  << " seamFallback=" << seamFallback << '/' << std::count(seam.begin(), seam.end(), true);
        require(fallback == 0, "unexpected order drop");
    }
    return seam;
}

template <class Op>
auto integrals(Op const &op, typename Op::Field const &u) {
    std::array<long double, Op::fields> q{};
    for (Index i = 0; i < op.size(); ++i)
        for (int f = 0; f < Op::fields; ++f) q[f] += op.cell(i).volume() * u[i][f];
    return q;
}

// Synchronized validation driver. Only the weak constant test contributes to
// the mean update. Regenerate all higher modes at every RK stage.
template <class Op>
Errors evolve(Op const &op, auto const &exact, double end) {
    using RK = Rk3Stage3<double>;
    using State = typename Op::State;
    auto const seam = band(op);
    auto u = op.project([&](auto const &x) { return exact(x, 0.); });
    auto const initial = integrals(op, u);
    typename Op::Field stage(op.size());
    typename Op::Modal::Field modes(op.size()), weak;
    std::array<long double, Op::fields> outward{};
    double t = 0, theta = 1;
    int steps = 0, limited = 0, seamLimited = 0;
    auto const boundary = [&](auto, auto const &p, double time, auto const &) {
        return exact(p.x, time);
    };
    while (t < end) {
        double dt = end - t;
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto const &v = s ? stage : u;
            for (Index i = 0; i < op.size(); ++i) {
                double const a = op.reconstruct(i, v, modes[i]);
                require(a >= 0, "inadmissible stage");
                theta = std::min(theta, a);
                limited += a < 1;
                seamLimited += a < 1 && seam[i];
            }
            auto const balance = op.transport().residual(modes, weak, t + RK::c(s) * dt, boundary);
            double const rate = balance.rate / (2 * Op::order - 1);
            if (!s) dt = std::min(dt, 0.35 / rate);
            require(dt * rate <= 0.65 && t + dt > t, "FV CFL");
            for (int f = 0; f < Op::fields; ++f)
                outward[f] += RK::b(s) * dt * balance.boundary[f];
            double const alpha = !s ? 1 : s == 1 ? 0.25 : RK::b(2);
            for (Index i = 0; i < op.size(); ++i) {
                double const ratio = dt / op.cell(i).volume();
                for (int f = 0; f < Op::fields; ++f) {
                    double const base = u[i][f];
                    stage[i][f] = base + alpha * (v[i][f] - base + ratio * weak[i][0][f]);
                }
            }
        }
        t += dt;
        stage.swap(u);
        require(++steps < 1000, "step limit");
    }
    auto const final = integrals(op, u);
    double budget = 0;
    for (int f = 0; f < Op::fields; ++f) {
        double const defect = final[f] - initial[f] + outward[f];
        double const scale = 1 + std::abs(initial[f]) + std::abs(outward[f]);
        near(defect, 0, (256 + 24 * steps) * eps * scale, "FV component budget");
        budget = std::max(budget, std::abs(defect));
    }
    constexpr bool gas = Op::fields > 1;
    constexpr int density = gas ? 2 : 0;
    Errors err;
    double rhoMin = 1.e30, pMin = 1.e30;
    for (Index i = 0; i < op.size(); ++i) {
        require(op.reconstruct(i, u, modes[i]) >= 0, "invalid accepted mean");
        long double integral = 0, vol = 0;
        auto const box = cf::bounds(op.leaf(i));
        quadrature<2, dg_detail::Rule<10, Quadrature::gaussLegendre>>(
            [&](Point<2> const &s, double w) {
                auto const g = evaluate(op.root(i), box, s);
                State const v = Op::Cell::value(modes[i], s);
                rhoMin = std::min(rhoMin, v[density]);
                if constexpr (gas) pMin = std::min(pMin, v.getPressure());
                integral += w * g.J * exact(g.x, end)[density];
                vol += w * g.J;
            });
        double const e = u[i][density] - integral / vol;
        err.global.add(vol, e);
        if (seam[i]) err.seam.add(vol, e);
    }
    require(rhoMin > 0 && pMin > 0 && err.seam.volume > 0, "positive mapped states and seam");
    std::cout << " steps=" << steps << " limited=" << limited << '/' << 3 * steps * op.size()
              << " seamLimited=" << seamLimited << " theta=" << theta << " budget=" << budget
              << " rhoMin=" << rhoMin;
    if constexpr (gas) {
        auto const pressure = [&](double y) {
            Point<2> const x{0.01, y};
            for (Index i = 0; i < op.size(); ++i) {
                if (op.leaf(i).root != 3) continue;
                auto const s = inverse(op.root(i), cf::bounds(op.leaf(i)), x);
                if (s) return Op::Cell::value(modes[i], *s).getPressure();
            }
            throw std::runtime_error("missing shock sample");
        };
        double const behind = pressure(0.55), ahead = pressure(0.76);
        std::cout << " pMin=" << pMin << " behind=" << behind << " ahead=" << ahead << std::endl;
        require(behind > 0.22 && behind < 0.42 && std::abs(ahead - 0.1) < 0.04, "shock position");
    }
    return err;
}

template <int N>
void advection(bool hanging) {
    Errors previous;
    for (int l : {3, 4, 5}) {
        std::cout << "advection order=" << N << " n=" << (1 << l) << " hanging=" << hanging;
        using Op = cw::Operator<2, N, cm::Advection<2>>;
        Op const op(cf::coreWedges<2>(), wedges<2>(),
            cf::uniform<2>(std::array{l, l, l, l + hanging, l}), {{0.8, 0.35}});
        auto const current = evolve(op, wave, 0.6);
        current.report(previous, N == 3 ? 2.25 : 0.45);
        previous = current;
    }
}

using Probe = cw::Operator<2, 3, cm::Advection<2>>;

// Continue a fine affine chart across x=0. Its virtual cells on the coarse side
// are exact children. Integrate over the children, then fit a second stencil.
void virtualSeam() {
    cf::Connectivity<2> mesh(2);
    mesh.connect({0, 1}, {1, 0});
    std::vector<Root<2>> const roots{Root<2>::affine(0, {-1., 0.}, {0., 1.}),
        Root<2>::affine(1, {0., 0.}, {1., 1.})};
    double previousDirect = 0, previousVirtual = 0;
    for (int l : {3, 4, 5}) {
        Probe const mixed(mesh, roots, cf::uniform<2>(std::array{l, l + 1}));
        Probe const continued(mesh, roots, cf::uniform<2>(std::array{l + 1, l + 1}));
        auto const u = mixed.project([](auto const &x) { return wave(x, 0.); });
        Probe::Field v(continued.size());
        cw::Transfer const policy(mixed, u);
        Index const coarse = 1 << (2 * l);
        for (Index i = 0; i < coarse; ++i) {
            double integral = 0;
            for (int b = 0; b < 4; ++b) {
                Index const j = 4 * i + b;
                v[j] = policy.prolong(mixed, i, u[i], continued, j, b);
                integral += continued.integral(j, v[j])[0];
            }
            near(integral, mixed.integral(i, u[i])[0], 64 * eps * mixed.cell(i).volume(),
                "nonconservative virtual donor");
        }
        std::copy(u.begin() + coarse, u.end(), v.begin() + 4 * coarse);
        Norm direct, ghost;
        for (auto const &m : mixed.faces()) {
            if (!m.rootSeam) continue;
            require(m.tile >= 0, "missing coarse virtual parent");
            Index const i = m.peer, j = i + 3 * coarse;
            auto const x = cf::ownerPoint(m, mixed.leaf(m.owner), mixed.root(m.owner), {}).x;
            double const y = wave(x, 0.)[0];
            direct.add(1, mixed.polynomial(i, u).value(mixed.moments(i), x)[0] - y);
            ghost.add(1, continued.polynomial(j, v).value(continued.moments(j), x)[0] - y);
        }
        std::cout << "affine n=" << (1 << l) << " direct=" << direct.one()
                  << " virtual=" << ghost.one() << std::endl;
        require(direct.volume == (2 << l), "virtual samples");
        if (previousDirect)
            require(direct.one() * 5 < previousDirect && ghost.one() * 5 < previousVirtual,
                "virtual convergence");
        previousDirect = direct.one();
        previousVirtual = ghost.one();
    }
}

// Both traces at a common physical mortar point, including rotated and reversed
// tiles. Also check L1 and RMS over the full cells and their incident seam band.
void seams() {
    virtualSeam();
    Errors previous;
    for (int l : {3, 4, 5}) {
        Probe const op(cf::coreWedges<2>(), wedges<2>(),
            cf::uniform<2>(std::array{l, l, l, l + 1, l}), {{0.8, 0.35}});
        std::cout << "reconstruction n=" << (1 << l);
        auto const seam = band(op);
        auto const u = op.project([](auto const &x) { return wave(x, 0.); });
        Errors errors;
        Probe::Modal::Field modes(op.size()), weak;
        Probe::Field const uniform(op.size(), Scalar{1.25});
        for (Index i = 0; i < op.size(); ++i) {
            auto const p = op.polynomial(i, u);
            quadrature<2, dg_detail::Rule<8, Quadrature::gaussLegendre>>(
                [&](Point<2> const &s, double w) {
                    auto const g = evaluate(op.root(i), cf::bounds(op.leaf(i)), s);
                    double const e = p.value(op.moments(i), g.x)[0] - wave(g.x, 0.)[0];
                    errors.global.add(w * g.J, e);
                    if (seam[i]) errors.seam.add(w * g.J, e);
                });
            op.reconstruct(i, uniform, modes[i]);
            require(modes[i] == Probe::Modes{uniform[i]}, "nonconstant free stream");
        }
        auto const balance = op.transport().residual(modes, weak, 0.,
            [](auto, auto const &, double, auto const &v) { return v; });
        for (Index i = 0; i < op.size(); ++i)
            near(weak[i][0][0], 0, 128 * eps * balance.rate * op.cell(i).volume(),
                "uniform FV weak rate");
        Norm traces;
        for (auto const &m : op.faces()) {
            if (!m.rootSeam) continue;
            for (double s : {-0.7, 0.1, 0.6}) {
                auto const a = cf::ownerPoint(m, op.leaf(m.owner), op.root(m.owner), {s});
                auto const b = cf::peerPoint(m, op.leaf(m.peer), op.root(m.peer), {s});
                for (int d = 0; d < 2; ++d) near(a.x[d], b.x[d], 16 * eps, "seam points");
                for (Index i : {m.owner, m.peer})
                    traces.add(a.measure(), op.polynomial(i, u).value(op.moments(i), a.x)[0] -
                        wave(a.x, 0.)[0]);
            }
        }
        std::cout << " trace=" << traces.one();
        require(traces.one() < 0.01 && traces.one() < 3 * errors.seam.one(), "seam trace");
        errors.report(previous, 2.4);
        previous = errors;
    }
}

void shock() {
    // Same gamma=1.4 Sod data as the modal reference. The shock crosses y=0.5
    // at a reversed hanging interface before reaching y=0.6203.
    using Op = cw::Operator<2, 3, cm::Euler<2, std::ratio<7, 5>>>;
    auto const exact = [](Point<2> const &x, double t) {
        auto const make = [](double rho, double v, double pressure) {
            Op::State u;
            double const e = pressure * Op::State::kInverseGammaMinusOne;
            u[1] = rho * v;
            u.setDensity(rho);
            u.setEnergy(e + 0.5 * rho * v * v);
            u.setTau(Op::State::entropyTracer(e));
            return u;
        };
        double const xi = t > 0 ? (x[1] - 0.375) / t : x[1] < 0.375 ? -10 : 10;
        constexpr double p = 0.3031301780506468, v = 0.9274526200489499;
        double const a = std::sqrt(1.4);
        if (xi < -a) return make(1., 0., 1.);
        if (xi < v - a * std::pow(p, 1. / 7)) {
            double const vel = (a + xi) / 1.2;
            return make(std::pow((vel - xi) / a, 5), vel, std::pow((vel - xi) / a, 7));
        }
        if (xi < v) return make(std::pow(p, 1. / 1.4), v, p);
        if (xi < 1.752155732030178) return make(0.265573711705307, v, p);
        return make(0.125, 0., 0.1);
    };
    Op const op(cf::coreWedges<2>(), wedges<2>(), cf::uniform<2>(std::array{4, 4, 4, 5, 4}));
    auto const e = evolve(op, exact, 0.14);
    e.report({}, 0);
    require(e.global.one() < 0.05 && e.seam.one() < 0.08, "Sod density");
}

}    // namespace

int main(int argc, char **argv) {
    require(argc == 2, "expected a WENO test case");
    std::cout << std::setprecision(7);
    std::string_view const name(argv[1]);
    if (name == "wave") {
        advection<1>(true);
        advection<3>(false);
        advection<3>(true);
    } else if (name == "shock") shock();
    else if (name == "seams") seams();
    else throw std::invalid_argument("unknown WENO test");
}
