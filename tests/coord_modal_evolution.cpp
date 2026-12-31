// End-to-end CPU modal convergence, seam crossing and balance checks.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string_view>
#include <vector>

#include "coord_modal_common.hpp"

namespace check_modal {

struct Norm {
    long double volume = 0, l1 = 0, l2 = 0;
    double maximum = 0;

    void add(double dv, double error) {
        volume += dv;
        l1 += dv * std::abs(error);
        l2 += dv * error * error;
        maximum = std::max(maximum, std::abs(error));
    }
    double one() const { return l1 / volume; }
    double two() const { return std::sqrt(l2 / volume); }
};

struct Error {
    Norm global, seam, average, seamAverage;
};

template <class Op, class Exact, class Source = cm::NoSource>
void evolve(Op const &op, typename Op::Field &u, Exact const &exact, double end,
    Source const &forcing = {}) {
    auto const initial = totals(op, u);
    auto boundary = initial;
    boundary.fill(0);
    auto source = boundary;
    double minDt = end, maxDt = 0, t = 0, theta = 1;
    int steps = 0, retries = 0;
    typename Op::Scratch scratch;
    while (t < end) {
        auto const step = op.advance(u, scratch, t, end - t, 0.68,
            [&](auto, auto const &p, double time, auto const &) { return exact(p.x, time); },
            forcing);
        for (int f = 0; f < Op::fields; ++f) {
            boundary[f] += step.boundary[f];
            source[f] += step.source[f];
        }
        t += step.dt;
        minDt = std::min(minDt, step.dt);
        maxDt = std::max(maxDt, step.dt);
        theta = std::min(theta, step.minTheta);
        retries += step.retries;
        require(++steps < 10000, "step budget");
    }
    auto const final = totals(op, u);
    double worst = 0;
    for (int f = 0; f < Op::fields; ++f) {
        double const residual = final[f] - initial[f] + boundary[f] - source[f];
        double const scale = 1 + std::abs(initial[f]) + std::abs(boundary[f]) + std::abs(source[f]);
        near(residual, 0, eps * (256 + 24 * steps) * scale, "RK conservation budget");
        worst = std::max(worst, std::abs(residual));
    }
    std::cout << " steps=" << steps << " dt=" << minDt << ".." << maxDt
              << " retries=" << retries << " theta=" << theta << " budget=" << worst;
}

template <int D, int N, class Law, class Exact>
Error errors(cm::Operator<D, N, Law> const &op,
    typename cm::Operator<D, N, Law>::Field const &u, Exact const &exact, double time) {
    using Cell = cm::Element<D, N>;
    constexpr bool scalar = Law::fields == 1;
    constexpr int density = scalar ? 0 : D;
    std::vector<bool> band(op.size());
    int hanging = 0;
    for (auto const &m : op.faces()) {
        if (m.rootSeam) band[m.owner] = band[m.peer] = true;
        hanging += m.tile >= 0;
    }
    Error err;
    double minRho = 1.e30, minP = 1.e30;
    for (cf::Index i = 0; i < op.size(); ++i) {
        auto const box = cf::bounds(op.leaf(i));
        long double mean = 0, volume = 0;
        // Independent quadrature for pointwise and physical cell-average errors.
        quadrature<D, dg_detail::Rule<8, Quadrature::gaussLegendre>>(
            [&](Point<D> const &s, double w) {
                auto const g = evaluate(op.root(i), box, s);
                auto const v = Cell::value(u[i], s);
                double const rho = exact(g.x, time)[density];
                double const e = v[density] - rho, dv = w * g.J;
                mean += dv * rho;
                volume += dv;
                err.global.add(dv, e);
                if (band[i]) err.seam.add(dv, e);
                minRho = std::min(minRho, v[density]);
                if constexpr (!scalar) minP = std::min(minP, v.getPressure());
            });
        double const delta = op.cell(i).mean(u[i])[density] - mean / volume;
        err.average.add(volume, delta);
        if (band[i]) err.seamAverage.add(volume, delta);
    }
    require(minRho > 0 && minP > 0 && err.seam.volume > 0, "positive state and seam band");
    std::cout << " hanging=" << hanging << " rhoMin=" << minRho;
    if constexpr (!scalar) std::cout << " pMin=" << minP;
    std::cout << " L1=" << err.global.one() << " L2=" << err.global.two()
              << " seamV=" << err.seam.volume << " seamL1=" << err.seam.one()
              << " seamL2=" << err.seam.two() << " seamMax=" << err.seam.maximum
              << " avgL1=" << err.average.one() << " seamAvgL1=" << err.seamAverage.one()
              << std::endl;
    return err;
}

void convergence(Error const &prev, Error const &e, double minimum) {
    if (prev.global.volume == 0) return;
    std::array const rates{std::log2(prev.global.one() / e.global.one()),
        std::log2(prev.global.two() / e.global.two()), std::log2(prev.seam.one() / e.seam.one()),
        std::log2(prev.seam.two() / e.seam.two())};
    std::cout << "  rates";
    for (double p : rates) std::cout << ' ' << p;
    std::cout << std::endl;
    for (double p : rates) require(p > minimum, "smooth convergence");
}

void diskProbe(int last) {
    using Op = cm::Operator<2, 2, cm::Advection<2>>;
    auto const exact = [](Point<2> const &x, double t) {
        return Op::State{1 + 0.2 * std::sin(2.7 * (x[0] - 0.8 * t) + 0.3) *
            std::cos(2.4 * (x[1] - 0.35 * t) - 0.17)};
    };
    Error prev;
    for (int level = 3; level <= last; ++level) {
        Op const op(cf::coreWedges<2>(), wedges<2>(), cf::uniform<2>(repeat<5>(level)),
            {{0.8, 0.35}});
        int seams = 0;
        for (auto const &m : op.faces()) seams += m.rootSeam;
        require(seams == (8 << level), "probe seam count");
        double peak = 0;
        {
            Op::Field constant(op.size()), rate;
            for (auto &v : constant) v[0][0] = 1;
            auto const balance = op.residual(constant, rate, 0.,
                [](auto, auto const &, double, auto const &v) { return v; });
            op.solve(rate);
            for (auto const &v : rate)
                for (auto const &mode : v) peak = std::max(peak, std::abs(mode[0]));
            require(peak < 128 * eps * balance.rate, "disk probe uniform derivative");
        }
        auto u = op.project([&](auto const &x) { return exact(x, 0.); });
        std::cout << "disk probe n=" << (1 << level) << " uniform=" << peak;
        evolve(op, u, exact, 0.6);
        auto const e = errors(op, u, exact, 0.6);
        convergence(prev, e, 1.45);
        if (level > 3) {
            require(e.average.one() < 0.4 * prev.average.one() &&
                    e.seamAverage.one() < 0.4 * prev.seamAverage.one(), "probe mean convergence");
        }
        prev = e;
    }
}

enum class Shape { affine, warped, disk, ball };

template <int D, int N>
void smooth(Shape shape) {
    using Op = cm::Operator<D, N>;
    bool const box = shape == Shape::affine || shape == Shape::warped;
    double const end = D == 3 ? 0.012 : 0.04;
    Point<D> v;
    v[0] = 0.27;
    v[1] = -0.19;
    if constexpr (D == 3) v[2] = 0.11;
    auto const profile = [&](Point<D> const &x, double t) {
        double wave = 0.15;
        for (int a = 0; a < D; ++a) {
            double const k = box ? 2 * std::numbers::pi : 1.35 + 0.3 * a;
            wave *= std::sin(k * (x[a] - v[a] * t) + 0.4 + a);
        }
        return wave;
    };
    auto const exact = [&](Point<D> const &x, double t) {
        return gas<D>(1 + (1 + t) * profile(x, t), v);
    };
    // Material density derivative is profile. Pressure and velocity are
    // constant, so only kinetic energy changes and the tau source vanishes.
    auto const forcing = [&](Point<D> const &x, double t, auto const &) {
        Gas<D> s;
        double const rho = profile(x, t);
        s.setDensity(rho);
        double energy = 0;
        for (int d = 0; d < D; ++d) {
            s[d] = rho * v[d];
            energy += 0.5 * s[d] * v[d];
        }
        s.setEnergy(energy);
        return s;
    };
    Error prev;
    int const start = D == 3 ? 1 : box ? 3 : 2;
    for (int level = start; level < start + 3; ++level) {
        auto mesh = cf::coreWedges<D>();
        auto roots = wedges<D>();
        if constexpr (D == 2) {
            if (box) {
                mesh = cf::Connectivity<2>{};
                mesh.periodic({0, 0}, {0, 1}, {1., 0.});
                mesh.periodic({0, 2}, {0, 3}, {0., 1.});
                roots.clear();
                roots.push_back(shape == Shape::warped ? Root<2>::warp(0) :
                    Root<2>::affine(0, {0., 0.}, {1., 1.}));
            }
        }
        std::vector<int> levels(roots.size(), level);
        if (shape == Shape::disk) ++levels[3];
        // Split a boundary leaf for a true curved radial mortar on the ball.
        auto leaves = cf::uniform<D>(levels);
        if constexpr (D == 3) {
            auto const last = leaves.back();
            leaves.pop_back();
            for (int c = 0; c < 8; ++c) leaves.push_back(last.child(c));
        }
        Op const op(mesh, std::move(roots), std::move(leaves));
        auto u = op.project([&](auto const &x) { return exact(x, 0.); });
        constexpr char const *names[] = {"affine", "warped", "disk", "ball"};
        std::cout << names[static_cast<int>(shape)] << " order=" << N << " n=" << (1 << level);
        evolve(op, u, exact, end, forcing);
        auto const e = errors(op, u, exact, end);
        convergence(prev, e, N - 0.85);
        prev = e;
    }
}

void vortex() {
    using Op = cm::Operator<2, 3>;
    auto const exact = [](Point<2> x, double t) {
        // Translated isentropic vortex, center moves from x=0.4 to x=0.6.
        double const a = (x[0] - 0.4 - t) / 0.32, b = (x[1] - 0.1 * t) / 0.32;
        double const w = 0.45 * std::exp(0.5 * (1 - a * a - b * b));
        double const temp = 1 - w * w * Gas<2>::kGammaMinusOne / (2 * Gas<2>::kGamma);
        double const rho = std::pow(temp, Gas<2>::kInverseGammaMinusOne);
        return gas<2>(rho, {1 - w * b, 0.1 + w * a}, rho * temp);
    };
    Error prev;
    for (int l : {2, 3, 4}) {
        Op const op(cf::coreWedges<2>(), wedges<2>(),
            cf::uniform<2>(std::array{l, l + 1, l, l, l}));
        auto u = op.project([&](auto const &x) { return exact(x, 0.); });
        std::cout << "vortex n=" << (1 << l);
        evolve(op, u, exact, 0.2);
        auto const e = errors(op, u, exact, 0.2);
        convergence(prev, e, 1.3);
        prev = e;
    }
}

// Sod with a left rarefaction, contact and right shock. The +y wedge
// reverses the core tangent, and its cells are half the logical width.
void sod() {
    using Op = cm::Operator<2, 2, cm::Euler<2, std::ratio<7, 5>>>;
    using State = Op::State;
    auto const exact = [](Point<2> const &x, double t) {
        auto const make = [](double rho, double v, double p) {
            State u;
            double const e = p * State::kInverseGammaMinusOne;
            u[1] = rho * v;
            u.setDensity(rho);
            u.setEnergy(e + 0.5 * rho * v * v);
            u.setTau(State::entropyTracer(e));
            return u;
        };
        double const xi = t > 0 ? (x[1] - 0.375) / t : x[1] < 0.375 ? -10 : 10;
        constexpr double p = 0.3031301780506468, v = 0.9274526200489499;
        double const a = std::sqrt(1.4);
        if (xi < -a) return make(1., 0., 1.);
        if (xi < v - a * std::pow(p, 1. / 7)) {
            double const u = (a + xi) / 1.2;
            return make(std::pow((u - xi) / a, 5), u, std::pow((u - xi) / a, 7));
        }
        if (xi < v) return make(std::pow(p, 1. / 1.4), v, p);
        if (xi < 1.752155732030178) return make(0.265573711705307, v, p);
        return make(0.125, 0., 0.1);
    };
    Op const op(cf::coreWedges<2>(), wedges<2>(), cf::uniform<2>(std::array{4, 4, 4, 5, 4}));
    auto u = op.project([&](auto const &x) { return exact(x, 0.); });
    std::cout << "Sod n=16";
    evolve(op, u, exact, 0.14);
    auto const e = errors(op, u, exact, 0.14);
    require(e.global.one() < 0.035 && e.seam.one() < 0.065, "Sod density error");
    auto const pressure = [&](double y) {
        Point<2> const x{0.01, y};
        for (cf::Index i = 0; i < op.size(); ++i) {
            if (op.leaf(i).root != 3) continue;
            auto const local = inverse(op.root(i), cf::bounds(op.leaf(i)), x);
            if (local) return Op::Cell::value(u[i], *local).getPressure();
        }
        throw std::runtime_error("Sod sample outside wedge");
    };
    double const behind = pressure(0.55), ahead = pressure(0.76);
    std::cout << "  pressure jump " << behind << " -> " << ahead << std::endl;
    require(behind > 0.22 && behind < 0.42 && std::abs(ahead - 0.1) < 0.04, "shock crossing");
}

void rotation() {
    using Op = cm::Operator<3, 3>;
    auto const exact = [](Point<3> const &x, double) {
        return gas<3>(1., {-0.25 * x[1], 0.25 * x[0], 0.},
            1. + (x[0] * x[0] + x[1] * x[1]) / 32.);
    };
    double previous = 1.;
    for (int l : {1, 2}) {
        Op const op(cf::coreWedges<3>(2), wedges<3>(2), cf::uniform<3>(repeat<5>(l)));
        auto u = op.project([&](auto const &x) { return exact(x, 0.); });
        Op::Field rhs;
        op.residual(u, rhs, 0., [&](auto, auto const &p, double t, auto const &) {
            return exact(p.x, t);
        });
        op.solve(rhs);
        auto const initial = u;
        std::cout << "cylinder n=" << (1 << l);
        evolve(op, u, exact, 0.02);
        Norm force[2], pressure[2];
        long double angular[2]{};
        for (cf::Index i = 0; i < op.size(); ++i) {
            auto const box = cf::bounds(op.leaf(i));
            int const j = op.leaf(i).root != 0;
            quadrature<3, dg_detail::Rule<8, Quadrature::gaussLegendre>>(
                [&](Point<3> const &s, double w) {
                    auto const g = evaluate(op.root(i), box, s);
                    auto const [x, y, z] = g.x;
                    auto const a = Op::Cell::value(initial[i], s);
                    auto const b = Op::Cell::value(u[i], s);
                    auto const rate = Op::Cell::value(rhs[i], s);
                    double const dv = w * g.J;
                    force[j].add(dv, (x * rate[0] + y * rate[1]) / std::hypot(x, y));
                    angular[j] += dv * (x * (b[1] - a[1]) - y * (b[0] - a[0]));
                    pressure[j].add(dv, b.getPressure() - a.getPressure());
                });
        }
        for (int j : {0, 1}) {
            std::cout << (j ? " shell" : " core") << " radial=" << force[j].one()
                      << " dL=" << angular[j] << " dp=" << pressure[j].one();
            require(std::abs(angular[j]) < 0.01 && pressure[j].one() < 0.01, "rotation drift");
        }
        std::cout << std::endl;
        require(force[1].one() < 0.6 * previous, "decreasing shell radial residual");
        previous = force[1].one();
    }
}

}    // namespace check_modal

int main(int argc, char **argv) {
    using namespace check_modal;
    std::cout << std::setprecision(7);
    require(argc == 2, "expected a modal case");
    std::string_view const name(argv[1]);
    if (name == "probe") diskProbe(6);
    else if (name == "boxes") {
        for (auto shape : {Shape::affine, Shape::warped, Shape::disk}) {
            smooth<2, 2>(shape);
            smooth<2, 3>(shape);
        }
    } else if (name == "ball") {
        smooth<3, 2>(Shape::ball);
        smooth<3, 3>(Shape::ball);
    } else if (name == "vortex") vortex();
    else if (name == "sod") sod();
    else if (name == "rotation") rotation();
    else throw std::invalid_argument("unknown modal case");
}
