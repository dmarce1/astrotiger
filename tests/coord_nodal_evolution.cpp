// End-to-end checks for the synchronized reference steppers.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "coord/nodal_step.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace cn = coord::nodal;
using cn::Method;

template <int N>
using Hydro = cn::Operator<2, N>;

template <int N>
auto disk(int level) {
    return Hydro<N>(cf::coreWedges<2>(), wedges<2>(),
        cf::uniform<2>(std::array{level, level, level, level + 1, level}));
}

template <int N>
void evolve(Hydro<N> const &op, typename Hydro<N>::Field &u, Method method, double end,
    auto const &boundary, typename Hydro<N>::Flags flags = {}) {
    auto const start = totals(op, u);
    decltype(totals(op, u)) boundaryFlux{};
    cn::Stepper<2, N> work;
    double t = 0, theta = 1;
    int n = 0, retries = 0;
    while (t < end) {
        auto const step = work.advance(op, u, t, end - t, 0.46, method, boundary, {}, flags);
        for (int f = 0; f < Hydro<N>::fields; ++f) {
            boundaryFlux[f] += step.boundary[f];
            require(step.source[f] == 0, "unexpected source");
        }
        t += step.dt;
        theta = std::min(theta, step.minTheta);
        retries += step.retries;
        require(++n < 10000, "timestep stalled");
    }
    auto const final = totals(op, u);
    double peak = 0;
    for (int f = 0; f < Hydro<N>::fields; ++f) {
        double const defect = std::abs(final[f] - start[f] + boundaryFlux[f]);
        double const scale = 1 + std::abs(start[f]) + std::abs(boundaryFlux[f]);
        require(defect <= (256 + 24 * n) * eps * scale, "Euler integral budget");
        peak = std::max(peak, defect);
    }
    std::cout << (method == Method::rk ? "RK" : "ADER") << " P" << N - 1 << " steps "
              << n << " retries " << retries << " theta " << theta << " balance " << peak;
}

template <int N>
void transport(Method method) {
    std::array<double, 4> previous{};
    for (int level : {2, 3, 4}) {
        auto const op = disk<N>(level);
        double const end = 0.04;
        auto const exact = [](Point<2> const &x, double t) {
            Point<2> const v{0.27, -0.19};
            double const f = 0.15 * std::sin(2.7 * (x[0] - v[0] * t) + 0.3) *
                std::cos(2.4 * (x[1] - v[1] * t) - 0.17);
            return gas<2>(1 + f, v);
        };
        auto u = op.project([&](auto const &x) { return exact(x, 0.); });
        evolve(op, u, method, end, [&](auto, auto const &p, double t, auto const &) {
            return exact(p.x, t);
        });
        std::vector<bool> seam(op.size());
        for (auto const &m : op.faces())
            if (m.rootSeam) seam[m.owner] = seam[m.peer] = true;
        std::array<double, 4> error{};
        double volume = 0, band = 0;
        for (cf::Index i = 0; i < op.size(); ++i) {
            auto const box = cf::bounds(op.leaf(i));
            quadrature<2, dg_detail::Rule<8, Quadrature::gaussLegendre>>(
                [&](auto const &s, double w) {
                    auto const g = evaluate(op.root(i), box, s);
                    auto const v = Hydro<N>::Cell::value(u[i], s);
                    double const e = std::abs(v.getDensity() - exact(g.x, end).getDensity());
                    w *= g.J;
                    volume += w;
                    error[0] += w * e;
                    error[1] += w * e * e;
                    if (seam[i]) {
                        band += w;
                        error[2] += w * e;
                        error[3] += w * e * e;
                    }
                });
        }
        near(volume, 4 * std::numbers::pi, 5.e-10, "independent disk volume");
        require(band > 0 && band < volume, "empty seam band or interior");
        std::cout << " width " << (1 << level) << " band " << band;
        for (int k = 0; k < 4; ++k) {
            error[k] /= k < 2 ? volume : band;
            if (k & 1) error[k] = std::sqrt(error[k]);
            std::cout << " error " << error[k];
            if (level > 2) {
                double const rate = std::log2(previous[k] / error[k]);
                std::cout << " rate " << rate << std::flush;
                require(rate > N - 0.85, "smooth spatial convergence");
            }
        }
        previous = error;
        std::cout << '\n';
    }
}

template <int N>
void timeOrder(Method method) {
    using Law = cm::Advection<2>;
    using Op = cn::Operator<2, N, Law>;
    Op const op(cf::Connectivity<2>{}, {Root<2>::warp(0)}, cf::uniform<2>(std::array{0}),
        {{0., 0.}});
    cn::Stepper<2, N, Law> work;
    auto const bc = [](auto, auto const &, double, auto const &v) { return v; };
    double last = 0;
    for (int n : {4, 8, 16}) {
        auto u = op.project([](auto const &) { return Law::State{1.}; });
        double source = 0;
        for (int j = 0; j < n; ++j) {
            auto const step = work.advance(op, u, j * 1. / n, 1. / n, 0.5, method, bc,
                [](auto const &, double, auto const &v) { return Law::State{-v[0]}; });
            source += step.source[0];
        }
        double const amount = totals(op, u)[0];
        near(amount - 1, source, 128 * eps, "time source budget");
        double const error = std::abs(amount - std::exp(-1.));
        if (last) {
            double const rate = std::log2(last / error);
            std::cout << (method == Method::rk ? "RK" : "ADER") << " P" << N - 1
                      << " time n " << n << " rate " << rate << '\n';
            require(rate > N - 0.2, "temporal order");
        }
        last = error;
    }
}

void shock(Method method) {
    // Normal Mach 2 shock, gamma=5/3, upstream rho=p=1, v=0.
    double const speed = 2 * std::sqrt(5. / 3), end = 0.105;
    auto const profile = [=](double y, double t) {
        if (y > 0.375 + speed * t) return gas<2>(1., {0., 0.});
        auto v = gas<2>(16. / 7, {0., 9. / 16 * speed}, 4.75);
        v.setTau((16. / 7) * gas<2>(1., {0., 0.}).getTau());
        return v;
    };
    auto const op = disk<2>(3);
    auto u = op.project([&](auto const &x) { return profile(x[1], 0); });
    std::vector<std::uint8_t> flags(op.size());
    for (cf::Index i = 0; i < op.size(); ++i) {
        double const y = position(op.root(i), cf::bounds(op.leaf(i)), {})[1];
        flags[i] = y > 0.1 && y < 0.95;
    }
    int flipped = 0, mixed = 0;
    for (auto const &m : op.faces()) {
        if (m.tile >= 0 && m.rootSeam && m.orientation.axis[0] < 0 &&
            op.leaf(m.owner).root == 0 && flags[m.owner] && flags[m.peer]) ++flipped;
        if (flags[m.owner] != flags[m.peer]) ++mixed;
    }
    require(flipped && mixed, "rotated FV and mixed mortars");
    evolve(op, u, method, end, [&](auto, auto const &p, double t, auto const &) {
        return profile(p.x[1], t);
    }, flags);
    double minPressure = 10, minDensity = 10, behind = 0, ahead = 0;
    int left = 0, right = 0;
    for (cf::Index i = 0; i < op.size(); ++i) {
        auto const box = cf::bounds(op.leaf(i));
        for (int k = 0; k < Hydro<2>::Cell::count; ++k) {
            auto const x = position(op.root(i), box, Hydro<2>::Cell::node(k));
            auto const &v = u[i][k];
            minDensity = std::min(minDensity, v.getDensity());
            minPressure = std::min(minPressure, v.getPressure());
            if (std::abs(x[0]) > 0.16) continue;
            if (x[1] > 0.5 && x[1] < 0.56) {
                behind += v.getPressure();
                ++left;
            }
            if (x[1] > 0.775 && x[1] < 0.85) {
                ahead += v.getPressure();
                ++right;
            }
        }
    }
    require(left && right, "missing shock probes");
    behind /= left;
    ahead /= right;
    std::cout << " p behind " << behind << " ahead " << ahead << " minima " << minDensity
              << ' ' << minPressure << '\n';
    require(behind > 3 && behind < 5.25 && ahead > 0.8 && ahead < 1.8, "shock crossing");
    require(minDensity > 0 && minPressure > 0, "inadmissible nodal shock");
}

void recovery(Method method) {
    using Op = cn::Operator<2, 3>;
    Op const op(cf::Connectivity<2>{}, {Root<2>::warp(0)}, cf::uniform<2>(std::array{0}));
    auto u = op.project([](auto const &) { return gas<2>(1., {0., 0.}); });
    auto invalid = u[0];
    invalid[0].setDensity(std::numeric_limits<double>::infinity());
    auto const snapshot = invalid;
    require(op.limit(0, invalid) < 0 && invalid == snapshot, "invalid density accepted or changed");
    invalid = u[0];
    invalid[0].setEnergy(std::numeric_limits<double>::quiet_NaN());
    require(op.limit(0, invalid) < 0 && std::isnan(invalid[0].getEnergy()), "NaN energy accepted");
    auto troubled = u[0];
    troubled.front().setDensity(-0.5);
    auto const before = op.cell(0).integral(troubled);
    double const theta = op.limit(0, troubled);
    require(theta > 0 && theta < 1, "limiter did not engage");
    auto const after = op.cell(0).integral(troubled);
    for (int f = 0; f < Op::fields; ++f) near(after[f], before[f], 32 * eps, "mean limiter");
    for (double x : {-1., -0.6, 0.6, 1.})
        require(Op::Cell::value(troubled, {x, -1.}).getDensity() > 0, "negative limited trace");
    cn::Stepper<2, 3> work;
    auto const bc = [](auto, auto const &, double, auto const &v) { return v; };
    double sink = -200.;
    auto const source = [&](auto const &, double, auto const &) {
        Op::State s;
        s.setDensity(sink);
        return s;
    };
    auto const step = work.advance(op, u, 0., 0.006, 0.9, method, bc, source);
    require(step.retries == 1, "negative state must reject trial");
    near(step.source.getDensity(), -0.6, 64 * eps, "rejected source leaked");
    near(totals(op, u)[2], 0.4, 64 * eps, "accepted density");
    auto const accepted = u;
    sink = -1.e12;
    bool rejected = false;
    try {
        work.advance(op, u, step.dt, 0.006, 0.9, method, bc, source);
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && u == accepted, "retry exhaustion rollback");
}

}    // namespace

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    std::cout << std::unitbuf;
    std::string_view const name(argv[1]);
    for (auto method : {Method::rk, Method::ader}) {
        if (name == "transport") {
            transport<2>(method);
            transport<3>(method);
            transport<4>(method);
        } else if (name == "steps") {
            timeOrder<2>(method);
            timeOrder<3>(method);
            timeOrder<4>(method);
            recovery(method);
        } else if (name == "shock") shock(method);
        else return 2;
    }
}
