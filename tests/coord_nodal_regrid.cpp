// A moving Euler contact traverses the circular seam of two adaptive annuli.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/amr.hpp"
#include "coord/nodal_step.hpp"
#include "coord/nodal_transfer.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace ca = coord::adaptivity;
namespace cn = coord::nodal;
using ca::Tag;
using cf::Index;
using cn::Method;
using Op = cn::Operator<2, 3>;
using Policy = cn::Transfer<2, 3>;
using State = Op::State;
using Amount = std::array<long double, Op::fields>;
using Errors = std::array<double, 6>;

constexpr double pi = std::numbers::pi;
constexpr double crossing = 0.09, finish = 0.18;
constexpr Point<2> velocity{1., 0.25};

Op build(std::vector<cf::Leaf<2>> leaves) {
    cf::Connectivity<2> mesh(2);
    mesh.connect({0, 1}, {1, 0});
    for (Index r : {0u, 1u}) mesh.periodic({r, 2}, {r, 3});
    return Op(mesh, {Root<2>::annulus(0, 0.4, 1.), Root<2>::annulus(1, 1., 1.6)},
        std::move(leaves));
}

State exact(Point<2> const &x, double t) {
    double const a = x[0] - 0.8 - velocity[0] * (t - crossing);
    double const b = x[1] - 0.6 - velocity[1] * (t - crossing);
    return gas<2>(1 + 0.2 * std::exp(-3 * (a * a + b * b)), velocity, 0.45);
}

State exterior(cf::RootFace, FacePoint<2> const &p, double t, State const &) {
    return exact(p.x, t);
}

// Direct polar coordinates. On these maps J is linear in the radial
// coordinate, so a three-point Gauss rule integrates J times Q2 exactly.
double radius(cf::Leaf<2> const &leaf, double s) {
    return 0.4 + 0.6 * (leaf.root + (leaf.lower[0] + 0.5 * (1 + s)) / (1 << leaf.level));
}

Amount physical(Op const &op, Op::Field const &u) {
    Amount q{};
    double const a = std::sqrt(3. / 5);
    std::array const x{-a, 0., a};
    constexpr std::array w{5. / 9, 8. / 9, 5. / 9};
    for (Index i = 0; i < op.size(); ++i) {
        auto const &leaf = op.leaf(i);
        double const h = 1. / (1 << leaf.level);
        for (int j = 0; j < 3; ++j) {
            double const jac = 0.3 * pi * h * h * radius(leaf, x[j]);
            for (int k = 0; k < 3; ++k) {
                long double const dv = jac * w[j] * w[k];
                for (int f = 0; f < Op::fields; ++f) q[f] += dv * u[i][3 * j + k][f];
            }
        }
    }
    return q;
}

struct Minimum {
    double rho = 10, pressure = 10, tau = 10;

    void check(Op::Field const &u) {
        for (auto const &cell : u) {
            for (auto const &v : cell) {
                double const r = v.getDensity();
                require(r > 0 && v.getTau() > 0, "nonpositive nodal density or tracer");
                double const p = State::kGammaMinusOne * v.energyResidual(1 / r);
                require(p > 0, "nonpositive nodal thermal pressure");
                rho = std::min(rho, r);
                pressure = std::min(pressure, p);
                tau = std::min(tau, v.getTau());
            }
        }
    }
};

struct Norm {
    long double volume = 0, absolute = 0, square = 0;
    void add(double dv, double e) {
        volume += dv;
        absolute += dv * std::abs(e);
        square += dv * e * e;
    }
};

Errors measure(Op const &op, Op::Field const &u, double arcError, double boundaryError) {
    // Independently evaluate the three cardinal polynomials on each axis.
    auto const basis = [](double x) {
        double const z = x * std::sqrt(5. / 3);
        return std::array{0.5 * z * (z - 1), 1 - z * z, 0.5 * z * (z + 1)};
    };
    Norm all, band;
    double peak = 0, peakRadius = 0;
    for (Index i = 0; i < op.size(); ++i) {
        auto const &leaf = op.leaf(i);
        int const n = 1 << leaf.level;
        bool const seam = leaf.lower[0] == (leaf.root == 0 ? n - 1 : 0);
        quadrature<2, dg_detail::Rule<10, Quadrature::gaussLegendre>>(
            [&](Point<2> const &s, double w) {
                double const r = radius(leaf, s[0]);
                double const phi = pi * (2 * leaf.lower[1] + 1 + s[1]) / n;
                Point<2> const x{r * std::cos(phi), r * std::sin(phi)};
                auto const a = basis(s[0]), b = basis(s[1]);
                double rho = 0;
                for (int j = 0; j < 3; ++j)
                    for (int k = 0; k < 3; ++k)
                        rho += a[j] * b[k] * u[i][3 * j + k].getDensity();
                if (rho > peak) {
                    peak = rho;
                    peakRadius = r;
                }
                double const e = rho - exact(x, finish).getDensity();
                double const dv = w * 0.3 * pi * r / (n * n);
                all.add(dv, e);
                if (seam) band.add(dv, e);
            });
    }
    near(all.volume, 2.4 * pi, 128 * eps, "annulus area");
    require(band.volume > 0 && band.volume < all.volume, "missing radial seam band");
    std::cout << " peakRadius=" << peakRadius << " band=" << band.volume;
    require(peak > 1.1 && peakRadius > 1, "contact stayed in inner annulus");
    return {double(all.absolute / all.volume), std::sqrt(double(all.square / all.volume)),
        double(band.absolute / band.volume), std::sqrt(double(band.square / band.volume)),
        arcError, boundaryError};
}

struct Transfers {
    Amount net{}, absolute{};
    Index splits = 0, merges = 0;
};

// Refine the first quadrant on the inner side or the upper half on the
// outer side. The angular wrap is periodic and also changes resolution.
void change(Op &op, Op::Field &u, int base, Index fine, Transfers &remap) {
    std::vector<Tag> tags(op.size());
    int const n = 1 << base;
    for (Index i = 0; i < op.size(); ++i) {
        auto const &leaf = op.leaf(i);
        int const width = 1 << leaf.level;
        bool const radial = fine ? leaf.lower[0] < width / 2 : leaf.lower[0] >= width / 2;
        bool const target = leaf.root == fine && radial && leaf.lower[1] < width / (fine ? 2 : 4);
        tags[i] = target && leaf.level == base ? Tag::refine :
            !target && leaf.level > base ? Tag::coarsen : Tag::keep;
    }
    auto const before = physical(op, u);
    auto const old = op.size();
    auto const b = ca::regrid<2>(op, u, tags, build, Policy{});
    auto const after = physical(op, u);
    Index const splits = n * n / (fine ? 4 : 8);
    Index const merges = (old - 2 * n * n) / 3;
    require(b.splits == splits && b.merges == merges && op.size() == 2 * n * n + 3 * splits,
        "wrong adapted families");
    require(!b.limited && b.minTheta == 1, "smooth contact limited on transfer");
    remap.splits += b.splits;
    remap.merges += b.merges;
    for (int f = 0; f < Op::fields; ++f) {
        auto const d = after[f] - before[f];
        double const tol = 128 * eps * (1 + std::abs(before[f]));
        near(d, 0., tol, "nonconservative regrid");
        near(d, b.delta[f], tol, "transfer ledger mismatch");
        remap.net[f] += d;
        remap.absolute[f] += std::abs(d);
    }
    int tiles = 0;
    bool covered = false;
    double const phi = std::atan2(0.6, 0.8);
    for (auto const &m : op.faces()) {
        auto const &owner = op.leaf(m.owner);
        if (owner.root == op.leaf(m.peer).root || m.tile < 0) continue;
        require(owner.root != fine && owner.level == base && op.leaf(m.peer).level == base + 1,
            "curved seam did not change owner");
        int const tile = 2 * owner.lower[1] + m.tile;
        if (tile * pi / n < phi && phi < (tile + 1) * pi / n) covered = true;
        ++tiles;
    }
    require(covered && tiles == (fine ? n : n / 2), "contact misses a hanging circular tile");
}

double quarterFlux(double r, int quadrant, double t) {
    long double flux = 0;
    quadrature<1, dg_detail::Rule<24, Quadrature::gaussLegendre>>(
        [&](Point<1> const &s, double w) {
            double const phi = 0.25 * pi * (2 * quadrant + 1 + s[0]);
            Point<2> const x{r * std::cos(phi), r * std::sin(phi)};
            double const rvn = velocity[0] * x[0] + velocity[1] * x[1];
            flux += 0.25 * pi * w * exact(x, t).getDensity() * rvn;
        });
    return flux;
}

double outwardMass() {
    long double amount = 0;
    quadrature<1, dg_detail::Rule<10, Quadrature::gaussLegendre>>(
        [&](Point<1> const &s, double w) {
            double const t = 0.5 * finish * (1 + s[0]);
            for (int q = 0; q < 4; ++q)
                amount += 0.5 * finish * w * (quarterFlux(1.6, q, t) - quarterFlux(0.4, q, t));
        });
    return amount;
}

// Audit the actual numerical mass flux through the first quadrant while
// the density maximum crosses r=1. Orient every amount toward increasing r.
double crossingError(Op const &op, Op::Field const &u, double t) {
    long double flux = 0;
    Op::Field weak(op.size());
    for (auto const &m : op.faces()) {
        auto const &leaf = op.leaf(m.owner);
        if (leaf.root == op.leaf(m.peer).root || leaf.lower[1] >= (1 << leaf.level) / 4) continue;
        require(m.tile >= 0, "first quadrant must be hanging at crossing");
        op.mortar(m, u, weak, [&](auto const &, auto const &, State const &f) {
            flux += leaf.root ? -f.getDensity() : f.getDensity();
        });
    }
    double const reference = quarterFlux(1., 0, t);
    require(flux > velocity[0] + velocity[1], "no excess contact flux");
    near(flux, reference, 0.01, "inaccurate hanging arc mass flux");
    return std::abs(flux - reference);
}

void rejectStep(Op const &op, Op::Field &u, cn::Stepper<2, 3> &work, Method method, double t) {
    auto const saved = u;
    auto const ptr = u.data();
    bool rejected = false;
    try {
        work.advance(op, u, t, 0.01, 0.5, method, exterior, [](auto const &, double, State const &) {
            State sink{};
            sink.setDensity(-1.e12);
            return sink;
        });
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && u.data() == ptr && u == saved, "failed step changed accepted field");
}

Errors run(int base, Method method) {
    auto op = build(cf::uniform<2>(std::array{base, base}));
    auto u = op.project([](auto const &x) { return exact(x, 0.); });
    double inner = 0, outer = 0;
    for (Index i = 0; i < op.size(); ++i) {
        auto &peak = op.leaf(i).root ? outer : inner;
        for (auto const &v : u[i]) peak = std::max(peak, v.getDensity());
    }
    require(inner > outer, "initial density peak is outside the seam");
    auto const initial = physical(op, u);
    Amount boundary{};
    Transfers remap;
    cn::Stepper<2, 3> work;
    Minimum minimum;
    minimum.check(u);
    int steps = 0;
    double t = 0, crossingStart = 0, crossingEnd = 0, fluxError = 0;
    auto const adapt = [&](Index fine) {
        change(op, u, base, fine, remap);
        minimum.check(u);
    };
    auto const evolve = [&](double end) {
        while (t < end) {
            auto const step = work.advance(op, u, t, end - t, 0.5, method, exterior);
            require(!step.retries && step.minTheta == 1 && step.dt > 0, "smooth step failed");
            for (int f = 0; f < Op::fields; ++f) {
                require(step.source[f] == 0, "unexpected source on accepted step");
                boundary[f] += step.boundary[f];
            }
            if (t < crossing && t + step.dt > crossing) {
                crossingStart = t;
                crossingEnd = t + step.dt;
                fluxError = crossingError(op, u, crossingEnd);
            }
            t += step.dt;
            ++steps;
            minimum.check(u);
        }
    };
    evolve(0.02);
    adapt(0);
    evolve(0.06);
    adapt(1);
    if (base == 2) rejectStep(op, u, work, method, t);
    evolve(0.10);
    require(crossingStart >= 0.06 && crossingEnd <= 0.10 && crossingEnd > crossing,
        "accepted step did not straddle the curved seam crossing");
    adapt(0);
    evolve(0.14);
    adapt(1);
    evolve(finish);

    auto const final = physical(op, u);
    long double transfer = 0, update = 0, worst = 0;
    for (int f = 0; f < Op::fields; ++f) {
        auto const defect = final[f] - initial[f] + boundary[f];
        double const scale = 1 + std::abs(initial[f]) + std::abs(boundary[f]);
        double const tol = (128 + 8 * steps) * eps * scale;
        near(defect, 0., tol, "full adaptive Euler budget");
        near(defect - remap.net[f], 0., tol, "accepted Euler steps budget");
        transfer = std::max(transfer, remap.absolute[f]);
        update = std::max(update, std::abs(defect - remap.net[f]));
        worst = std::max(worst, std::abs(defect));
    }
    std::cout << (method == Method::rk ? "RK" : "ADER") << " n=" << (1 << base)
              << " steps=" << steps << " splits,merges=" << remap.splits << ',' << remap.merges
              << " sumAbsRemap=" << transfer << " update=" << update << " budget=" << worst
              << " outwardMass=" << boundary[2]
              << " rho,p,tau=" << minimum.rho << ',' << minimum.pressure << ',' << minimum.tau
              << " crossing=" << crossingStart << ',' << crossingEnd;
    static double const reference = outwardMass();
    near(boundary[2], reference, 0.1 * reference, "inaccurate outward mass");
    auto const errors = measure(op, u, fluxError, std::abs(boundary[2] - reference));
    std::cout << " L1,RMS global,seam and arc,boundary flux errors";
    for (double e : errors) std::cout << ' ' << e;
    std::cout << std::endl;
    return errors;
}

void rejectTransfer() {
    auto op = build(cf::uniform<2>(std::array{2, 2}));
    auto u = op.project([](auto const &) { return gas<2>(1., {0., 0.}); });
    std::vector<Tag> tags(op.size());
    tags.front() = tags.back() = Tag::refine;
    // Admissible at every node but deliberately unbounded between nodes.
    // The right radial cardinal is negative on average on the left half.
    for (int k = 6; k < 9; ++k) u.back()[k].setDensity(100.);
    auto const saved = u;
    auto const field = u.data();
    auto const faces = op.faces().data();
    auto const cells = &op.cell(0);
    auto const leaves = &op.leaf(0);
    auto const amount = physical(op, u);
    bool rejected = false;
    try {
        ca::regrid<2>(op, u, tags, build, Policy{});
    } catch (std::domain_error const &) {
        rejected = true;
    }
    require(rejected && op.size() == saved.size() && op.faces().data() == faces &&
        &op.cell(0) == cells && &op.leaf(0) == leaves && u.data() == field && u == saved &&
        physical(op, u) == amount, "failed transfer changed published generation");
    double const theta = op.limit(op.size() - 1, u.back());
    require(theta > 0 && theta < 1, "parent limiter did not contract");
    auto const retry = ca::regrid<2>(op, u, tags, build, Policy{});
    require(retry.splits == 2, "failed to recover after rejected regrid");
    Minimum{}.check(u);
    auto const after = physical(op, u);
    for (int f = 0; f < Op::fields; ++f)
        near(after[f], amount[f], 128 * eps * (1 + std::abs(amount[f])), "limited retry budget");

    // Restrict a sharp radial jump. The unscaled parent projection has
    // a negative inner trace even though its physical mean is positive.
    tags.assign(op.size(), Tag::keep);
    for (Index i = op.size() - 4; i < op.size(); ++i) {
        tags[i] = Tag::coarsen;
        double const rho = op.leaf(i).lower[0] & 1 ? 1. : 0.001;
        u[i].fill(gas<2>(rho, {0., 0.}));
    }
    auto const before = physical(op, u);
    auto const merge = ca::regrid<2>(op, u, tags, build, Policy{});
    require(merge.merges == 1 && merge.limited == 1 && merge.minTheta > 0 && merge.minTheta < 1,
        "expected limited coarsening");
    Minimum{}.check(u);
    require(Op::Cell::value(u.back(), {-1., 0.}).getDensity() > 0, "negative limited trace");
    auto const limited = physical(op, u);
    for (int f = 0; f < Op::fields; ++f)
        near(limited[f], before[f], 128 * eps * (1 + std::abs(before[f])), "limited merge budget");
    std::cout << "rejected inadmissible child, recovered with parent theta=" << theta
              << " merge theta=" << merge.minTheta << '\n';
}

}    // namespace

int main() {
    std::cout << std::setprecision(8) << std::unitbuf;
    rejectTransfer();
    for (auto const method : {Method::rk, Method::ader}) {
        Errors previous{};
        for (int base : {2, 3, 4}) {
            auto const errors = run(base, method);
            if (base > 2)
                for (std::size_t k = 0; k < errors.size(); ++k)
                    require(std::log2(previous[k] / errors[k]) > 2.15, "adaptive convergence");
            previous = errors;
        }
    }
}
