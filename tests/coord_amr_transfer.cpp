// Independent geometric and conservation tests for a single synchronized generation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include "coord/amr_modal.hpp"
#include "coord_modal_common.hpp"

namespace {

using namespace check_modal;
namespace ca = coord::adaptivity;
using ca::Tag;
using cf::Index;
using cf::Leaf;

template <class Exception>
void rejects(auto const &attempt) {
    try {
        attempt();
    } catch (Exception const &) {
        return;
    }
    throw std::runtime_error("Expected rejection");
}

// A level-2 face cell splits. Only its oriented level-1 neighbor must follow.
// The expected lower bits come from the signed tangents of a rigid affine
// chart, without using the forest's coordinate or child transformations.
template <int D>
void rotated(cf::Orientation<D> orientation) {
    auto const old = cf::uniform<D>(std::array{2, 1});
    constexpr Index half = 1 << D;
    for (int a = 0; a < 2 * D; ++a) {
        for (int b = 0; b < 2 * D; ++b) {
            cf::Connectivity<D> mesh(2);
            mesh.connect({0, a}, {1, b}, orientation);
            std::array<int, D> fine{}, coarse{};
            fine[a / 2] = 3 * (a & 1);
            coarse[b / 2] = b & 1;
            for (int j = 0; j < D - 1; ++j) {
                fine[j + (j >= a / 2)] = 3 * j;
                int const s = orientation.axis[j];
                coarse[j + (j >= b / 2)] = s < 0 ? 2 + s : s - 1;
            }
            std::vector<Tag> tags(old.size());
            for (Index i = 0; i < old.size(); ++i)
                if (!old[i].root && old[i].lower == fine) tags[i] = Tag::refine;
            auto const next = ca::adapt<D>(mesh, old, tags);
            require(next.size() == old.size() + 2 * (half - 1), "minimal face closure");
            int seen = 0;
            ca::forEachFamily<D>(old, next, [&](Index i, Index n, Index j, Index m) {
                require(n == 1, "unexpected merge");
                if (m == 1 || !old[i].root) return;
                require(m == half && old[i].lower == coarse, "rotated peer");
                ++seen;
                for (Index k = 0; k < m; ++k)
                    for (int d = 0; d < D; ++d)
                        require(next[j + k].lower[d] == 2 * coarse[d] + int((k >> d) & 1),
                            "oriented child order");
            });
            require(seen == 1, "unique oriented coarse peer");
            cf::plan(mesh, next, [](auto const &) {}, [](auto, auto) {});
        }
    }
}

void topology() {
    rotated<1>({});
    for (int s : {-1, 1}) {
        auto const sign = static_cast<std::int8_t>(s);
        rotated<2>({{sign}});
        for (int t : {-1, 1})
            for (int first : {1, 2})
                rotated<3>({{static_cast<std::int8_t>(s * first),
                    static_cast<std::int8_t>(t * (3 - first))}});
    }

    // Raise a coarser neighbor through a translated periodic end.
    // A simultaneous proposed merge must be vetoed.
    cf::Connectivity<1> line;
    line.periodic({0, 0}, {0, 1}, {1.});
    std::vector<Leaf<1>> leaves{{0, 3, {0}}, {0, 3, {1}}, {0, 2, {1}},
        {0, 2, {2}}, {0, 2, {3}}};
    std::vector<Tag> tags{Tag::refine, Tag::keep, Tag::coarsen, Tag::coarsen, Tag::coarsen};
    auto const next = ca::adapt<1>(line, leaves, tags);
    require(next.size() == 7 && next.back().level == 3, "periodic merge veto");
    cf::plan(line, next, [](auto const &) {}, [](auto, auto) {});
    tags[3] = Tag::keep;
    tags[0] = Tag::keep;
    require(ca::adapt<1>(line, leaves, tags).size() == leaves.size(), "partial vote ignored");
    tags[0] = static_cast<Tag>(5);
    rejects<std::invalid_argument>([&] { ca::adapt<1>(line, leaves, tags); });
    tags.pop_back();
    rejects<std::invalid_argument>([&] { ca::adapt<1>(line, leaves, tags); });
    auto const empty = [](auto...) {};
    rejects<std::invalid_argument>([&] {
        ca::forEachFamily<1>(leaves, std::span(next).first(6), empty);
    });
    rejects<std::invalid_argument>([&] {
        ca::forEachFamily<1>(cf::uniform<1>(std::array{0}), cf::uniform<1>(std::array{2}), empty);
    });

    // A split at level four propagates over three old interfaces, opposite
    // to the traversal order. Enforce transitive closure to a fixed point.
    cf::Connectivity<1> open;
    std::vector<Leaf<1>> stair{{0, 1, {0}}, {0, 2, {2}}, {0, 3, {6}},
        {0, 4, {14}}, {0, 4, {15}}};
    std::vector<Tag> raise(stair.size());
    raise[3] = Tag::refine;
    auto const cascade = ca::adapt<1>(open, stair, raise);
    require(cascade.size() == 9 && cascade.front().level == 2, "transitive closure");
    cf::plan(open, cascade, [](auto const &) {}, [](auto, auto) {});
}

template <int D, int N>
void roundTrip(cf::Connectivity<D> const &mesh, std::vector<Root<D>> const &roots) {
    using Law = cm::Advection<D>;
    using Op = cm::Operator<D, N, Law>;
    ca::ModalTransfer<D, N, Law> const transfer{};
    auto const a = cf::uniform<D>(std::vector<int>(roots.size(), 0));
    auto const b = ca::adapt<D>(mesh, a, std::vector<Tag>(a.size(), Tag::refine));
    Op const coarse(mesh, roots, a), fine(mesh, roots, b);
    typename Op::Field u(a.size());
    for (Index i = 0; i < a.size(); ++i)
        for (int k = 0; k < Op::Cell::count; ++k)
            u[i][k][0] = k == 0 ? 1.25 : std::sin(0.3 + 2 * i + k);
    auto const split = ca::remap<D>(coarse, u, fine, transfer);
    auto const merged = ca::remap<D>(fine, split.field, coarse, transfer);
    require(split.budget.splits == a.size() && merged.budget.merges == a.size(), "split/merge");
    double peak = 0;
    for (Index i = 0; i < a.size(); ++i)
        for (int k = 0; k < Op::Cell::count; ++k) {
            double const error = std::abs(merged.field[i][k][0] - u[i][k][0]);
            peak = std::max(peak, error);
            near(error, 0., 4096 * eps, "polynomial round trip");
        }
    for (auto &v : u) {
        v = {};
        v[0][0] = 1.625;
    }
    auto const constant = ca::remap<D>(coarse, u, fine, transfer);
    for (auto const &v : constant.field) require(v == u[0], "constant split");
    require(ca::remap<D>(fine, constant.field, coarse, transfer).field == u, "constant merge");
    std::cout << "roundtrip D=" << D << " N=" << N << " roots=" << roots.size()
              << " maxModeError=" << peak << '\n';
}

using Transport = cm::Advection<2>;
using Scalar = cm::Operator<2, 3, Transport>;
using Project = ca::ModalTransfer<2, 3, Transport>;

void rigidRotation() {
    // Express a global quadratic in an orthogonal frame (x,y)=(2-v,u-1).
    // The unit determinant permits the native affine chart in local (u,v).
    cf::Connectivity<2> mesh;
    std::vector roots{Root<2>::affine(0, {0., -2.}, {2., 1.})};
    Scalar const a(mesh, roots, cf::uniform<2>(std::array{0}));
    Scalar const b(mesh, roots, cf::uniform<2>(std::array{1}));
    auto const f = [](double x, double y) { return 1 + x + 2 * y + x * x + x * y - 0.5 * y * y; };
    auto const u = a.project([&](auto const &q) { return Scalar::State{f(2 - q[1], q[0] - 1)}; });
    auto const v = ca::remap<2>(a, u, b, Project{}).field;
    for (Index i = 0; i < 4; ++i) {
        double const x = i < 2 ? 3.25 : 1.75;
        double const y = i % 2 ? 0.5 : -0.5;
        double const expected = 1.5 * (f(x, y) + (1.5 * 1.5 - 0.5) / 12.);
        near(b.cell(i).integral(v[i])[0], expected, 128 * eps, "rotated affine integral");
    }
}

void rotatedWedge() {
    auto const mesh = cf::coreWedges<2>();
    auto const roots = wedges<2>();
    auto const leaves = cf::uniform<2>(std::array{1, 0, 0, 0, 0});
    std::vector<Tag> tags(leaves.size());
    tags[3] = Tag::refine;    // Upper-right core corner forces both +X and +Y neighbors.
    Scalar const a(mesh, roots, leaves);
    Scalar const b(mesh, roots, ca::adapt<2>(mesh, leaves, tags));
    Scalar::Field u(a.size());
    // The +Y wedge has x/y = -b. A mistaken tangent sign swaps its two halves.
    u[6] = {{{1.}, {-0.5}, {0.2}}};
    auto const result = ca::remap<2>(a, u, b, Project{});
    require(result.budget.splits == 3, "two-seam corner closure");
    int children = 0;
    for (Index i = 0; i < b.size(); ++i) {
        auto const &leaf = b.leaf(i);
        if (leaf.root != 3) continue;
        require(leaf.level == 1, "forced +Y split");
        ++children;
        long double moment = 0, flipped = 0;
        quadrature<2, dg_detail::Rule<18, Quadrature::gaussLegendre>>(
            [&](Point<2> const &s, double w) {
                double const p = 0.5 * (s[0] + (leaf.lower[0] ? 1 : -1));
                double const t = 0.5 * (s[1] + (leaf.lower[1] ? 1 : -1));
                double const dr = 2. / std::sqrt(1 + t * t) - 0.5;
                double const y = 0.5 + 0.5 * (1 + p) * dr;
                double const x = -t * y;
                double const dv = w * dr * y / 8;
                moment += dv * (1 + 0.2 * p + 0.5 * x / y);
                flipped += dv * (1 + 0.2 * p - 0.5 * x / y);
            });
        near(b.cell(i).integral(result.field[i])[0], moment, 32 * eps, "rotated wedge moment");
        require(std::abs(moment - flipped) > 0.1, "seam orientation control insensitive");
    }
    require(children == 4, "complete forced family");
}

auto basis(double x, double y) {
    return std::array{1., y, x, 1.5 * y * y - 0.5, x * y, 1.5 * x * x - 0.5};
}

double value(Scalar::Modes const &u, double x, double y) {
    auto const b = basis(x, y);
    double sum = 0;
    for (int k = 0; k < 6; ++k) sum += u[k][0] * b[k];
    return sum;
}

void warped() {
    cf::Connectivity<2> mesh;
    std::vector roots{Root<2>::warp(0, 0.11)};
    Scalar const a(mesh, roots, cf::uniform<2>(std::array{0}));
    Scalar const b(mesh, roots, cf::uniform<2>(std::array{1}));
    Scalar::Field u(1);
    u[0] = {{{1.25}, {-0.2}, {0.4}, {0.3}, {-0.1}, {0.2}}};
    auto v = ca::remap<2>(a, u, b, Project{}).field;
    using Rule = dg_detail::Rule<20, Quadrature::gaussLegendre>;
    // Integrate an explicit logical polynomial on each quadrant. The rule
    // differs from both production rules (24 parent and 15 child).
    auto const visit = [&](Index i, auto const &sample) {
        quadrature<2, Rule>([&](Point<2> const &s, double w) {
            double const x = 0.5 * (s[0] + (i % 2 ? 1. : -1.));
            double const y = 0.5 * (s[1] + (i / 2 ? 1. : -1.));
            double const pi = std::numbers::pi;
            double const jac = (1 + 0.22 * pi * std::cos(pi * x) * std::sin(pi * y)) / 16.;
            near(evaluate(roots[0], cf::bounds(b.leaf(i)), s).J, jac, 3 * eps, "warp J");
            sample(x, y, s, w * jac);
        });
    };
    double flatError = 0;
    for (Index i = 0; i < 4; ++i) {
        long double integral = 0;
        visit(i, [&](double x, double y, Point<2> const &s, double dv) {
            double const p = value(u[0], x, y);
            near(value(v[i], s[0], s[1]), p, 16 * eps, "child polynomial");
            integral += dv * p;
        });
        near(b.cell(i).integral(v[i])[0], integral, 16 * eps, "physical child moment");
        flatError = std::max(flatError, std::abs(v[i][0][0] * 0.25 - double(integral)));
        v[i][0][0] += i * i * 0.17;
        v[i][3][0] -= 0.1 * i;
    }
    require(flatError > 0.005, "flat child moment control insensitive");
    auto const p = ca::remap<2>(b, v, a, Project{}).field;
    std::array<long double, 6> residual{};
    for (Index i = 0; i < 4; ++i) {
        visit(i, [&](double x, double y, Point<2> const &s, double dv) {
            double const du = value(v[i], s[0], s[1]) - value(p[0], x, y);
            auto const phi = basis(x, y);
            for (int k = 0; k < 6; ++k) residual[k] += dv * phi[k] * du;
        });
    }
    for (auto r : residual) near(r, 0., 64 * eps, "weighted Galerkin orthogonality");
    std::cout << "warped flatError=" << flatError << " momentResidual=" << residual[0] << '\n';
}

void geometry() {
    auto const mesh = cf::polar<2>();
    auto const leaves = cf::uniform<2>(std::array{0});
    auto const one = Root<2>::annulus(0, 1.e-20, 1.);
    auto const two = Root<2>::annulus(0, 2.e-20, 1.);
    require(one.map({}).x == two.map({}).x && one != two, "sub-ulp annulus parameter");
    Scalar const a(mesh, {one}, leaves), copy(mesh, {one}, leaves), changed(mesh, {two}, leaves);
    Scalar::Field const u(1);
    require(ca::remap<2>(a, u, copy, Project{}).field == u, "exact chart copy");
    rejects<std::invalid_argument>([&] { ca::remap<2>(a, u, changed, Project{}); });

    auto const disk = wedges<2>();
    cf::Connectivity<2> reversed(5);
    reversed.connect({0, 3}, {3, 0});    // omits the -X tangential reversal
    rejects<std::invalid_argument>([&] {
        Scalar wrong(reversed, disk, cf::uniform<2>(std::array{1, 1, 1, 2, 1}));
    });
}

// A deliberate mismatch between nominally equivalent discrete mass tables.
// Zero data makes every component budget pass. The volume test must still fail.
struct BadMass : Scalar {
    using Scalar::Scalar;
    struct Cell {
        double volume() const { return 1.; }
    };
    Cell cell(Index) const { return {}; }
};

void badMass() {
    cf::Connectivity<2> mesh;
    std::vector roots{Root<2>::affine(0, {0., 0.}, {1., 1.})};
    BadMass const a(mesh, roots, cf::uniform<2>(std::array{0}));
    BadMass const b(mesh, roots, cf::uniform<2>(std::array{1}));
    rejects<std::domain_error>([&] { ca::remap<2>(a, Scalar::Field(1), b, Project{}); });

    // Each child integral is finite. Naive family sums and the scale overflow.
    using Constant = cm::Operator<2, 1, Transport>;
    std::vector large{Root<2>::affine(0, {0., 0.}, {2., 2.})};
    Constant const parent(mesh, large, cf::uniform<2>(std::array{0}));
    Constant const children(mesh, large, cf::uniform<2>(std::array{1}));
    Constant::Field huge(4);
    for (Index i = 0; i < 4; ++i) huge[i][0][0] = i < 2 ? 1.e308 : -6.e307;
    rejects<std::domain_error>([&] {
        ca::remap<2>(children, huge, parent, ca::ModalTransfer<2, 1, Transport>{});
    });
}

using GasOp = cm::Operator<2, 2>;
using GasPolicy = ca::ModalTransfer<2, 2>;

struct Fault : GasPolicy {
    int mode;
    mutable int calls = 0;

    double limit(GasOp const &op, Index i, GasOp::Modes &u) const {
        ++calls;
        if (i + 1 == op.size()) {
            if (mode == 0) return -1;
            if (mode == 1) u[0][0] += 0.125;
        }
        return 1.;
    }

    Data prolong(Op const &op, Index i, Data const &u, Op const &next, Index j, int bits) const {
        auto v = GasPolicy::prolong(op, i, u, next, j, bits);
        if (mode == 2 && j + 1 == next.size()) v[0].setDensity(0.5 * v[0].getDensity());
        return v;
    }
};

void rollback() {
    auto const mesh = cf::coreWedges<2>();
    auto const roots = wedges<2>();
    auto const build = [&](auto leaves) { return GasOp(mesh, roots, std::move(leaves)); };
    auto op = build(cf::uniform<2>(std::array{1, 0, 0, 1, 0}));
    auto u = op.project([](auto const &x) { return gas<2>(1. + 0.2 * x[0], {0.2, 0.3}); });
    auto const saved = u;
    auto const field = u.data();
    auto const faces = op.faces().data();
    auto const cells = &op.cell(0);
    auto const leaves = &op.leaf(0);
    auto const before = totals(op, u);
    std::vector<Tag> tags(op.size());
    auto const idle = ca::regrid<2>(op, u, tags, build, GasPolicy{});
    require(!idle.splits && !idle.merges && u.data() == field && &op.cell(0) == cells,
        "no-op replaced generation");
    for (Index i = 0; i < op.size(); ++i) {
        auto const r = op.leaf(i).root;
        tags[i] = r == 0 ? Tag::coarsen : r == 1 || r == 4 ? Tag::refine : Tag::keep;
    }
    for (int mode = 0; mode < 3; ++mode) {
        Fault const bad{{}, mode};
        rejects<std::domain_error>([&] { ca::regrid<2>(op, u, tags, build, bad); });
        require(bad.calls == 9, "failure did not reach last child");
        require(op.faces().data() == faces && &op.cell(0) == cells && &op.leaf(0) == leaves &&
            field == u.data() && u == saved && op.size() == saved.size() && totals(op, u) == before,
            "failed generation changed published data");
    }
    auto const budget = ca::regrid<2>(op, u, tags, build, GasPolicy{});
    require(budget.splits == 2 && budget.merges == 1 && u.size() == saved.size() + 3,
        "mixed generation commit");
    auto const after = totals(op, u);
    for (int f = 0; f < GasOp::fields; ++f)
        near(after[f] - before[f], budget.delta[f], 64 * eps, "mixed generation budget");
    std::cout << "rollback exact operator and field preserved on 3 late failures\n";
}

void periodic() {
    cf::Connectivity<2> mesh;
    mesh.periodic({0, 0}, {0, 1}, {1., 0.});
    mesh.periodic({0, 2}, {0, 3}, {0., 1.});
    std::vector roots{Root<2>::warp(0, 0.07)};
    auto const build = [&](auto leaves) { return GasOp(mesh, roots, std::move(leaves)); };
    auto op = build(cf::uniform<2>(std::array{1}));
    GasOp::Field u(op.size());
    auto const gas0 = gas<2>(1., {0.25, -0.125});
    for (auto &v : u) v[0] = gas0;
    auto const original = u;
    auto const cells = &op.cell(0);
    auto const faces = op.faces().data();
    auto const field = u.data();
    auto const initial = cf::uniform<2>(std::array{1});
    std::vector<Tag> vote(initial.size());
    vote[0] = Tag::refine;
    auto const wrong = [&](auto const &factory) {
        rejects<std::invalid_argument>([&] {
            ca::regrid<2>(op, u, vote, factory, GasPolicy{});
        });
        require(cells == &op.cell(0) && faces == op.faces().data() && field == u.data() &&
            original == u, "incorrect builder published a generation");
    };
    wrong([&](auto) { return build(initial); });
    wrong([&](auto) {
        auto other = vote;
        std::swap(other[0], other[1]);    // Same count, wrong region.
        return build(ca::adapt<2>(mesh, initial, other));
    });
    wrong([&](auto leaves) {
        cf::Connectivity<2> missing;
        missing.periodic({0, 2}, {0, 3}, {0., 1.});
        return GasOp(missing, roots, std::move(leaves));
    });
    for (int l : {1, 2}) {
        std::vector<Tag> tags(op.size());
        tags[0] = Tag::refine;
        auto const budget = ca::regrid<2>(op, u, tags, build, GasPolicy{});
        require(budget.splits == (l == 1 ? 1 : 3), "periodic corner closure");
    }
    auto const saved = u;
    auto const ptr = u.data();
    GasOp::Scratch scratch;
    auto const boundary = [](auto, auto const &, double, GasOp::State const &) -> GasOp::State {
        throw std::runtime_error("unexpected exterior");
    };
    auto const sink = [](auto const &, double, GasOp::State const &) {
        GasOp::State v;
        v.setDensity(-1.e20);
        return v;
    };
    rejects<std::domain_error>([&] { op.advance(u, scratch, 0., 0.01, 0.5, boundary, sink); });
    require(saved == u && ptr == u.data(), "rejected RK trial leaked after regrid");
    auto const step = op.advance(u, scratch, 0., 0.01, 0.5, boundary);
    require(step.dt > 0 && !step.retries, "recovery after rejected RK step");
    for (auto const &v : u)
        for (int k = 0; k < GasOp::Cell::count; ++k)
            for (int f = 0; f < GasOp::fields; ++f)
                near(v[k][f], k ? 0. : gas0[f], 64 * eps, "periodic moving constant");
}

void limiter() {
    auto const mesh = cf::polar<2>();
    std::vector roots{Root<2>::annulus(0, 0.5, 2.)};
    GasOp const old(mesh, roots, cf::uniform<2>(std::array{1}));
    GasOp const next(mesh, roots, cf::uniform<2>(std::array{0}));
    GasOp::Field u(4);
    for (Index i = 0; i < 4; ++i) u[i][0] = gas<2>(i % 2 ? 1. : 0.001, {0., 0.});
    auto const trial = ca::remap<2>(old, u, next, GasPolicy{});
    require(trial.budget.limited == 1 && trial.budget.minTheta > 0 &&
        trial.budget.minTheta < 1, "positivity limiter must engage");
    // Exact circular-sector areas, independent of the quadrature and mass solve.
    double const rho = (0.001 * (1.25 * 1.25 - 0.25) + (4 - 1.25 * 1.25)) / 3.75;
    near(next.cell(0).mean(trial.field[0]).getDensity(), rho, 64 * eps, "weighted anchor");
    require(std::abs(rho - 0.5005) > 0.1, "arithmetic average negative control");
    for (double v : trial.budget.limiterDelta) near(v, 0., 64 * eps, "limiter budget");
    for (double x : {-1., 1.})
        for (double y : {-1., 1.})
            require(GasOp::Cell::value(trial.field[0], {x, y}).getDensity() > 0.,
                "limited density");
    for (auto &data : u) data[0].setDensity(-1.);
    rejects<std::domain_error>([&] { ca::remap<2>(old, u, next, GasPolicy{}); });
}

}    // namespace

int main() {
    topology();
    rigidRotation();
    rotatedWedge();
    warped();
    geometry();
    badMass();
    rollback();
    periodic();
    limiter();
    roundTrip<1, 3>(cf::Connectivity<1>{}, {Root<1>::stretch(0, -2., 3., 0.31)});
    roundTrip<2, 1>(cf::polar<2>(), {Root<2>::annulus(0, 0.5, 2.)});
    roundTrip<2, 2>(cf::coreWedges<2>(), wedges<2>());
    roundTrip<3, 3>(cf::coreWedges<3>(), wedges<3>());
}
