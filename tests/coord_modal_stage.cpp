// Strict serial parity of the disk stage with two disjoint sets of local slots.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <span>
#include <type_traits>
#include <utility>
#include <vector>

#include "coord/amr_checkpoint_disk.hpp"
#include "coord/modal_stage.hpp"
#include "coord_modal_common.hpp"

namespace check_modal {
namespace {

using Disk = coord::adaptivity::DiskEuler;
using Op = Disk::Op;
using Stage = cm::LocalStage<2, 2>;
using State = Op::State;
using Modes = Op::Modes;
using Mortar = Op::Mortar;
using Index = Op::Index;
using RK = Rk3Stage3<double>;
static_assert(Op::fields == 5 && Op::Cell::count == 3 && sizeof(Modes) == 120);

bool same(double x, double y) {
    return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
}

bool same(State const &x, State const &y) {
    for (int f = 0; f < Op::fields; ++f)
        if (!same(x[f], y[f])) return false;
    return true;
}

void compare(Modes const &a, Modes const &b, int stage, Index leaf, int owner, char const *what) {
    for (int k = 0; k < Op::Cell::count; ++k)
        for (int f = 0; f < Op::fields; ++f)
            if (!same(a[k][f], b[k][f])) {
                std::cerr << what << " stage=" << stage << " leaf=" << leaf << " owner=" << owner
                          << " mode=" << k << " field=" << f << std::hexfloat
                          << " local=" << a[k][f] << " serial=" << b[k][f] << '\n';
                require(false, "modal bit mismatch");
            }
}

Stage::Rule rule(Op const &op, Mortar const &m) {
    return Stage::mortarRule(op.root(m.owner).kind(), op.leaf(m.owner).level,
        op.root(m.peer).kind(), op.leaf(m.peer).level);
}

struct Slot {
    Op::Cell cell;
    Modes base, current, weak;
};

struct Site {
    std::vector<Slot> slots;
    std::vector<double> trace, flux;
    double rate = 0;
};

// Only the serial oracle keeps a global field. Offsets are per owner stream,
// in nodes. The test deliberately fills rows in reverse traversal order.
struct Layout {
    struct Address {
        int site;
        std::size_t slot;
    };
    std::array<Site, 2> sites;
    std::vector<Address> address;
    std::vector<std::size_t> offset;
    std::vector<std::pair<Index, int>> exterior;

    Layout(Op const &op, Op::Field const &initial, auto const &place) {
        std::vector<Op::Leaf> leaves;
        for (Index i = 0; i < op.size(); ++i) {
            int const r = place(i);
            auto &slots = sites.at(r).slots;
            address.push_back({r, slots.size()});
            slots.push_back({Op::Cell(op.root(i), op.leaf(i)), initial[i], initial[i], {}});
            leaves.push_back(op.leaf(i));
        }
        std::array<std::size_t, 2> count{};
        cf::plan(cf::coreWedges<2>(), leaves, [&](Mortar const &m) {
            auto &n = count[address[m.owner].site];
            offset.push_back(n);
            if (remote(m)) n += rule(op, m).nodes.size();
        }, [&](Index i, cf::RootFace f) { exterior.emplace_back(i, f.face); });
        require(offset.size() == op.faces().size(), "tile count");
        for (int r = 0; r < 2; ++r) {
            sites[r].trace.resize(Op::fields * count[r]);
            sites[r].flux.resize(Op::fields * count[r]);
        }
    }

    Slot &row(Index i) {
        auto const [r, j] = address[i];
        return sites[r].slots[j];
    }

    bool remote(Mortar const &m) const { return address[m.owner].site != address[m.peer].site; }

    auto packet(std::size_t k, Mortar const &m, Stage::Rule q) {
        auto &site = sites[address[m.owner].site];
        auto const span = [&](std::vector<double> &data) {
            return std::span(data).subspan(Op::fields * offset[k], Op::fields * q.nodes.size());
        };
        return std::pair{span(site.trace), span(site.flux)};
    }

    void prepare(Op const &op, Stage const &kernel) {
        for (std::size_t k = op.faces().size(); k-- > 0;) {
            auto const &m = op.faces()[k];
            if (!remote(m)) continue;
            auto const q = rule(op, m);
            auto const [trace, flux] = packet(k, m, q);
            require(kernel.peerTrace(m, q, row(m.peer).current, trace), "peer trace");
            require(kernel.solve(m, q, op.root(m.owner), op.leaf(m.owner),
                row(m.owner).current, trace, flux), "owner solve");
        }
    }
};

// Keep the reference fluxes for just the current serial tile or exterior face.
// Each call from Operator::residual represents one actual weighted node.
template <class Boundary>
struct Replay {
    Op const &op;
    Layout &layout;
    Stage const &kernel;
    Op::Balance &balance;
    Boundary const &bc;
    double t;
    mutable std::size_t tile = 0, face = 0, node = 0;
    mutable std::array<State, 24> expected{};

    void operator()(Mortar const &m, FacePoint<2> const &, State const &f) const {
        auto const &next = op.faces().at(tile);
        require(next.owner == m.owner && next.ownerFace == m.ownerFace && next.tile == m.tile,
            "serial mortar identity");
        auto const q = rule(op, m);
        expected.at(node++) = f;
        if (node < q.nodes.size()) return;
        auto &a = layout.row(m.owner);
        auto &b = layout.row(m.peer);
        if (layout.remote(m)) {
            auto const [trace, flux] = layout.packet(tile, m, q);
            for (std::size_t j = 0; j < node; ++j)
                for (int h = 0; h < Op::fields; ++h)
                    require(same(flux[j * Op::fields + h], expected[j][h]), "remote node");
            require(kernel.lift(m, q, 1, flux, a.weak), "owner lift");
            require(kernel.lift(m, q, -1, flux, b.weak), "peer lift");
        } else {
            bool ok = true;
            std::size_t seen = 0;
            require(kernel.local(m, q, op.root(m.owner), op.leaf(m.owner), a.current,
                b.current, a.weak, b.weak, [&](std::size_t j, auto const &, State const &flux) noexcept {
                    ok &= j == seen++ && j < node && same(expected[j], flux);
                }), "streamed local solve");
            require(ok && seen == node, "local node");
        }
        ++tile;
        node = 0;
    }

    void boundary(Index i, FacePoint<2> const &, State const &f) const {
        auto const [leaf, side] = layout.exterior.at(face);
        require(i == leaf && tile == op.faces().size(), "exterior order");
        expected.at(node++) = f;
        auto const q = cm::detail::rule<2>(op.root(i).kind(), op.leaf(i).level);
        if (node < q.nodes.size()) return;
        auto &a = layout.row(i);
        bool ok = true;
        std::size_t seen = 0;
        require(kernel.exterior(op.root(i), op.leaf(i), side, a.current, t, a.weak, bc,
            [&](std::size_t j, auto const &, State const &flux) noexcept {
                ok &= j == seen++ && j < node && same(expected[j], flux);
                cm::detail::add(balance.boundary, 1., flux);
            }), "exterior solve");
        require(ok && seen == node, "boundary node");
        ++face;
        node = 0;
    }
};

double freeStream(Op::Cell const &cell, Modes const &weak, double rate) {
    double const tol = (24 * 24 + 256) * eps * cell.volume() * rate;
    for (auto const &mode : weak)
        for (double f : mode) near(f, 0., tol, "constant weak");
    std::array<std::array<double, 3>, 3> inverse{};
    for (int k = 0; k < 3; ++k) inverse[k][k] = 1.;
    cell.solve(inverse);
    double bound = 0;
    for (auto const &row : inverse) {
        double sum = 0;
        for (double v : row) sum += std::abs(v);
        bound = std::max(bound, sum * tol);
    }
    return bound;
}

template <class Boundary, class Source = cm::NoSource>
void parity(Op const &op, Op::Field const &initial, auto const &place, Boundary const &bc,
    double cap, double cfl, bool uniform, Source const &source = {}) {
    Layout layout(op, initial, place);
    Stage const kernel;
    Op::Field reference = initial, previous = initial, weak;
    Op::Scratch scratch;
    Op::Step step;
    step.dt = cap;
    int stages = 0;
    auto const check = [&](int s, Op::Step const &accepted, Op::Balance const &rates,
                           Op::Field const &stage, Op::Field const &solved) {
        require(s == stages++ && !accepted.retries, "unexpected retry");
        double const t = RK::c(s) * step.dt;
        Op::Balance local;
        for (auto &site : layout.sites) site.rate = 0;
        for (Index i = 0; i < op.size(); ++i) {
            auto &a = layout.row(i);
            double rate = 0;
            require(kernel.volume(op.root(i), op.leaf(i), a.current, t, a.weak, rate, source,
                [&](double scale, State const &f) noexcept {
                    cm::detail::add(local.source, scale, f);
                }), "volume");
            auto &site = layout.sites[layout.address[i].site];
            site.rate = std::max(site.rate, rate);
        }
        local.rate = std::max(layout.sites[0].rate, layout.sites[1].rate);
        layout.prepare(op, kernel);
        Replay<Boundary> replay{op, layout, kernel, local, bc, t};
        op.residual(previous, weak, t, bc, source, replay);
        require(replay.tile == op.faces().size() && replay.face == layout.exterior.size() &&
            !replay.node, "incomplete replay");
        require(same(local.rate, rates.rate) && same(local.boundary, rates.boundary) &&
            same(local.source, rates.source), "stage balance");
        if (s == 0 && local.rate > 0) step.dt = std::min(cap, 0.95 * cfl / local.rate);
        require(same(step.dt, accepted.dt) && step.dt * local.rate <= cfl, "stage CFL");
        cm::detail::add(step.boundary, step.dt * RK::b(s), local.boundary);
        cm::detail::add(step.source, step.dt * RK::b(s), local.source);
        require(same(step.boundary, accepted.boundary) && same(step.source, accepted.source),
            "integrated budget");
        for (Index i = 0; i < op.size(); ++i) {
            auto &a = layout.row(i);
            int const r = layout.address[i].site;
            compare(a.weak, weak[i], s, i, r, "weak");
            double const tol = uniform ? freeStream(a.cell, a.weak, local.rate) : 0.;
            a.cell.solve(a.weak);
            compare(a.weak, solved[i], s, i, r, "solved");
            double theta = 0;
            require(kernel.update(a.cell, a.base, a.current, a.weak, s, step.dt,
                a.current, theta), "limited update");
            step.minTheta = std::min(step.minTheta, theta);
            compare(a.current, stage[i], s, i, r, "stage");
            if (uniform) {
                for (int k = 0; k < Op::Cell::count; ++k)
                    for (int f = 0; f < Op::fields; ++f) {
                        near(a.weak[k][f], 0., tol, "constant derivative");
                        near(a.current[k][f], a.base[k][f], tol * step.dt + 8 * eps,
                            "constant stage");
                    }
            }
        }
        require(same(step.minTheta, accepted.minTheta), "limiter decision");
        previous = stage;
    };
    auto const result = op.advance(reference, scratch, 0., cap, cfl, bc, source, check);
    require(stages == RK::stageCount() && !result.retries, "accepted step");
    if (uniform) require(result.minTheta == 1, "limited free stream");
    if constexpr (std::is_same_v<Source, cm::NoSource>)
        require(same(step.source, State{}), "nonzero disk source");
    for (Index i = 0; i < op.size(); ++i)
        compare(layout.row(i).current, reference[i], stages, i, layout.address[i].site, "endpoint");
}

// The +Y core face has length one. It joins the wedge's lower radial
// face with opposite tangential coordinate, whichever side is coarse.
void seam(Op const &op, Op::Field const &constant, bool splitCore, bool splitWedge) {
    Stage const kernel;
    Layout layout(op, constant, [&](Index i) { return int(op.leaf(i).root != 0); });
    if (splitWedge) {
        constexpr std::array<Index, 5> peers{2, 1, 7, 5, 3};
        constexpr std::array<int, 5> faces{0, 1, 2, 3, 3}, tiles{-1, -1, -1, 0, 1};
        constexpr std::array<std::size_t, 6> offsets{0, 24, 48, 72, 87, 102};
        for (std::size_t k = 0; k < peers.size(); ++k) {
            auto const &m = op.faces().at(k);
            require(m.owner == 0 && m.peer == peers[k] && m.ownerFace == faces[k] &&
                m.tile == tiles[k] && layout.offset[k] == offsets[k] &&
                rule(op, m).nodes.size() == offsets[k + 1] - offsets[k], "mixed disk offsets");
        }
        auto const &site = layout.sites[0];
        require((site.trace.size() + site.flux.size()) * sizeof(double) == 8160 &&
            layout.sites[1].trace.empty(), "two-way payload");
    }
    int seen = 0;
    for (auto const &m : op.faces()) {
        auto const left = op.leaf(m.owner).root, right = op.leaf(m.peer).root;
        if (!((left == 0 && right == 3) || (left == 3 && right == 0))) continue;
        auto const q = rule(op, m);
        bool const split = splitCore || splitWedge;
        require((left == 3) == splitCore && m.orientation.axis[0] == -1 &&
            m.tile == (split ? seen : -1) && q.nodes.size() == (splitWedge ? 15u : 24u),
            "reversed seam");
        ++seen;
        std::vector<double> trace(Op::fields * q.nodes.size()), flux(trace.size());
        auto const &a = constant[m.owner];
        auto const &b = constant[m.peer];
        require(kernel.peerTrace(m, q, b, trace) && kernel.solve(m, q, op.root(m.owner),
            op.leaf(m.owner), a, trace, flux), "seam solve");
        Modes owner{}, peer{};
        require(kernel.lift(m, q, 1, flux, owner) && kernel.lift(m, q, -1, flux, peer),
            "seam lifts");
        double const amount = split ? 1. / 16 : 1. / 8;
        double const raw = splitCore ? amount : -amount;
        for (std::size_t j = 0; j < q.nodes.size(); ++j)
            near(flux[j * Op::fields + 2], 0.5 * raw * q.weights[j], 32 * eps, "mass node");
        auto const &core = splitCore ? peer : owner;
        auto const &wedge = splitCore ? owner : peer;
        double const mid = split ? (m.tile == 0 ? -0.5 : 0.5) : 0.;
        near(core[0].getDensity(), amount, 32 * eps, "core inflow");
        near(core[1].getDensity(), amount, 32 * eps, "core y");
        near(core[2].getDensity(), splitCore ? 0. : mid * amount, 32 * eps, "core x");
        near(wedge[0].getDensity(), -amount, 32 * eps, "wedge outflow");
        near(wedge[1].getDensity(), splitCore ? -mid * amount : 0., 32 * eps, "wedge y");
        near(wedge[2].getDensity(), amount, 32 * eps, "wedge x");

        Modes slope = b;
        slope[1].setDensity(1. / 32);
        slope[2].setDensity(1. / 64);
        require(kernel.peerTrace(m, q, slope, trace), "sloped seam");
        for (std::size_t j = 0; j < q.nodes.size(); ++j) {
            double const s = q.nodes[j];
            double const rho = splitCore ? 1. + 1. / 32 - s / 64 : 1. - s / 32 - 1. / 64;
            near(trace[j * Op::fields + 2], rho, 2 * eps, "peer GL orientation");
        }
    }
    require(seen == (splitCore || splitWedge ? 2 : 1), "seam tiles");
}

struct Probe : cm::Euler<2> {
    int *calls;

    State riemann(State const &a, State const &b, Point<2> const &n) const {
        ++*calls;
        return cm::Euler<2>::riemann(a, b, n);
    }

    double rate(State const &, Metric<2> const &) const {
        return std::numeric_limits<double>::quiet_NaN();
    }
};

void failures(Op const &op, Modes const &valid) {
    int calls = 0;
    cm::LocalStage<2, 2, Probe> const kernel(Probe{{}, &calls});
    auto const &m = op.faces().front();
    auto const &root = op.root(m.owner);
    auto const &leaf = op.leaf(m.owner);
    auto const q = rule(op, m);
    std::vector<double> trace(Op::fields * q.nodes.size()), flux(trace.size());
    Modes bad = valid, weak{}, out{};
    bad[0].setDensity(-1.);
    require(!kernel.peerTrace(m, q, bad, trace), "invalid peer");
    require(kernel.peerTrace(m, q, valid, trace), "valid peer");
    require(!kernel.solve(m, q, root, leaf, bad, trace, flux), "invalid owner");
    require(!kernel.solve(m, q, root, leaf, valid, std::span(trace).subspan(1), flux),
        "short trace");
    require(!kernel.lift(m, q, 0, flux, weak), "invalid sign");
    require(!kernel.lift(m, q, 1, std::span(flux).first(5), weak), "short flux");
    for (int f : {0, 2, 3, 4}) {
        double const saved = trace[f];
        trace[f] = f == 0 ? std::numeric_limits<double>::infinity() : 0.;
        require(!kernel.solve(m, q, root, leaf, valid, trace, flux), "bad incoming trace");
        trace[f] = saved;
    }
    require(!kernel.local(m, q, root, leaf, valid, bad, weak, out), "local bad trace");
    auto const &outer = op.leaf(m.peer);
    require(!kernel.exterior(op.root(m.peer), outer, 1, valid, 0., weak,
        [&](auto const &...) noexcept { return bad[0]; }, cm::NoAudit{}), "bad boundary");
    require(!calls, "LLF called on invalid trace");
    require(kernel.solve(m, q, root, leaf, valid, trace, flux) &&
        calls == int(q.nodes.size()), "one LLF per common node");
    double rate = 0;
    require(!kernel.volume(root, leaf, valid, 0., weak, rate), "NaN lost in maximum");
    double theta = 0;
    require(!kernel.update(op.cell(m.owner), valid, bad, Modes{}, 0, 1., out, theta),
        "negative mean");
    auto const &cell = op.cell(m.peer);
    Modes rhs{};
    rhs[2].setDensity(2.);
    Modes expected = valid;
    expected[2] = rhs[2];
    auto const mean = cell.mean(expected);
    require(mean.getDensity() > 1., "nonconstant weighted mass row");
    double const limit = cm::Euler<2>{}.limit(cell, expected);
    require(limit > 0 && limit < 1 && kernel.update(cell, valid, valid, rhs, 0, 1., out, theta)
        && same(limit, theta), "active weighted limiter");
    compare(out, expected, 0, m.peer, 1, "limited coefficients");
    near(cell.mean(out).getDensity(), mean.getDensity(), 16 * eps, "limited physical mean");
}

void checks() {
    State const u = gas<2>(1., {0.25, -0.125});
    auto const bc = [&](auto const &...) noexcept { return u; };
    auto const alternating = [](Index i) { return int(i & 1); };
    auto const reversed = [&](Index i) { return 1 - alternating(i); };
    auto const local = [](Index) { return 0; };
    for (auto levels : {std::array{0, 0, 0, 0, 0}, std::array{0, 0, 0, 1, 0},
             std::array{1, 0, 0, 0, 0}}) {
        Op const op(cf::coreWedges<2>(), wedges<2>(), cf::uniform<2>(levels));
        Op::Field field(op.size());
        for (auto &m : field) m[0] = u;
        seam(op, field, levels[0], levels[3]);
        if (!levels[0] && !levels[3]) failures(op, field[0]);
        parity(op, field, alternating, bc, 1., 0.4, true);
        for (Index i = 0; i < op.size(); ++i) {
            for (int f = 0; f < Op::fields; ++f) {
                field[i][1][f] = (1. + i + f) / 1024;
                field[i][2][f] = -(2. + 2 * i + f) / 1024;
            }
        }
        auto const source = [](Point<2> const &x, double t, State const &v) noexcept {
            State s;
            s[0] = (x[1] + t) * v.getDensity() / 64;
            return s;
        };
        parity(op, field, reversed, bc, 0.001, 0.4, false, source);
    }
    Disk::Parameters const p;
    Disk const disk(p);
    auto const exact = [&](auto, FacePoint<2> const &face, double t, State const &) noexcept {
        return p.exact(face.x, t);
    };
    double const cap = p.eventTime(1);
    parity(disk.op(), disk.field(), alternating, exact, cap, p.cfl, false);
    parity(disk.op(), disk.field(), reversed, exact, cap, p.cfl, false);
    parity(disk.op(), disk.field(), local, exact, cap, p.cfl, false);
}

}    // namespace
}    // namespace check_modal

int main() {
    check_modal::checks();
}
