// Included by test_amr_dust_drag.cpp in its private fixture namespace.
// Two concentrations straddle the density cutoff. Outflow from the first
// and inflow into the second swap the tagged blocks during a real step.
namespace regrid_case {

constexpr int n = 6;
constexpr double interval = 0x1p-12;
using Layout = std::vector<amr::PatchBox<3>>;

Layout tagged(Point const &root) { return amr::makeLayout<3>(n, {{root}}, tree, 2); }

bool inBlock(Point x, Point const &root) {
    for (int j = 0; j < 3; ++j)
        if (x[j] / 2 != root[j] / 2) return false;
    return true;
}

dust::State seed(Point x, int level, Point const &old, Point const &next) {
    int const r = amr::refinementRatio();
    if (level && x == Point{r * old[0] + 1, r * old[1] + 1, r * old[2] + 1}) {
        double constexpr peak = 1. + 0x1p-10;
        return {peak, {peak, 0., 0.}};
    }
    if (!level && x == Point{next[0] + 1, next[1] + 1, next[2] + 1})
        return {1. - 0x1p-12, {}};
    if (!level && x == Point{next[0], next[1] + 1, next[2] + 1})
        return {.5, {.5, 0., 0.}};
    double const rho = .125 + .0078125 * (x[1] % 4);
    return {rho, {rho * .125, 0., 0.}};
}

// Independent serial control. Only this tiny test expands dust to a
// uniform lattice. Interior fluxes cancel on restriction. Gas transport
// runs once, then the two serial drag controls cover disjoint volumes.
class Reference {
    int const r_ = amr::refinementRatio();
    Gas gas_;
    dust::Mesh fine_{n * r_};
    Point root_;

    dust::State restrictCell(Point x) const {
        long double rho = 0;
        std::array<long double, 3> m{};
        for (int d = 0; d < 3; ++d) x[d] *= r_;
        forEach(amr::Region<3>(r_).shift(x), [&](Point const &y) {
            auto const &u = fine_[fine_.index(y)];
            rho += u.rho;
            for (int d = 0; d < 3; ++d) m[d] += u.momentum[d];
        });
        int const count = r_ * r_ * r_;
        return {double(rho / count), {double(m[0] / count), double(m[1] / count), double(m[2] / count)}};
    }

public:
    Reference(Layout const &layout, Point const &old, Point const &next)
      : gas_(n, 1, tree, 2), root_(old) {
        gas_.reset(layout);
        initialize(gas_, true);
        forEach(amr::Region<3>(fine_.width()), [&](Point const &y) {
            auto const x = amr::parent(y);
            fine_[fine_.index(y)] = inBlock(x, old) ? seed(y, 1, old, next) : seed(x, 0, old, next);
        });
    }

    Gas &gas() { return gas_; }

    void advance(Checks &checks, double time) {
        checks.same(gas_.advance(time, time + interval), interval);
        fine_.transport(interval);
        dust::Mesh coarse(n);
        forEach(amr::Region<3>(n), [&](Point const &x) { coarse[coarse.index(x)] = restrictCell(x); });
        Gas copy(n, 1, tree, 2);
        copy.reset(gas_.layout());
        for (std::size_t p = 0; p < gas_.size(); ++p) copy.state(p) = gas_.state(p);
        dust::Hydro(copy, coarse, grain).exchange(interval);
        dust::Hydro(gas_, fine_, grain).exchange(interval);
        for (std::size_t p = 0; p < gas_.size(); ++p) {
            auto const &[level, box] = gas_.region(p);
            forEach(box, [&](Point const &x) {
                if (inBlock(level ? amr::parent(x) : x, root_)) return;
                auto const i = box.flatten(x);
                auto &u = gas_.state(p);
                for (int f = 0; f < 6; ++f)
                    for (std::size_t m = 0; m < u[f].size(); ++m)
                        u[f][m][i] = copy.state(p)[f][m][i];
            });
        }
        forEach(amr::Region<3>(fine_.width()), [&](Point const &y) {
            auto const x = amr::parent(y);
            if (!inBlock(x, root_)) fine_[fine_.index(y)] = coarse[coarse.index(x)];
        });
    }

    // Kinetic energy lost by merging streams equals half the
    // mass-weighted velocity variance within each collapsed parent.
    long double change(Point const &next) {
        long double const h = 1.L / fine_.width();
        long double loss = 0;
        forEach(amr::Region<3>(2).shift(root_), [&](Point const &x) {
            auto const u = restrictCell(x);
            for (int i = 0; i < r_ * r_ * r_; ++i) {
                auto &v = fine_[fine_.index(amr::childPoint(x, i))];
                if (v.rho > 0)
                    for (int j = 0; j < 3; ++j) {
                        long double const dv = static_cast<long double>(v.momentum[j]) / v.rho -
                            static_cast<long double>(u.momentum[j]) / u.rho;
                        loss += .5L * v.rho * dv * dv;
                    }
                v = u;
            }
        });
        root_ = next;
        return loss * h * h * h;
    }

    double compare(Checks &checks, Gas const &gas, dust::LeafMesh const &dust) const {
        bool const sameGas = std::equal(gas.layout().begin(), gas.layout().end(),
            gas_.layout().begin(), gas_.layout().end(),
            [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; });
        checks.require(sameGas, "serial gas layout disagrees");
        if (!sameGas) return std::numeric_limits<double>::infinity();
        auto const layout = tagged(root_);
        checks.require(std::equal(layout.begin(), layout.end(), dust.layout().begin(), dust.layout().end(),
            [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }),
            "wrong density-driven layout");
        double error = 0;
        auto const match = [&](double a, double b) {
            checks.require(std::abs(a - b) < 5.e-14, "adaptive serial mismatch");
            error = std::max(error, std::abs(a - b));
        };
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &u = gas.state(p);
            for (int f = 0; f < 6; ++f)
                for (std::size_t m = 0; m < u[f].size(); ++m)
                    for (std::size_t i = 0; i < u[f][m].size(); ++i)
                        match(u[f][m][i], gas_.state(p)[f][m][i]);
        }
        for (std::size_t p = 0; p < dust.size(); ++p) {
            if (!dust.owns(p)) {
                checks.require(dust.state(p).empty(), "nonowner holds dust");
                continue;
            }
            auto const &[level, box] = dust.region(p);
            forEach(box, [&](Point const &x) {
                auto const &a = dust.state(p)[box.flatten(x)];
                auto const &b = fine_[fine_.index(level ? x : amr::childPoint(x, 0))];
                match(a.rho, b.rho);
                for (int j = 0; j < 3; ++j) match(a.momentum[j], b.momentum[j]);
            });
        }
        return error;
    }
};

// Local snapshots in this test also cover fields unaffected by remap.
std::vector<double> snapshot(Gas const &gas, dust::LeafMesh const &dust) {
    std::vector<double> v;
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto const &u = gas.state(p);
        for (int f = 0; f < 6; ++f)
            for (std::size_t m = 0; m < u[f].size(); ++m)
                for (std::size_t i = 0; i < u[f][m].size(); ++i) v.push_back(u[f][m][i]);
    }
    for (std::size_t p = 0; p < dust.size(); ++p)
        for (auto const &u : dust.state(p)) {
            v.push_back(u.rho);
            v.push_back(u.thermal);
            for (double m : u.momentum) v.push_back(m);
        }
    return v;
}

// Independently count rows by enumerating base cells and all their children.
// This uses the two owner maps, never the overlap or packet plans.
struct Expected {
    std::size_t moved = 0, splits = 0, rows = 0;
    std::set<std::pair<std::size_t, std::size_t>> peers;
};

Expected routing(Point const &old, Point const &next, std::size_t sites) {
    auto const from = tagged(old), to = tagged(next);
    auto const a = amr::validateLayout(from, n, 1), b = amr::validateLayout(to, n, 1);
    auto const src = d::partition(from, 1, sites, false), dst = d::partition(to, 1, sites, false);
    Expected expected;
    auto const send = [&](std::size_t i, std::size_t j) {
        if (i == j) return;
        ++expected.rows;
        expected.peers.emplace(i, j);
    };
    forEach(amr::Region<3>(n), [&](Point const &x) {
        auto const i = src[a.locate(from, 0, x)], j = dst[b.locate(to, 0, x)];
        if (inBlock(x, old)) {
            std::set<int> patches;
            std::set<std::size_t> owners;
            for (int c = 0; c < amr::refinementPower(3); ++c) {
                int const p = a.locate(from, 1, amr::childPoint(x, c));
                owners.insert(src[p]);
                if (patches.insert(p).second) send(src[p], j);
            }
            expected.splits += owners.size() > 1;
        } else if (inBlock(x, next)) {
            std::set<std::size_t> owners;
            for (int c = 0; c < amr::refinementPower(3); ++c)
                owners.insert(dst[b.locate(to, 1, amr::childPoint(x, c))]);
            for (auto peer : owners) send(i, peer);
        } else {
            send(i, j);
            expected.moved += i != j;
        }
    });
    return expected;
}

void run(Checks &checks, dust::Links const &links, int ratio, int origin) {
    globalOptions.amr.ratio = ratio;
    Point const old{origin, origin, origin}, next{origin + 2, origin + 2, origin + 2};
    auto const layout = tagged({0, 4, 0});
    Gas gas(n, 1, layout, d::partition(layout, 1, links.sites, true), {}, {}, true);
    initialize(gas, true);
    dust::LeafMesh dust(n, 1, tagged(old));
    for (std::size_t p = 0; p < dust.size(); ++p) {
        if (!dust.owns(p)) continue;
        auto const &[level, box] = dust.region(p);
        forEach(box, [&](Point const &x) { dust.state(p)[box.flatten(x)] = seed(x, level, old, next); });
    }
    Reference reference(layout, old, next);
    dust::CoupledStep step(gas, g, dust, s, grain);
    auto stamp = s;
    checks.rejects([&] { step.adapt(links, g, stamp, 1.); });
    auto const first = step.advance(links, g, stamp, interval);
    checks.same(first.dt, interval);
    reference.advance(checks, 0.);
    double error = reference.compare(checks, gas, dust);
    auto const accepted = snapshot(gas, dust);
    auto const before = budget(gas, dust);
    auto const mass = masses(gas, dust);
    auto const updates = gas.lastCellUpdates();
    auto const bytes = gas.payloadBytes();
    if (links.sites > 1) {
        checks.rejects([&] { step.adapt(links, g, stamp, links.me ? .5 : 1.); });
        auto stale = stamp;
        if (links.me) ++stale.revision;
        checks.rejects([&] { step.adapt(links, g, stale, 1.); });
    }
    long double const loss = reference.change(next);
    int visits = 0;
    dust::RegridReport trial;
    checks.rejects([&] {
        step.adapt(links, g, stamp, 1., [&](auto const &candidate, auto const &report) {
            ++visits;
            trial = report;
            error = std::max(error, reference.compare(checks, gas, candidate));
            if (links.me + 1 == links.sites) throw std::domain_error("Remote remap veto");
        });
    });
    checks.require(visits == 1 && stamp == s && step.steps() == 1, "regrid veto missed");
    checks.same(step.time(), interval);
    auto const unchangedFields = [&] {
        auto const retained = snapshot(gas, dust);
        checks.require(retained.size() == accepted.size(), "remap changed owner storage on veto");
        for (std::size_t i = 0; i < std::min(accepted.size(), retained.size()); ++i)
            checks.same(accepted[i], retained[i]);
    };
    unchangedFields();
    checks.require(gas.payloadBytes() == bytes, "rejected remap communicated gas");
    // Veto a full step on the old routes, too. This exercises the live
    // transport and drag workspaces before retrying the layout change.
    bool oldStep = false;
    checks.rejects([&] {
        step.advance(links, g, stamp, 2 * interval, [&](dust::StepReport const &report) {
            oldStep = report.dt == interval && report.gasUpdates == updates;
            if (links.me + 1 == links.sites) throw std::domain_error("Old layout step veto");
        });
    });
    checks.require(oldStep && step.time() == interval && step.steps() == 1, "old route retry");
    unchangedFields();
    auto const retriedBytes = gas.payloadBytes();
    auto const result = step.adapt(links, g, stamp, 1.);
    checks.require(result.changed && stamp == d::MeshStamp{s.id, s.revision + 1} &&
        result.transfer.bytes == trial.transfer.bytes && result.transfer.packets == trial.transfer.packets,
        "regrid retry changed route");
    error = std::max(error, reference.compare(checks, gas, dust));
    auto const after = budget(gas, dust);
    auto const endMass = masses(gas, dust);
    auto const unchanged = step.adapt(links, g, stamp, 1.);
    checks.require(!unchanged.changed && !unchanged.transfer.bytes && !unchanged.transfer.packets &&
        stamp.revision == s.revision + 1, "unchanged layout was remapped");
    checks.rejects([&] { step.advance(links, g, s, 2 * interval); });
    checks.require(gas.lastCellUpdates() == updates && gas.payloadBytes() == retriedBytes &&
        step.steps() == 1 && step.time() == interval, "remap advanced gas or clock");

    auto const second = step.advance(links, g, stamp, 2 * interval);
    checks.require(second.gasUpdates == gas.cells() && step.steps() == 2, "post-remap gas count");
    checks.same(step.time(), 2 * interval);
    reference.advance(checks, interval);
    error = std::max(error, reference.compare(checks, gas, dust));
    std::vector<std::vector<double>> totals(links.sites);
    auto &row = totals.front();
    row = {double(endMass[0] - mass[0]), double(endMass[1] - mass[1]),
        double(after[0] - before[0]), double(after[1] - before[1]), double(after[2] - before[2]),
        double(after[3] - before[3])};
    for (auto v : {result.refined, result.coarsened, result.migrated, result.splitParents,
             result.marks.bytes, result.marks.packets, result.transfer.bytes, result.transfer.packets,
             second.gas.bytes, second.gas.packets, second.dust.bytes, second.dust.packets,
             second.drag.bytes, second.drag.packets})
        row.push_back(double(v));
    row.push_back(double(endMass[2] - mass[2]));
    row.push_back(error);
    auto rows = d::exchange(std::move(totals));
    if (links.me) return;
    auto &v = rows.front();
    for (std::size_t i = 1; i < rows.size(); ++i) {
        for (int j = 0; j < 21; ++j) v[j] += rows[i][j];
        v[21] = std::max(v[21], rows[i][21]);
    }
    for (int i = 0; i < 5; ++i) checks.require(std::abs(v[i]) < 2.e-15, "remap conservation");
    checks.require(loss > 0 && v[20] < 0 && std::abs(v[20] + loss) < 2.e-15 &&
        std::abs(v[5] + loss) < 2.e-15, "collapse failed the relative velocity variance budget");
    checks.require(v[6] == 8 && v[7] == 8, "missing refinement/coarsening");
    auto const expected = routing(old, next, links.sites);
    checks.require(v[8] == expected.moved && v[9] == expected.splits, "wrong owner routing");
    checks.require(v[12] == expected.rows * 4 * sizeof(double) && v[13] == expected.peers.size(),
        "unexpected remap payload");
    if (links.sites > 1) {
        checks.require(v[10] == 8 && v[11] == 1, "expected one marked tile");
        if (ratio == 3 || origin == 2) checks.require(v[8] > 0, "missing owner change");
        else checks.require(!v[12] && !v[13], "local change sent field data");
        if (ratio == 3 && origin == 2) checks.require(v[9] > 0, "no split parent restriction");
        for (int i = 14; i < 20; ++i) checks.require(v[i] > 0, "missing post-remap exchange");
    } else for (int i = 8; i < 20; ++i) checks.require(!v[i], "serial traffic");
    std::printf("adapt sites=%zu ratio=%d origin=%d up=%.0f down=%.0f migrated=%.0f split=%.0f "
                "marks=%.0f/%.0f transfer=%.0f/%.0f gas=%.0f/%.0f dust=%.0f/%.0f drag=%.0f/%.0f "
                "dm=%g/%g dp=%g dK=%.12g variance=%.12Lg dK_res=%Lg dE_res=%Lg error=%g\n",
        links.sites, ratio, origin, v[6], v[7], v[8],
        v[9], v[10], v[11], v[12], v[13], v[14], v[15], v[16], v[17], v[18], v[19],
        v[0], v[1], std::hypot(v[2], v[3], v[4]), v[20], loss, v[20] + loss, v[5] + loss, v[21]);
}

// A two-depth control, separate from the moving-peak cases. Uniform
// counterflow has a uniform serial solution on every level. Collapse a
// mixed L1/L2 tree directly to L0, grow back twice, then advance at L2.
void nested(Checks &checks, dust::Links const &links) {
    globalOptions.amr.ratio = 2;
    constexpr int width = 4;
    auto const layout = amr::makeLayout<3>(width, {}, tree, 2);
    Gas gas(width, 0, layout, d::partition(layout, 0, links.sites, false), {}, {}, true);
    Gas serial(width, 0, tree, 2);
    serial.reset(layout);
    initialize(gas, false);
    initialize(serial, false);
    dust::LeafMesh dust(width, 2, amr::makeLayout<3>(width, {{}, {{3, 3, 3}}}, tree, 2));
    bool middle = false, fine = false;
    for (std::size_t p = 0; p < dust.size(); ++p) {
        middle |= dust.region(p).level == 1;
        fine |= dust.region(p).level == 2;
        for (auto &u : dust.state(p)) {
            u = initialDust({}, false);
            u.thermal = .0625;
        }
    }
    checks.require(middle && fine, "expected mixed depth");
    dust::Mesh mesh(width);
    for (std::size_t i = 0; i < mesh.size(); ++i) mesh[i] = initialDust({}, false);
    dust::Hydro oracle(serial, mesh, grain);
    dust::CoupledStep cycle(gas, g, dust, s, grain);
    auto stamp = s;
    double error = 0;
    auto const compare = [&](double a, double b) {
        checks.require(std::abs(a - b) < 5.e-14, "nested uniform solution");
        error = std::max(error, std::abs(a - b));
    };
    std::size_t bytes = 0, packets = 0;
    for (int i = 0; i < 4; ++i) {
        double const end = (i + 1) * interval;
        auto const actual = cycle.advance(links, g, stamp, end);
        checks.same(actual.dt, oracle.advance(i * interval, end));
        auto const move = cycle.adapt(links, g, stamp, i ? .2 : .3);
        bytes += move.transfer.bytes;
        packets += move.transfer.packets;
        int const level = std::min(i, 2);
        checks.require(move.changed == (i < 3) && stamp.revision == unsigned(std::min(i + 1, 3)) &&
            cycle.time() == end && cycle.steps() == std::size_t(i + 1), "nested revision or clock");
        for (std::size_t p = 0; p < dust.size(); ++p) {
            checks.require(dust.region(p).level == level, "wrong nested depth");
            for (auto const &u : dust.state(p)) {
                compare(u.rho, mesh[0].rho);
                compare(u.thermal, .0625);
                for (int j = 0; j < 3; ++j) compare(u.momentum[j], mesh[0].momentum[j]);
            }
        }
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &u = gas.state(p);
            for (int f = 0; f < 6; ++f)
                for (std::size_t m = 0; m < u[f].size(); ++m)
                    for (std::size_t k = 0; k < u[f][m].size(); ++k)
                        compare(u[f][m][k], serial.state(p)[f][m][k]);
        }
    }
    std::vector<std::vector<double>> stats(links.sites);
    stats[0] = {double(bytes), double(packets), error};
    auto const rows = d::exchange(std::move(stats));
    if (links.me) return;
    bytes = packets = 0;
    for (auto const &row : rows) {
        bytes += std::size_t(row[0]);
        packets += std::size_t(row[1]);
        error = std::max(error, row[2]);
    }
    std::printf("adapt sites=%zu nested=1 cycles=4 revisions=3 transfer=%zu/%zu error=%g\n",
        links.sites, bytes, packets, error);
}

}    // namespace regrid_case
