// Private K=128 remap experiment for the axial DUSTYWAVE only. Limit
// conservative slopes inside old patches as in Stone et al. (2020),
// prolongation of cell-centered fields. No slope crosses a patch face,
// even if both patches are local.
namespace projection {

using Layout = dust::remap_detail::Layout;
using Mesh = dust::LeafMesh;

void match(Layout const &a, Layout const &b) {
    require(a.size() == b.size(), "Different wave patch counts");
    for (std::size_t p = 0; p < a.size(); ++p)
        require(a[p].level == b[p].level && a[p].box == b[p].box, "Different wave geometry");
}

struct Geometry {
    Layout gas, dust;

    void check(Run const &run, bool save) {
        if (save) {
            gas = run.gas().layout();
            dust = run.leaves().layout();
        } else {
            match(gas, run.gas().layout());
            match(dust, run.leaves().layout());
        }
    }
};

// Monotonized-central slope times the distance between the parent
// center and a child center, in coarse cell units.
double offset(double a, double b, double c) {
    double const l = b - a, r = c - b;
    if ((l > 0 && r > 0) || (l < 0 && r < 0))
        return std::copysign(std::min({.5 * std::abs(l), .5 * std::abs(r), .125 * std::abs(c - a)}), l);
    return 0;
}

struct Projection {
    struct Entry {
        std::size_t patch;
        Point lower;
        double dr, dm;
    };
    Layout layout;
    std::vector<Entry> local;
    dust::Traffic marks, slopes;
    long double variance = 0;

    // Predict the same marked layout before entering the native local veto
    // callback. Only two increments per eligible remote parent are sent.
    void prepare(Links const &links, Run const &run) {
        namespace r = dust::remap_detail;
        auto const &mesh = run.leaves();
        auto const &cfg = run.parameters();
        int const block = cfg.dust.block;
        std::vector<r::Mark> tags;
        Links::checked([&] {
            require(mesh.maxLevel() == 1 && amr::refinementRatio() == 2 && !mesh.reversed() &&
                block % 2 == 0, "Projection requires aligned one-level 2:1 blocks");
            tags = r::mark(mesh, block, cfg.threshold);
        });
        dust::RegridReport report;
        std::vector<Links::Peer> peers(links.sites);
        std::vector<std::size_t> senders;
        Links::checked([&] {
            layout = r::layout(links, mesh, block, std::move(tags), report);
            marks = report.marks;
            auto const owners = d::partition(layout, 1, links.sites, false);
            for (std::size_t p = 0; p < layout.size(); ++p) {
                auto const &[level, box] = layout[p];
                if (!level) continue;
                Point lo{};
                for (int j = 0; j < 3; ++j) lo[j] = box.lowerBound(j);
                int const old = mesh.spatialIndex().locate(mesh.layout(), 1, lo);
                if (mesh.region(old).level) continue;
                auto const src = mesh.owner(old), dst = owners[p];
                if (src != links.me && dst != links.me) continue;
                auto const &parent = mesh.region(old).box;
                forEach(amr::Region<3>(block / 2), [&](Point const &i) {
                    Point x{}, y{};
                    for (int j = 0; j < 3; ++j) {
                        x[j] = lo[j] / 2 + i[j];
                        y[j] = 2 * x[j];
                    }
                    if (x[2] == parent.lowerBound(2) || x[2] + 1 == parent.upperBound(2)) return;
                    double dr = 0, dm = 0;
                    if (src == links.me) {
                        auto const u = mesh.state(old);
                        auto const &b = u[parent.flatten(x)];
                        --x[2];
                        auto const &a = u[parent.flatten(x)];
                        x[2] += 2;
                        auto const &c = u[parent.flatten(x)];
                        dr = offset(a.rho, b.rho, c.rho);
                        dm = offset(a.momentum[2], b.momentum[2], c.momentum[2]);
                    }
                    if (dst == links.me) {
                        local.push_back({p, y, dr, dm});
                        senders.push_back(src);
                        if (src != dst) peers[src].expected += 2;
                    } else {
                        auto row = peers[dst].append(2);
                        row[0] = dr;
                        row[1] = dm;
                    }
                });
            }
        });
        Links::checked([&] {
            links.exchange(peers, 8, slopes);
            for (std::size_t i = 0; i < local.size(); ++i) {
                if (senders[i] == links.me) continue;
                auto const row = peers[senders[i]].take(2);
                local[i].dr = row[0];
                local[i].dm = row[1];
            }
            for (auto const &peer : peers)
                require(peer.cursor == peer.expected, "Unused projection rows");
        });
    }

    static void children(Entry const &e, auto &mesh, auto const &apply) {
        auto const &box = mesh.region(e.patch).box;
        auto field = mesh.state(e.patch);
        forEach(amr::Region<3>(2), [&](Point const &i) {
            Point x = e.lower;
            for (int j = 0; j < 3; ++j) x[j] += i[j];
            apply(field[box.flatten(x)], i[2] ? 1. : -1.);
        });
    }

    // Check all destinations before the joint vote. Only the two
    // prevalidated additions per child remain after publication.
    void check(Mesh const &mesh) {
        match(layout, mesh.layout());
        long double const w = mesh.baseWidth();
        variance = 0;
        for (auto const &e : local) {
            require(mesh.owns(e.patch), "Unexpected projected owner");
            auto const &u = mesh.state(e.patch)[mesh.region(e.patch).box.flatten(e.lower)];
            children(e, mesh, [&](dust::State const &v, double sign) {
                require(u.rho == v.rho && u.momentum == v.momentum &&
                    v.rho + sign * e.dr > 0 && std::isfinite(v.momentum[2] + sign * e.dm),
                    "Invalid injected parent");
            });
            long double const rho = u.rho, dr = e.dr;
            long double diff = 0;
            for (int j = 0; j < 3; ++j) {
                long double const m = u.momentum[j];
                long double const f = (j == 2 ? e.dm : 0.) - m * dr / rho;
                diff += f * f;
            }
            variance += .5L * rho * diff / ((rho - dr) * (rho + dr));
        }
        variance /= w * w * w;
    }

    void publish(Mesh &mesh) const noexcept {
        for (auto const &e : local)
            children(e, mesh, [&](dust::State &v, double sign) {
                v.rho += sign * e.dr;
                v.momentum[2] += sign * e.dm;
            });
    }
};

double apply(Links const &links, Run &run, Ledger &ledger, char const *pending, bool veto) {
    Projection plan;
    plan.prepare(links, run);
    bool checked = false;
    auto const review = [&](bool reject) {
        return run.regrid(links, [&](auto const &, auto const &dust, auto const &change) {
            require(change.dust.changed && !change.gas.changed, "Expected dust-only change");
            plan.check(dust);
            checked = true;
            if (reject && links.me + 1 == links.sites)
                throw std::domain_error("Projected wave veto");
        });
    };
    if (veto) {
        auto const gas = run.gasStamp(), dust = run.dustStamp();
        bool rejected = false;
        try { review(true); }
        catch (std::exception const &) { rejected = true; }
        Links::checked([&] {
            require(checked && rejected && run.pending() && run.gasStamp() == gas && run.dustStamp() == dust,
                "Wave veto published a candidate");
        });
        compare(links, run, pending);
    }
    auto const change = review(false);
    ledger.record(run, change);
    plan.publish(run.leaves());
    auto const after = totals(run);
    long double const gain = after.kinetic - ledger.current.kinetic;
    Links::checked([&] {
        require(std::abs(gain - plan.variance) < 1.e-21L &&
            std::abs(after.dust - ledger.current.dust) < 1.e-14L &&
            std::abs(after.pd[2] - ledger.current.pd[2]) < 1.e-17L,
            "Linear remap is inconsistent with child variance");
    });
    ledger.current = after;
    std::vector<std::vector<double>> rows(links.sites);
    rows[0] = {double(gain), double(plan.variance), double(plan.local.size()),
        double(plan.marks.bytes), double(plan.marks.packets), double(plan.slopes.bytes),
        double(plan.slopes.packets)};
    auto const all = d::exchange(std::move(rows));
    Links::checked([&] {
        if (links.me) return;
        std::array<double, 7> sum{};
        for (auto const &row : all)
            for (std::size_t i = 0; i < sum.size(); ++i) sum[i] += row.at(i);
        std::printf("projection sites=%zu gain=%g variance=%g parents=%.0f marks=%.0f/%.0f "
                    "slopes=%.0f/%.0f veto=%d\n", links.sites, sum[0], sum[1], sum[2], sum[3],
            sum[4], sum[5], sum[6], int(veto));
        require(sum[0] > 0 && sum[2] > 0 && ((sum[5] > 0) == (links.sites > 1)),
            "Missing projected wave work");
    });
    return double(plan.variance);
}

}    // namespace projection
