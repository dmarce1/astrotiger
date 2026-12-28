// Owner-only drag and transport verification. Each site builds tiny serial controls
// independently. Only counters and conservation residuals are reduced.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_dust_drag.hpp"
#include "amr_dust_transport.hpp"
#include "dust.hpp"

namespace {

namespace d = amr::distributed;
using Point = amr::PointD<3>;
using Vector = dust::Vector;
using Gas = amr::Hydro3D;
constexpr auto tree = amr::LayoutMode::octree;
constexpr dust::Grain grain{.003, 2.5};
constexpr double gasDensity = 2., dustDensity = .25, internal = 3.;
constexpr Vector gasV{.25, -.125, .0625}, dustV{.125, .125, -.25};
constexpr d::MeshStamp g{1, 0}, s{2, 0};

struct Checks {
    int errors = 0;
    void require(bool ok, char const *message) {
        if (!ok && ++errors <= 5)
            std::fprintf(stderr, "Drag on owner %zu: %s\n", d::rank(), message);
    }
    void same(double a, double b) {
        require(std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b),
            "different from serial");
    }
    void rejects(auto const &fn) {
        try {
            fn();
            require(false, "expected drag rejection");
        } catch (std::exception const &) {}
    }
};

dust::State initialDust(Point const &x, bool variable) {
    double const rho = variable ? .125 * ((x[0] + x[1]) % 4) : dustDensity;
    if (!rho) return {};
    return {rho, {rho * dustV[0], rho * (variable ? .03125 * x[2] : dustV[1]), rho * dustV[2]}};
}

void initialize(Gas &gas, bool variable) {
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto &u = gas.state(p);
        auto const &box = gas.region(p).box;
        forEach(box, [&](Point const &x) {
            auto const i = box.flatten(x);
            for (int f = 0; f < 6; ++f)
                for (std::size_t m = 1; m < u[f].size(); ++m)
                    u[f][m][i] = variable ? (f + m + 1) * .00001 : 0.;
            double const rho = variable ? 1 + .125 * x[0] : gasDensity;
            double const heat = variable ? 2 + .125 * x[1] : internal;
            u[3][0][i] = rho;
            u[4][0][i] = heat;
            u[5][0][i] = Gas::State::entropyTracer(heat);
            for (int j = 0; j < 3; ++j) {
                double const v = gasV[j] + (variable ? .015625 * x[j] : 0.);
                u[j][0][i] = rho * v;
                u[4][0][i] += .5 * rho * v * v;
            }
        });
    }
}

// Dust is uniform in the existing reference code. Each implicit group
// in this fixture falls entirely within one of its two resolutions.
void compare(Checks &checks, Gas const &gas, dust::LeafMesh const &leaves,
    auto const &dustLayout, bool variable, double dt, bool transported = false) {
    int const n = gas.baseWidth();
    for (int level = 0; level <= leaves.maxLevel(); ++level) {
        Gas reference(n, gas.maxLevel(), tree, 2);
        reference.reset(gas.layout());
        initialize(reference, variable);
        dust::Mesh mesh(leaves.baseWidth() * amr::refinementPower(level));
        forEach(amr::Region<3>(mesh.width()), [&](Point const &x) {
            mesh[mesh.index(x)] = initialDust(x, variable);
        });
        if (transported) mesh.transport(dt);
        dust::Hydro(reference, mesh, grain).exchange(dt);
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &[l, box] = gas.region(p);
            auto const &a = gas.state(p);
            auto const &b = reference.state(p);
            forEach(box, [&](Point const &x) {
                auto const q = !leaves.maxLevel() ? 0 : leaves.spatialIndex().locate(dustLayout, l, x);
                if (leaves.region(q).level != level) return;
                auto const i = box.flatten(x);
                for (int f = 0; f < 6; ++f)
                    for (std::size_t m = 0; m < a[f].size(); ++m)
                        checks.same(a[f][m][i], b[f][m][i]);
            });
        }
        for (std::size_t p = 0; p < leaves.size(); ++p) {
            if (!leaves.owns(p) || leaves.region(p).level != level) continue;
            auto const &box = leaves.region(p).box;
            forEach(box, [&](Point const &x) {
                auto const &a = leaves.state(p)[box.flatten(x)];
                auto const &b = mesh[mesh.index(x)];
                checks.same(a.rho, b.rho);
                for (int j = 0; j < 3; ++j) checks.same(a.momentum[j], b.momentum[j]);
            });
        }
    }
}

using Budget = std::array<long double, 6>;

Budget budget(Gas const &gas, dust::LeafMesh const &dust) {
    Budget sum{};    // momentum, combined energy, thermal energy, kinetic energy
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        long double const n = gas.baseWidth() * amr::refinementPower(gas.region(p).level);
        auto const &u = gas.state(p);
        for (std::size_t i = 0; i < u[3][0].size(); ++i) {
            long double kinetic = 0;
            for (int j = 0; j < 3; ++j) {
                long double const m = u[j][0][i];
                sum[j] += m / (n * n * n);
                kinetic += .5L * m * m / u[3][0][i];
            }
            sum[3] += u[4][0][i] / (n * n * n);
            sum[4] += (u[4][0][i] - kinetic) / (n * n * n);
            sum[5] += kinetic / (n * n * n);
        }
    }
    for (std::size_t p = 0; p < dust.size(); ++p) {
        long double const n = dust.baseWidth() * amr::refinementPower(dust.region(p).level);
        for (auto const &u : dust.state(p)) {
            if (!u.rho) continue;
            for (int j = 0; j < 3; ++j) {
                long double const m = u.momentum[j];
                sum[j] += m / (n * n * n);
                long double const kinetic = .5L * m * m / (u.rho * n * n * n);
                sum[3] += kinetic;
                sum[5] += kinetic;
            }
        }
    }
    return sum;
}

void exercise(Checks &checks, dust::Links const &links, bool variable, double stiffness) {
    int constexpr n = 6;
    auto const gasLayout = amr::makeLayout<3>(n, {{{1, 1, 1}}}, tree, 2);
    bool const natural = amr::refinementRatio() == 3;
    auto const dustLayout = natural ?
        amr::makeLayout<3>(n, {{{4, 4, 4}, {2, 2, 2}, {2, 4, 4}}}, tree, 2) :
        amr::makeLayout<3>(n, {{{4, 4, 4}}}, tree, 2);
    auto owners = d::partition(gasLayout, 1, d::sites(), true);
    // Only the original binary fixture rotates the level-balanced gas cut.
    // The ternary fixture uses the native partition on both meshes.
    if (!natural)
        for (auto &owner : owners) owner = (owner + 1) % d::sites();
    Gas gas(n, 1, gasLayout, std::move(owners), {}, {}, true);
    dust::LeafMesh leaves(n, 1, dustLayout);
    initialize(gas, variable);
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        if (!leaves.owns(p)) {
            checks.require(leaves.state(p).empty(), "remote dust storage");
            continue;
        }
        auto const &box = leaves.region(p).box;
        forEach(box, [&](Point const &x) {
            leaves.state(p)[box.flatten(x)] = initialDust(x, variable);
        });
    }
    auto const before = budget(gas, leaves);
    double const speed = std::sqrt(8 * Gas::State::kGammaMinusOne * internal /
        (std::numbers::pi * gasDensity));
    double const stop = grain.radius * grain.materialDensity / ((gasDensity + dustDensity) * speed);
    double const dt = stiffness * stop;
    d::CouplingPlan const plan(gas, g, leaves, s);
    dust::OwnerDrag source(gas, leaves, grain);
    if (variable) {
        checks.rejects([&] { source.exchange(links, plan, g, {s.id, 1}, dt); });
        // A single invalid gas mean, possibly discovered after the first
        // transfer, must not publish any velocity or heat on any peer.
        auto const p = gas.size() - 1;
        double saved = 0;
        if (gas.owns(p)) saved = std::exchange(gas.state(p)[5][0][0], -1.);
        checks.rejects([&] { source.exchange(links, plan, g, s, dt); });
        if (gas.owns(p)) {
            checks.same(gas.state(p)[5][0][0], -1.);
            gas.state(p)[5][0][0] = saved;
        }
        compare(checks, gas, leaves, dustLayout, variable, 0.);
    }
    auto const traffic = source.exchange(links, plan, g, s, dt);
    compare(checks, gas, leaves, dustLayout, variable, dt);
    checks.require(!gas.lastCellUpdates(), "drag advanced gas transport");
    auto const after = budget(gas, leaves);
    double const decay = 1. / (1. + stiffness);
    double const slip2 = dust::drag_detail::norm2(dust::drag_detail::difference(dustV, gasV));
    double const loss = .5 * gasDensity * dustDensity / (gasDensity + dustDensity) *
        slip2 * (1. - decay * decay);
    double maxError = 0;
    if (!variable) {
        auto const checkSpeed = [&](double speed, int j, bool gas) {
            double const barycenter = (gasDensity * gasV[j] + dustDensity * dustV[j]) /
                (gasDensity + dustDensity);
            double const expected = barycenter + ((gas ? gasV : dustV)[j] - barycenter) * decay;
            maxError = std::max(maxError, std::abs(speed - expected));
        };
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &u = gas.state(p);
            for (std::size_t i = 0; i < u[3][0].size(); ++i) {
                for (int j = 0; j < 3; ++j) checkSpeed(u[j][0][i] / gasDensity, j, true);
                double const heat = std::pow(u[5][0][i], Gas::State::kGamma) - internal;
                checks.require(std::abs(heat - loss) < 2.e-14, "frictional heating");
            }
        }
        for (std::size_t p = 0; p < leaves.size(); ++p)
            for (auto const &u : leaves.state(p))
                for (int j = 0; j < 3; ++j) checkSpeed(u.momentum[j] / dustDensity, j, false);
        checks.require(maxError < 3.e-15, "backward Euler stopping time");
    }

    std::vector<std::vector<double>> totals(d::sites());
    for (std::size_t i = 0; i < after.size(); ++i)
        totals[0].push_back(double(after[i] - before[i]));
    for (auto count : {traffic.gasFiner, traffic.dustFiner, traffic.bytes, traffic.packets})
        totals[0].push_back(double(count));
    totals[0].push_back(maxError);
    totals[0].push_back(double(traffic.splitGroups));
    auto const rows = d::exchange(std::move(totals));
    if (!d::rank()) {
        auto result = rows[0];
        for (std::size_t j = 1; j < rows.size(); ++j) {
            for (std::size_t i = 0; i < 10; ++i) result[i] += rows[j][i];
            result[10] = std::max(result[10], rows[j][10]);
            result[11] += rows[j][11];
        }
        for (int j = 0; j < 4; ++j)
            checks.require(std::abs(result[j]) < 3.e-14, "momentum or energy changed");
        checks.require(result[4] >= -1.e-15 && std::abs(result[4] + result[5]) < 3.e-14,
            "kinetic loss not converted to heat");
        if (!variable) checks.require(std::abs(result[4] - loss) < 2.e-14, "thermal budget");
        for (int j = 6; j <= 9; ++j)
            checks.require((result[j] > 0) == (dt > 0 && d::sites() > 1), "remote fine work or payload");
        if (natural && links.sites > 1)
            checks.require(result[11] > 0, "no shared adaptive groups");
        std::printf("drag sites=%zu variable=%d dt_over_stop=%g natural=%d shared=%.0f "
                    "gas_finer=%.0f dust_finer=%.0f "
                    "bytes=%.0f packets=%.0f speed_error=%g dp=%g dE=%g heat=%.16g residual=%g\n",
            d::sites(), int(variable), stiffness, int(natural), result[11],
            result[6], result[7], result[8], result[9],
            result[10], std::hypot(result[0], result[1], result[2]), result[3], result[4],
            result[4] + result[5]);
    }
}

// A single coarse patch against 27 fine patches puts actual siblings on
// different owners under the normal Morton cut. Reverse the two meshes,
// retaining their actual partitions and the same serial initialization.
void fragmented(Checks &checks, dust::Links const &links, bool fineGas, int ratio, double dt,
    bool nested = false) {
    globalOptions.amr.ratio = ratio;
    int const fine = ratio == 3 ? 6 : 8;
    int const ng = fineGas ? fine : 2, nd = fineGas ? 2 : fine;
    // The middle gas patch straddles all eight dust cells at ratio
    // three, mixing two gas resolutions inside each recoil group.
    auto const gasLayout = nested ? amr::makeLayout<3>(ng, {{{2, 2, 2}}}, tree, 2) :
                                    amr::makeLayout<3>(ng, {}, tree, 2);
    auto const grains = amr::makeLayout<3>(nd, {}, tree, 2);
    Gas gas(ng, int(nested), gasLayout, d::partition(gasLayout, int(nested), links.sites, false),
        {}, {}, true);
    initialize(gas, true);
    dust::LeafMesh leaves(nd, 0, grains);
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        if (!leaves.owns(p)) continue;
        auto const &box = leaves.region(p).box;
        forEach(box, [&](Point const &x) {
            leaves.state(p)[box.flatten(x)] = initialDust(x, true);
        });
    }
    d::CouplingPlan const plan(gas, g, leaves, s);
    dust::OwnerDrag source(gas, leaves, grain);
    auto const before = budget(gas, leaves);
    if (links.sites > 1) {
        checks.rejects([&] { source.exchange(links, plan, g, s, links.me ? dt : 0.); });
        checks.rejects([&] {
            source.exchange(links, plan, g, links.me ? d::MeshStamp{s.id, 1} : s, dt);
        });
    }
    // A bad donor on just one owner cannot commit any partner. Repair
    // it in place and reuse the same channels and plan.
    auto const last = gas.size() - 1;
    double saved = 0;
    if (gas.owns(last)) saved = std::exchange(gas.state(last)[5][0][0], -1.);
    checks.rejects([&] { source.exchange(links, plan, g, s, dt); });
    if (gas.owns(last)) {
        checks.same(gas.state(last)[5][0][0], -1.);
        gas.state(last)[5][0][0] = saved;
    }
    compare(checks, gas, leaves, grains, true, 0.);
    if (!fineGas && ratio == 3) {
        // This bad mode is absent from both packets. Its owner vetoes
        // the update only after the reply and the other owner's solve.
        double constexpr bad = std::numeric_limits<double>::infinity();
        if (gas.owns(0)) saved = std::exchange(gas.state(0)[4][1][0], bad);
        checks.rejects([&] { source.exchange(links, plan, g, s, dt); });
        if (gas.owns(0)) {
            checks.same(gas.state(0)[4][1][0], bad);
            gas.state(0)[4][1][0] = saved;
        }
        compare(checks, gas, leaves, grains, true, 0.);
    }
    auto const t = source.exchange(links, plan, g, s, dt);
    compare(checks, gas, leaves, grains, true, dt);
    auto const after = budget(gas, leaves);
    checks.require(!gas.lastCellUpdates(), "duplicate gas step");
    std::vector<std::vector<double>> stats(links.sites);
    for (std::size_t i = 0; i < before.size(); ++i)
        stats[0].push_back(double(after[i] - before[i]));
    for (auto n : {t.gasFiner, t.dustFiner, t.splitGroups, t.bytes, t.packets})
        stats[0].push_back(double(n));
    auto rows = d::exchange(std::move(stats));
    if (links.me) return;
    auto &v = rows.front();
    for (std::size_t i = 1; i < rows.size(); ++i)
        for (std::size_t j = 0; j < v.size(); ++j) v[j] += rows[i][j];
    double const dp = std::hypot(v[0], v[1], v[2]);
    checks.require(dp < 5.e-14 && std::abs(v[3]) < 5.e-14, "split conservation");
    checks.require(v[4] > 0 && std::abs(v[4] + v[5]) < 5.e-14, "split heating");
    if (links.sites > 1) {
        double const count = v[fineGas ? 6 : 7];
        checks.require(count > 0 && v[fineGas ? 7 : 6] == 0, "wrong remote split direction");
        if (ratio == 3) checks.require(v[8] > 0, "no cross-owner sibling group");
        checks.require(v[9] == count * (fineGas ? 9 : 7) * sizeof(double) && v[10] == 2,
            "wrong split payload");
    } else checks.require(!v[8] && !v[9] && !v[10], "unexpected serial traffic");
    std::printf("split sites=%zu gas=%d dust=%d nested=%d dt=%g gas_finer=%.0f dust_finer=%.0f "
                "shared=%.0f bytes=%.0f packets=%.0f dp=%g dE=%g heat=%g residual=%g\n",
        links.sites, ng, nd, int(nested), dt, v[6], v[7], v[8], v[9], v[10], dp, v[3], v[4], v[4] + v[5]);
}

// Advance a uniform projection of the piecewise-constant initial leaves.
// Interior fluxes cancel in a restricted coarse cell. This independent
// reference covers nonuniform states, vacuum, colliding streams and seams.
void transport(Checks &checks, dust::Links const &links, bool refined) {
    int constexpr n = 6;
    double constexpr dt = .013;
    int const r = amr::refinementRatio();
    auto const layout = refined ?
        amr::makeLayout<3>(n, {{{0, 0, 0}, {2, 2, 2}, {4, 4, 4}}}, tree, 2) :
        amr::makeLayout<3>(n, {}, tree, 2);
    dust::LeafMesh leaves(n, int(refined), layout);
    dust::LeafTransport step(leaves);
    dust::Mesh reference(refined ? r * n : n);
    auto const initial = [&](Point const &x) {
        auto state = initialDust(x, true);
        if (refined) {
            for (int d = 0; d < 3; ++d)
                if (x[d] % 3 == 1) state.momentum[d] = -state.momentum[d];
        }
        return state;
    };
    auto const visit = [&](auto const &body) {
        for (std::size_t p = 0; p < layout.size(); ++p) {
            auto const &[level, box] = layout[p];
            int const scale = refined && !level ? r : 1;
            forEach(box, [&](Point const &x) {
                Point lo{}, hi{};
                for (int d = 0; d < 3; ++d) {
                    lo[d] = x[d] * scale;
                    hi[d] = lo[d] + scale;
                }
                body(p, box.flatten(x), x, amr::Region<3>(lo, hi));
            });
        }
    };
    visit([&](auto p, auto i, auto const &x, auto const &children) {
        auto const state = initial(x);
        forEach(children, [&](Point const &y) { reference[reference.index(y)] = state; });
        if (leaves.owns(p)) leaves.state(p)[i] = state;
    });
    auto const empty = step.step(links, 0.);
    checks.require(!empty.packets && !empty.bytes && !empty.remoteFaces, "zero transport traffic");
    checks.rejects([&] { step.step(links, 1.); });
    if (links.sites > 1) checks.rejects([&] { step.step(links, links.me ? dt : 0.); });
    auto const last = leaves.size() - 1;
    double saved = 0;
    if (leaves.owns(last)) saved = std::exchange(leaves.state(last)[0].rho, -1.);
    checks.rejects([&] { step.step(links, dt); });
    if (leaves.owns(last)) {
        checks.same(leaves.state(last)[0].rho, -1.);
        leaves.state(last)[0].rho = saved;
    }
    if (!refined) {
        // Both means are admissible. Only the assembled update across
        // the periodic seam overflows, after halo communication.
        double constexpr high = std::numeric_limits<double>::max();
        auto const seam = [&](bool inject) {
            for (int j : {0, n - 1}) {
                Point const x{j, 0, 0};
                auto const p = leaves.spatialIndex().locate(layout, 0, x);
                if (!leaves.owns(p)) continue;
                auto &u = leaves.state(p)[layout[p].box.flatten(x)];
                if (inject) u = {high, {j ? high : 0., 0., 0.}};
                else {
                    checks.same(u.rho, high);
                    checks.same(u.momentum[0], j ? high : 0.);
                    u = initial(x);
                }
            }
        };
        seam(true);
        checks.rejects([&] { step.step(links, dt); });
        seam(false);
    }
    visit([&](auto p, auto i, auto const &x, auto const &) {
        if (!leaves.owns(p)) return;
        auto const a = initial(x);
        auto const b = leaves.state(p)[i];
        checks.same(a.rho, b.rho);
        for (int j = 0; j < 3; ++j) checks.same(a.momentum[j], b.momentum[j]);
    });
    auto const t = step.step(links, dt);
    reference.transport(dt);
    double error = 0;
    std::array<long double, 4> changes{};
    visit([&](auto p, auto i, auto const &x, auto const &children) {
        if (!leaves.owns(p)) return;
        auto const old = initial(x);
        auto const &u = leaves.state(p)[i];
        dust::State projected{};
        forEach(children, [&](Point const &y) {
            auto const &a = reference[reference.index(y)];
            projected.rho += a.rho;
            for (int j = 0; j < 3; ++j) projected.momentum[j] += a.momentum[j];
        });
        auto const test = [&](int j, double after, double before, double total) {
            double const expected = total / children.volume();
            if (!refined) checks.same(after, expected);
            error = std::max(error, std::abs(after - expected));
            changes[j] += (static_cast<long double>(after) - before) *
                children.volume() / reference.size();
        };
        test(0, u.rho, old.rho, projected.rho);
        for (int j = 0; j < 3; ++j)
            test(j + 1, u.momentum[j], old.momentum[j], projected.momentum[j]);
    });
    checks.require(error < 1.e-15, "dust transport differs from fine projection");
    if (!refined) {
        auto const gasLayout = amr::makeLayout<3>(2, {}, tree, 2);
        Gas gas(2, 0, gasLayout, d::partition(gasLayout, 0, links.sites, false), {}, {}, true);
        initialize(gas, true);
        d::CouplingPlan const plan(gas, g, leaves, s);
        dust::OwnerDrag source(gas, leaves, grain);
        source.exchange(links, plan, g, s, dt);
        compare(checks, gas, leaves, layout, true, dt, true);
        checks.require(!gas.lastCellUpdates(), "dust transport advanced gas");
    }
    std::vector<std::vector<double>> stats(links.sites);
    for (auto v : changes) stats[0].push_back(double(v));
    for (auto v : {t.remoteFaces, t.remoteSubfaces, t.bytes, t.packets}) stats[0].push_back(double(v));
    stats[0].push_back(error);
    auto rows = d::exchange(std::move(stats));
    if (links.me) return;
    auto &v = rows.front();
    for (std::size_t p = 1; p < rows.size(); ++p) {
        for (int j = 0; j < 8; ++j) v[j] += rows[p][j];
        v[8] = std::max(v[8], rows[p][8]);
    }
    double const dp = std::hypot(v[1], v[2], v[3]);
    checks.require(std::abs(v[0]) < 1.e-15 && dp < 1.e-15, "dust transport conservation");
    if (links.sites > 1) {
        checks.require(v[4] > 0 && (v[5] > 0) == refined, "remote subface coverage");
        checks.require(v[6] > 0 && v[6] < 8 * sizeof(double) * v[4] && v[7] == 2,
            "underdetermined or duplicate halo payload");
    } else checks.require(!v[4] && !v[5] && !v[6] && !v[7], "unexpected transport traffic");
    std::printf("transport sites=%zu refined=%d ratio=%d faces=%.0f subfaces=%.0f "
                "bytes=%.0f packets=%.0f error=%g dm=%g dp=%g\n",
        links.sites, int(refined), r, v[4], v[5], v[6], v[7], v[8], v[0], dp);
}

}    // namespace

int checkDrag() {
    Checks checks;
    // Valid coverage, but a single patch exceeds the int cell index.
    // On two sites the non-owner must reject it as well.
    try {
        constexpr int width = 2048;
        dust::LeafMesh oversized(width, 0, {{0, amr::Region<3>(width)}});
        checks.require(false, "oversized dust patch accepted");
    } catch (std::overflow_error const &) {
        // Expected before field allocation.
    } catch (std::exception const &) {
        checks.require(false, "wrong failure for oversized dust patch");
    }
    dust::Links links;
    for (double stiffness : {0., 1.e-8, .5, 1., 100., 1.e30})
        exercise(checks, links, false, stiffness);
    exercise(checks, links, true, .5);
    for (int ratio : {2, 3})
        for (bool fineGas : {false, true})
            for (double dt : {.001, 1.e20})
                fragmented(checks, links, fineGas, ratio, dt);
    fragmented(checks, links, true, 3, .001, true);
    exercise(checks, links, true, .5);
    for (int ratio : {2, 3}) {
        globalOptions.amr.ratio = ratio;
        transport(checks, links, true);
    }
    transport(checks, links, false);
    globalOptions.amr.ratio = 2;
    return checks.errors;
}

HPX_PLAIN_ACTION(checkDrag, checkDrag_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        auto const peers = hpx::find_remote_localities();
        auto const sites = 1 + peers.size();
        if (auto const *expected = std::getenv("OCTOII_TEST_SITES");
            expected && std::to_string(sites) != expected) {
            std::fprintf(stderr, "Expected %s HPX localities, found %zu\n", expected, sites);
            hpx::finalize();
            return 1;
        }
        std::vector<hpx::future<int>> pending;
        for (auto const &peer : peers)
            pending.push_back(hpx::async<checkDrag_action>(peer));
        int errors = checkDrag();
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
