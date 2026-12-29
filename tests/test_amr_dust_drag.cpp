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
#include <memory>
#include <numbers>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_dust_checkpoint.hpp"
#include "amr_dust_drag.hpp"
#include "amr_dust_step.hpp"
#include "amr_dust_transport.hpp"
#include "dust.hpp"

namespace {

namespace d = amr::distributed;
using Point = amr::PointD<3>;
using Vector = dust::Vector;
using Gas = amr::Hydro3D;
constexpr auto tree = amr::LayoutMode::octree;
constexpr dust::Grain grain{.003, 2.5};
constexpr std::array binSizes{grain, dust::Grain{.00002, 3.}, dust::Grain{.22, 1.75}};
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

dust::State initialDust(Point const &x, bool variable, std::size_t k = 0) {
    // Distinct empty cells and counterflows expose bin or component swaps.
    if (k) {
        double const rho = .03125 * ((x[1] + 2 * x[2] + k) % 5);
        if (!rho) return {};
        double const sign = k == 1 ? -1. : 1.;
        return {rho, {sign * rho * .03125 * (x[0] + 1), -sign * rho * .0625, .125 * rho}};
    }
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

void compareLevel(Gas const &gas, dust::LeafMesh const &leaves, Gas const &reference,
    dust::Mesh const &mesh, int level, auto const &match) {
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto const &[l, box] = gas.region(p);
        auto const &a = gas.state(p);
        auto const &b = reference.state(p);
        forEach(box, [&](Point const &x) {
            auto const q = !leaves.maxLevel() ? 0 : leaves.spatialIndex().locate(leaves.layout(), l, x);
            if (leaves.region(q).level != level) return;
            auto const i = box.flatten(x);
            for (int f = 0; f < 6; ++f)
                for (std::size_t m = 0; m < a[f].size(); ++m)
                    match(a[f][m][i], b[f][m][i]);
        });
    }
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        if (!leaves.owns(p) || leaves.region(p).level != level) continue;
        auto const &box = leaves.region(p).box;
        forEach(box, [&](Point const &x) {
            auto const a = leaves.cell(p, box.flatten(x));
            auto const b = mesh.cell(mesh.index(x));
            for (std::size_t k = 0; k < a.size(); ++k) {
                match(a[k].rho, b[k].rho);
                for (int j = 0; j < 3; ++j) match(a[k].momentum[j], b[k].momentum[j]);
            }
        });
    }
}

// Dust is uniform in the existing reference code. Each implicit group
// in this fixture falls entirely within one of its two resolutions.
void compare(Checks &checks, Gas const &gas, dust::LeafMesh const &leaves,
    bool variable, double dt, bool transported = false) {
    int const n = gas.baseWidth();
    for (int level = 0; level <= leaves.maxLevel(); ++level) {
        Gas reference(n, gas.maxLevel(), tree, 2);
        reference.reset(gas.layout());
        initialize(reference, variable);
        dust::Mesh mesh(leaves.baseWidth() * amr::refinementPower(level), leaves.bins());
        forEach(amr::Region<3>(mesh.width()), [&](Point const &x) {
            for (std::size_t k = 0; k < mesh.bins(); ++k)
                mesh(mesh.index(x), k) = initialDust(x, variable, k);
        });
        if (transported) mesh.transport(dt);
        dust::Hydro(reference, mesh, std::span(binSizes).first(mesh.bins())).exchange(dt);
        compareLevel(gas, leaves, reference, mesh, level,
            [&](double a, double b) { checks.same(a, b); });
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
        compare(checks, gas, leaves, variable, 0.);
    }
    auto const traffic = source.exchange(links, plan, g, s, dt);
    compare(checks, gas, leaves, variable, dt);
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
    bool nested = false, std::size_t bins = 1) {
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
    dust::LeafMesh leaves(nd, 0, grains, false, bins);
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        if (!leaves.owns(p)) continue;
        auto const &box = leaves.region(p).box;
        forEach(box, [&](Point const &x) {
            for (std::size_t k = 0; k < bins; ++k)
                leaves.cell(p, box.flatten(x))[k] = initialDust(x, true, k);
        });
    }
    d::CouplingPlan const plan(gas, g, leaves, s);
    auto const sizes = std::span(binSizes).first(bins);
    auto source = bins == 1 ? dust::OwnerDrag(gas, leaves, grain) :
                              dust::OwnerDrag(gas, leaves, sizes);
    auto const before = budget(gas, leaves);
    if (bins > 1 && !fineGas && dt < 1.) {
        // A metadata mismatch on one owner must veto every owner, including
        // the one that would otherwise publish the whole coarse update.
        checks.rejects([&] {
            auto const list = links.me ? sizes : sizes.first(bins - 1);
            dust::OwnerDrag(gas, leaves, list).exchange(links, plan, g, s, dt);
        });
        if (links.sites > 1) checks.rejects([&] {
            auto changed = binSizes;
            if (!links.me) changed[bins - 1].radius *= 2;
            dust::OwnerDrag(gas, leaves, std::span(changed).first(bins))
                .exchange(links, plan, g, s, dt);
        });
    }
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
    compare(checks, gas, leaves, true, 0.);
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
        compare(checks, gas, leaves, true, 0.);
    }
    auto const t = source.exchange(links, plan, g, s, dt);
    compare(checks, gas, leaves, true, dt);
    auto const after = budget(gas, leaves);
    if (bins == binSizes.size()) {
        // Repeat the same physical exchange in different caller layouts.
        // Only the test restores the original order for the serial oracle.
        for (auto map : {std::array{2, 1, 0}, std::array{1, 2, 0}}) {
            if (links.me) std::rotate(map.begin(), map.begin() + 1, map.end());
            auto table = binSizes;
            for (std::size_t k = 0; k < bins; ++k) table[k] = binSizes[map[k]];
            initialize(gas, true);
            auto const cells = [&](auto const &fn) {
                for (std::size_t p = 0; p < leaves.size(); ++p) {
                    if (!leaves.owns(p)) continue;
                    auto const &box = leaves.region(p).box;
                    forEach(box, [&](Point const &x) { fn(x, leaves.cell(p, box.flatten(x))); });
                }
            };
            cells([&](Point const &x, auto u) {
                for (std::size_t k = 0; k < bins; ++k) u[k] = initialDust(x, true, map[k]);
            });
            auto const again = dust::OwnerDrag(gas, leaves, table).exchange(links, plan, g, s, dt);
            checks.require(again.bytes == t.bytes && again.packets == t.packets &&
                again.splitGroups == t.splitGroups, "bin permutation changed drag traffic");
            cells([&](Point const &, auto u) {
                std::array<dust::State, binSizes.size()> original;
                for (std::size_t k = 0; k < bins; ++k) original[map[k]] = u[k];
                std::copy(original.begin(), original.end(), u.begin());
            });
            compare(checks, gas, leaves, true, dt);
        }
    }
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
        checks.require(v[9] == count * (fineGas ? 9 : 7 * bins) * sizeof(double) && v[10] == 2,
            "wrong split payload");
    } else checks.require(!v[8] && !v[9] && !v[10], "unexpected serial traffic");
    std::printf("split sites=%zu gas=%d dust=%d bins=%zu nested=%d dt=%g gas_finer=%.0f dust_finer=%.0f "
                "shared=%.0f bytes=%.0f packets=%.0f dp=%g dE=%g heat=%g residual=%g\n",
        links.sites, ng, nd, bins, int(nested), dt, v[6], v[7], v[8], v[9], v[10], dp, v[3],
        v[4], v[4] + v[5]);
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
        state.thermal = state.rho * (.0625 * x[2]);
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
    if (links.sites > 1 && !refined) {
        dust::LeafMesh mixed(n, 0, layout, false, links.me ? 4 : 5);
        dust::LeafTransport bad(mixed);
        checks.rejects([&] { bad.step(links, dt); });
    }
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
        checks.same(a.thermal, b.thermal);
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
            projected.thermal += a.thermal;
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
        double const expectedHeat = projected.thermal / children.volume();
        if (!refined) checks.same(u.thermal, expectedHeat);
        error = std::max(error, std::abs(u.thermal - expectedHeat));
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
        compare(checks, gas, leaves, true, dt, true);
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
        checks.require(v[6] > 0 && v[6] < 10 * sizeof(double) * v[4] && v[7] == 2,
            "underdetermined or duplicate halo payload");
    } else checks.require(!v[4] && !v[5] && !v[6] && !v[7], "unexpected transport traffic");
    std::printf("transport sites=%zu refined=%d ratio=%d faces=%.0f subfaces=%.0f "
                "bytes=%.0f packets=%.0f error=%g dm=%g dp=%g\n",
        links.sites, int(refined), r, v[4], v[5], v[6], v[7], v[8], v[0], dp);
}

// Step budgets use actual owner volumes. Pressureless transport only
// evolves mass and momentum, so separately measure kinetic mixing.
std::array<long double, 3> masses(Gas const &gas, dust::LeafMesh const &leaves) {
    std::array<long double, 3> sum{};
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        long double const n = gas.baseWidth() * amr::refinementPower(gas.region(p).level);
        auto const &rho = gas.state(p)[3][0];
        for (std::size_t i = 0; i < rho.size(); ++i) sum[0] += rho[i] / (n * n * n);
    }
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        long double const n = leaves.baseWidth() * amr::refinementPower(leaves.region(p).level);
        for (auto const &u : leaves.state(p)) {
            sum[1] += u.rho / (n * n * n);
            if (u.rho)
                for (long double m : u.momentum) sum[2] += .5L * m * m / (u.rho * n * n * n);
        }
    }
    return sum;
}

void joint(Checks &checks, dust::Links const &links, int ratio, AmrPartition cut, bool fast) {
    globalOptions.amr.ratio = ratio;
    int constexpr ng = 6;
    int const nd = fast ? ng * ratio : ng;
    auto const layout = amr::makeLayout<3>(ng, {{{1, 1, 1}}}, tree, 2);
    // Vary the actual work split, keeping the transport synchronized.
    auto owners = d::partition(layout, 1, links.sites, true, cut);
    if (links.sites > 1 && cut == AmrPartition::domain)
        checks.require(owners != d::partition(layout, 1, links.sites, true, AmrPartition::level),
            "expected distinct owner cuts");
    Gas gas(ng, 1, layout, std::move(owners), {}, {}, true);
    Gas serial(ng, 1, tree, 2);
    serial.reset(layout);
    initialize(gas, true);
    initialize(serial, true);
    dust::LeafMesh leaves(nd, 0, amr::makeLayout<3>(nd, {}, tree, 2));
    dust::Mesh mesh(nd);
    forEach(amr::Region<3>(nd), [&](Point const &x) { mesh[mesh.index(x)] = initialDust(x, true); });
    if (fast) {
        Point const x{nd - 1, nd - 1, nd - 1};
        auto const p = leaves.spatialIndex().locate(leaves.layout(), 0, x);
        checks.require(leaves.owner(p) == links.sites - 1, "fast grain has wrong owner");
        mesh[mesh.index(x)] = {0x1p-20, {0x1p-11, 0., 0.}};
    }
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        if (!leaves.owns(p)) continue;
        auto const &box = leaves.region(p).box;
        forEach(box, [&](Point const &x) { leaves.state(p)[box.flatten(x)] = mesh[mesh.index(x)]; });
    }
    double time = .125;
    dust::Hydro oracle(serial, mesh, grain);
    dust::CoupledStep cycle(gas, g, leaves, s, grain, time);
    if (links.sites > 1) {
        checks.rejects([&] { cycle.advance(links, g, s, links.me ? 1. : .375); });
        checks.rejects([&] { cycle.advance(links, g, links.me ? d::MeshStamp{s.id, 1} : s, 1.); });
    }
    // A bad dust donor must be rejected before its peers enter gas
    // transport. A CFL interval below the clock spacing must be too.
    auto const p = leaves.size() - 1;
    auto const bytesBefore = gas.payloadBytes();
    for (auto const bad : {dust::State{-1., {}}, dust::State{1., {0x1p60, 0., 0.}}}) {
        dust::State saved{};
        if (leaves.owns(p)) saved = std::exchange(leaves.state(p)[0], bad);
        checks.rejects([&] { cycle.advance(links, g, s, 1.); });
        if (leaves.owns(p)) leaves.state(p)[0] = saved;
    }
    checks.require(gas.payloadBytes() == bytesBefore && gas.lastCellUpdates() == 0,
        "invalid dust interval reached gas");
    for (std::size_t step = 0; step < 2; ++step) {
        double const finalTime = step ? time + 0x1p-22 : 1.;
        auto const before = budget(gas, leaves);
        auto const mass = masses(gas, leaves);
        auto const savedUpdates = gas.lastCellUpdates();
        auto const savedFine = gas.lastFineSteps();
        auto const bytes = gas.payloadBytes(), packets = gas.packets();
        // Both transports and the drag replies have completed when the
        // final owner vetoes. Retry in place on the very same channels.
        int votes = 0;
        dust::StepReport trial;
        checks.rejects([&] {
            cycle.advance(links, g, s, finalTime, [&](dust::StepReport const &r) {
                ++votes;
                trial = r;
                if (links.me + 1 == links.sites) throw std::domain_error("Late dust veto");
            });
        });
        checks.require(votes == 1, "missed late vote");
        checks.same(cycle.time(), time);
        checks.require(cycle.steps() == step && gas.lastCellUpdates() == savedUpdates &&
            gas.lastFineSteps() == savedFine, "veto published update count");
        compareLevel(gas, leaves, serial, mesh, 0, [&](double a, double b) { checks.same(a, b); });

        double const limit = mesh.timeStep();
        double const dt = oracle.advance(time, finalTime);
        if (step) checks.same(dt, finalTime - time);
        else if (fast) {
            double const rounded = time + limit;
            checks.require(rounded - time > limit, "dust CFL fixture should round up");
            checks.same(dt, std::nextafter(rounded, time) - time);
        } else checks.require(dt < std::min(limit, finalTime - time), "expected gas CFL");

        Budget advected{};
        long double mixing = 0;
        auto const result = cycle.advance(links, g, s, finalTime, [&](dust::StepReport const &) {
            advected = budget(gas, leaves);
            mixing = masses(gas, leaves)[2] - mass[2];
        });
        time += dt;
        checks.same(cycle.time(), time);
        checks.same(trial.dt, dt);
        checks.same(result.dt, dt);
        checks.require(cycle.steps() == step + 1 && gas.lastFineSteps() == 1 &&
            result.gasUpdates == gas.cells() && gas.lastCellUpdates() == serial.lastCellUpdates(),
            "wrong accepted gas schedule");
        checks.require(trial.gas.bytes == result.gas.bytes && trial.gas.packets == result.gas.packets &&
            gas.payloadBytes() - bytes == 2 * result.gas.bytes &&
            gas.packets() - packets == 2 * result.gas.packets, "unexpected gas replay traffic");
        compareLevel(gas, leaves, serial, mesh, 0, [&](double a, double b) { checks.same(a, b); });
        auto const after = budget(gas, leaves);
        auto const endMass = masses(gas, leaves);
        long double const heat = after[4] - advected[4];
        std::vector<std::vector<double>> stats(links.sites);
        auto &row = stats.front();
        row = {double(endMass[0] - mass[0]), double(endMass[1] - mass[1]),
            double(after[0] - before[0]), double(after[1] - before[1]), double(after[2] - before[2]),
            double(after[3] - before[3] - mixing), double(heat + after[5] - advected[5]),
            double(heat), double(mixing)};
        for (auto n : {result.gas.bytes, result.gas.packets, result.dust.bytes, result.dust.packets,
                 result.dust.remoteFaces, result.drag.bytes, result.drag.packets,
                 result.drag.gasFiner, result.drag.dustFiner})
            row.push_back(double(n));
        auto rows = d::exchange(std::move(stats));
        if (links.me) continue;
        auto &v = rows.front();
        for (std::size_t i = 1; i < rows.size(); ++i)
            for (std::size_t j = 0; j < v.size(); ++j) v[j] += rows[i][j];
        for (int i = 0; i < 7; ++i)
            checks.require(std::abs(v[i]) < 5.e-14, "gas-dust step conservation");
        checks.require(v[7] > 0 && v[8] < 0, "missing heat or transport mixing");
        for (int i = 9; i < 16; ++i)
            checks.require((v[i] > 0) == (links.sites > 1), "missing or unexpected joint traffic");
        if (links.sites > 1) checks.require(v[fast ? 17 : 16] > 0, "missing remote drag direction");
        std::printf("joint sites=%zu r=%d cut=%s fast=%d step=%zu dt=%.17g gas_updates=%zu "
                    "gas=%.0f/%.0f dust=%.0f/%.0f faces=%.0f drag=%.0f/%.0f finer=%.0f/%.0f "
                    "dm=%g/%g dp=%g dE=%g heat=%g residual=%g mixing=%g\n",
            links.sites, ratio, cut == AmrPartition::level ? "level" : "domain", int(fast),
            cycle.steps(), dt, result.gasUpdates,
            v[9], v[10], v[11], v[12], v[13], v[14], v[15], v[16], v[17], v[0], v[1],
            std::hypot(v[2], v[3], v[4]), v[5], v[7], v[6], v[8]);
    }
}

// When both fields refine different blocks, use an independent fine
// lattice for FV, then the uniform serial drag solver at each occupied
// dust resolution. Each recoil group belongs entirely to one resolution.
dust::StepReport displaced(Checks &checks, dust::Links const &links, std::size_t bins = 1,
    bool mixedOrder = false) {
    constexpr int n = 6, r = 3;
    constexpr double end = 0x1p-12;
    globalOptions.amr.ratio = r;
    auto const layout = amr::makeLayout<3>(n, {{{1, 1, 1}}}, tree, 2);
    Gas gas(n, 1, layout, d::partition(layout, 1, links.sites, true), {}, {}, true);
    initialize(gas, true);
    auto const sizes = std::span(binSizes).first(bins);
    dust::LeafMesh leaves(n, 1,
        amr::makeLayout<3>(n, {{{4, 4, 4}, {2, 2, 2}, {2, 4, 4}}}, tree, 2), false, bins);
    dust::Mesh fine(n * r, bins);
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const &[level, box] = leaves.region(p);
        forEach(box, [&](Point const &x) {
            for (std::size_t k = 0; k < bins; ++k) {
                auto const u = initialDust(x, true, k);
                if (leaves.owns(p)) leaves.cell(p, box.flatten(x))[k] = u;
                if (level) fine(fine.index(x), k) = u;
                else for (int c = 0; c < r * r * r; ++c)
                    fine(fine.index(amr::childPoint(x, c)), k) = u;
            }
        });
    }
    auto const before = budget(gas, leaves);
    auto const mass = masses(gas, leaves);
    auto const binMass = [&] {
        std::array<long double, binSizes.size()> sum{};
        for (std::size_t p = 0; p < leaves.size(); ++p) {
            if (!leaves.owns(p)) continue;
            auto const &[level, box] = leaves.region(p);
            long double const width = level ? n * r : n;
            auto const cells = std::size_t(box.volume());
            for (std::size_t i = 0; i < cells; ++i)
                for (std::size_t k = 0; k < bins; ++k)
                    sum[k] += leaves.cell(p, i)[k].rho / (width * width * width);
        }
        return sum;
    };
    auto const initial = binMass();
    // Swap only on the second owner, including across a late veto and
    // retry. Keep both serial controls in the original physical order.
    auto table = binSizes;
    auto const flip = [&] {
        if (!mixedOrder || !links.me) return;
        std::swap(table.front(), table[bins - 1]);
        for (std::size_t p = 0; p < leaves.size(); ++p) {
            auto const states = leaves.state(p);
            for (std::size_t i = 0; i < states.size(); i += bins)
                std::swap(states[i], states[i + bins - 1]);
        }
    };
    flip();
    dust::CoupledStep cycle(gas, g, leaves, s, std::span(table).first(bins));
    bool visited = false;
    checks.rejects([&] {
        cycle.advance(links, g, s, end, [&](dust::StepReport const &) {
            visited = true;
            if (links.me + 1 == links.sites) throw std::domain_error("Late mixed veto");
        });
    });
    checks.require(visited && cycle.time() == 0 && !cycle.steps() && !gas.lastCellUpdates() &&
        !gas.lastFineSteps(), "mixed step clock rollback");
    flip();
    compare(checks, gas, leaves, true, 0.);
    flip();
    long double mixing = 0;
    auto const result = cycle.advance(links, g, s, end, [&](dust::StepReport const &) {
        mixing = masses(gas, leaves)[2] - mass[2];
    });
    flip();
    checks.same(cycle.time(), end);
    checks.require(cycle.steps() == 1 && result.gasUpdates == gas.cells(), "mixed gas clock");
    Gas serial(n, 1, tree, 2);
    serial.reset(layout);
    initialize(serial, true);
    checks.same(serial.advance(0., end), result.dt);
    fine.transport(end);
    double error = 0;
    auto const match = [&](double a, double b) {
        checks.require(std::abs(a - b) < 1.e-14, "mixed step differs from serial projection");
        error = std::max(error, std::abs(a - b));
    };
    {
        Gas coarseGas(n, 1, tree, 2);
        coarseGas.reset(layout);
        for (std::size_t p = 0; p < layout.size(); ++p) coarseGas.state(p) = serial.state(p);
        dust::Mesh coarse(n, bins);
        forEach(amr::Region<3>(n), [&](Point const &x) {
            for (std::size_t k = 0; k < bins; ++k) {
                auto &u = coarse(coarse.index(x), k);
                for (int c = 0; c < r * r * r; ++c) {
                    auto const &v = fine(fine.index(amr::childPoint(x, c)), k);
                    u.rho += v.rho;
                    for (int j = 0; j < 3; ++j) u.momentum[j] += v.momentum[j];
                }
                u.rho /= r * r * r;
                for (double &m : u.momentum) m /= r * r * r;
            }
        });
        dust::Hydro(coarseGas, coarse, sizes).exchange(end);
        compareLevel(gas, leaves, coarseGas, coarse, 0, match);
    }
    dust::Hydro(serial, fine, sizes).exchange(end);
    compareLevel(gas, leaves, serial, fine, 1, match);
    auto const after = budget(gas, leaves);
    auto const endMass = masses(gas, leaves);
    std::vector<std::vector<double>> stats(links.sites);
    auto &row = stats.front();
    row = {double(endMass[0] - mass[0]), double(endMass[1] - mass[1]),
        double(after[0] - before[0]), double(after[1] - before[1]), double(after[2] - before[2]),
        double(after[3] - before[3] - mixing)};
    for (auto v : {result.gas.bytes, result.gas.packets, result.dust.bytes, result.dust.packets,
             result.dust.remoteSubfaces, result.drag.bytes, result.drag.packets,
             result.drag.gasFiner, result.drag.dustFiner, result.drag.splitGroups})
        row.push_back(double(v));
    auto const final = binMass();
    for (std::size_t k = 0; k < bins; ++k) row.push_back(double(final[k] - initial[k]));
    row.push_back(error);
    auto rows = d::exchange(std::move(stats));
    if (links.me) return result;
    auto &v = rows.front();
    for (std::size_t i = 1; i < rows.size(); ++i) {
        for (std::size_t j = 0; j + 1 < v.size(); ++j) v[j] += rows[i][j];
        v.back() = std::max(v.back(), rows[i].back());
    }
    for (std::size_t k = 0; k < bins; ++k)
        checks.require(std::abs(v[16 + k]) < 5.e-14, "mixed step changed a bin mass");
    for (int i = 0; i < 6; ++i) checks.require(std::abs(v[i]) < 5.e-14, "mixed step conservation");
    for (int i = 6; i < 16; ++i)
        checks.require((v[i] > 0) == (links.sites > 1), "mixed remote coverage");
    std::printf("mixed sites=%zu bins=%zu mixed_order=%d gas_updates=%zu gas=%.0f/%.0f dust=%.0f/%.0f subfaces=%.0f "
                "drag=%.0f/%.0f finer=%.0f/%.0f shared=%.0f dm=%g/%g dp=%g dE=%g error=%g\n",
        links.sites, bins, int(mixedOrder), result.gasUpdates, v[6], v[7], v[8], v[9], v[10], v[11], v[12], v[13],
        v[14], v[15], v[0], v[1], std::hypot(v[2], v[3], v[4]), v[5], v.back());
    return result;
}

// Adding each half-ULP separately to one would round both away.
void thresholdOrder(Checks &checks) {
    dust::LeafMesh mesh(2, 1, amr::makeLayout<3>(2, {}, tree, 2), false, 3);
    for (int large = 0; large < 3; ++large) {
        if (mesh.owns(0)) {
            auto bin = mesh.cell(0, 0);
            for (int k = 0; k < 3; ++k) bin[k].rho = k == large ? 1. : 0x1p-53;
        }
        auto const marks = dust::remap_detail::mark(mesh, 2, 1. + 0x1p-52);
        checks.require(marks.size() == std::size_t(mesh.owns(0)), "order-dependent dust tag");
        checks.require(dust::remap_detail::mark(mesh, 2, 1. + 0x1p-51).empty(), "spurious dust tag");
    }
}

#include "test_amr_dust_regrid.ipp"
#include "test_amr_dust_checkpoint.ipp"

}    // namespace

int checkDrag(int mode) {
    Checks checks;
    if (mode) {
        dust::Links links;
        checkpoint_case::run(checks, links, mode);
        return checks.errors;
    }
    thresholdOrder(checks);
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
    for (auto bins : {std::size_t(0), std::numeric_limits<std::size_t>::max()})
        checks.rejects([&] { dust::LeafMesh(2, 0, {{0, amr::Region<3>(2)}}, false, bins); });
    dust::Links links;
    for (double stiffness : {0., 1.e-8, .5, 1., 100., 1.e30})
        exercise(checks, links, false, stiffness);
    exercise(checks, links, true, .5);
    for (int ratio : {2, 3})
        for (bool fineGas : {false, true})
            for (double dt : {.001, 1.e20})
                fragmented(checks, links, fineGas, ratio, dt);
    fragmented(checks, links, true, 3, .001, true);
    for (bool fineGas : {false, true})
        for (double dt : {.001, 1.e20})
            fragmented(checks, links, fineGas, 3, dt, fineGas, binSizes.size());
    exercise(checks, links, true, .5);
    for (int ratio : {2, 3}) {
        globalOptions.amr.ratio = ratio;
        transport(checks, links, true);
    }
    transport(checks, links, false);
    for (auto cut : {AmrPartition::level, AmrPartition::domain}) {
        joint(checks, links, 3, cut, false);
        joint(checks, links, 2, cut, true);
    }
    auto const one = displaced(checks, links);
    auto const many = displaced(checks, links, binSizes.size());
    if (links.sites > 1) {
        auto const mixed = displaced(checks, links, binSizes.size(), true);
        checks.require(mixed.dust.bytes == many.dust.bytes && mixed.dust.packets == many.dust.packets &&
            mixed.drag.bytes == many.drag.bytes && mixed.drag.packets == many.drag.packets,
            "local grain order changed payload");
    }
    checks.require(many.dust.packets == one.dust.packets &&
        many.dust.bytes == binSizes.size() * one.dust.bytes &&
        many.drag.packets == one.drag.packets, "grain bins replicated peer exchanges");
    for (int ratio : {2, 3})
        for (int origin : {0, 2}) regrid_case::run(checks, links, ratio, origin);
    regrid_case::nested(checks, links);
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
        auto const *mode = std::getenv("OCTOII_DUST_CHECKPOINT");
        int const operation = mode ? std::stoi(mode) : 0;
        std::vector<hpx::future<int>> pending;
        for (auto const &peer : peers)
            pending.push_back(hpx::async<checkDrag_action>(peer, operation));
        int errors = checkDrag(operation);
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
