// Owner-only drag verification. Each site builds tiny serial controls
// independently. Only counters and conservation residuals are reduced.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <numbers>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_dust_drag.hpp"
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
    auto const &dustLayout, bool variable, double dt) {
    int const n = gas.baseWidth();
    for (int level : {0, 1}) {
        Gas reference(n, 1, tree, 2);
        reference.reset(gas.layout());
        initialize(reference, variable);
        dust::Mesh mesh(n << level);
        forEach(amr::Region<3>(mesh.width()), [&](Point const &x) {
            mesh[mesh.index(x)] = initialDust(x, variable);
        });
        dust::Hydro(reference, mesh, grain).exchange(dt);
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &[l, box] = gas.region(p);
            auto const &a = gas.state(p);
            auto const &b = reference.state(p);
            forEach(box, [&](Point const &x) {
                auto const q = leaves.spatialIndex().locate(dustLayout, l, x);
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
        long double const n = gas.baseWidth() << gas.region(p).level;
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
        long double const n = dust.baseWidth() << dust.region(p).level;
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

void exercise(Checks &checks, d::CouplingLinks const &links, bool variable, double stiffness) {
    int constexpr n = 6;
    auto const gasLayout = amr::makeLayout<3>(n, {{{1, 1, 1}}}, tree, 2);
    auto const dustLayout = amr::makeLayout<3>(n, {{{4, 4, 4}}}, tree, 2);
    auto owners = d::partition(gasLayout, 1, d::sites(), true);
    // Keep the level-balanced gas cut, but rotate its locality labels.
    // The unrotated cut leaves every fine-dust group on its gas owner.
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
    for (auto count : {traffic.gasFiner, traffic.lightFiner, traffic.bytes, traffic.packets})
        totals[0].push_back(double(count));
    totals[0].push_back(maxError);
    auto const rows = d::exchange(std::move(totals));
    if (!d::rank()) {
        auto result = rows[0];
        for (std::size_t j = 1; j < rows.size(); ++j) {
            for (std::size_t i = 0; i < 10; ++i) result[i] += rows[j][i];
            result[10] = std::max(result[10], rows[j][10]);
        }
        for (int j = 0; j < 4; ++j)
            checks.require(std::abs(result[j]) < 3.e-14, "momentum or energy changed");
        checks.require(result[4] >= -1.e-15 && std::abs(result[4] + result[5]) < 3.e-14,
            "kinetic loss not converted to heat");
        if (!variable) checks.require(std::abs(result[4] - loss) < 2.e-14, "thermal budget");
        for (int j = 6; j <= 9; ++j)
            checks.require((result[j] > 0) == (dt > 0 && d::sites() > 1), "remote fine work or payload");
        std::printf("drag sites=%zu variable=%d dt_over_stop=%g gas_finer=%.0f dust_finer=%.0f "
                    "bytes=%.0f packets=%.0f speed_error=%g dp=%g dE=%g heat=%.16g residual=%g\n",
            d::sites(), int(variable), stiffness, result[6], result[7], result[8], result[9],
            result[10], std::hypot(result[0], result[1], result[2]), result[3], result[4],
            result[4] + result[5]);
    }
}

void fragmented(Checks &checks, d::CouplingLinks const &links) {
    auto const layout = amr::makeLayout<3>(2, {}, tree, 2);
    Gas gas(2, 0, layout, d::partition(layout, 0, d::sites(), false), {}, {}, true);
    initialize(gas, false);
    dust::LeafMesh leaves(8, 0, amr::makeLayout<3>(8, {}, tree, 2));
    for (std::size_t p = 0; p < leaves.size(); ++p)
        for (auto &u : leaves.state(p)) u = initialDust({}, false);
    auto const before = budget(gas, leaves);
    d::CouplingPlan const plan(gas, g, leaves, s);
    dust::OwnerDrag source(gas, leaves, grain);
    checks.rejects([&] { source.exchange(links, plan, g, s, .001); });
    checks.require(before == budget(gas, leaves), "partial-group publication");
}

}    // namespace

int checkDrag() {
    Checks checks;
    d::CouplingLinks links;
    for (double stiffness : {0., 1.e-8, .5, 1., 100., 1.e30})
        exercise(checks, links, false, stiffness);
    exercise(checks, links, true, .5);
    fragmented(checks, links);
    return checks.errors;
}

HPX_PLAIN_ACTION(checkDrag, checkDrag_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        std::vector<hpx::future<int>> pending;
        for (auto const &peer : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkDrag_action>(peer));
        int errors = checkDrag();
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
