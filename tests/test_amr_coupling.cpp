// Small serial oracles are generated independently on each site. No test
// fetches fields from a remote patch or gathers an owner mesh for comparison.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <memory>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_coupling_source.hpp"
#include "amr_partition.hpp"
#include "constants.hpp"
#include "options.hpp"

namespace {

namespace d = amr::distributed;
using Light = amr::M1Mesh;
using Point = amr::PointD<3>;
constexpr auto tree = amr::LayoutMode::octree;
constexpr Opacities opacity{5, 8, 3};
constexpr double ratio = 2., dt = .001;

struct Checks {
    int errors = 0;
    void require(bool ok, char const *test) {
        if (!ok && ++errors <= 5)
            std::fprintf(stderr, "C1 site %zu failed %s\n", d::rank(), test);
    }
    void rejects(auto const &work, char const *test) {
        try {
            work();
            require(false, test);
        } catch (std::exception const &) {}
    }
};

struct Coverage {
    using Counts = std::vector<std::vector<std::uint64_t>>;
    Counts gas, light;
    std::set<std::tuple<bool, int, int, std::size_t>> sent;
    std::set<std::pair<bool, std::size_t>> packets;
    std::size_t doubles = 0, replies = 0, finerGas = 0, finerLight = 0;

    // A leaf must be covered once. Use integer volumes on a common finest
    // lattice and check every fine cell against its actual coarse donor.
    static Counts empty(auto const &mesh) {
        Counts values(mesh.size());
        for (std::size_t p = 0; p < mesh.size(); ++p)
            if (mesh.owns(p)) values[p].resize(mesh.region(p).box.volume());
        return values;
    }

    static void check(Checks &checks, auto const &mesh, Counts const &hits, int width) {
        for (std::size_t p = 0; p < hits.size(); ++p) {
            auto const level = mesh.region(p).level;
            std::uint64_t const n = width / (mesh.baseWidth() * amr::refinementPower(level));
            for (auto sum : hits[p]) checks.require(sum == n * n * n, "unique coverage");
        }
    }

    template <class Gas>
    Coverage(Checks &checks, d::CouplingPlan const &plan, Gas const &a, d::MeshStamp g,
        Light const &b, d::MeshStamp l) : gas(empty(a)), light(empty(b)) {
        int const width = std::max(a.baseWidth() * amr::refinementPower(a.maxLevel()),
            b.baseWidth() * amr::refinementPower(b.maxLevel()));
        plan.visit(a, g, b, l, [&](d::CouplingTile const &t, std::size_t src, std::size_t dst) {
            auto const [p, i] = t.coarse;
            auto const &donor = t.gasCoarse ? a.region(p) : b.region(p);
            auto const &fine = t.gasCoarse ? b.region(t.finePatch) : a.region(t.finePatch);
            auto const donorWidth = (t.gasCoarse ? a.baseWidth() : b.baseWidth()) *
                amr::refinementPower(donor.level);
            auto const fineWidth = (t.gasCoarse ? b.baseWidth() : a.baseWidth()) *
                amr::refinementPower(fine.level);
            if (fineWidth != donorWidth) (t.gasCoarse ? finerLight : finerGas)++;
            int const shrink = fineWidth / donorWidth;
            checks.require(shrink == amr::refinementPower(t.depth + t.levels), "subtree");
            auto const region = t.leaves();
            checks.require(fine.box.contains(region), "outside fine patch");
            std::uint64_t const n = width / fineWidth;
            auto const volume = n * n * n;
            if (src == d::rank())
                (t.gasCoarse ? gas : light)[p][i] += volume * region.volume();
            if (dst == d::rank()) {
                forEach(region, [&](Point x) {
                    auto &hit = (t.gasCoarse ? light : gas)[t.finePatch][fine.box.flatten(x)];
                    checks.require(!hit, "duplicate fine cell");
                    hit += volume;
                    for (int &j : x) j /= shrink;
                    checks.require(donor.box.contains(x) && donor.box.flatten(x) == i, "donor");
                });
            }
            if (src == dst) return;
            constexpr int modes = kModeSize<3, Gas::order>;
            if (src == d::rank()) {
                packets.emplace(false, dst);
                if (sent.emplace(t.gasCoarse, p, i, dst).second)
                    doubles += t.gasCoarse ? 6 * modes : 4;
            } else {
                packets.emplace(true, src);
                doubles += t.gasCoarse ? 5 * modes : 4;
                ++replies;
            }
        });
        check(checks, a, gas, width);
        check(checks, b, light, width);
    }
};

void compare(Checks &checks, auto const &gas, Light const &light,
    auto const &serial, Light const &reference) {
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto const &a = gas.state(p);
        auto const &b = serial.state(p);
        for (int f = 0; f < 6; ++f)
            for (std::size_t m = 0; m < a[f].size(); ++m)
                checks.require(!std::memcmp(&a[f][m][0], &b[f][m][0],
                    a[f][m].size() * sizeof(double)), "gas mode bits");
    }
    for (std::size_t p = 0; p < light.size(); ++p) {
        if (!light.owns(p)) continue;
        for (std::size_t i = 0; i < light.state(p).size(); ++i)
            for (int f = 0; f < 4; ++f)
                checks.require(std::bit_cast<std::uint64_t>(light.state(p)[i][f]) ==
                    std::bit_cast<std::uint64_t>(reference.state(p)[i][f]), "M1 bits");
    }
}

auto budget(auto const &gas, Light const &light) {
    auto totals = gas.totals();
    for (std::size_t p = 0; p < light.size(); ++p) {
        double const h = 1. / (light.baseWidth() * amr::refinementPower(light.region(p).level));
        for (auto const &u : light.state(p)) {
            for (int f = 0; f < 3; ++f)
                totals[f] += ratio * h * h * h * u[f] / getCodeConstants().c;
            totals[4] += ratio * h * h * h * u[3];
        }
    }
    return totals;
}

template <class Gas>
void exercise(Checks &checks, d::CouplingLinks const &links, int gasWidth, int lightWidth,
    int levels, int r) {
    globalOptions.amr.ratio = r;
    Gas reference(gasWidth, levels, tree, 2);
    reference.initialize([](auto const &x) {
        typename Gas::State u;
        double const rho = x[0] > .125 && x[0] < .375 && x[1] > .375 && x[1] < .625 &&
            x[2] > .375 && x[2] < .625 ? 1.25 : 1.;
        u.setDensity(rho);
        u.setMomentum({.0001, -.000025, .00005});
        u.setEnergy(.009 + .002 * x[0]);
        u.setTau(u.entropyTracer(u.getEnergy()));
        return u;
    });
    Light radiation(lightWidth, levels, tree, 2);
    radiation.initialize([](Point x) {
        return RadiationState<double>({1.e-5, 2.e-5, 3.e-5,
            x == Point{6, 4, 4} ? 2.e-4 : 1.e-4 + 1.e-7 * (x[1] + 3 * x[2])});
    });
    if (levels) {
        checks.require(reference.adapt(.1), "gas refinement");
        checks.require(radiation.adapt(.1), "light refinement");
    }
    // At a two-level gap some siblings straddle a remote owner cut.
    // Deliberately give gas a different cut from the M1 partition.
    std::vector<std::size_t> owners(reference.size());
    if (d::sites() > 1)
        for (std::size_t p = 0; p < owners.size(); ++p) owners[p] = (p + 1) % 2;
    Gas gas(gasWidth, levels, reference.layout(), owners, {}, {}, true);
    Light light(lightWidth, levels, tree, 2, radiation.layout(), false);
    for (std::size_t p = 0; p < gas.size(); ++p)
        if (gas.owns(p)) gas.state(p) = reference.state(p);
    for (std::size_t p = 0; p < light.size(); ++p)
        if (light.owns(p)) light.state(p) = radiation.state(p);

    constexpr d::MeshStamp g{1, 3}, l{2, 4};
    d::CouplingPlan const plan(gas, g, light, l);
    Coverage const expected(checks, plan, gas, g, light, l);
    if (levels) {
        auto const seen = d::maximum({double(expected.finerGas), double(expected.finerLight), 0, 0});
        checks.require(seen[0] && seen[1], "displaced refinement on both sides");
    }
    if (gasWidth != lightWidth)
        checks.require(d::maximum({double(plan.fragments()), 0, 0, 0})[0], "split coarse cells");
    if (d::sites() > 1)
        checks.require(d::maximum({double(expected.sent.size()), 0, 0, 0})[0], "remote cut");

    auto const c = getCodeConstants();
    auto const mu = std::sqrt(std::sqrt(1.e-4 / c.aR)) * c.kB /
        ((Gas::State::kGamma - 1) * c.amu * .01);
    typename amr::RadiationHydro<Gas>::OwnerSource source(gas, light, mu, opacity, ratio);
    auto const attempt = [&](d::MeshStamp a, d::MeshStamp b) {
        return source.exchange(links, plan, a, b, dt);
    };
    checks.rejects([&] { attempt({g.id, g.revision + 1}, l); }, "stale gas");
    checks.rejects([&] { attempt(g, {l.id, l.revision + 1}); }, "stale light");
    checks.rejects([&] { attempt(g, d::rank() ? l : d::MeshStamp{9, 4}); }, "reopened light");
    compare(checks, gas, light, reference, radiation);

    // Damage the final radiation state, reject globally and retry on the
    // same fields. A peer may already have completed its local solve.
    auto const last = light.size() - 1;
    if (light.owns(last)) light.state(last).back()[3] = -1.;
    checks.rejects([&] { attempt(g, l); }, "unphysical moment");
    if (light.owns(last)) {
        checks.require(light.state(last).back()[3] == -1., "rejected state overwritten");
        light.state(last).back()[3] = radiation.state(last).back()[3];
    }
    compare(checks, gas, light, reference, radiation);

    auto const before = budget(reference, radiation);
    auto const traffic = attempt(g, l);
    checks.require(traffic.inputs == expected.sent.size() && traffic.replies == expected.replies &&
        traffic.bytes == expected.doubles * sizeof(double) &&
        traffic.packets == expected.packets.size(), "sparse traffic");
    if (gasWidth == 2 && lightWidth == 2 && d::rank() > 1)
        checks.require(!traffic.packets && !traffic.bytes && !plan.blocks(), "idle rank");
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto const &rho = gas.state(p)[3];
        for (std::size_t m = 0; m < rho.size(); ++m)
            checks.require(!std::memcmp(&rho[m][0], &reference.state(p)[3][m][0],
                rho[m].size() * sizeof(double)), "density changed");
    }
    amr::RadiationHydro<Gas>(reference, radiation, mu, opacity, ratio).exchange(dt);
    compare(checks, gas, light, reference, radiation);
    auto const after = budget(reference, radiation);
    double delta = 0;
    for (int f = 0; f < 5; ++f) delta = std::max(delta, std::abs(after[f] - before[f]));
    checks.require(delta <= 3.e-13, "weighted momentum and energy");
    std::printf("owner=%zu r=%d widths=%d/%d levels=%d blocks=%zu pieces=%zu "
        "inputs=%zu replies=%zu bytes=%zu packets=%zu drift=%.4g errors=%d\n",
        d::rank(), r, gasWidth, lightWidth, levels, plan.blocks(), plan.fragments(),
        traffic.inputs, traffic.replies, traffic.bytes, traffic.packets, delta, checks.errors);
}

// Exercise true layout replacement independently of the field test.
// The old plans must be safe to reject after their meshes are destroyed.
void revisions(Checks &checks) {
    using Gas = amr::Hydro3D;
    globalOptions.amr.ratio = 2;
    d::OwnerSlot<Gas> gas;
    d::OwnerSlot<Light> light;
    auto const coarse = amr::makeLayout<3>(8, {}, tree, 2);
    auto const makeGas = [](auto const &layout) {
        auto owners = d::partition<3>(layout, 1, d::sites(), false);
        return std::make_unique<Gas>(8, 1, layout, std::move(owners),
            Options::Grid::Omega{}, cosmology::ScaleFactor{}, true);
    };
    gas.open(11, makeGas(coarse));
    light.open(12, std::make_unique<Light>(8, 1, tree, 2, coarse, false));
    auto const build = [&] {
        return d::CouplingPlan(gas.get(gas.key()), gas.stamp(), light.get(light.key()),
            light.stamp());
    };
    auto const stale = [&](d::CouplingPlan const &old) {
        checks.rejects([&] {
            old.visit(gas.get(gas.key()), gas.stamp(), light.get(light.key()), light.stamp(),
                [&](auto const &, auto, auto) { checks.require(false, "reused stale cut"); });
        }, "stale after regrid");
    };
    auto const first = build();
    {
        auto change = gas.prepare(11, 13);
        change.candidate = makeGas(amr::makeLayout<3>(8, {{{1, 3, 5}}}, tree, 2));
        checks.require(d::commitOwners(true, change), "gas-only revision");
    }
    stale(first);
    auto const second = build();
    {
        auto change = light.prepare(12, 14);
        change.candidate = std::make_unique<Light>(8, 1, tree, 2,
            amr::makeLayout<3>(8, {{{6, 5, 1}}}, tree, 2), false);
        checks.require(d::commitOwners(true, change), "M1-only revision");
    }
    stale(second);
    Coverage const coverage(checks, build(), gas.get(13), gas.stamp(), light.get(14),
        light.stamp());
    auto const seen = d::maximum({double(coverage.finerGas), double(coverage.finerLight), 0, 0});
    checks.require(seen[0] && seen[1], "replanned after both regrids");
}

}    // namespace

int checkCoupling() {
    Checks checks;
    d::CouplingLinks links;
    int const ratioBefore = globalOptions.amr.ratio;
    bool const parallel = std::exchange(globalOptions.amr.parallel, false);
    exercise<amr::Hydro3D>(checks, links, 2, 2, 0, 2);
    exercise<amr::Hydro3D>(checks, links, 8, 2, 0, 2);
    exercise<amr::Hydro3D>(checks, links, 2, 8, 0, 2);
    exercise<amr::Hydro3D>(checks, links, 6, 2, 0, 3);
    exercise<amr::Hydro3D>(checks, links, 2, 6, 0, 3);
    exercise<amr::AderHydro3D>(checks, links, 8, 8, 1, 2);
    revisions(checks);
    globalOptions.amr.parallel = parallel;
    globalOptions.amr.ratio = ratioBefore;
    return checks.errors;
}

HPX_PLAIN_ACTION(checkCoupling, checkCoupling_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        std::vector<hpx::future<int>> pending;
        for (auto const &peer : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkCoupling_action>(peer));
        int errors = checkCoupling();
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
