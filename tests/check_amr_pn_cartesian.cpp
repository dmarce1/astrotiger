// Run with --sites=1, 2 or 3 and matching HPX localities. The independent
// full fine-grid control is test-only. The solver stores owned leaves and
// the remote boundary donors of its face stencil.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_pn_cartesian.hpp"

namespace {

namespace p = problems::cartesian_p1;
namespace d = amr::distributed;
using p::State;
using p::Index;
using Bits = std::array<std::uint64_t, 4>;

p::Layout mesh(int width, bool tree, bool mixed) {
    int const b = tree ? 2 : 4;
    std::vector<std::vector<Index>> tags(mixed ? 1 : 0);
    if (mixed) {
        for (int i = tree ? 4 : 8; i < (tree ? 8 : 12); i += b)
            for (int j = 0; j < width; j += b)
                for (int k = 0; k < width; k += b)
                    tags[0].push_back({i, j, k});
    }
    return amr::makeLayout<3>(width, std::move(tags),
        tree ? amr::LayoutMode::octree : amr::LayoutMode::patch, b);
}

State seed(int level, Index const& x) {
    auto const [i, j, k] = x;
    return {1 + .09 * std::sin(i - 3. * j + 2 * k + level), .04 * std::cos(j + k * .7),
        .06 * std::sin(k - i * .9), .05 * std::cos(i + j * .8 - k)};
}

std::vector<Bits> snapshot(p::Grid const& grid) {
    std::vector<Bits> values;
    grid.visit([&](int, Index const&, State const& u) { values.push_back(std::bit_cast<Bits>(u)); });
    return values;
}

bool compare(int width, bool tree, bool mixed, double ratio, int mode = 0) {
    p::Grid grid(width, mesh(width, tree, mixed), ratio);
    // Start with zero transverse flux on a nonplanar field. Its first
    // accepted update creates transverse modes and changes the next halo.
    // In mode 2 only the origin has a transverse component, one subnormal.
    auto const profile = [mode](int l, Index const& x) {
        auto u = seed(l, x);
        if (mode) u[1] = u[2] = 0.;
        if (mode == 2 && x == Index{}) u[1] = std::numeric_limits<double>::denorm_min();
        return u;
    };
    bool ok = grid.initialize(profile);
    if (mode == 2 && !d::rank()) {
        bool found = false;
        grid.visit([&](int, Index const& x, State const& u) {
            if (x == Index{}) found = std::bit_cast<std::uint64_t>(u[1]) == 1;
        });
        ok &= found;
    }
    auto const original = snapshot(grid);
    bool const last = d::rank() + 1 == d::sites();
    ok &= !grid.initialize([&](int l, Index const& x) {
        State u = seed(l, x);
        if (last) u[0] = std::numeric_limits<double>::quiet_NaN();
        return u;
    });
    double const dt = grid.limit();
    ok &= !grid.step(last ? (d::sites() > 1 ? .5 * dt : 2 * dt) : dt);
    ok &= !grid.step(dt, last);
    ok &= !grid.steps() && grid.time() == 0 && original == snapshot(grid);

    // Replicate each coarse state to its eight children, apply the native
    // uniform transport and scatter operator, then average children back.
    // Internal fluxes cancel. The four boundary fluxes have equal area
    // and the source is linear, so this tests every mixed-face weight.
    int const n = width << int(mixed);
    std::size_t const size = n;
    std::vector<double> ref(4 * n * n * n), next(ref.size());
    auto const children = [&](int level, Index const& x, auto const& f) {
        int const m = 1 << (int(mixed) - level);
        for (int k = m * x[2]; k < m * (x[2] + 1); ++k)
            for (int j = m * x[1]; j < m * (x[1] + 1); ++j)
                for (int i = m * x[0]; i < m * (x[0] + 1); ++i)
                    f(4 * (i + n * (j + n * k)));
    };
    auto const fill = [&](int level, Index const& x, State const& u) {
        children(level, x, [&](int i) { std::copy(u.begin(), u.end(), ref.begin() + i); });
    };
    for (auto const& [l, box] : grid.layout())
        forEach(box, [&](Index const& x) { fill(l, x, profile(l, x)); });

    radiation::PnCartesian const native(1);
    std::size_t const first = grid.traffic().bytes;
    double error = 0;
    for (int step = 0; step < 3; ++step) {
        double const h = step == 2 ? .37 * dt : dt;
        native.transport(ref, next, {size, size, size}, 1. / n, h, 5., ratio);
        auto const before = grid.traffic().bytes;
        ok &= grid.step(h);
        auto const sent = grid.traffic().bytes - before;
        ok &= sent == first * (step && mode == 1 ? 2 : 1);
        auto const mean = [&](int l, Index const& x) {
            State u{};
            children(l, x, [&](int i) {
                for (int a = 0; a < 4; ++a) u[a] += next[i + a];
            });
            if (mixed && !l)
                for (double& value : u) value *= .125;
            return u;
        };
        grid.visit([&](int l, Index const& x, State const& u) {
            auto const expected = mean(l, x);
            if (!mixed) ok &= std::bit_cast<Bits>(u) == std::bit_cast<Bits>(expected);
            for (int a = 0; a < 4; ++a) error = std::max(error, std::abs(u[a] - expected[a]));
        });
        for (auto const& [l, box] : grid.layout())
            forEach(box, [&](Index const& x) { fill(l, x, mean(l, x)); });
    }
    ok &= grid.steps() == 3;
    auto const& t = grid.traffic();
    auto const peak = d::maximum({error, double(t.active), double(t.bytes), double(!ok)});
    ok = !peak[3] && peak[0] <= (mixed ? 4.e-15 : 0.);
    if (d::sites() > 1) ok &= peak[2] > 0 && (!mixed || peak[1] > 0);
    if (!d::rank())
        std::printf("nonplanar width=%d tree=%d mode=%d ratio=%g max_error=%.12g veto_retry=%d\n",
            width, int(tree), mode, ratio, peak[0], int(ok));
    return ok;
}

}    // namespace

bool checkCartesianP1() {
    bool ok = compare(8, true, false, 1);
    ok &= compare(8, true, false, 1, 1);
    ok &= compare(8, true, false, 1, 2);
    ok &= compare(12, true, true, 2);
    ok &= compare(20, false, true, 1);
    return ok;
}

HPX_PLAIN_ACTION(checkCartesianP1, checkCartesianP1Action);

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    hpx::program_options::options_description options("FV Cartesian P1");
    options.add_options()("sites", hpx::program_options::value<int>()->default_value(1),
        "Expected number of HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        auto const sites = d::sites();
        bool ok = sites <= 3 && int(sites) == vm["sites"].as<int>();
        if (ok) {
            std::vector<hpx::future<bool>> pending;
            for (auto const& peer : hpx::find_remote_localities())
                pending.push_back(hpx::async<checkCartesianP1Action>(peer));
            ok = checkCartesianP1();
            for (auto& r : pending) ok &= r.get();
        }
        if (ok) std::printf("PASS Cartesian P1 nonplanar owners sites=%zu\n", sites);
        hpx::finalize();
        return ok ? 0 : 1;
    }, argc, argv, params);
}
