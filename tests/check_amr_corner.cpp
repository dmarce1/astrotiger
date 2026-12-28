// Two owners write the checkpoint. Fresh one- and three-owner processes
// independently construct the expected leaves and read the same file.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_corner_mesh.hpp"

namespace {

namespace dist = amr::distributed;
namespace hydro = problems::literature_hydro;
using namespace amr::corner;

// Subface coordinates computed independently from either side. At ratio
// three, fine indices 3, 4, 5 lie on two different four-cell patches.
bool mortar(int r, bool upper) {
    auto& a = globalOptions.amr;
    a.levels = 1;
    a.layout = "octree";
    a.ratio = r;
    int const start = upper ? 4 : 0;
    Mesh mesh(8, amr::makeLayout<2>(8, {{{start, start}}}, amr::LayoutMode::octree, 4, topology));
    double error = 0;
    int remote = 0, mixed = 0;
    for (auto const& f : mesh.plan.interfaces) {
        if (f.half < 0) continue;
        if (mesh.part.owns(f.left.patch) != mesh.part.owns(f.right.patch)) ++remote;
    }
    for (int axis : {0, 1}) {
        for (int direction : {-1, 1}) {
            auto const state = [&](int sign, int i) {
                double const u = direction * (5. + sign + 0.03 * i);
                return hydro::gas<State>(1. + 0.11 * i + 0.2 * sign, axis ? 0.3 : u,
                    axis ? u : -0.17, 1. + 0.01 * i);
            };
            auto const index = [&](amr::Cell c, int half) {
                int const i = mesh.point(c)[1 - axis];
                if (half < 0) return i;
                if (!mesh.layout[c.patch].level) return r * i + half;
                if (i % r != half) error = 1;
                return i;
            };
            auto const trace = [&](amr::Cell c, int sign, int half) {
                return state(sign, index(c, half));
            };
            interfaceFlux(mesh, axis, trace, [&](amr::Cell c, int, int half, State const& f, double w) {
                auto const exact = state(direction, index(c, half)).flux(axis);
                for (int k = 0; k < State::fieldCount(); ++k)
                    error = std::max(error, std::abs(exact[k] - f[k]));
                if (w != (half >= 0 && !mesh.layout[c.patch].level ? 1. / r : 1.)) error = 1;
                if (half >= 0) ++mixed;
            });
        }
    }
    auto const summary = dist::maximum({error, double(remote), double(mixed), 0});
    std::printf("mortar site=%zu ratio=%d upper=%d remote=%d mixed=%d error=%.3g\n",
        dist::rank(), r, int(upper), remote, mixed, error);
    return summary[0] < 1.e-12 && summary[2] > 0 && (dist::sites() == 1 || summary[1] > 0);
}

State seed(int n, amr::Point x) {
    double const u = (x[0] + 0.5) / n, v = (x[1] + 0.5) / n;
    return hydro::gas<State>(1 + (u > 0.76 && v > 0.69) + 0.1 * u, -0.8 + v, 0.4 + u, 1 + u * v);
}

bool equal(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

bool migrate(int r, std::string const& mode) {
    auto& a = globalOptions.amr;
    a.levels = 2;
    a.layout = mode;
    a.ratio = r;
    auto mesh = initial(32);
    auto const start = mesh.layout;
    int const finest = mesh.domains.back().nx;
    auto const lookup = amr::validateLayout(start, mesh.width, a.levels, topology);
    for (std::size_t p = 0; p < start.size(); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [level, box] = start[p];
        forEach(box, [&](amr::Point x) {
            mesh.cells[p][box.flatten(x)] = seed(mesh.domains[level].nx, x);
        });
    }
    History h;
    h.initial = totals(mesh);
    h.cycle = 5;
    h.time = 0.01;
    adapt(mesh, h);
    auto const after = totals(mesh);
    double error = 0;
    for (int k = 0; k < 4; ++k) error = std::max(error, std::abs(h.initial[k] - after[k]));
    // Brute force the integer lattice in this small test. No production
    // overlap code or knowledge of the initial owner's memory is used.
    History local;
    std::vector<Budget> boundary;
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [level, box] = mesh.layout[p];
        int const stride = finest / mesh.domains[level].nx;
        forEach(box, [&](amr::Point x) {
            State sum;
            for (int i = 0; i < stride; ++i) {
                for (int j = 0; j < stride; ++j) {
                    amr::Point const y{x[0] * stride + i, x[1] * stride + j};
                    int const q = lookup.locate(start, a.levels, y);
                    int const n = mesh.domains[start[q].level].nx, s = finest / n;
                    auto const value = seed(n, {y[0] / s, y[1] / s});
                    for (int k = 0; k < 5; ++k) sum[k] += value[k];
                }
            }
            for (int k = 0; k < 5; ++k)
                error = std::max(error, std::abs(sum[k] / (stride * stride) - mesh.cells[p][box.flatten(x)][k]));
        });
        local.updates += box.volume();
        local.samples += 2 * box.volume();
        mesh.plan.forEachPhysicalFace(mesh.layout, p, [&](amr::Cell c, int axis, int sign) {
            if (boundary.empty() || boundary.back().patch != p) boundary.push_back({p});
            auto& integral = sign < 0 ? boundary.back().wall : boundary.back().inlet;
            auto const f = amr::corner::boundary(mesh, c, mesh.cells[p][c.index], axis, sign, h.time);
            for (int k = 0; k < 4; ++k) integral[k] += f[k] * mesh.domains[level].dx;
        });
    }
    mergeStep(mesh, h, local, boundary);
    auto const file = "corner_" + mode + std::to_string(r) + ".h5";
    if (dist::sites() == 2) writeCheckpoint(mesh, h, 2, file);
    History loaded;
    auto restored = readCheckpoint(32, 2, file, 0.6, loaded);
    bool ok = h.refined && h.coarsened && h.regrids && loaded.migrated &&
        loaded.time == h.time && loaded.cycle == h.cycle && loaded.updates == h.updates &&
        loaded.samples == h.samples && loaded.refined == h.refined && loaded.coarsened == h.coarsened &&
        loaded.initial == h.initial && loaded.inlet == h.inlet && loaded.wall == h.wall &&
        restored.layout.size() == mesh.layout.size();
    for (std::size_t p = 0; p < mesh.layout.size() && ok; ++p) {
        ok &= restored.layout[p].box == mesh.layout[p].box && restored.layout[p].level == mesh.layout[p].level;
        if (mesh.part.owns(p))
            for (std::size_t i = 0; i < mesh.cells[p].size(); ++i)
                ok &= std::ranges::equal(mesh.cells[p][i], restored.cells[p][i], equal);
    }
    auto const check = dist::maximum({error, double(!ok), 0, 0});
    if (!dist::rank())
        std::printf("restart sites=%zu mode=%s r=%d patches=%zu refined=%zu coarsened=%zu "
                    "migrated=%zu saved=%zu error=%.3g mismatch=%g\n", dist::sites(), mode.c_str(),
            r, mesh.layout.size(), std::size_t(h.refined), std::size_t(h.coarsened),
            std::size_t(h.migrated), std::size_t(loaded.migrated), check[0], check[1]);
    return !check[1] && check[0] < 2.e-12;
}

}    // namespace

int verifyCorner() {
    int failures = 0;
    for (int r : {2, 3}) {
        for (bool upper : {false, true}) failures += !mortar(r, upper);
        for (auto const* mode : {"patch", "octree"}) failures += !migrate(r, mode);
    }
    return failures;
}

HPX_PLAIN_ACTION(verifyCorner, verifyCorner_action);

int main(int argc, char** argv) {
    return hpx::init([](int, char**) {
        std::vector<hpx::future<int>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<verifyCorner_action>(id));
        int failures = verifyCorner();
        for (auto& result : pending) failures += result.get();
        hpx::finalize();
        return failures ? 1 : 0;
    }, argc, argv);
}
