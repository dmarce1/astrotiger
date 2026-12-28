// Verify owner routing independently of tube symmetry. Each component varies
// with cell position, including both periodic coordinates.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_volume_tube_mesh.hpp"

namespace {

namespace dist = amr::distributed;
namespace tube = amr::volume_tube;
namespace gas = problems::literature_hydro;
using amr::Cell;
using Index = amr::PointD<3>;

// Closed intervals include both blocks at an exactly aligned jump.
bool refined(std::string_view name, int x, int block, int width) {
    int const lo = x / block * block;
    auto const covers = [&](int n, int d) { return d * lo <= n * width && n * width <= d * (lo + block); };
    if (name == "double_rarefaction_3d") return covers(1, 2);
    if (name == "shu_osher_3d") return covers(1, 10);
    if (name == "interacting_blasts_3d") return covers(1, 10) || covers(9, 10);
    if (name == "leblanc_3d") return covers(1, 3);
    return name == "noh_wall_3d" && !lo;
}

template <class State>
State label(Index x, int l) {
    State u;
    int const id = ((x[0] * 128 + x[1]) * 128 + x[2]) * 2 + l + 1;
    for (int f = 0; f < 6; ++f) u[f] = 8 * id + f;
    return u;
}

template <class State>
bool check(std::string_view name, int w, int levels, int block) {
    auto& a = globalOptions.amr;
    a.levels = levels;
    a.blockSize = block;
    tube::Mesh<State> mesh(w, tube::layout(w, name));
    auto const& parts = mesh.layout;
    auto const& owner = mesh.part;
    auto trial = mesh.field();
    bool ok = mesh.plan.halos.empty();
    // Track four independent quadrants per owned block face.
    using Mask = std::array<unsigned char, 6>;
    std::vector<std::vector<Mask>> seen(parts.size());
    std::size_t cells = 0;
    for (int p = 0; p < int(parts.size()); ++p) {
        auto const& [l, box] = parts[p];
        ok &= l == int(levels && refined(name, box.lowerBound(0) >> l, block, w));
        for (int d = 0; d < 3; ++d) ok &= box.span(d) == block;
        if (!owner.owns(p)) {
            ok &= mesh.cells[p].size() == std::size_t(owner.interfaceCount(p));
            if (!mesh.cells[p].empty()) {
                try {
                    mesh.point({p, 0});
                    ok = false;
                } catch (std::out_of_range const&) {}
            }
            continue;
        }
        cells += box.volume();
        seen[p].resize(box.volume());
        forEach(box, [&](Index x) {
            int const i = int(box.flatten(x));
            ok &= mesh.point({p, i}) == x;
            mesh.cells[p][i] = label<State>(x, l);
            trial[p][i][4] = -mesh.cells[p][i][4];
        });
    }
    mesh.exchange();
    std::size_t const fullBytes = owner.bytes, fullPackets = owner.packets;
    mesh.exchangeEnergy(trial);

    // Decode donor labels without using the plan's lookup or ghost indices.
    auto const point = [&](Cell c) {
        auto const& u = mesh.cells[c.patch][c.index];
        int const id = (int(u[0]) / 8 - 1) / 2;
        Index const x{id / (128 * 128), id / 128 % 128, id % 128};
        auto const& [l, box] = parts[c.patch];
        ok &= box.contains(x) && std::ranges::equal(u, label<State>(x, l));
        if (owner.owns(c.patch)) ok &= mesh.point(c) == x;
        return x;
    };
    auto const mark = [&](Cell c, int d, int sign, int bits) {
        auto& m = seen[c.patch][c.index][2 * d + (sign > 0)];
        ok &= !(m & bits);
        m |= bits;
    };
    std::vector<std::set<std::pair<int, int>>> sent(dist::sites());
    std::array<double, 5> balance{};
    int mixed = 0, remote = 0;
    for (auto const& [left, right, d, half] : mesh.plan.interfaces) {
        auto const x = point(left), y = point(right);
        int const l = parts[left.patch].level, r = parts[right.patch].level;
        int const sx = 2 >> l, sy = 2 >> r;
        int edge = sx * (x[d] + 1);
        if (d && edge == 2 * w) edge = 0;
        ok &= edge == sy * y[d];
        for (int j = 0; j < 3; ++j)
            if (j != d) ok &= (x[j] >> l) == (y[j] >> r) && (l != r || x[j] == y[j]);
        auto const fine = l > r ? x : y;
        if (l != r) {
            ok &= d == 0 && half == (fine[1] % 2 + 2 * (fine[2] % 2));
            if (owner.owns(left.patch)) {
                ++mixed;
                remote += !owner.owns(right.patch);
            }
        } else ok &= half == -1;
        auto const add = [&](Cell c, Cell other, int sign, int scale, bool coarse) {
            if (!owner.owns(c.patch)) return;
            if (!owner.owns(other.patch)) sent[owner.owner(other.patch)].emplace(c.patch, c.index);
            mark(c, d, sign, coarse && half >= 0 && half < 4 ? 1 << half : 15);
            // Exact dyadic flux integral in units of a finest face.
            double const area = scale * scale * (coarse ? 0.25 : 1.);
            for (int f = 0; f < 5; ++f) {
                double const flux = mesh.cells[left.patch][left.index][f] - 2 * mesh.cells[right.patch][right.index][f];
                balance[f] += sign * area * flux;
            }
        };
        add(left, right, 1, sx, l < r);
        add(right, left, -1, sy, r < l);
    }
    for (int p = 0; p < int(parts.size()); ++p) {
        for (std::size_t i = 0; i < trial[p].size(); ++i) {
            auto const& u = trial[p][i];
            for (int f = 0; f < 6; ++f) ok &= u[f] == (f == 4 ? -mesh.cells[p][i][4] : 0.);
        }
        if (!owner.owns(p)) continue;
        auto const& [l, box] = parts[p];
        mesh.plan.forEachPhysicalFace(parts, p, [&](Cell c, int d, int sign) {
            ok &= d == 0 && mesh.point(c)[0] == (sign < 0 ? 0 : (w << l) - 1);
            mark(c, d, sign, 15);
        });
        forEach(box, [&](Index x) {
            auto const& mask = seen[p][box.flatten(x)];
            for (int d = 0; d < 3; ++d) {
                ok &= mask[2 * d] == (x[d] == box.lowerBound(d) ? 15 : 0);
                ok &= mask[2 * d + 1] == (x[d] + 1 == box.upperBound(d) ? 15 : 0);
            }
        });
    }
    std::size_t bytes = 0, packets = 0;
    for (auto const& peer : sent) {
        bytes += peer.size() * sizeof(double);
        packets += !peer.empty();
    }
    ok &= fullBytes == 6 * bytes && owner.bytes == 7 * bytes;
    ok &= fullPackets == packets && owner.packets == 2 * packets;

    std::vector<std::vector<double>> summary(dist::sites());
    summary[0] = {double(cells), double(mixed), double(remote), double(owner.bytes), double(owner.packets)};
    summary[0].insert(summary[0].end(), balance.begin(), balance.end());
    std::array<double, 10> total{};
    for (auto const& row : dist::exchange(std::move(summary)))
        for (std::size_t j = 0; j < row.size(); ++j) total[j] += row[j];
    if (!dist::rank()) {
        int expected = 0, cuts = 0;
        bool previous = false;
        for (int i = 0; i < w; ++i) {
            bool const fine = levels && refined(name, i, block, w);
            expected += w * w * (fine ? 8 : 1);
            cuts += i && previous != fine;
            previous = fine;
        }
        ok &= total[0] == expected && total[1] == 4 * w * w * cuts;
        if (dist::sites() == 2 && levels) {
            ok &= total[3] > 0 && total[4] == 4;
            if (w == 12 || w == 14) ok &= total[2] > 0;
        }
        for (int f = 0; f < 5; ++f) ok &= total[5 + f] == 0;
    }
    bool const pass = !dist::maximum({double(!ok), 0, 0, 0})[0];
    if (!dist::rank())
        std::printf("%s %.*s w=%d b=%d sites=%zu cells=%.0f cf=%.0f remote_cf=%.0f bytes=%.0f packets=%.0f\n",
            pass ? "PASS" : "FAIL", int(name.size()), name.data(), w, block, dist::sites(),
            total[0], total[1], total[2], total[3], total[4]);
    return pass;
}

}    // namespace

int checkTubeMesh() {
    auto& a = globalOptions.amr;
    a.ratio = 2;
    a.layout = "octree";
    a.partition = AmrPartition::level;
    a.levels = 1;
    a.blockSize = 2;
    int failures = 0;
    auto const reject = [&](int w, std::string_view name) {
        try {
            tube::layout(w, name);
            ++failures;
        } catch (std::invalid_argument const&) {}
    };
    reject(8, "unknown_3d");
    reject(7, "leblanc_3d");
    reject(66, "noh_wall_3d");
    a.ratio = 3;
    reject(8, "shu_osher_3d");
    a.ratio = 2;
    // Only one block in the private uniform control. Even an idle owner
    // must enter both collectives before moving to the mixed hierarchy.
    failures += !check<gas::VolumeAir>("double_rarefaction_3d", 4, 0, 4);
    failures += !check<gas::VolumeAir>("double_rarefaction_3d", 4, 1, 2);
    for (int w : {12, 16}) {
        failures += !check<gas::VolumeAir>("double_rarefaction_3d", w, 1, 2);
        failures += !check<gas::VolumeAir>("shu_osher_3d", w, 1, 2);
        failures += !check<gas::VolumeAir>("interacting_blasts_3d", w == 12 ? 14 : w, 1, 2);
        failures += !check<gas::VolumeMonatomic>("leblanc_3d", w, 1, 2);
        failures += !check<gas::VolumeMonatomic>("noh_wall_3d", w, 1, 2);
    }
    return failures;
}

HPX_PLAIN_ACTION(checkTubeMesh, checkTubeMesh_action);

int main(int argc, char** argv) {
    hpx::init_params params;
    hpx::program_options::options_description options("Volume tube mesh checks");
    options.add_options()("sites", hpx::program_options::value<int>(), "Expected HPX localities");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map& vm) {
        int failures = vm.count("sites") && vm["sites"].as<int>() != int(dist::sites());
        std::vector<hpx::future<int>> pending;
        for (auto const& id : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkTubeMesh_action>(id));
        failures += checkTubeMesh();
        for (auto& result : pending) failures += result.get();
        hpx::finalize();
        return failures ? 1 : 0;
    }, argc, argv, params);
}
