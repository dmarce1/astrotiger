// Tag only owned cells. Use the mechanics face plan for periodic,
// coarse/fine and off-site jumps, then share one mark per selected tile.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/all_gather.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collective_sequence.hpp"
#include "amr_exchange.hpp"
#include "fld_euler_detail.hpp"
#include "options.hpp"

namespace fld {
namespace {
namespace dist = amr::distributed;
using Tile = std::array<std::uint16_t, 4>;
using Point = amr::PointD<3>;

struct TileSequence {
    static constexpr char const *name = "/octoII/fld_euler/tiles/";
};

Layout gatherLayout(int width, std::vector<Tile> local) {
    auto const &a = getOptions().amr;
    std::ranges::sort(local);
    local.erase(std::unique(local.begin(), local.end()), local.end());
    std::vector<std::vector<Point>> tags(a.levels);
    auto const unpack = [&](auto const &tiles) {
        for (auto const &[level, x, y, z] : tiles)
            tags.at(level).push_back({x * a.blockSize, y * a.blockSize, z * a.blockSize});
    };
    if (dist::sites() == 1) unpack(local);
    else {
        namespace c = hpx::collectives;
        auto &s = dist::reductionSequence<TileSequence>();
        for (auto const &tiles : c::all_gather(s.comm, std::move(local), c::this_site_arg{dist::rank()},
                 c::generation_arg{++s.generation}).get())
            unpack(tiles);
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    auto next = amr::makeLayout<3>(width, std::move(tags), mode, a.blockSize);
    euler_detail::splitCube(next, width);
    return next;
}
}    // namespace

void euler_detail::splitCube(Layout &next, int width) {
    if (next.size() == 1 && dist::sites() > 1) {
        // The only patch covers the whole periodic cube. Keep x-major row
        // order even when the entire cube is at a finer level.
        int const level = next.front().level;
        int const n = width * amr::refinementPower(level);
        int const count = int(std::min<std::size_t>(dist::sites(), n));
        next.clear();
        for (int i = 0; i < count; ++i) {
            Point const lo{i * n / count, 0, 0}, hi{(i + 1) * n / count, n, n};
            next.push_back({level, amr::Region<3>(lo, hi)});
        }
    }
}

Layout Euler::taggedLayout() {
    auto &s = *impl_;
    auto const &a = getOptions().amr;
    if (!a.levels) return {};
    if (s.medium.fixedMaterial || a.blockSize < 2 || a.blockSize % 2 ||
        gas().baseWidth() % a.blockSize || !(a.threshold > 0 && std::isfinite(a.threshold)))
        throw std::invalid_argument("Invalid moving FLD tagging options");

    // Reuse idle face slots. Check bands separately so opposite jumps
    // cannot hide a spectral feature with flat total energy.
    auto &t = s.trace;
    s.cells([&](auto p, auto j, auto i) {
        auto const &u = gas().state(p);
        t[i] = {u[3][0][j], u[4][0][j], s.light[i * s.groups], 0.};
    });
    auto compare = [&](auto i, auto j) {
        auto &l = t[i];
        auto &r = t[j];
        if (l[3] >= a.threshold && r[3] >= a.threshold) return;
        double jump = 0.;
        auto test = [&](double a, double b) {
            if (a != b) jump = std::max(jump, std::abs(a - b) / std::max(a, b));
        };
        for (int k = 0; k < 3; ++k) test(l[k], r[k]);
        for (std::size_t g = 1; g < s.groups; ++g)
            test(s.light[i * s.groups + g], s.light[j * s.groups + g]);
        l[3] = std::max(l[3], jump);
        r[3] = std::max(r[3], jump);
    };
    auto interior = [&] {
        for (std::size_t p = 0; p < gas().size(); ++p) {
            if (!gas().owns(p)) continue;
            auto const &box = gas().region(p).box;
            for (int d = 0; d < 3; ++d)
                forEach(box.shrink(d, {0, 1}), [&](Point const &x) {
                    auto const i = s.offsets[p] + box.flatten(x);
                    compare(i, i + box.strides()[d]);
                });
        }
    };
    if (s.peers.size() == 1) interior();
    else {
        std::vector<std::vector<double>> send(s.peers.size());
        for (std::size_t p = 0; p < s.peers.size(); ++p) {
            auto &out = send[p];
            out.reserve((2 + s.groups) * s.peers[p].send.size());
            for (auto i : s.peers[p].send) {
                out.insert(out.end(), t[i].begin(), t[i].begin() + 3);
                for (std::size_t g = 1; g < s.groups; ++g) out.push_back(s.light[i * s.groups + g]);
            }
        }
        auto const in = dist::exchangeDuring(std::move(send), dist::InteriorWork(interior));
        for (std::size_t p = 0; p < s.peers.size(); ++p) {
            auto const &slots = s.peers[p].receive;
            if (in[p].size() != (2 + s.groups) * slots.size())
                throw std::logic_error("FLD tag halo mismatch");
            auto src = in[p].begin();
            for (auto i : slots) {
                t[i] = {src[0], src[1], src[2], 0.};
                for (std::size_t g = 1; g < s.groups; ++g) s.light[i * s.groups + g] = src[2 + g];
                src += 2 + s.groups;
            }
        }
    }
    for (auto const &face : s.faces) compare(face.left, face.right);

    std::vector<Tile> local;
    auto const add = [&](int level, Point const &x) {
        Tile tile{std::uint16_t(level)};
        for (int d = 0; d < 3; ++d) tile[d + 1] = std::uint16_t(x[d] / a.blockSize);
        if (local.empty() || local.back() != tile) local.push_back(tile);
    };
    for (std::size_t p = 0; p < gas().size(); ++p) {
        if (!gas().owns(p)) continue;
        auto const &[level, box] = gas().region(p);
        forEach(box, [&](Point const &x) {
            auto const jump = t[s.offsets[p] + box.flatten(x)][3];
            if (jump >= a.threshold && level < a.levels) add(level, x);
            if (jump >= .5 * a.threshold && level > 0) add(level - 1, amr::parent(x));
        });
    }
    auto next = gatherLayout(gas().baseWidth(), std::move(local));
    if (std::ranges::equal(next, gas().layout(), [](auto const &x, auto const &y) {
            return x.level == y.level && x.box == y.box;
        })) return {};
    return next;
}

}    // namespace fld
