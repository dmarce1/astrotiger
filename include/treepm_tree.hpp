// Fixed box octants give every slab the same spatial partition, even
// when only the particles in the slab and its five-cell halo are present.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

#include "treepm_walk.hpp"

namespace treepm {

struct Tree {
    std::vector<unsigned> ids;
    std::vector<Node> nodes;
    std::vector<Body> rows;

    bool build(unsigned count, double length, double inverse, auto const &point) {
        ids.resize(count);
        std::iota(ids.begin(), ids.end(), 0u);
        {
            // Reuse one scratch permutation at every depth. Preserve ID
            // order within each child for repeatable mass reductions.
            std::vector<unsigned> scratch(count);
            double const h = length * .5;
            if (!split(0, count, {h, h, h}, h, inverse, 0, scratch, point)) return false;
        }
        rows.reserve(count);
        for (auto id : ids) {
            auto const p = point(id);
            auto const &x = p.position;
            rows.push_back({{x[0], x[1], x[2]}, p.force ? p.mass : -p.mass});
        }
        return true;
    }

private:
    using Center = std::array<double, 3>;

    bool split(unsigned begin, unsigned end, Center const &mid, double half, double inverse,
        int depth, std::vector<unsigned> &scratch, auto const &point) {
        if (nodes.size() == std::numeric_limits<unsigned>::max()) return false;
        auto const index = unsigned(nodes.size());
        nodes.push_back({{mid[0], mid[1], mid[2]}, half, {}, begin, end, index + 1});
        if (end - begin <= leafSize) return true;

        auto const octant = [&](auto const &x) {
            return unsigned(x[0] >= mid[0]) | (unsigned(x[1] >= mid[1]) << 1) |
                (unsigned(x[2] >= mid[2]) << 2);
        };
        bool const compact = half * inverse <= maxHalf;
        std::array<unsigned, 8> starts{};
        long double mass = 0, moment[3]{};
        auto const first = point(ids[begin]).position;
        bool coincident = true;
        for (auto k = begin; k < end; ++k) {
            auto const p = point(ids[k]);
            ++starts[octant(p.position)];
            if (compact) {
                coincident = coincident && p.position == first;
                long double const m = p.mass;
                mass += m;
                for (int d = 0; d < 3; ++d) moment[d] += m * p.position[d];
            }
        }
        if (compact) {
            if (!(mass > 0) || mass > std::numeric_limits<double>::max()) return false;
            auto &body = nodes[index].monopole;
            body.mass = double(mass);
            for (int d = 0; d < 3; ++d)
                body.x[d] = coincident ? first[d] : double(moment[d] / mass);
            if (coincident) return true;
        }
        // Pathological separations at the precision limit stay direct.
        if (depth >= 48 || half == 0.) return true;
        starts[0] += begin;
        std::partial_sum(starts.begin(), starts.end(), starts.begin());
        for (auto k = end; k-- > begin;) {
            auto const id = ids[k];
            scratch[--starts[octant(point(id).position)]] = id;
        }
        std::copy(scratch.begin() + begin, scratch.begin() + end, ids.begin() + begin);
        double const h = half * .5;
        for (unsigned c = 0; c < 8; ++c) {
            unsigned const stop = c == 7 ? end : starts[c + 1];
            if (starts[c] == stop) continue;
            Center child;
            for (int d = 0; d < 3; ++d)
                child[d] = mid[d] + ((c >> d) & 1 ? h : -h);
            if (!split(starts[c], stop, child, h, inverse, depth + 1, scratch, point))
                return false;
        }
        nodes[index].next = unsigned(nodes.size());
        return true;
    }
};

}    // namespace treepm
