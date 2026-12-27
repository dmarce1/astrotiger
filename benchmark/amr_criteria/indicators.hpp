#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_transfer.hpp"

namespace study {

using Mesh = amr::Hydro;
using amr::Cell;
using amr::Point;

static_assert(Mesh::order == 3);
static_assert(dg_detail::gradedPowers<2, 3> ==
              std::array<Point, 6>{{{0, 0}, {0, 1}, {1, 0}, {0, 2}, {1, 1}, {2, 0}}});

using Modes = std::array<double, 6>;
inline Modes read(Mesh const &mesh, Cell c, int f) {
    auto const &a = mesh.state(c.patch)[f];
    return {a[0][c.index], a[1][c.index], a[2][c.index],
            a[3][c.index], a[4][c.index], a[5][c.index]};
}

constexpr double square(double x) { return x * x; }
constexpr double high(Modes const &u) {
    return (square(u[3]) + square(u[5])) / 5 + square(u[4]) / 9;
}

// Persson & Peraire (7), in RMS amplitude units. Guillet et al. (57)
// evaluated on [-1,1]^2 with the original derivative weights 2 and 8.
inline double persson(Modes const &u) {
    double const q = high(u);
    return std::sqrt(q / (square(u[0]) + (square(u[1]) + square(u[2])) / 3 + q));
}
constexpr double guillet(Modes const &u) {
    return 8 * (std::max(square(u[2]) + 39 * square(u[5]),
                         square(u[1]) + 39 * square(u[3])) + square(u[4]) / 3);
}

inline Point point(Mesh const &mesh, Cell c) {
    auto const &b = mesh.region(c.patch).box;
    int const n = b.span(1);
    return {b.lowerBound(0) + c.index / n, b.lowerBound(1) + c.index % n};
}

using Trace = std::array<double, 3>;
constexpr Trace trace(Modes const &u, int axis, int side) {
    return {u[0] + side * u[2 - axis] + u[5 - 2 * axis],
            u[1 + axis] + side * u[4], u[3 + 2 * axis]};
}
constexpr double jumpSquared(Trace const &a, Trace const &b) {
    return (square(a[0] - b[0]) + square(a[1] - b[1]) / 3 + square(a[2] - b[2]) / 5) / 4;
}

struct Range {
    double lo = std::numeric_limits<double>::infinity(), hi = 0;
    void add(double x) {
        lo = std::min(lo, x);
        hi = std::max(hi, x);
    }
    double normalize(double x) const {
        return hi - lo > 1.e-14 ? (x - lo) / (hi - lo) : 0;
    }
};

using Values = std::vector<std::vector<double>>;
inline Values zeros(Mesh const &mesh) {
    Values result(mesh.size());
    for (size_t p = 0; p < mesh.size(); ++p)
        result[p].resize(mesh.region(p).box.volume());
    return result;
}

// Basile et al. (29), (32)-(35), applied separately to the two monitored
// scalars. Use a half-face weight on the coarse side of a 2:1 interface.
inline Values combined(Mesh const &mesh) {
    auto result = zeros(mesh);
    for (int f : {2, 3}) {
        auto jumps = zeros(mesh);
        mesh.visitNeighbors([&](Cell a, Cell b) {
            auto const x = point(mesh, a), y = point(mesh, b);
            int const la = mesh.region(a.patch).level, lb = mesh.region(b.patch).level;
            int const level = std::max(la, lb), n = mesh.baseWidth() << level;
            int const axis = (((x[0] + 1) << (level - la)) % n == (y[0] << (level - lb))) ? 0 : 1;
            if ((((x[axis] + 1) << (level - la)) % n) != (y[axis] << (level - lb)))
                throw std::logic_error("inconsistent face orientation");
            Trace l = trace(read(mesh, a, f), axis, 1);
            Trace r = trace(read(mesh, b, f), axis, -1);
            if (la < lb) l = amr::prolong<1, 3>(l, y[1 - axis] & 1);
            if (lb < la) r = amr::prolong<1, 3>(r, x[1 - axis] & 1);
            double const j = jumpSquared(l, r) / 4;
            jumps[a.patch][a.index] += la < lb ? .5 * j : j;
            jumps[b.patch][b.index] += lb < la ? .5 * j : j;
        });
        Range modal, face;
        for (int p = 0; p < int(mesh.size()); ++p)
            for (int i = 0; i < int(jumps[p].size()); ++i) {
                modal.add(std::sqrt(high(read(mesh, {p, i}, f))));
                face.add(jumps[p][i] = std::sqrt(jumps[p][i]));
            }
        for (int p = 0; p < int(mesh.size()); ++p)
            for (int i = 0; i < int(jumps[p].size()); ++i) {
                double const value = modal.normalize(std::sqrt(high(read(mesh, {p, i}, f)))) +
                                     face.normalize(jumps[p][i]);
                result[p][i] = std::max(result[p][i], value);
            }
    }
    return result;
}

inline bool adapt(Mesh &mesh, std::string_view method, double threshold) {
    if (method == "jump") return mesh.adapt(threshold);
    if (method != "guillet" && method != "persson" && method != "combined")
        throw std::invalid_argument("unknown criterion");
    std::vector<std::vector<Point>> tags(mesh.maxLevel());
    {
        auto const both = method == "combined" ? combined(mesh) : Values{};
        for (int p = 0; p < int(mesh.size()); ++p) {
            auto const &[level, box] = mesh.region(p);
            forEach(box, [&](Point x) {
                int const i = box.flatten(x);
                double score = 0;
                if (!both.empty()) {
                    score = both[p][i];
                } else {
                    for (int f : {2, 3}) {
                        auto const u = read(mesh, {p, i}, f);
                        score = std::max(score, method == "persson" ? persson(u) : guillet(u));
                    }
                }
                if (!std::isfinite(score)) throw std::runtime_error("nonfinite indicator");
                if (level && score >= threshold * (method == "guillet" ? .25 : .5))
                    tags[level - 1].push_back(amr::parent(x));
                if (level < mesh.maxLevel() && score >= threshold)
                    tags[level].push_back(x);
            });
        }
    }
    auto const next = amr::makeLayout<2>(mesh.baseWidth(), std::move(tags),
                                         mesh.layoutMode(), mesh.blockSize());
    if (mesh.size() == next.size()) {
        size_t p = 0;
        while (p < next.size() && mesh.region(p).level == next[p].level &&
               mesh.region(p).box == next[p].box) ++p;
        if (p == next.size()) return false;
    }
    mesh.regrid(next);
    return true;
}
} // namespace study
