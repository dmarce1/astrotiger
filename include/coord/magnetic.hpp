// Integrated magnetic fluxes on a fixed three-dimensional forest.
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/forest_geometry.hpp"
#include "coord/geometry_quadrature.hpp"

namespace coord::magnetic {

using forest::Index;
inline constexpr Index exterior = std::numeric_limits<Index>::max();
inline constexpr int extent = 1 << forest::maxLevel;
using Vertex = std::array<std::uint16_t, 3>;
static_assert(extent <= std::numeric_limits<Vertex::value_type>::max());

struct Edge {
    Index root;
    Vertex start;
    std::uint16_t length;
    std::uint8_t axis;

    // Physical line integral, including curved edges.
    template <class Rule>
    double integral(Root<3> const &chart, auto const &field) const {
        assert(chart.id() == root);
        Point<3> q;
        for (int i = 0; i < 3; ++i) q[i] = 2. * start[i] / extent - 1.;
        double const half = double(length) / extent;
        double const center = q[axis] + half;
        double sum = 0.;
        quadrature<1, Rule>([&](Point<1> const &u, double w) {
            q[axis] = center + half * u[0];
            auto const p = chart.map(q);
            auto const v = field(p.x);
            double line = 0.;
            for (int i = 0; i < 3; ++i) line += v[i] * p.A[i][axis];
            sum += w * line;
        });
        return half * sum;
    }
};

// Every face touching this logical side uses the same subsegments.
// [first,last) runs backwards when first > last.
struct Side {
    Index first, last;
};

struct Face {
    forest::Mortar<3> tile;
    std::array<Side, 4> sides;

    template <class Rule>
    double flux(forest::Leaf<3> const &owner, Root<3> const &chart, auto const &field) const {
        double sum = 0.;
        quadrature<2, Rule>([&](Point<2> const &u, double w) {
            auto const p = forest::ownerPoint(tile, owner, chart, u);
            auto const b = field(p.x);
            double dot = 0.;
            for (int i = 0; i < 3; ++i) dot += b[i] * p.area[i];
            sum += w * dot;
        });
        return sum;
    }

    double circulation(std::span<double const> values) const {
        double sum = 0.;
        for (auto [first, last] : sides) {
            if (first < last)
                while (first < last) sum += values[first++];
            else
                while (first > last) sum -= values[--first];
        }
        return sum;
    }
};

namespace detail {

// A whole logical line has zero in its varying slot. Carry orientation
// separately so a reflected root maps every interval on the same line.
struct Line {
    Index root;
    Vertex x;
    std::uint8_t axis;
    auto operator<=>(Line const &) const = default;
};

struct Image {
    Line line;
    bool reversed;
};

inline Image canonical(forest::Connectivity<3> const &mesh, Line line,
    std::vector<Image> &images) {
    images.clear();
    images.push_back({line, false});
    for (std::size_t i = 0; i < images.size(); ++i) {
        auto const [here, reversed] = images[i];
        for (int d = 0; d < 3; ++d) {
            if (d == here.axis || (here.x[d] != 0 && here.x[d] != extent)) continue;
            auto const &to = mesh.link({here.root, 2 * d + (here.x[d] == extent)});
            if (to.kind == forest::Kind::physical) continue;
            int const normal = to.peer.face / 2;
            Line other{to.peer.root, {}, 0};
            other.x[normal] = to.peer.face & 1 ? extent : 0;
            bool flip = reversed;
            for (int j = 0; j < 2; ++j) {
                int const sign = to.orientation.axis[j];
                int const t = std::abs(sign) - 1;
                int const src = t + (t >= d), dst = j + (j >= normal);
                if (src == here.axis) {
                    other.axis = dst;
                    flip ^= sign < 0;
                } else {
                    other.x[dst] = sign < 0 ? extent - here.x[src] : here.x[src];
                }
            }
            auto const seen = std::ranges::find(images, other, &Image::line);
            if (seen == images.end()) images.push_back({other, flip});
            else if (seen->reversed != flip)
                throw std::invalid_argument("Inconsistent magnetic edge orientation");
        }
    }
    return *std::ranges::min_element(images, {}, &Image::line);
}

// Tangents omit the normal axis. Their cross product points along
// (-1)^normal times the positive coordinate normal.
inline void checkOrientation(forest::Mortar<3> const &m) {
    auto const [a, b] = m.orientation.axis;
    bool const flip = (a < 0) ^ (b < 0) ^ (std::abs(a) == 2);
    auto const positive = [](int face) { return (face & 1) != (face / 2 == 1); };
    if ((positive(m.ownerFace) ^ positive(m.peerFace) ^ flip) == 0)
        throw std::invalid_argument("Magnetic mortar normals do not oppose");
}

struct End {
    Line line;
    Index face;
    std::uint16_t pos;
    std::uint8_t side;
    bool low, first;
};

}    // namespace detail

class Topology {
    std::vector<Face> faces_;
    std::vector<Edge> edges_;
    Index cells_;

    // Split at every incident endpoint. Skip uncovered portions of lines.
    void partition(std::vector<detail::End> &ends) {
        std::sort(ends.begin(), ends.end(), [](auto const &a, auto const &b) {
            return a.line != b.line ? a.line < b.line : a.pos < b.pos;
        });
        std::size_t active = 0;
        std::uint16_t previous = 0;
        for (auto const &e : ends) {
            if (active && previous != e.pos) {
                if (edges_.size() == exterior) throw std::overflow_error("Too many CT edges");
                auto x = e.line.x;
                x[e.line.axis] = previous;
                edges_.push_back({e.line.root, x, std::uint16_t(e.pos - previous), e.line.axis});
            }
            auto &s = faces_[e.face].sides[e.side];
            (e.first ? s.first : s.last) = static_cast<Index>(edges_.size());
            if (e.low) ++active;
            else --active;
            previous = e.pos;
        }
        assert(active == 0);
    }

public:
    Topology(forest::Connectivity<3> const &mesh, std::span<forest::Leaf<3> const> leaves) {
        auto add = [&](forest::Mortar<3> const &tile) {
            if (faces_.size() == exterior) throw std::overflow_error("Too many CT faces");
            if (tile.peer != exterior) detail::checkOrientation(tile);
            faces_.push_back({tile, {}});
        };
        forest::plan(mesh, leaves, add, [&](Index owner, forest::RootFace boundary) {
            add({owner, exterior, std::int8_t(boundary.face), -1, -1, {}, false});
        });
        cells_ = static_cast<Index>(leaves.size());
        std::vector<detail::End> ends;
        ends.reserve(8 * faces_.size());
        std::vector<detail::Image> images;
        for (Index f = 0; f < faces_.size(); ++f) {
            auto const &m = faces_[f].tile;
            auto const &leaf = leaves[m.owner];
            int const n = m.ownerFace / 2;
            int const width = extent >> leaf.level;
            int const h = m.tile < 0 ? width : width / 2;
            Vertex origin;
            for (int d = 0; d < 3; ++d) {
                int const offset = d == n ? (m.ownerFace & 1) * width :
                    m.tile < 0 ? 0 : ((m.tile >> (d - (d > n))) & 1) * h;
                origin[d] = leaf.lower[d] * width + offset;
            }
            // Cyclic tangent order gives +normal. Reverse all four
            // incidences on a lower face, independently of seam flips.
            for (std::uint8_t s = 0; s < 4; ++s) {
                auto const axis = std::uint8_t((n + 1 + (s & 1)) % 3);
                auto x = origin;
                x[axis] = 0;
                if (s == 1 || s == 2) x[3 - n - axis] += h;
                auto const [line, flip] = detail::canonical(mesh, {leaf.root, x, axis}, images);
                int const lo = flip ? extent - origin[axis] - h : origin[axis];
                bool const forward = (s < 2) ^ !(m.ownerFace & 1) ^ flip;
                ends.push_back({line, f, std::uint16_t(lo), s, true, forward});
                ends.push_back({line, f, std::uint16_t(lo + h), s, false, !forward});
            }
        }
        partition(ends);
    }

    std::span<Face const> faces() const { return faces_; }
    std::span<Edge const> edges() const { return edges_; }

    // Faraday's law. Input is the time AND line integral, once per segment.
    void advance(std::span<double> flux, std::span<double const> emf) const {
        if (flux.size() != faces_.size() || emf.size() != edges_.size())
            throw std::invalid_argument("Wrong CT flux or EMF size");
        for (std::size_t f = 0; f < faces_.size(); ++f)
            flux[f] -= faces_[f].circulation(emf);
    }

    // Integrated divergence. Divide by physical cell volume for a density.
    void balance(std::span<double const> flux, std::span<double> net) const {
        if (flux.size() != faces_.size() || net.size() != cells_)
            throw std::invalid_argument("Wrong CT flux or balance size");
        std::fill(net.begin(), net.end(), 0.);
        for (std::size_t f = 0; f < faces_.size(); ++f) {
            auto const &m = faces_[f].tile;
            net[m.owner] += flux[f];
            if (m.peer != exterior) net[m.peer] -= flux[f];
        }
    }
};

}    // namespace coord::magnetic
