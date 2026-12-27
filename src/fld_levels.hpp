// V-cycle on one owner block of the integrated diffusion matrix.
// Crossing faces stay in the diagonal. PCG applies the complete operator.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "fld_graph.hpp"
#include "multigrid.hpp"

namespace fld::detail {

using Point = std::array<int, 3>;

inline Index checked(std::size_t i) {
    if (i >= absent)
        throw std::length_error("Too many cells or faces on one FLD owner");
    return static_cast<Index>(i);
}

struct Level {
    int n;
    std::size_t rows;
    Vector mass, inverse, rhs, phi, work;
    std::vector<Edge> edges;
    std::vector<Index> parent, coarseFace;

    // The shared cycle stops at n == 2. Collapse to one unknown, even
    // when several independent aggregates still occupy the last 2^3 bin.
    Level(int width, std::size_t count)
      : n(count <= 1 ? 2 : width + 1), rows(count) {}

    // The CUDA uploader only needs geometry. Allocate iteration vectors
    // after topology construction and only for a host V-cycle.
    void allocate() {
        mass.resize(rows);
        inverse.resize(rows);
        rhs.resize(rows);
        phi.resize(rows);
        work.resize(rows);
    }

    void prepare() {
        inverse = mass;
        for (auto const &e : edges) {
            inverse[e.a] += e.weight;
            inverse[e.b] += e.weight;
        }
        for (auto &d : inverse)
            d = (2. / 3) / d;
    }

    void defect() {
        for (std::size_t i = 0; i < phi.size(); ++i)
            work[i] = rhs[i] - mass[i] * phi[i];
        for (auto const &e : edges) {
            double const flux = e.weight * (phi[e.a] - phi[e.b]);
            work[e.a] -= flux;
            work[e.b] += flux;
        }
    }

    template <int, bool = false>
    void smooth(int sweeps, multigrid::Layout = multigrid::Layout::canonical) {
        if (n == 2) {
            if (!phi.empty())
                phi[0] = rhs[0] / mass[0];
            return;
        }
        for (int step = 0; step < sweeps; ++step) {
            defect();
            for (std::size_t i = 0; i < phi.size(); ++i)
                phi[i] = std::fma(inverse[i], work[i], phi[i]);
        }
    }

    template <int>
    void residual(Level *coarse) {
        defect();
        std::fill(coarse->rhs.begin(), coarse->rhs.end(), 0.);
        for (std::size_t i = 0; i < phi.size(); ++i)
            coarse->rhs[parent[i]] += work[i];
    }

    // ADL selects this transfer only for composite FLD.
    friend void addCorrection(Level &fine, Level const &coarse) {
        for (std::size_t i = 0; i < fine.phi.size(); ++i)
            fine.phi[i] += coarse.phi[fine.parent[i]];
    }

    // Galerkin product for piecewise constant interpolation. Interior
    // subfaces of each aggregate cancel, surviving conductances add.
    void coarsen(Level &coarse) const {
        std::fill(coarse.mass.begin(), coarse.mass.end(), 0.);
        for (std::size_t i = 0; i < parent.size(); ++i)
            coarse.mass[parent[i]] += mass[i];
        for (auto &e : coarse.edges)
            e.weight = 0;
        for (std::size_t i = 0; i < edges.size(); ++i)
            if (coarseFace[i] != absent)
                coarse.edges[coarseFace[i]].weight += edges[i].weight;
    }

    Level aggregate(std::vector<Point> &points, int ratio) {
        std::unordered_map<std::uint64_t, Index> ids;
        parent.reserve(points.size());
        for (auto x : points) {
            std::uint64_t key = 0;
            for (int &coordinate : x) {
                coordinate /= ratio;
                key = (key << 16) | unsigned(coordinate);
            }
            auto const [it, inserted] = ids.try_emplace(key, checked(ids.size()));
            if (inserted)
                points[it->second] = x;
            parent.push_back(it->second);
        }
        points.resize(ids.size());
        Level next((n - 2) / ratio + 1, points.size());
        ids.clear();
        coarseFace.reserve(edges.size());
        for (auto const &e : edges) {
            Index const a = std::min(parent[e.a], parent[e.b]);
            Index const b = std::max(parent[e.a], parent[e.b]);
            if (a == b) {
                coarseFace.push_back(absent);
                continue;
            }
            auto const key = (std::uint64_t(a) << 32) | b;
            auto const [it, inserted] = ids.try_emplace(key, checked(ids.size()));
            if (inserted)
                next.edges.push_back({a, b});
            coarseFace.push_back(it->second);
        }
        return next;
    }
};

}    // namespace fld::detail
