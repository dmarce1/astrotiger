// Brio–Wu and Ryu–Jones 2a, Felker & Stone (2018), sections 5.4–5.5,
// https://arxiv.org/abs/1711.07439 . Retain all three components of v and B.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_partition.hpp"
#include "mhd_literature.hpp"
#include "mhd_problems.hpp"

namespace amr::mhd_tube {

namespace ref = mhd::literature;
using State = ref::Tube;
using Integral = std::array<double, State::kPsi>;
using Packets = std::vector<std::vector<double>>;
inline constexpr std::array fields{0, 1, 2, 3, 4, 6, 7};

inline void local(auto const& work) {
    std::exception_ptr error;
    try {
        work();
    } catch (...) {
        error = std::current_exception();
    }
    if (distributed::maximum({0, 0, 0, double(bool(error))})[3]) {
        if (error) std::rethrow_exception(error);
        throw std::runtime_error("Remote MHD tube failure");
    }
}

inline auto layout(int n, int block, int levels) {
    if (n < 4 || n > 4096 || block < 2 || block % 2 || n % block ||
        levels < 0 || levels > 1 || getOptions().amr.ratio != 2)
        throw std::invalid_argument("Invalid MHD tube hierarchy");
    // Refine the block containing the last left-state cell. When the cut
    // is block aligned the initial Riemann problem sits directly on a
    // level transition. Level zero is for the uniform reference test.
    std::vector<std::vector<PointD<1>>> tags(levels);
    if (levels) tags[0].push_back({n / 2 - 1});
    auto tiles = makeLayout<1>(n, std::move(tags), LayoutMode::octree, block, Topology<1>{{true}});
    auto const key = [](auto const& tile) { return tile.box.lowerBound(0) << (1 - tile.level); };
    std::sort(tiles.begin(), tiles.end(), [&](auto const& a, auto const& b) { return key(a) < key(b); });
    return tiles;
}

// Sorted 1D Morton owners have a contiguous span of whole leaves. Store
// the two end traces separately, with no per-cell connectivity or flux array.
struct Line {
    bool ryu;
    int width, block;
    std::vector<PatchBox<1>> tiles;
    std::vector<std::size_t> owners;
    std::size_t first, last;
    std::vector<State> cells, next;
    State low{}, high{};
    Integral left{}, right{};
    double bx, rate = 0;
    int retries = 0;

    State initial(double x) const {
        return ryu ? ref::ryuJones({x}) : mhd::brioWu({x});
    }

    Line(bool problem, int n, int b, int levels)
      : ryu(problem)
      , width(n)
      , block(b)
      , tiles(layout(n, b, levels))
      , owners(distributed::partition(tiles, levels, distributed::sites(), false))
      , bx(initial(0)[5]) {
        if (!std::is_sorted(owners.begin(), owners.end()))
            throw std::logic_error("Expected contiguous MHD tube owners");
        auto const range = std::equal_range(owners.begin(), owners.end(), distributed::rank());
        first = range.first - owners.begin();
        last = range.second - owners.begin();
        cells.resize((last - first) * block);
        next.resize(cells.size());
        low[5] = high[5] = bx;
        for (auto p = first; p < last; ++p) {
            auto const& tile = tiles[p];
            if (tile.box.span(0) != block) throw std::logic_error("Unexpected MHD block width");
            for (int i = 0; i < block; ++i)
                cells[(p - first) * block + i] = initial((tile.box.lowerBound(0) + i + .5) * spacing(p));
        }
    }

    double spacing(std::size_t p) const {
        return 1. / (width << tiles[p].level);
    }

    // Bx and psi have identically zero flux for one-dimensional CT.
    // Check both before accepting a trial, so neither has to cross the wire.
    void exchange() {
        if (distributed::sites() == 1) return;
        Packets data(distributed::sites());
        auto const send = [&](std::size_t peer, State const& u) {
            auto& row = data[peer];
            row.reserve(fields.size());
            for (int f : fields) row.push_back(u[f]);
        };
        if (!cells.empty()) {
            if (first) send(owners[first - 1], cells.front());
            if (last < tiles.size()) send(owners[last], cells.back());
        }
        auto const recv = distributed::exchange(std::move(data));
        auto const read = [&](std::size_t peer, State& u) {
            auto const& row = recv[peer];
            if (row.size() != fields.size()) throw std::runtime_error("Invalid MHD tube trace");
            for (std::size_t i = 0; i < fields.size(); ++i) u[fields[i]] = row[i];
        };
        if (!cells.empty()) {
            if (first) read(owners[first - 1], low);
            if (last < tiles.size()) read(owners[last], high);
        }
    }

    // Fuse the next CFL reduction with the accept vote. Idle ranks also
    // participate. Reject before either a field or a boundary integral changes.
    bool vote(std::vector<State> const& candidate, bool failed = false) {
        double speed = 0;
        bool reject = false;
        if (!failed) {
            for (auto p = first; p < last; ++p) {
                double s = 0;
                for (int i = 0; i < block; ++i) {
                    auto const& u = candidate[(p - first) * block + i];
                    if (u[5] != bx || u[8] != 0 || !u.sanityCheck() ||
                        !std::all_of(u.begin(), u.end(), [](double x) { return std::isfinite(x); })) {
                        reject = true;
                        break;
                    }
                    auto const waves = u.eigenvalues(0);
                    double const v = std::max(-waves.lower(), waves.upper());
                    if (!(v > 0 && std::isfinite(v))) reject = true;
                    s = std::max(s, v);
                }
                speed = std::max(speed, (1 << tiles[p].level) * s);
            }
        }
        auto const result = distributed::maximum({speed, double(reject), 0, double(failed)});
        if (result[3]) throw std::runtime_error("MHD tube trial failed");
        if (result[1]) return false;
        rate = result[0];
        return true;
    }

    State boundary(State const& inside, int side) const {
        return ryu ? ref::Reservoir::flux(inside, 0., side) : mhd::Outflow::flux(inside, 0.);
    }

    // Synchronized limit of Matsumoto (2007), section 5.4, equations 34–36,
    // https://arxiv.org/abs/astro-ph/0609105 . A point face has unit area on
    // both sides. Only dt/h changes across it. Both owners solve left to right.
    bool trial(double dt) {
        State inlet{}, outlet{};
        bool failed = false;
        try {
            if (!cells.empty()) {
                State flux = first ? solveRiemannProblem(low, cells.front(), 0, 0.) :
                                     boundary(cells.front(), -1);
                if (!first) inlet = flux;
                std::size_t j = 0;
                for (auto p = first; p < last; ++p) {
                    double const scale = dt / spacing(p);
                    for (int i = 0; i < block; ++i, ++j) {
                        auto const& u = cells[j];
                        State const plus = j + 1 == cells.size() && last == tiles.size() ?
                            boundary(u, 1) : solveRiemannProblem(u, j + 1 < cells.size() ? cells[j + 1] : high, 0, 0.);
                        for (int f = 0; f < State::fieldCount(); ++f)
                            next[j][f] = u[f] - scale * (plus[f] - flux[f]);
                        flux = plus;
                    }
                }
                if (last == tiles.size()) outlet = flux;
            }
        } catch (...) {
            failed = true;
        }
        if (!vote(next, failed)) return false;
        cells.swap(next);
        for (int f = 0; f < State::kPsi; ++f) {
            left[f] += dt * inlet[f];
            right[f] += dt * outlet[f];
        }
        return true;
    }

    double advance(double time, double end) {
        if (!rate && !vote(cells)) throw std::runtime_error("Invalid initial MHD state");
        double dt = std::min((1. / width) / rate, end - time);
        exchange();
        for (int attempt = 0; attempt <= 24 && time + dt > time; ++attempt) {
            if (trial(dt)) return dt == end - time ? end : time + dt;
            dt *= .5;
            ++retries;
        }
        throw std::runtime_error("MHD tube step stalled");
    }
};

}    // namespace amr::mhd_tube
