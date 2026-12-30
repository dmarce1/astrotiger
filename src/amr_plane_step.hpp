// The same Lax-Friedrichs split as evolvePlane. Use the true transverse
// length of each subface on both sides of a level change.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include "amr_plane_grid.hpp"
#include "amr_plane_optics.hpp"

namespace problems::plane::adaptive {

inline void vote(auto const &work) {
    std::exception_ptr failure;
    try {
        work();
    } catch (...) {
        failure = std::current_exception();
    }
    if (d::maximum({double(bool(failure)), 0, 0, 0})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("A peer rejected the planar radiation step");
    }
}

// Only inter-block transfers are indirect. Every cell, including a
// compact remote donor, is closed once regardless of subface count.
struct Link {
    amr::Cell from;
    int to;
    std::uint8_t axis, level;
    std::int8_t sign;
    bool half;
    bool watch;
};

template <class State>
class Sweep {
    std::vector<int> first;
    std::vector<Link> edges;
    std::vector<State> u, next, ghost;

    void connect(amr::ExchangePlanD<2> const &plan) {
        for (auto const &face : plan.interfaces) {
            bool const mixed = face.half >= 0;
            bool const remote = part.owner(face.left.patch) != part.owner(face.right.patch);
            // Count each real subface once, on the lower-coordinate owner.
            if (mixed && part.owns(face.left.patch)) {
                ++mixedFaces;
                remoteMixed += remote;
            }
            auto const link = [&](amr::Cell from, amr::Cell to, int sign) {
                if (!part.owns(to.patch)) return;
                int const level = grid.layout[to.patch].level;
                edges.push_back({from, first[to.patch] + to.index, std::uint8_t(face.axis),
                    std::uint8_t(level), std::int8_t(sign), mixed && !level, remote && mixed && sign < 0});
            };
            link(face.left, face.right, 1);
            link(face.right, face.left, -1);
        }
        std::sort(edges.begin(), edges.end(), [](Link const &a, Link const &b) {
            return std::tie(a.from.patch, a.from.index) < std::tie(b.from.patch, b.from.index);
        });
    }

    // Partition remaps ghost indices in increasing native donor order.
    // Visiting donors by patch then index preserves addition order across
    // different Morton cuts, even on a rank with no local patches.
    void transport(double dt) {
        std::array<std::array<double, 2>, 2> lambda;
        for (int l : {0, 1}) {
            lambda[l] = {dt / data.dx(l), dt / data.dy(l)};
        }
        for (int p : owned) {
            auto const &[level, box] = grid.layout[p];
            double const keep = 1 - lambda[level][0] - lambda[level][1];
            int const end = first[p] + int(box.volume());
            for (int n = first[p]; n < end; ++n)
                for (std::size_t k = 0; k < u[n].size(); ++k)
                    next[n][k] = keep * u[n][k];
        }
        auto edge = edges.begin();
        for (int p : donors) {
            auto const &[level, box] = grid.layout[p];
            bool const local = part.owns(p);
            int const size = local ? int(box.volume()) : part.interfaceCount(p);
            int const stride = int(box.span(0));
            int const nx = data.nx << level, ny = data.ny << level;
            for (int index = 0; index < size; ++index) {
                int const n = first[p] + index;
                State const &a = local ? u[n] : ghost[n];
                auto const flux = fluxes(a);
                if (local) {
                    int const i = box.lowerBound(0) + index % stride;
                    int const j = box.lowerBound(1) + index / stride;
                    auto const send = [&](int axis, int sign, int dest, bool inside, bool physical) {
                        double const weight = lambda[level][axis];
                        if (inside) {
                            add(next[dest], .5 * weight, a);
                            add(next[dest], .5 * sign * weight, flux[axis]);
                        } else if (physical) {
                            data.boundary(next[n], a, flux[axis], i, j, level, axis, sign, weight, ledger[level]);
                        }
                    };
                    send(0, -1, n - 1, i > box.lowerBound(0), !data.crossing && i == 0);
                    send(0, 1, n + 1, i + 1 < box.upperBound(0), !data.crossing && i + 1 == nx);
                    send(1, -1, n - stride, j > box.lowerBound(1), j == 0);
                    send(1, 1, n + stride, j + 1 < box.upperBound(1), j + 1 == ny);
                }
                while (edge != edges.end() && edge->from.patch == p && edge->from.index == index) {
                    auto &e = *edge++;
                    // A fine receiver uses the full length of its own
                    // face. A coarse receiver gets two half-length terms.
                    double const w = (e.half ? .25 : .5) * lambda[e.level][e.axis];
                    add(next[e.to], w, a);
                    add(next[e.to], e.sign * w, flux[e.axis]);
                    if (e.watch && (a[0] > 0 || u[e.to][0] > 0)) {
                        ++activeMixed;
                        e.watch = false;
                    }
                }
            }
        }
        forOwned([&](int n, int i, int j, int l) {
            data.source(next[n], i, j, l, dt, ledger[l]);
        });
    }

    std::vector<int> owned, donors;

public:
    Optics<State> const &data;
    Grid const &grid;
    d::Partition<2> part;
    std::array<Ledger, 2> ledger{};
    std::size_t mixedFaces = 0, remoteMixed = 0, activeMixed = 0;
    long double initial = 0;

    Sweep(Optics<State> const &optics, Grid &mesh, amr::ExchangePlanD<2> plan)
      : data(optics), grid(mesh), part(mesh.layout, plan, std::move(mesh.owners)) {
        int cells = 0, imports = 0;
        first.reserve(grid.layout.size());
        for (int p = 0; p < int(grid.layout.size()); ++p) {
            if (part.owns(p)) {
                first.push_back(cells);
                cells += int(grid.layout[p].box.volume());
                owned.push_back(p);
                donors.push_back(p);
            } else {
                first.push_back(imports);
                int const count = part.interfaceCount(p);
                imports += count;
                if (count) donors.push_back(p);
            }
        }
        connect(plan);
        u.resize(cells);
        next.resize(cells);
        ghost.resize(imports);
        forOwned([&](int n, int i, int j, int l) {
            u[n] = data.initial(i, j, l);
            initial += u[n][0] * data.dx(l) * data.dy(l);
        });
    }

    void forOwned(auto const &visit) const {
        for (int p : owned) {
            auto const &[l, box] = grid.layout[p];
            int n = first[p];
            for (int j = box.lowerBound(1); j < box.upperBound(1); ++j)
                for (int i = box.lowerBound(0); i < box.upperBound(0); ++i)
                    visit(n++, i, j, l);
        }
    }

    State const &state(int n) const { return u[n]; }
    std::size_t count() const { return u.size(); }

    void step(double dt) {
        if (d::sites() > 1) {
            part.template halos<d::HaloStencil::interfaces>(0, grid.layout, std::tuple_size_v<State>, 0,
                [&](amr::Cell c, bool, auto const &transfer) {
                    auto &field = part.owns(c.patch) ? u : ghost;
                    for (double &x : field[first[c.patch] + c.index]) transfer(x);
                });
        }
        vote([&] { transport(dt); });
        u.swap(next);
    }
};

}    // namespace problems::plane::adaptive
