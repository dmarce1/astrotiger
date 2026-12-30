// Higher-order stage storage and HPX face traffic for periodic MMS.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_distribution.hpp"
#include "amr_mms_dg.hpp"

namespace amr::manufactured {

// Both ends sort by patch then cell. Partition's compact interface indices
// preserve that order. A peer requiring one side gets its trace once, even
// across four subfaces. Two traces already cost >= one cell for orders 2-4.
struct Routes {
    struct Entry {
        int cell;
        int direction; // +/- (axis + 1), zero for the volume
    };
    struct Slot {
        std::size_t offset;
        bool volume;
    };
    std::vector<std::vector<Entry>> send;
    std::vector<Slot> slots;
    std::vector<std::size_t> lengths;

    static void compact(std::vector<Entry> &route) {
        std::sort(route.begin(), route.end(), [](Entry a, Entry b) { return a.cell < b.cell; });
        std::size_t count = 0;
        for (auto e : route) {
            if (count && route[count - 1].cell == e.cell) {
                if (route[count - 1].direction != e.direction) route[count - 1].direction = 0;
            } else {
                route[count++] = e;
            }
        }
        route.resize(count);
    }

    void plan(distributed::Partition<3> const &part, std::vector<Interface> const &faces,
        auto const &index, int ghosts, int surface, int volume) {
        send.resize(distributed::sites());
        slots.resize(ghosts);
        lengths.resize(send.size());
        std::vector<std::vector<Entry>> receive(send.size());
        for (auto const &e : faces) {
            bool const left = part.owns(e.left.patch);
            if (left == part.owns(e.right.patch)) continue;
            auto const local = left ? e.left : e.right;
            auto const other = left ? e.right : e.left;
            auto const peer = part.owner(other.patch);
            int const side = left ? e.axis + 1 : -1 - e.axis;
            send[peer].push_back({index(local), side});
            receive[peer].push_back({index(other), -side});
        }
        for (std::size_t p = 0; p < send.size(); ++p) {
            compact(send[p]);
            compact(receive[p]);
            for (auto const e : receive[p]) {
                slots[e.cell] = {lengths[p], !e.direction};
                lengths[p] += e.direction ? surface : volume;
            }
        }
    }
};

template <class Physics>
class Stages {
    using State = typename Physics::State;
    using Trace = typename Physics::Trace;
    using Exchange = typename Physics::Exchange;
    using RK = typename Physics::RK;
    static constexpr int stages = RK::stageCount();
    static constexpr int surface = Physics::fields * Trace{}[0].size();
    static constexpr int volume = Physics::fields * State{}[0].size();
    static_assert(2 * surface >= volume);
    // SSPRK(10,4) has two runs of identical columns. Keep their running
    // sums and one working derivative instead of ten full stage vectors.
    static constexpr bool groups = stages == 10;
    std::array<std::vector<State>, groups ? 3 : stages> delta_;
    std::array<std::vector<Exchange>, Physics::coupled ? stages : 0> exchange_;
    Routes routes_;

    static void add(State &u, State const &v, double a) {
        for (int f = 0; f < Physics::fields; ++f)
            for (std::size_t m = 0; m < u[f].size(); ++m)
                u[f][m] = std::fma(a, v[f][m], u[f][m]);
    }

public:
    void allocate(int cells, int ghosts, auto const &part, auto const &faces, auto const &index) {
        for (auto &d : delta_) d.resize(cells);
        for (auto &v : exchange_) v.resize(cells);
        if (part) routes_.plan(*part, faces, index, ghosts, surface, volume);
    }

    bool combine(int s, int i, State &u, State const &old, Physics const &p, double dt) {
        u = old;
        bool const end = s == stages;
        if constexpr (groups) {
            if (s) add(u, delta_[0][i], end ? RK::b(0) : RK::a(s, 0));
            if (s > 5) add(u, delta_[1][i], end ? RK::b(5) : RK::a(s, 5));
        } else {
            for (int j = 0; j < s; ++j) {
                double const a = end ? RK::b(j) : RK::a(s, j);
                if (a != 0) add(u, delta_[j][i], a);
            }
        }
        if constexpr (Physics::coupled) {
            if (!end) {
                for (int j = 0; j < s; ++j)
                    p.exchange(u, exchange_[j][i], RK::implicitA(s, j) - RK::a(s, j));
                if (!p.solve(u, exchange_[s][i], RK::implicitA(s, s), dt)) return false;
            }
        }
        return p.admissible(u);
    }

    std::vector<State> &derivative(int s) { return delta_[groups ? 2 : s]; }

    void complete(int s, int i, Physics const &p) {
        if constexpr (Physics::coupled)
            p.exchange(delta_[s][i], exchange_[s][i], 1.);
        if constexpr (groups) {
            auto &sum = delta_[s / 5][i];
            if (s % 5 == 0) sum = delta_[2][i];
            else add(sum, delta_[2][i], 1.);
        }
    }

    using Packets = std::vector<std::vector<double>>;
    Packets halos(distributed::Partition<3> &part, std::vector<State> const &stage,
        distributed::InteriorWork const &work) const {
        Packets data(routes_.send.size());
        for (std::size_t p = 0; p < data.size(); ++p) {
            auto &out = data[p];
            auto const &entries = routes_.send[p];
            if (entries.empty()) continue;
            std::size_t n = 0;
            for (auto e : entries) n += e.direction ? surface : volume;
            out.reserve(n);
            auto const append = [&](auto const &values) {
                for (auto const &field : values) out.insert(out.end(), field.begin(), field.end());
            };
            for (auto [cell, dir] : entries) {
                if (dir) append(Physics::trace(stage[cell], std::abs(dir) - 1, dir > 0 ? 1 : -1));
                else append(stage[cell]);
            }
            part.bytes += sizeof(double) * n;
            ++part.packets;
        }
        auto received = distributed::exchangeDuring(std::move(data), work);
        for (std::size_t p = 0; p < received.size(); ++p)
            if (received[p].size() != routes_.lengths[p])
                throw std::runtime_error("Invalid MMS trace packet");
        return received;
    }

    Trace read(std::vector<double> const &in, int cell, int axis, int side) const {
        auto const slot = routes_.slots[cell];
        auto at = in.begin() + slot.offset;
        auto const unpack = [&](auto &value) {
            for (auto &field : value) {
                std::copy_n(at, field.size(), field.begin());
                at += field.size();
            }
        };
        if (slot.volume) {
            State v;
            unpack(v);
            return Physics::trace(v, axis, side);
        }
        Trace v;
        unpack(v);
        return v;
    }
};

}    // namespace amr::manufactured
