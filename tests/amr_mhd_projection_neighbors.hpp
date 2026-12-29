// Conservative face transfers in the private periodic W8 sheet test.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <type_traits>
#include <vector>

#include "amr_mhd_projection_balance.hpp"
#include "amr_partition.hpp"

namespace sheet_pressure {

template <bool mixed>
struct Adjacent : Correction {
    struct Cell {
        size_t p;
        int c;
        bool fitted;
        double shift, capacity;
    };
    std::vector<Cell> selected;
    size_t external = 0, cross = 0, skipped = 0;
    double inter = 0, debit = 0;
    size_t mortar = 0;
    double coarseEnergy = 0;

    size_t bytes() const {
        return Correction::bytes() + selected.capacity() * sizeof(Cell);
    }

    bool patch(Grid const &grid, size_t p, Report &attempt, bool transfer) {
        require(transfer, "adjacent fit requires transfer");
        Patch state;
        if (!prepare(grid, p, attempt, true, state))
            return false;
        for (int c = 0; c < 8; ++c)
            if (state.fitted[c])
                selected.push_back({p, c, true, state.shift[c], state.capacity[c]});
        return true;
    }

    // Flat indices of a 2^3 patch encode one bit per axis.
    static amr::PointD<3> coordinate(Grid const &grid, size_t p, int c) {
        auto const &box = grid.region(p).box;
        amr::PointD<3> x{};
        for (int d = 0; d < 3; ++d)
            x[d] = box.lowerBound(d) + bool(c & box.strides()[d]);
        require(box.flatten(x) == c, "wrong sheet cell");
        return x;
    }

    static Margin trace(Grid const &grid, size_t p, int c, Fluid const &u, State const &mean) {
        auto const x = coordinate(grid, p, c);
        Subfaces face{x[0] % 4 == 0 ? -1 : 1};
        face.field(curl(grid, p, c));
        for (int f = 0; f < 5; ++f)
            face.fluid(f, u[f]);
        return sampleMargin(face.values, mean);
    }

    void check(Grid const &grid, std::array<double, 8> const &start,
        double div, double jump) const {
        Correction::check(grid, start, div, jump);
        for (auto const &s : means)
            if (grid.region(s.patch).level == 0) {
                Fluid u;
                auto const mean = extract(grid, s.patch, s.cell, u);
                auto const m = trace(grid, s.patch, s.cell, u, mean);
                require(s.donor && m.minimum > Margin::threshold && m.pressureRatio >= required,
                    "coarse donor subface guard");
            }
    }

    // A donor already used on another face keeps its remaining budget.
    // A receiver cannot donate. A non-cold donor is added at most once.
    Cell *donor(Grid const &grid, size_t p, int c, double need) {
        for (auto &s : selected)
            if (s.p == p && s.c == c)
                return s.capacity > 0 ? &s : nullptr;
        Fluid u;
        auto const mean = extract(grid, p, c, u);
        auto v = magnetic(curl(grid, p, c));
        auto const old = margin(u, v, mean);
        double const thermal = mean.getPressure() / (State::adiabaticIndex() - 1);
        if (!grid.region(p).level) {
            auto const face = trace(grid, p, c, u, mean);
            double const ratio = std::min(old.pressureRatio, face.pressureRatio);
            require(old.minimum > 0 && face.minimum > 0, "invalid coarse donor");
            double const cap = thermal * std::clamp(ratio - target, 0., target);
            std::fprintf(stderr, "Coarse p=%zu c=%d native=%.17g trace=%.17g available=%.17g\n",
                p, c, old.pressureRatio, face.pressureRatio, cap);
            if (cap == 0)
                return nullptr;
            selected.push_back({p, c, false, 0, cap});
            return &selected.back();
        }
        require(old.pressureRatio > Margin::sheetThreshold && old.minimum > 0,
            "missing cold donor");
        double available = thermal * std::clamp(old.pressureRatio - target, 0., target);
        bool fitted = false;
        if (available < need) {
            auto const opt = optimum(u, v, mean);
            double const cap = thermal * std::clamp(opt.lower - target, 0., target);
            if (cap > available) {
                edits.push_back({p, c, u[4]});
                fitted = true;
                available = cap;
            }
        }
        if (available <= 0)
            return nullptr;
        selected.push_back({p, c, fitted, 0, available});
        return &selected.back();
    }

    // First try the same three neighbors as the original local proposal,
    // then the opposite same-level faces, then the one coarse face (if
    // present). A shared coarse donor spends from a single volume budget.
    template <class Send = std::nullptr_t>
    bool supply(Grid const &grid, Cell receiver, auto const &cut,
        Send send = nullptr) {
        auto const [p, c, fitted, amount, capacity] = receiver;
        require(fitted && capacity == 0, "invalid sheet receiver");
        auto const &box = grid.region(p).box;
        auto const x = coordinate(grid, p, c);
        double need = amount;
        int coarse = -1;
        for (int face = 0; face < (mixed ? 7 : 6) && need > 0; ++face) {
            if (face == 6 && coarse < 0)
                break;
            int const axis = face % 3;
            int const stride = box.strides()[axis];
            size_t patch = p;
            int cell = c ^ stride;
            if (face >= 3) {
                auto y = x;
                y[axis] = (y[axis] + ((c & stride) ? 1 : 15)) % 16;
                bool const low = face == 6;
                if (low)
                    for (int d = 0; d < 3; ++d)
                        y[d] /= 2;
                patch = 0;
                while (patch < grid.size() && (grid.region(patch).level != int(!low) ||
                        !grid.region(patch).box.contains(y)))
                    ++patch;
                if (patch == grid.size()) {
                    require(!low && axis == 0, "missing incident patch");
                    ++skipped;
                    coarse = axis;
                    continue;
                }
                cell = grid.region(patch).box.flatten(y);
            }
            double const volume = face == 6 ? 8. : 1.;
            auto const z = coordinate(grid, patch, cell);
            int distance = 0;
            for (int i = 0; i < 3; ++i) {
                int const scale = face == 6 ? 2 : 1;
                int const delta = std::abs(z[i] - x[i] / scale);
                distance += std::min(delta, 16 / scale - delta);
            }
            require(distance == 1 && (p != patch) == (face >= 3) &&
                grid.region(patch).level == int(face != 6), "nonlocal debit");
            // With the private level cut the last face is a request.
            // The donor's locality alone computes and spends its budget.
            bool queued = false;
            if constexpr (!std::is_same_v<Send, std::nullptr_t>) {
                if (face == 6) {
                    send(x, patch, cell, need);
                    queued = true;
                }
            }
            double taken = need;
            if (!queued) {
                auto *s = donor(grid, patch, cell, need / volume);
                if (!s)
                    continue;
                require(s->shift <= 0, "receiver offered a debit");
                taken = std::min(need, volume * s->capacity);
                s->capacity -= taken / volume;
                s->shift -= taken / volume;
            }
            need -= taken;
            if (face == 6) {
                coarseEnergy += taken;
                ++mortar;
            }
            debit += taken;
            ++pairs;
            external += p != patch;
            cross += cut[p] != cut[patch];
            if (p != patch)
                inter += taken;
            std::fprintf(stderr, "Pair r=%zu/%d/%d/%d/%zu d=%zu/%d/%d/%d/%zu take=%.17g volume=%.0f\n",
                p, x[0], x[1], x[2], cut[p], patch, z[0], z[1], z[2], cut[patch], taken, volume);
        }
        if (need > 0) {
            std::fprintf(stderr, "Short patch=%zu cell=%d request=%.17g unmet=%.17g "
                "skipped=%zu upper=%.17g\n", p, c, amount, need, skipped, bound);
            return false;
        }
        volumeEnergy += amount / 4096;
        largest = std::max(largest, amount);
        return true;
    }

    bool finish(Grid const &grid) {
        if (!receivers)
            return true;
        // The complete replicated test state is already on locality zero.
        // Audit the actual two-site synchronized cut on both reference paths.
        Grid::Layout layout;
        layout.reserve(grid.size());
        for (size_t p = 0; p < grid.size(); ++p)
            layout.push_back(grid.region(p));
        auto const cut = amr::distributed::partition<3>(layout, 1, 2, false);
        auto const n = selected.size();
        for (size_t i = 0; i < n; ++i)
            if (selected[i].shift > 0 && !supply(grid, selected[i], cut))
                return false;
        double balance = 0;
        for (auto const &s : selected) {
            if (s.shift == 0)
                continue;
            double const old = grid.state(s.p)[4][0][s.c];
            double const next = old + s.shift;
            balance += (next - old) * (grid.region(s.p).level ? 1 : 8);
            donors += s.shift < 0;
            donorsWithoutFit += s.shift < 0 && !s.fitted;
            means.push_back({s.p, s.c, next, s.shift < 0});
        }
        residual = std::abs(balance);
        require(residual < 2.e-15 && std::abs(debit - volumeEnergy * 4096) < 2.e-15,
            "unbalanced adjacent exchange");
        std::fprintf(stderr, "Adjacent external=%zu cross=%zu skipped=%zu inter=%.17g "
            "debit=%.17g residual=%.17g mortar=%zu coarse=%.17g\n", external, cross,
            skipped, inter / 4096, debit / 4096, residual, mortar, coarseEnergy / 4096);
        return true;
    }
};

}    // namespace sheet_pressure
