// Two moving, mirrored fine bands for the periodic Gaussian M1 slab.
// All layout changes occur between complete, synchronized IMEX steps.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_moment_owners.hpp"
#include "amr_transfer.hpp"

namespace amr::moments {

struct RemapTraffic {
    // Local sent payload including failed attempts. Excludes checkpoints.
    std::size_t bytes = 0, buffers = 0, exchanges = 0, reductions = 0;
    // Committed counts only. Count refinement and coarsening by donor
    // parent footprint, and migration only for unchanged-level leaves.
    std::size_t refined = 0, coarsened = 0, migrated = 0;
    std::size_t moves = 0, vetoes = 0;
};

class MovingPulse {
public:
    using Placement = PulseLine::Placement;
    static constexpr int width = PulseLine::width;
    static constexpr int band = width / 8;
    static constexpr int cells = width + 2 * band;
    static constexpr int interval = 64;

private:
    friend class PulseCheckpoint;
    using Line = PulseLine;
    using Cell = std::array<Line::Modes, Line::State::kFields>;
    using Packets = std::vector<std::vector<double>>;
    static constexpr int center = width / 2;
    static constexpr int tile = 4;
    static_assert(width % (8 * tile) == 0);

    // Each patch spans complete base cells. Both siblings therefore
    // always have one donor and one destination, even at a moving cut.
    static Line::Layout layout(int gap) {
        if (refinementRatio() != 2 || gap < 0 || gap > center - band || gap % tile)
            throw std::invalid_argument("Invalid M1 band geometry");
        Line::Layout patches;
        int const outer = center - gap - band;
        if (outer) patches.push_back({0, {0, outer}});
        if (!gap) {
            patches.push_back({1, {2 * outer, 2 * (width - outer)}});
        } else {
            patches.push_back({1, {2 * outer, 2 * (center - gap)}});
            // Bound the size of a patch crossing the load-balancing cut.
            constexpr int block = band / 2;
            for (int i = center - gap; i < center + gap; i += block)
                patches.push_back({0, {i, std::min(i + block, center + gap)}});
            patches.push_back({1, {2 * (center + gap), 2 * (width - outer)}});
        }
        if (outer) patches.push_back({0, {width - outer, width}});
        return patches;
    }

    Placement placement_;
    int gap_ = 0;
    int cycle_ = 0;
    bool pending_ = false;
    double time_ = 0;
    Line line_;
    RemapTraffic traffic_;

    double maximum(double value) {
        if (line_.sites_ == 1) return value;
        ++traffic_.reductions;
        return distributed::maximum({value, 0, 0, 0})[0];
    }

    // Compare means on the same physical scale, on the positive half
    // of the symmetric problem. Break exact ties toward larger radius.
    int target() {
        double peak = -1;
        int index = -1;
        for (auto const& p : line_.patches_) {
            auto const& flux = line_.accepted_[0][0];
            int const stride = 1 << p.level;
            for (int i = std::max(0, center * stride - p.lower); i < p.count; i += stride) {
                int const j = p.first + i;
                double const mean = p.level ? 0.5 * (flux[j] + flux[j + 1]) : flux[j];
                if (std::abs(mean) >= peak) {
                    peak = std::abs(mean);
                    index = (p.lower + i) / stride;
                }
            }
        }
        double const global = maximum(peak);
        if (global == 0) return gap_;
        int const radius = int(maximum(peak == global ? index : -1)) - center;
        int const shift = ((radius + tile / 2) / tile) * tile - band / 2;
        return std::clamp(shift, 0, center - band);
    }

    struct Span {
        std::size_t owner;
        int first, level;
    };

    // Walk intersections in physical order. Local indices are meaningful
    // only at the corresponding owner. No cell route table or IDs on wire.
    void overlaps(int gap, auto const& visit) const {
        auto const old = layout(gap_), next = layout(gap);
        auto const from = Line::owners(old, 1, line_.sites_, placement_);
        auto const to = Line::owners(next, 1, line_.sites_, placement_);
        std::size_t const me = rank();
        std::size_t a = 0, b = 0;
        int i = 0, j = 0;
        for (int x = 0; x < width;) {
            auto const end = [](auto const& patch) { return patch.box.upperBound(0) >> patch.level; };
            int const left = end(old[a]), right = end(next[b]);
            int const count = std::min(left, right) - x;
            if (from[a] == me || to[b] == me)
                visit(Span{from[a], i, old[a].level}, Span{to[b], j, next[b].level}, count);
            if (from[a] == me) i += count << old[a].level;
            if (to[b] == me) j += count << next[b].level;
            x += count;
            a += x == left;
            b += x == right;
        }
    }

    static Cell load(Line const& line, int i) {
        Cell u;
        for (int f = 0; f < Line::State::kFields; ++f)
            for (int m = 0; m < Line::kModeCount; ++m) u[f][m] = line.accepted_[f][m][i];
        return u;
    }

    static void store(Line& line, int i, Cell const& u) {
        for (int f = 0; f < Line::State::kFields; ++f)
            for (int m = 0; m < Line::kModeCount; ++m) line.trial_[f][m][i] = u[f][m];
    }

    // Reduce on the donor and expand on the receiver. Both cases send
    // one six-mode row per base footprint. Identical levels copy exactly.
    Cell project(int i, bool coarsen) const {
        auto u = load(line_, i);
        if (coarsen) {
            auto const other = load(line_, i + 1);
            for (int f = 0; f < Line::State::kFields; ++f) {
                auto const a = restrictChild<1, Line::kModeCount>(u[f], 0);
                auto const b = restrictChild<1, Line::kModeCount>(other[f], 1);
                for (int m = 0; m < Line::kModeCount; ++m) u[f][m] = a[m] + b[m];
            }
        }
        return u;
    }

    static void deposit(Line& next, int i, Cell const& u, bool refine) {
        if (!refine) return store(next, i, u);
        for (int child = 0; child < 2; ++child) {
            Cell v;
            for (int f = 0; f < Line::State::kFields; ++f)
                v[f] = prolong<1, Line::kModeCount>(u[f], child);
            store(next, i + child, v);
        }
    }

    static void pack(std::vector<double>& data, Cell const& u) {
        for (auto const& field : u) data.insert(data.end(), field.begin(), field.end());
    }

    static Cell unpack(std::vector<double> const& data, std::size_t& offset) {
        Cell u;
        for (auto& field : u)
            for (auto& value : field) value = data.at(offset++);
        return u;
    }

    std::size_t rank() const { return line_.sites_ == 1 ? 0 : distributed::rank(); }

    // A locality can veto after staging, including after a real exchange.
    // The accepted state, ownership and clock stay live for a retry.
    bool move(int gap, bool veto) {
        Line next(layout(gap), placement_, true);
        auto const me = rank();
        std::size_t refined = 0, coarsened = 0, migrated = 0;
        struct Import {
            std::size_t peer;
            int first, rows;
            bool refine;
        };
        std::vector<Import> imports;
        Packets send(line_.sites_);
        overlaps(gap, [&](Span src, Span dst, int count) {
            bool const up = src.level < dst.level, down = src.level > dst.level;
            int const rows = count << std::min(src.level, dst.level);
            if (src.owner != me) {
                imports.push_back({src.owner, dst.first, rows, up});
                return;
            }
            if (up) refined += count;
            if (down) coarsened += count;
            if (!up && !down && dst.owner != me) migrated += rows;
            for (int k = 0; k < rows; ++k) {
                auto const u = project(src.first + (k << down), down);
                if (dst.owner == me) deposit(next, dst.first + (k << up), u, up);
                else pack(send[dst.owner], u);
            }
        });
        if (line_.sites_ > 1) {
            for (auto const& packet : send) {
                traffic_.bytes += packet.size() * sizeof(double);
                traffic_.buffers += !packet.empty();
            }
            ++traffic_.exchanges;
            auto const received = distributed::exchange(std::move(send));
            std::vector<std::size_t> offsets(line_.sites_);
            for (auto const& [peer, first, rows, up] : imports) {
                for (int k = 0; k < rows; ++k) {
                    auto const u = unpack(received[peer], offsets[peer]);
                    deposit(next, first + (k << up), u, up);
                }
            }
            ++traffic_.reductions;
        }
        if (!next.limit(veto)) {
            ++traffic_.vetoes;
            return false;
        }
        next.traffic_ = line_.traffic_;
        line_ = std::move(next);
        line_.workspace();
        line_.accepted_.swap(line_.trial_);
        line_.ready_ = true;
        gap_ = gap;
        ++traffic_.moves;
        traffic_.refined += refined;
        traffic_.coarsened += coarsened;
        traffic_.migrated += migrated;
        return true;
    }

    MovingPulse(Placement placement, int gap, int cycle, double time)
      : placement_(placement), gap_(gap), cycle_(cycle), time_(time), line_(layout(gap), placement) {}

public:
    explicit MovingPulse(Placement placement = Placement::natural)
      : MovingPulse(placement, 0, 0, 0.) {
        line_.initialize();
    }

    void step(double dt) {
        if (pending_) throw std::logic_error("M1 regrid decision pending");
        line_.step(dt, 1.);
        time_ += dt;
        ++cycle_;
        pending_ = cycle_ % interval == 0;
    }

    bool adapt(bool veto = false) {
        if (!pending_) return true;
        int const gap = target();
        if (gap != gap_ && !move(gap, veto)) return false;
        pending_ = false;
        return true;
    }

    Line const& line() const { return line_; }
    int gap() const { return gap_; }
    int cycle() const { return cycle_; }
    double time() const { return time_; }
    RemapTraffic const& traffic() const { return traffic_; }
};

}    // namespace amr::moments
