// Synchronized periodic M1 transport on moving dyadic bands.
// All layout changes occur between complete, synchronized IMEX steps.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_moment_owners.hpp"
#include "amr_moment_tags.hpp"
#include "amr_transfer.hpp"

namespace amr::moments {

struct RemapTraffic {
    // Local sent payload including failed attempts. Excludes checkpoints.
    std::size_t bytes = 0, buffers = 0, exchanges = 0, reductions = 0;
    // Scalar face averages transferred for energy-jump decisions.
    std::size_t haloBytes = 0, haloBuffers = 0, haloExchanges = 0;
    // Local logical input to packed tag reductions, excluding HPX transport.
    std::size_t tagBytes = 0;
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
    static constexpr int tile = tileSize;
    static_assert(width % (8 * tile) == 0);

    // Each patch spans complete base cells. Both siblings therefore
    // always have one donor and one destination, even at a moving cut.
    static Line::Layout symmetric(int gap) {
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

    struct Geometry {
        int gap = 0;
        double threshold = 0;    // Zero selects the original mirrored profile.
        int base = width;
        TagWords mask;
    };

    // Emit complete parents in physical order. Bound runs at 32 leaves
    // to preserve load balance even on the initially uniform slab.
    static Line::Layout layout(Geometry const& g) {
        if (g.threshold == 0) return symmetric(g.gap);
        if (!(g.threshold > 0 && std::isfinite(g.threshold)) || refinementRatio() != 2)
            throw std::invalid_argument("Invalid M1 tagging parameters");
        if (!fitsHierarchy<1>(g.base, 1) || !validTags(g.mask, g.base))
            throw std::invalid_argument("Invalid M1 tile mask");
        int const count = tileCount(g.base);
        Line::Layout patches;
        auto const level = [&](int i) { return int(taggedTile(g.mask, i)); };
        for (int i = 0; i < count;) {
            int const l = level(i), first = i++;
            while (i < count && level(i) == l && ((i - first) * tile << l) < 32) ++i;
            patches.push_back({l, {(first * tile) << l, std::min(i * tile, g.base) << l}});
        }
        return patches;
    }

    // Match Radiation::adapt for the unit-height Gaussian. Both sides
    // of a face see the same jump and tag only their own leaf. Existing
    // refinement is retained at half the coarse threshold.
    TagWords tags() {
        TagWords local(geometry_.mask.size());
        auto const& energy = line_.accepted_[1][0];
        auto const mark = [&](Line::Patch const& p, int i, double jump) {
            if (jump >= (p.level ? 0.5 * geometry_.threshold : geometry_.threshold)) {
                int const parent = (p.lower + i) >> p.level;
                int const t = parent / tile;
                local[t / 64] |= std::uint64_t{1} << (t % 64);
            }
        };
        auto const edge = [&](int slot, bool last) {
            auto const& p = line_.patches_[slot];
            return energy[p.first + (last ? p.count - 1 : 0)];
        };
        Packets received;
        std::vector<std::size_t> offset;
        if (line_.sites_ > 1) {
            Packets send(line_.sites_);
            for (auto const& face : line_.links_) {
                if (face.left >= 0 && face.right >= 0) continue;
                auto& row = send[face.peer];
                traffic_.haloBuffers += row.empty();
                traffic_.haloBytes += sizeof(double);
                row.push_back(face.left >= 0 ? edge(face.left, true) : edge(face.right, false));
            }
            ++traffic_.haloExchanges;
            received = distributed::exchange(std::move(send));
            offset.resize(line_.sites_);
        }
        for (auto const& p : line_.patches_)
            for (int i = 1; i < p.count; ++i) {
                double const jump = std::abs(energy[p.first + i] - energy[p.first + i - 1]);
                mark(p, i - 1, jump);
                mark(p, i, jump);
            }
        for (auto const& face : line_.links_) {
            auto const endpoint = [&](int slot, bool last) {
                if (slot >= 0) return edge(slot, last);
                return received[face.peer].at(offset[face.peer]++);
            };
            double const jump = std::abs(endpoint(face.left, true) - endpoint(face.right, false));
            if (face.left >= 0) {
                auto const& p = line_.patches_[face.left];
                mark(p, p.count - 1, jump);
            }
            if (face.right >= 0) mark(line_.patches_[face.right], 0, jump);
        }
        // Periodic one-tile buffer as in layout_detail::bufferTiles.
        // At the fine CFL a front can travel 3.84 base cells in 64 steps.
        bufferTags(local, geometry_.base);
        if (line_.sites_ == 1) return local;
        ++traffic_.reductions;
        traffic_.tagBytes += local.size() * sizeof(std::uint64_t);
        return unionTags(std::move(local));
    }

    Placement placement_;
    Geometry geometry_;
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
        if (global == 0) return geometry_.gap;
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
    bool overlaps(Line::Layout const& next, auto const& visit) const {
        auto const old = layout(geometry_);
        auto const from = Line::owners(old, 1, line_.sites_, placement_);
        auto const to = Line::owners(next, 1, line_.sites_, placement_);
        std::size_t const me = rank();
        bool remote = false;
        std::size_t a = 0, b = 0;
        int i = 0, j = 0;
        for (int x = 0; x < geometry_.base;) {
            auto const end = [](auto const& patch) { return patch.box.upperBound(0) >> patch.level; };
            int const left = end(old[a]), right = end(next[b]);
            int const count = std::min(left, right) - x;
            remote |= from[a] != to[b];
            if (from[a] == me || to[b] == me)
                visit(Span{from[a], i, old[a].level}, Span{to[b], j, next[b].level}, count);
            if (from[a] == me) i += count << old[a].level;
            if (to[b] == me) j += count << next[b].level;
            x += count;
            a += x == left;
            b += x == right;
        }
        return remote;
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
    bool move(Geometry proposed, auto const& veto) {
        auto const patches = layout(proposed);
        Line next(patches, placement_, true, proposed.base);
        auto const me = rank();
        std::size_t refined = 0, coarsened = 0, migrated = 0;
        struct Import {
            std::size_t peer;
            int first, rows;
            bool refine;
        };
        std::vector<Import> imports;
        Packets send(line_.sites_);
        bool const remote = overlaps(patches, [&](Span src, Span dst, int count) {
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
        // Every owner derives the same decision from the replicated
        // intervals. A layout change need not move the owner cuts.
        if (remote) {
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
        }
        traffic_.reductions += line_.sites_ > 1;
        if (!next.limit(veto(!imports.empty()))) {
            ++traffic_.vetoes;
            return false;
        }
        next.traffic_ = line_.traffic_;
        line_ = std::move(next);
        line_.workspace();
        line_.accepted_.swap(line_.trial_);
        line_.ready_ = true;
        geometry_ = std::move(proposed);
        ++traffic_.moves;
        traffic_.refined += refined;
        traffic_.coarsened += coarsened;
        traffic_.migrated += migrated;
        return true;
    }

    MovingPulse(Placement placement, Geometry g, int cycle, double time)
      : placement_(placement), geometry_(std::move(g)), cycle_(cycle), time_(time),
        line_(layout(geometry_), placement, geometry_.base) {}

public:
    explicit MovingPulse(Placement placement = Placement::natural)
      : MovingPulse(placement, Geometry{}, 0, 0.) {
        line_.initialize();
    }

    // All participants provide the same profile and placement. Start
    // coarse and make the first decision from the accepted evolution.
    static MovingPulse adaptive(auto const& profile, double threshold,
        Placement placement = Placement::natural, int baseWidth = width) {
        bool const valid = threshold > 0 && std::isfinite(threshold) && refinementRatio() == 2 &&
            fitsHierarchy<1>(baseWidth, 1);
        if (placement != Placement::serial && distributed::sites() > 1) {
            // Fold placement into the sign of the positive threshold.
            double const value = placement == Placement::reversed ? -threshold : threshold;
            // Agree on the reduction length before allocating variable masks.
            double const span = valid ? baseWidth : 0;
            auto const bounds = distributed::maximum({valid ? value : 0.,
                valid ? -value : 0., span, -span});
            if (bounds[0] != -bounds[1] || !bounds[2] || bounds[2] != -bounds[3])
                throw std::invalid_argument("Inconsistent M1 threshold, placement or width");
        }
        if (!valid) throw std::invalid_argument("Invalid M1 tagging threshold");
        MovingPulse run(placement, Geometry{0, threshold, baseWidth, TagWords(wordCount(baseWidth))}, 0, 0.);
        run.line_.initialize(profile);
        return run;
    }

    void step(double dt) {
        if (pending_) throw std::logic_error("M1 regrid decision pending");
        double const next = time_ + dt;
        // Reject stalled clocks and non-restartable cycles through the
        // existing collective step vote, before constructing any stages.
        bool const valid = cycle_ < std::numeric_limits<int>::max() - 1 &&
            next > time_ && std::isfinite(next);
        line_.step(valid ? dt : 0., 1.);
        time_ = next;
        ++cycle_;
        pending_ = cycle_ % interval == 0;
    }

    // Once unpacked, a local policy may reject incoming work. It must
    // not throw across the collective acceptance decision.
    bool adaptUnless(auto const& veto) {
        static_assert(noexcept(veto(false)));
        if (!pending_) return true;
        Geometry next{0, geometry_.threshold, geometry_.base, {}};
        if (next.threshold > 0) next.mask = tags();
        else next.gap = target();
        if ((next.mask != geometry_.mask || next.gap != geometry_.gap) && !move(std::move(next), veto))
            return false;
        pending_ = false;
        return true;
    }

    bool adapt(bool veto = false) {
        return adaptUnless([veto](bool) noexcept { return veto; });
    }

    Line const& line() const { return line_; }
    int gap() const { return geometry_.gap; }
    int baseWidth() const { return geometry_.base; }
    TagWords const& tileWords() const { return geometry_.mask; }
    std::uint64_t mask() const {
        if (geometry_.mask.size() > 1) throw std::logic_error("Use tileWords for multiword masks");
        return geometry_.mask.empty() ? 0 : geometry_.mask.front();
    }
    int cycle() const { return cycle_; }
    double time() const { return time_; }
    RemapTraffic const& traffic() const { return traffic_; }
};

}    // namespace amr::moments
