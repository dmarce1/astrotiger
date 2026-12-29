// One independent, owner-aligned hierarchy for the cycle ending at a regrid.
// Only the marks survive the comparison. See docs/amr_shadow.md.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_hydro_vote.hpp"
#include "amr_transfer.hpp"
#include "options.hpp"

namespace amr {

// Fresh Euler meshes have no evolved shadow yet. Its discrepancy threshold
// is independent of the jump threshold used to resolve the initial data.
template <class Mesh>
int refineInitialMesh(Mesh &mesh, Options::Amr const &options) {
    double const jump = options.shadow ? Options::Amr{}.threshold : options.threshold;
    int changes = 0;
    while (changes < mesh.maxLevel() && mesh.adapt(jump)) ++changes;
    return changes;
}

namespace shadow {
inline int baseWidth(int width) {
    int const r = refinementRatio();
    if (r < 2 || width % r || width / r < 2)
        throw std::invalid_argument("Shadow AMR requires the base width to be a multiple of r and at least 2r");
    return width / r;
}
}    // namespace shadow

template <typename I, int D, template <typename, int> class Model>
HydroImpl<I, D, Model>::HydroImpl(HydroImpl const &fine, ShadowSeed) requires(hasTracer)
  : width_(shadow::baseWidth(fine.width_)), levels_(fine.levels_), mode_(LayoutMode::patch),
    blockSize_(fine.blockSize_), omega_(fine.omega_), scale_(fine.scale_) {
    int const r = refinementRatio();
    int const children = refinementPower(D);
    if (getOptions().hydro.reconstruction != "modal" || fine.speciesCount() || getOptions().reacting())
        throw std::invalid_argument("Shadow AMR requires modal Euler patches without species or reactions");

    // A shadow level has the same label and physical coverage, including
    // level zero. Build the exchange plan directly, without a uniform mesh.
    Layout layout;
    layout.reserve(fine.size());
    for (auto const &[level, box] : fine.layout()) {
        Point lo, hi;
        for (int d = 0; d < D; ++d) {
            if (box.lowerBound(d) % r || box.upperBound(d) % r)
                throw std::invalid_argument("Shadow AMR requires patch bounds divisible by the refinement ratio");
            lo[d] = box.lowerBound(d) / r;
            hi[d] = box.upperBound(d) / r;
        }
        layout.push_back({level, {lo, hi}});
    }
    auto plan = planFor(layout);
    if (fine.partitioned()) {
        std::vector<std::size_t> owners(fine.size());
        for (std::size_t p = 0; p < fine.size(); ++p) owners[p] = fine.owner(p);
        plan.index = {};
        partition_.emplace(layout, plan, std::move(owners), omega_.rotating());
    }
    install(layout, std::move(plan));
    fine.hostState();
    onOwners([&](std::size_t p) {
        auto const &src = fine.state(p);
        auto &dst = state(p);
        auto const &box = region(p).box;
        forEach(box, [&](Point x) {
            Modes modes{};
            for (int c = 0; c < children; ++c) {
                auto const i = fine.region(p).box.flatten(childPoint(x, c));
                auto const read = Grid::template readModes<double>(src, i);
                for (int f = 0; f < Grid::kFieldCount; ++f) {
                    auto const term = restrictChild<D, order>(read(f), c);
                    for (int m = 0; m < Grid::kModeVolume; ++m) modes[f][m] += term[m];
                }
            }
            // Limit the polynomial only. The estimator must start from
            // exactly the conserved child averages, even at a shock.
            State mean;
            for (int f = 0; f < Grid::kFieldCount; ++f) mean[f] = modes[f][0];
            double const theta = Grid::positiveScale(mean, modes);
            auto const i = box.flatten(x);
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                for (int m = 1; m < Grid::kModeVolume; ++m) modes[f][m] *= theta;
                cell_simd::store(dst[f], i, modes[f]);
            }
        });
    });
}

// Decode the compact tile IDs shared by the HPX jump and shadow paths.
template <int D>
void appendTiles(std::vector<std::vector<PointD<D>>> &marks, int block,
    std::vector<double> const &tiles) {
    for (double value : tiles) {
        auto key = std::uint64_t(value);
        PointD<D> x;
        for (int d = D - 1; d >= 0; --d) {
            x[d] = block * int(key & 32767);
            key >>= 15;
        }
        marks.at(key).push_back(x);
    }
}

template <class Mesh>
auto layoutFromTiles(Mesh const &mesh, std::vector<std::vector<PointD<Mesh::dimensions>>> marks)
    -> typename Mesh::Layout {
    auto next = makeLayout<Mesh::dimensions>(mesh.baseWidth(), std::move(marks),
        mesh.layoutMode(), mesh.blockSize());
    if (next.size() == mesh.size()) {
        std::size_t p = 0;
        for (; p < next.size(); ++p)
            if (next[p].level != mesh.region(p).level || next[p].box != mesh.region(p).box) break;
        if (p == next.size()) return {};
    }
    return next;
}

namespace shadow {

// Same exact 15-bit tile coordinates as the owner jump indicator.
// One double carries the level and at most three coordinates in the reply.
template <std::size_t D>
double tile(int level, std::array<int, D> const &x, int span) {
    std::uint64_t key = level;
    for (int i : x) key = (key << 15) | (i / span);
    return double(key);
}

inline void validate(int block, double threshold) {
    int const r = refinementRatio();
    if (!(threshold > 0 && std::isfinite(threshold)) || r < 2 || block < 2 || block % 2 || block % r)
        throw std::invalid_argument("Invalid AMR shadow threshold or block size");
}

template <class Mesh>
std::vector<double> compare(Mesh const &fine, Mesh const &coarse, int block, double threshold) {
    constexpr int D = Mesh::dimensions;
    using Point = PointD<D>;
    validate(block, threshold);
    if (fine.size() != coarse.size() || baseWidth(fine.baseWidth()) != coarse.baseWidth())
        throw std::invalid_argument("Mismatched AMR shadow domain");
    std::vector<double> tags;
    int const span = block / refinementRatio();
    int const children = refinementPower(D);
    double const weight = 1. / children;
    for (std::size_t p = 0; p < fine.size(); ++p) {
        auto const &[level, box] = coarse.region(p);
        if (level != fine.region(p).level || refine(box) != fine.region(p).box ||
            fine.owner(p) != coarse.owner(p))
            throw std::invalid_argument("Mismatched AMR shadow patch");
        if (!fine.owns(p)) continue;
        auto const &src = fine.state(p);
        auto const &dst = coarse.state(p);
        Point lo, hi;
        for (int d = 0; d < D; ++d) {
            lo[d] = box.lowerBound(d) / span;
            hi[d] = (box.upperBound(d) + span - 1) / span;
        }
        // Each tile covers complete groups of r^D children.
        // Reduce before storing tags, including for a fully marked shock.
        forEach(Region<D>(lo, hi), [&](Point origin) {
            for (int &i : origin) i *= span;
            auto const cells = intersection(box, Region<D>(span).shift(origin));
            double error = 0;
            forEach(cells, [&](Point x) {
                double rho = 0, energy = 0;
                for (int c = 0; c < children; ++c) {
                    auto const i = fine.region(p).box.flatten(childPoint(x, c));
                    rho += src[D][0][i] * weight;
                    energy += src[D + 1][0][i] * weight;
                }
                auto const i = box.flatten(x);
                auto const discrepancy = [](double a, double b) {
                    if (!(a > 0 && b > 0 && std::isfinite(a) && std::isfinite(b)))
                        throw std::domain_error("Invalid AMR shadow mean");
                    return std::abs(a - b) / std::max(a, b);
                };
                error = std::max({error, discrepancy(rho, dst[D][0][i]),
                    discrepancy(energy, dst[D + 1][0][i])});
            });
            if (level && error >= 0.5 * threshold)
                tags.push_back(tile(level - 1, origin, block));
            if (level < fine.maxLevel() && error >= threshold)
                tags.push_back(tile(level, origin, span));
        });
    }
    std::ranges::sort(tags);
    tags.erase(std::unique(tags.begin(), tags.end()), tags.end());
    return tags;
}

struct Sample {
    double dt;
    std::size_t bytes, packets, shadowUpdates;
    std::vector<double> tiles;
};

// Advance the production solution exactly once. A shortened final cycle or
// a positivity retry changes the endpoint that the shadow must reach.
template <class Mesh>
Sample advance(Mesh &fine, double time, double end, TimeStepping stepping, int block, double threshold) {
    std::optional<Mesh> coarse;
    auto const seed = [&] {
        validate(block, threshold);
        coarse.emplace(fine, typename Mesh::ShadowSeed{});
    };
    if (fine.partitioned()) {
        // Every owner, including an idle one, must reach the first halo or
        // reject preparation together.
        hydro_detail::checkedMaximum<typename Mesh::Grid::InvalidMean>([&] {
            seed();
            return hydro_detail::Vote{};
        }, distributed::maximum);
    } else {
        seed();
    }
    double const dt = fine.advance(time, end, stepping);
    double const target = Mesh::Grid::stepEndTime(time, dt, end);
    std::size_t updates = 0;
    while (time < target) {
        double const step = coarse->advance(time, target, stepping);
        updates += coarse->lastCellUpdates();
        double const next = Mesh::Grid::stepEndTime(time, step, target);
        if (!(next > time && next <= target))
            throw std::runtime_error("Shadow failed to reach the AMR synchronization time");
        time = next;
    }
    return {dt, coarse->payloadBytes(), coarse->packets(), updates, compare(fine, *coarse, block, threshold)};
}

}    // namespace shadow
}    // namespace amr
