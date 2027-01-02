// Periodic snapshot adapter for CosmicTiger's ROCKSTAR. See docs/ROCKSTAR.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "rockstar_detail.hpp"
#include "rockstar_properties.hpp"

namespace rockstar {
namespace {

using detail::Context;
using detail::Index;
using detail::Point;

void positive(double x) {
    if (!(x > 0 && detail::isFinite(x))) {
        throw std::invalid_argument("ROCKSTAR requires finite positive masses, lengths and scales");
    }
}

void analyze(std::vector<Point> const &points, Context const &context, double length,
    Catalogue &catalogue, Catalogue const *previous) {
    // CosmicTiger's outer FOF cutoff is independent of the ten-particle seed cutoff.
    if (points.size() < 20)
        return;
    auto groups = detail::seeds(points, context);
    auto halos = detail::finalize(groups, points, context);
    if (halos.empty())
        return;

    auto const offset = catalogue.halos.size();
    if (halos.size() > Catalogue::field - offset)
        throw std::length_error("Too many ROCKSTAR halos");
    auto const fof = std::ranges::min_element(points, {}, &Point::id)->id;
    for (std::size_t i = 0; i < halos.size(); ++i) {
        auto &halo = halos[i];
        halo.fof = fof;
        for (auto &x : halo.center) {
            x -= length * std::floor(x / length);
            if (x >= length)
                x = 0;
        }
        for (auto const index : groups[i].members) {
            auto const id = points[index].id;
            halo.id = std::min(halo.id, id);
            catalogue.member[id] = static_cast<Index>(offset + i);
        }
    }
    // Count the overlap with one candidate at a time. Do not store the
    // previous-by-current halo matrix or count subhalos twice in their host.
    std::unordered_map<Index, std::size_t> overlap;
    for (std::size_t i = 0; i < halos.size(); ++i) {
        auto &halo = halos[i];
        if (halo.host != none)
            halo.host = halos.at(halo.host).id;
        if (previous) {
            overlap.clear();
            for (auto const index : groups[i].members) {
                auto const old = previous->member[points[index].id];
                if (old != Catalogue::field)
                    ++overlap[old];
            }
            for (auto const &[old, count] : overlap) {
                auto &best = catalogue.descendants[old];
                if (count > best.overlap || (count == best.overlap && halo.id < best.id)) {
                    best.id = halo.id;
                    best.overlap = count;
                }
            }
        }
        catalogue.halos.push_back(halo);
    }
}

// Periodic spatial FOF. Unlink neighbors immediately when discovered, so
// a dense clump does not generate an edge list. The growing component is
// also the BFS queue. Lift every new particle relative to its linking
// neighbor, including chains that extend more than half a box from the seed.
template <class Id>
void components(auto const &rows, Frame const &frame, Context const &context, double link,
    Catalogue &catalogue, Catalogue const *previous) {
    double const a = context.a, length = frame.length;
    double const box = frame.coldFraction ? length * a : length;
    double const radius = frame.coldFraction ? link * a : link;
    positive(box);
    positive(radius * radius);
    auto const n = rows.size();
    // At most N cell heads. Cell width >= linking length except for one
    // all-containing cell. The search visits each wrapped neighbor once.
    auto const side = std::size_t(std::max(1., std::min(std::cbrt(double(n)), box / radius)));
    double const scale = side / box;
    double const radius2 = radius * radius;
    auto const cell = [&](Vector const &x) {
        std::array<std::size_t, 3> c;
        for (int d = 0; d < 3; ++d)
            c[d] = std::min(side - 1, std::size_t(x[d] * scale));
        return c;
    };
    constexpr auto end = std::numeric_limits<Id>::max();
    std::vector<Id> head(side * side * side, end), next(n);
    double const mass = rows[0].mass;
    for (auto i = n; i--;) {
        auto const &p = rows[i];
        if (p.mass != mass)
            throw std::invalid_argument("ROCKSTAR requires equal-mass dark matter");
        for (int d = 0; d < 3; ++d) {
            if (!(p.position[d] >= 0 && p.position[d] < box && detail::isFinite(p.momentum[d])))
                throw std::invalid_argument("Invalid ROCKSTAR phase coordinates");
        }
        auto const [x, y, z] = cell(p.position);
        auto &first = head[(x * side + y) * side + z];
        next[i] = first;
        first = Id(i);
    }

    std::vector<Point> points;
    auto const add = [&](Id id, Vector const &x, Vector const &p) {
        if (points.size() == std::numeric_limits<Index>::max())
            throw std::length_error("ROCKSTAR group exceeds local index range");
        auto &point = points.emplace_back(Point{x, p, id});
        if (!frame.coldFraction) {
            for (double &v : point.v) {
                v /= a;
                if (!detail::isFinite(v))
                    throw std::overflow_error("ROCKSTAR peculiar velocity overflow");
            }
        }
        if (previous && previous->member[id] != Catalogue::field) {
            auto const &old = previous->halos.at(previous->member[id]);
            point.previousHalo = old.id;
            point.previousHost = old.host;
        }
    };
    auto const width = std::min<std::size_t>(side, 3);
    for (auto &first : head) {
        while (first != end) {
            points.clear();
            auto const root = rows[first];
            add(first, root.position, root.momentum);
            first = next[first];
            for (std::size_t cursor = 0; cursor < points.size(); ++cursor) {
                auto const origin = points[cursor].x;
                auto const wrapped = rows[points[cursor].id].position;
                auto const c = cell(wrapped);
                std::size_t cells[3][3];
                for (int d = 0; d < 3; ++d) {
                    cells[d][0] = c[d];
                    cells[d][1] = c[d] ? c[d] - 1 : side - 1;
                    cells[d][2] = c[d] + 1 == side ? 0 : c[d] + 1;
                }
                for (std::size_t i = 0; i < width; ++i)
                    for (std::size_t j = 0; j < width; ++j)
                        for (std::size_t k = 0; k < width; ++k) {
                            auto const bin = (cells[0][i] * side + cells[1][j]) * side + cells[2][k];
                            auto *entry = &head[bin];
                            while (*entry != end) {
                                auto const id = *entry;
                                auto const &body = rows[id];
                                double r2 = 0;
                                Vector x;
                                for (int d = 0; d < 3; ++d) {
                                    double dx = body.position[d] - wrapped[d];
                                    // Subtract the high coordinate from the box first.
                                    // Rounding a long displacement before wrapping can
                                    // change which side of the strict link a pair is on.
                                    if (dx > 0.5 * box)
                                        dx = (body.position[d] - box) - wrapped[d];
                                    else if (dx < -0.5 * box)
                                        dx = body.position[d] + (box - wrapped[d]);
                                    x[d] = origin[d] + dx;
                                    r2 += dx * dx;
                                }
                                if (r2 < radius2) {
                                    add(id, x, body.momentum);
                                    *entry = next[id];
                                } else {
                                    entry = &next[id];
                                }
                            }
                        }
            }
            if (frame.coldFraction)
                for (auto &point : points)
                    for (double &x : point.x)
                        x /= a;
            analyze(points, context, length, catalogue, previous);
        }
    }
}

Catalogue snapshot(auto const &rows, Frame const &frame, double a, Settings const &settings,
    Catalogue const *previous) {
    auto const n = rows.size();
    if (!n || (previous && previous->member.size() != n))
        throw std::invalid_argument("Invalid ROCKSTAR particle count or history");
    positive(frame.length);
    positive(frame.gravity);
    positive(a);
    positive(settings.linkingLength);
    positive(settings.softening);
    if (!(frame.coldFraction >= 0 && frame.coldFraction <= 1))
        throw std::invalid_argument("Invalid ROCKSTAR cold matter fraction");
    auto const &bg = frame.background;
    auto const thresholds = haloDensityThresholds(
        a, bg.omegaMatter, bg.omegaRadiation, bg.omegaLambda, bg.omegaCurvature);
    double const spacing = frame.length / std::cbrt(double(n));
    double const density = double(n) / frame.length / frame.length / frame.length;
    double const mass = rows[0].mass / (frame.coldFraction ? frame.coldFraction : 1);
    Context const context{a, frame.gravity * mass, settings.softening * spacing, mass,
        density * thresholds.virialMeanMatter, density * thresholds.soReferenceMeanMatter};
    positive(mass);
    positive(context.gm / a);
    positive(context.softening);
    positive(context.virialDensity);
    positive(context.referenceDensity);
    Catalogue result;
    result.member.resize(n, Catalogue::field);
    if (previous) {
        result.descendants.reserve(previous->halos.size());
        for (auto const &halo : previous->halos)
            result.descendants.push_back({halo.id});
    }
    double const link = settings.linkingLength * spacing;
    if (n <= std::numeric_limits<Index>::max())
        components<Index>(rows, frame, context, link, result, previous);
    else
        components<std::size_t>(rows, frame, context, link, result, previous);
    return result;
}

}    // namespace

Catalogue find(std::span<dark_matter::Particle const> rows, Frame const &frame, double a,
    Settings const &settings, Catalogue const *previous) {
    return snapshot(rows, frame, a, settings, previous);
}

Catalogue find(dark_matter::ParticleBlock const &rows, Frame const &frame, double a,
    Settings const &settings, Catalogue const *previous) {
    return snapshot(rows, frame, a, settings, previous);
}

}    // namespace rockstar
