// CosmicTiger ROCKSTAR, adapted from src/analysis/rockstar{,_catalogue}.cpp.
// Copyright (C) 2026 Dominic C. Marcello. Boost Software License 1.0 (LICENSE_1_0.txt).
// Behroozi, Wechsler & Wu (2013), https://arxiv.org/html/1110.4372v3
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "rockstar_detail.hpp"
#include "rockstar_properties.hpp"

namespace rockstar::detail {
namespace {

double distance2(Vector const &a, Vector const &b) {
    double const x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return x * x + y * y + z * z;
}

using View = std::span<Index const>;

// Sum deviations from the first point. Coincident positions or cold streams
// then have exactly zero dispersion even for a nonzero uniform offset.
Vector mean(Points points, View members, Vector Point::*field) {
    auto const &origin = points[members.front()].*field;
    Vector result{};
    for (auto id : members) {
        auto const &value = points[id].*field;
        for (int d = 0; d < 3; ++d)
            result[d] += value[d] - origin[d];
    }
    for (int d = 0; d < 3; ++d)
        result[d] = origin[d] + result[d] / members.size();
    return result;
}

double variance(Points points, View members, Vector Point::*field, Vector const &center) {
    double sum = 0;
    for (auto id : members)
        sum += distance2(points[id].*field, center);
    return sum / members.size();
}

// Sec. III.2, Eq. (1). Renormalize distances at each level without rescaling
// particles or accumulating roundoff when ascending the hierarchy.
class PhaseTree {
    struct Node {
        Index begin, end;
        Index right = 0;    // Left child immediately follows the parent.
        int axis = 0;
        double split = 0;
        bool empty() const { return begin == end; }
    };

    Points points_;
    Members order_;
    std::vector<Node> tree_;
    double weight_[2];

    double coordinate(Index i, int axis) const {
        return axis < 3 ? points_[i].x[axis] : points_[i].v[axis - 3];
    }

    Index build(Index begin, Index end) {
        Index const node = tree_.size();
        tree_.push_back({begin, end});
        if (end - begin <= 24)
            return node;
        double widest = 0;
        int axis = 0;
        for (int d = 0; d < 6; ++d) {
            double lo = coordinate(order_[begin], d), hi = lo;
            for (auto i = begin + 1; i < end; ++i) {
                double const value = coordinate(order_[i], d);
                lo = std::min(lo, value);
                hi = std::max(hi, value);
            }
            double const width2 = (hi - lo) * (hi - lo) * weight_[d / 3];
            if (width2 > widest) {
                axis = d;
                widest = width2;
            }
        }
        if (widest == 0)
            return node;
        Index const middle = std::midpoint(begin, end);
        auto const start = order_.begin();
        std::nth_element(start + begin, start + middle, start + end, [&](Index a, Index b) {
            double const x = coordinate(a, axis), y = coordinate(b, axis);
            return x == y ? a < b : x < y;
        });
        tree_[node].axis = axis;
        tree_[node].split = coordinate(order_[middle], axis);
        build(begin, middle);
        Index const right = build(middle, end);
        tree_[node].right = right;
        return node;
    }

    // Query nearer child first. The first pass tightens the radius to the
    // nearest neighbor. The second removes linked points as they enter the
    // component queue, so a dense clique needs no pair list or relabeling.
    template <bool extract>
    void visit(Index node, Index id, double &limit2, Index *&tail) {
        auto &n = tree_[node];
        if (n.empty() || (!extract && limit2 == 0))
            return;
        if (n.right) {
            double const delta = coordinate(id, n.axis) - n.split;
            Index const left = node + 1;
            visit<extract>(delta < 0 ? left : n.right, id, limit2, tail);
            if (delta * delta * weight_[n.axis / 3] <= limit2)
                visit<extract>(delta < 0 ? n.right : left, id, limit2, tail);
            if constexpr (extract) {
                if (tree_[left].empty() && tree_[n.right].empty())
                    n.end = n.begin;
            }
            return;
        }
        auto const &p = points_[id];
        for (auto i = n.begin; i < n.end;) {
            auto const other = order_[i];
            auto const &q = points_[other];
            double const d2 = distance2(p.x, q.x) * weight_[0] +
                distance2(p.v, q.v) * weight_[1];
            if constexpr (extract) {
                if (d2 <= limit2) {
                    *tail++ = other;
                    order_[i] = order_[--n.end];
                    continue;
                }
            } else if (id != other && d2 < limit2) {
                limit2 = d2;
                if (d2 == 0)
                    break;
            }
            ++i;
        }
    }

public:
    PhaseTree(Points points, View ids) : points_(points), order_(ids.begin(), ids.end()) {
        auto const weight = [&](Vector Point::*field) {
            double const s2 = variance(points, ids, field, mean(points, ids, field));
            if (!isFinite(s2))
                throw std::overflow_error("ROCKSTAR phase-space dispersion overflow");
            return s2 > 0 ? 1 / std::max(s2, std::numeric_limits<double>::min()) : 1;
        };
        weight_[0] = weight(&Point::x);
        weight_[1] = weight(&Point::v);
        build(0, ids.size());
    }

    double linkingLength2() {
        std::vector<double> nearest;
        nearest.reserve(order_.size());
        for (auto id : order_) {
            double d2 = std::numeric_limits<double>::infinity();
            Index *unused = nullptr;
            visit<false>(0, id, d2, unused);
            nearest.push_back(d2);
        }
        // CosmicTiger brackets f = 0.7 with order statistics k and k+1.
        auto const k = std::min(std::size_t(0.7 * nearest.size()), nearest.size() - 2);
        auto const upper = nearest.begin() + k + 1;
        std::nth_element(nearest.begin(), upper, nearest.end());
        double const lower = *std::max_element(nearest.begin(), upper);
        if (lower == *upper)
            return lower;    // Preserve equality on the closed linking sphere.
        double const length = std::midpoint(std::sqrt(lower), std::sqrt(*upper));
        return std::max(lower, length * length);
    }

    bool empty() const { return tree_.front().empty(); }

    Index *component(Index *first, double link2) {
        Index root = 0;
        while (tree_[root].right)
            root = tree_[root + 1].empty() ? tree_[root].right : root + 1;
        Index const start = order_[tree_[root].begin];
        // The first query extracts the start itself. Subsequent queries
        // process each point once, including links across leaf boundaries.
        Index *tail = first;
        visit<true>(0, start, link2, tail);
        if (tail == first)
            throw std::runtime_error("ROCKSTAR phase search missed its own point");
        for (Index *p = first; p != tail && !empty(); ++p) {
            if (*p != start)
                visit<true>(0, *p, link2, tail);
        }
        return tail;
    }
};

// Iterative postorder traversal. Pending children and each parent's leftover
// particles occupy disjoint slices of a single permutation of the FOF group.
struct Job {
    std::span<Index> ids;
    std::size_t firstSeed = none;
};

std::span<Index> refine(Points points, std::span<Index> ids, std::vector<Job> &jobs) {
    PhaseTree tree(points, ids);
    double const link2 = tree.linkingLength2();
    auto first = ids.data();
    auto last = first + ids.size();
    while (!tree.empty()) {
        auto const end = tree.component(first, link2);
        auto const count = end - first;
        if (count < minGroup) {
            if (end != last)
                std::copy_backward(first, end, last);
            last -= count;
        } else if (std::size_t(count) < ids.size()) {
            jobs.push_back({std::span(first, end)});
            first = end;
        }
        // A single full-size component (tied distances) is a terminal seed.
    }
    return std::span(last, ids.data() + ids.size());
}

}    // namespace

Vector coreVelocity(Points points, View members, Vector const &center, double radius) {
    if (members.empty())
        return {};
    double const aperture2 = 0.01 * radius * radius;
    double best = std::numeric_limits<double>::infinity();
    auto nearest = members.front();
    Vector origin{}, sum{};
    std::size_t count = 0;
    for (auto i : members) {
        double const d2 = distance2(points[i].x, center);
        if (d2 < best || (d2 == best && i < nearest)) {
            best = d2;
            nearest = i;
        }
        if (d2 <= aperture2) {
            if (count == 0)
                origin = points[i].v;
            ++count;
            for (int d = 0; d < 3; ++d)
                sum[d] += points[i].v[d] - origin[d];
        }
    }
    if (!count)
        return points[nearest].v;
    for (int d = 0; d < 3; ++d)
        origin[d] += sum[d] / count;
    return origin;
}

void updateCenter(Seed &seed, Points points) {
    View const ids = seed.members;
    if (ids.empty())
        return;
    Vector const center = mean(points, ids, &Point::x);
    double const uncertainty = std::sqrt(variance(points, ids, &Point::x, center) / ids.size());
    if (uncertainty <= seed.uncertainty) {
        seed.uncertainty = uncertainty;
        seed.center = center;    // Sec. III.5.1, minimum Poisson position error.
    }
}

void update(Seed &seed, Points points, Context const &context) {
    View const ids = seed.members;
    if (ids.empty())
        return;
    updateCenter(seed, points);
    seed.bulk = mean(points, ids, &Point::v);
    std::vector<double> radii;
    radii.reserve(ids.size());
    double sum = 0;
    for (auto i : ids) {
        double const r2 = distance2(points[i].x, seed.center);
        sum += r2;
        radii.push_back(std::sqrt(r2));
    }
    std::sort(radii.begin(), radii.end());
    double const density = context.virialDensity;
    double const factor = 4 * std::numbers::pi / 3 * density;
    auto const virial = sphericalOverdensity(radii, density);
    seed.rVir = virial.count ? virial.radius : std::cbrt(ids.size() / factor);
    seed.core = coreVelocity(points, ids, seed.center, seed.rVir);
    seed.sigmaX2 = std::max(sum / ids.size(), 1.e-30);
    seed.sigmaV2 = std::max(variance(points, ids, &Point::v, seed.core), 1.e-30);
    // In Eq. (4) the common G m / a cancels between Vmax^2 and the density term.
    double peak = 0;
    for (std::size_t i = 0; i < radii.size(); ++i)
        if (radii[i] > 0)
            peak = std::max(peak, (i + 1) / radii[i]);
    seed.rDyn = std::max(std::sqrt(peak / factor), 1.e-15);
}

namespace {

// Sec. III.3, Eq. (2). Recheck earlier candidates whenever a merge changes
// the center and dispersion of a larger seed.
void mergeSeeds(std::vector<Seed> &groups, std::size_t first, Points points, Context const &ctx) {
    auto const smaller = [](Seed const &a, Seed const &b) {
        if (a.members.size() != b.members.size())
            return a.members.size() < b.members.size();
        return a.members.front() < b.members.front();
    };
    for (;;) {
        std::sort(groups.begin() + first, groups.end(), smaller);
        bool merged = false;
        for (auto i = first; i + 1 < groups.size() && !merged; ++i) {
            auto const &a = groups[i];
            for (auto j = i + 1; j < groups.size(); ++j) {
                auto &b = groups[j];
                double const significance2 = a.members.size() *
                    (distance2(a.center, b.center) / a.sigmaX2 +
                        distance2(a.core, b.core) / a.sigmaV2);
                if (significance2 < 200) {
                    b.members.insert(b.members.end(), a.members.begin(), a.members.end());
                    update(b, points, ctx);
                    groups[i] = std::move(groups.back());
                    groups.pop_back();
                    merged = true;
                    break;
                }
            }
        }
        if (!merged)
            return;
    }
}

void assign(std::vector<Seed> &groups, Job job, Points points, Context const &ctx) {
    auto const first = job.firstSeed;
    if (groups.size() > first + 1)
        mergeSeeds(groups, first, points, ctx);
    if (job.ids.empty())
        return;
    if (groups.size() == first + 1) {
        auto &members = groups[first].members;
        members.insert(members.end(), job.ids.begin(), job.ids.end());
        update(groups[first], points, ctx);
        return;
    }
    // Eq. (3). Freeze the statistics during assignment so the metric is
    // independent of the order in which the unclaimed particles arrive.
    for (auto id : job.ids) {
        auto const &p = points[id];
        auto nearest = first;
        double best = std::numeric_limits<double>::infinity();
        for (auto i = first; i < groups.size(); ++i) {
            auto const &seed = groups[i];
            double const d2 = distance2(p.x, seed.center) / (seed.rDyn * seed.rDyn) +
                distance2(p.v, seed.core) / seed.sigmaV2;
            if (d2 < best) {
                best = d2;
                nearest = i;
            }
        }
        groups[nearest].members.push_back(id);
    }
    for (auto i = first; i < groups.size(); ++i)
        update(groups[i], points, ctx);
}

}    // namespace

std::vector<Seed> seeds(Points points, Context const &ctx) {
    if (points.size() < minGroup)
        return {};
    if (points.size() > std::numeric_limits<Index>::max())
        throw std::length_error("ROCKSTAR phase-space group too large");
    Members order(points.size());
    std::iota(order.begin(), order.end(), Index{});
    std::vector<Seed> groups;
    std::vector<Job> jobs{{std::span(order)}};
    while (!jobs.empty()) {
        auto const job = jobs.back();
        jobs.pop_back();
        if (job.firstSeed != none) {
            assign(groups, job, points, ctx);
            continue;
        }
        if (job.ids.size() > minGroup) {
            auto const parent = jobs.size();
            jobs.push_back({{}, groups.size()});
            auto const remaining = refine(points, job.ids, jobs);
            if (jobs.size() > parent + 1) {
                jobs[parent].ids = remaining;
                continue;
            }
            jobs.pop_back();
        }
        auto &seed = groups.emplace_back();
        seed.members.assign(job.ids.begin(), job.ids.end());
        update(seed, points, ctx);
    }
    return groups;
}

}    // namespace rockstar::detail
