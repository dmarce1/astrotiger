// Adapted from CosmicTiger src/analysis/rockstar_catalogue.cpp.
// Copyright (C) 2026 Dominic C. Marcello. Boost Software License 1.0 (LICENSE_1_0.txt).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

#include "rockstar_detail.hpp"
#include "rockstar_properties.hpp"

namespace rockstar::detail {
namespace {

using Indices = std::span<Index const>;
using Groups = std::vector<Seed>;

double distance2(Vector const &a, Vector const &b) {
    double const x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return x * x + y * y + z * z;
}

Vector meanVelocity(Points points, Indices indices) {
    auto const &origin = points[indices.front()].v;
    Vector result{};
    for (Index id : indices) {
        for (int d = 0; d < 3; ++d)
            result[d] += points[id].v[d] - origin[d];
    }
    for (int d = 0; d < 3; ++d)
        result[d] = origin[d] + result[d] / indices.size();
    return result;
}

// Behroozi, Wechsler & Wu (2013), section III.4. Associate the current core
// with the most frequent previous halo within 0.1 Rvir. Break ties by ID.
struct Previous {
    std::size_t halo = none, host = none;
};

Previous previousCore(Seed const &seed, Points points) {
    std::unordered_map<std::size_t, std::size_t> counts;
    Previous result;
    std::size_t most = 0;
    double nearest = std::numeric_limits<double>::max();
    double const aperture = 0.01 * seed.rVir * seed.rVir;
    for (Index id : seed.members) {
        auto const &p = points[id];
        if (p.previousHalo == none)
            continue;
        double const r2 = distance2(p.x, seed.center);
        if (r2 <= aperture) {
            auto const count = ++counts[p.previousHalo];
            if (count > most || (count == most && p.previousHalo < result.halo)) {
                most = count;
                result = {p.previousHalo, p.previousHost};
            }
        } else if (!most && r2 < nearest) {
            nearest = r2;
            result = {p.previousHalo, p.previousHost};
        }
    }
    return result;
}

void internalHierarchy(Groups &groups, Points points) {
    if (groups.size() == 1) {
        groups.front().parent = -1;
        return;
    }
    std::vector<Previous> previous;
    previous.reserve(groups.size());
    for (std::size_t i = 0; i < groups.size(); ++i) {
        auto &seed = groups[i];
        seed.parent = -1;
        double closest = std::numeric_limits<double>::max();
        for (std::size_t j = 0; j < groups.size(); ++j) {
            auto const &host = groups[j];
            if (host.members.size() < seed.members.size() ||
                (host.members.size() == seed.members.size() && j >= i))
                continue;
            // Eq. (3) uses the larger candidate's scales.
            double const d2 = distance2(seed.center, host.center) /
                    std::max(1.e-30, host.rDyn * host.rDyn) +
                distance2(seed.core, host.core) / std::max(1.e-30, host.sigmaV2);
            if (d2 < closest) {
                seed.parent = static_cast<int>(j);
                closest = d2;
            }
        }
        previous.push_back(previousCore(seed, points));
    }
    // Core histories can preserve a prior host when exclusive counts cross.
    for (std::size_t i = 0; i < groups.size(); ++i) {
        int const parent = groups[i].parent;
        if (parent >= 0 && previous[i].halo != none &&
            previous[parent].host == previous[i].halo && previous[parent].halo != previous[i].halo) {
            groups[i].parent = groups[parent].parent;
            groups[parent].parent = static_cast<int>(i);
        }
    }
}

// A subtree is a contiguous range of the preorder and of the corresponding
// particle indices. Freeze only indices, once per FOF group. The reverse order
// visits children before their parent even after a temporal host swap.
struct Tree {
    struct Range {
        std::size_t first, end, limit;
    };
    std::vector<int> order;
    std::vector<Range> range;
    Members members;
    Indices all;

    explicit Tree(Groups const &groups) : range(groups.size()) {
        if (groups.size() == 1) {
            order.push_back(0);
            all = groups.front().members;
            range[0] = {0, all.size(), 1};
            return;
        }
        auto const n = groups.size();
        std::vector<int> child(n + 1, -1), next(n);
        std::size_t size = 0;
        // Child list slot 0 represents the forest, slot i+1 represents seed i.
        for (std::size_t i = 0; i < n; ++i) {
            next[i] = std::exchange(child[groups[i].parent + 1], static_cast<int>(i));
            size += groups[i].members.size();
        }
        members.reserve(size);
        order.reserve(n);
        int i = child[0];
        while (i >= 0) {
            auto const &ids = groups[i].members;
            order.push_back(i);
            range[i] = {members.size(), members.size() + ids.size(), order.size()};
            members.insert(members.end(), ids.begin(), ids.end());
            if (child[i + 1] >= 0) {
                i = child[i + 1];
            } else {
                while (i >= 0 && next[i] < 0)
                    i = groups[i].parent;
                if (i >= 0)
                    i = next[i];
            }
        }
        all = members;
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            int const parent = groups[*it].parent;
            if (parent >= 0) {
                auto &r = range[parent];
                r.end = std::max(r.end, range[*it].end);
                r.limit = std::max(r.limit, range[*it].limit);
            }
        }
    }

    Indices inclusive(std::size_t i) const {
        auto const &r = range[i];
        return all.subspan(r.first, r.end - r.first);
    }
};

// Reconnect surviving descendants to the closest surviving ancestor. During
// SO pruning, a missing entry still contributes its exclusive bound particles
// to that ancestor. During unbinding rejected particles have already moved.
void compact(Groups &groups, std::vector<bool> const &keep) {
    std::vector<int> map(groups.size(), -1);
    int retained = 0;
    for (std::size_t i = 0; i < groups.size(); ++i) {
        if (keep[i])
            map[i] = retained++;
    }
    for (std::size_t i = 0; i < groups.size(); ++i) {
        int parent = groups[i].parent;
        while (parent >= 0 && !keep[parent])
            parent = groups[parent].parent;
        if (keep[i]) {
            groups[i].parent = parent < 0 ? -1 : map[parent];
        } else if (parent >= 0) {
            auto const &ids = groups[i].members;
            auto &dest = groups[parent].members;
            dest.insert(dest.end(), ids.begin(), ids.end());
        }
    }
    for (std::size_t i = 0; i < groups.size(); ++i) {
        if (keep[i] && std::size_t(map[i]) != i)
            groups[map[i]] = std::move(groups[i]);
    }
    groups.resize(retained);
}

// Section III.5.3. Use the original inclusive source set and bulk velocity
// throughout the single pass. Evaluate each binding system only as it becomes
// needed, so one per-particle mask suffices even in a deep hierarchy.
void unbind(Groups &groups, Points points, Context const &context) {
    Tree const tree(groups);
    std::vector<int> system(groups.size());
    for (int i : tree.order) {
        system[i] = i;
        int const parent = groups[i].parent;
        if (parent >= 0) {
            auto const a = groups[i].members.size(), b = groups[parent].members.size();
            if (3 * std::min(a, b) >= std::max(a, b))
                system[i] = system[parent];
        }
    }
    std::vector<bool> bound(points.size()), keep(groups.size());
    for (std::size_t pos = tree.order.size(); pos-- > 0;) {
        int const root = tree.order[pos];
        if (system[root] != root)
            continue;
        auto const ids = tree.inclusive(root);
        auto const velocity = meanVelocity(points, ids);
        auto const phi = potentials(points, ids, context);
        for (std::size_t j = 0; j < ids.size(); ++j)
            bound[ids[j]] = 0.5 * distance2(points[ids[j]].v, velocity) + phi[j] <= 0;

        // Major mergers share the test but keep separate particle ownership.
        for (std::size_t k = tree.range[root].limit; k-- > pos;) {
            int const i = tree.order[k];
            if (system[i] != root)
                continue;
            auto &seed = groups[i];
            auto &members = seed.members;
            auto const original = members.size();
            std::size_t n = 0;
            for (Index id : members) {
                if (bound[id])
                    members[n++] = id;
                else if (seed.parent >= 0)
                    groups[seed.parent].members.push_back(id);
            }
            members.resize(n);
            keep[i] = n >= minGroup && n * 2 >= original;
            if (!keep[i]) {
                if (seed.parent >= 0) {
                    auto &dest = groups[seed.parent].members;
                    dest.insert(dest.end(), members.begin(), members.end());
                }
                members.clear();
            }
        }
    }
    compact(groups, keep);
}

// Eq. (11). Shapes exclude substructure even when the mass includes it.
Shape shape(Points points, Seed const &seed, double radius) {
    Matrix3 tensor{};
    std::size_t n = 0;
    for (Index id : seed.members) {
        auto const &x = points[id].x;
        if (std::sqrt(distance2(x, seed.center)) > radius)
            continue;
        ++n;
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k <= j; ++k)
                tensor[j][k] += (x[j] - seed.center[j]) * (x[k] - seed.center[k]);
        }
    }
    if (!n)
        return {};
    for (int j = 0; j < 3; ++j) {
        tensor[j][j] /= n;
        for (int k = 0; k < j; ++k)
            tensor[k][j] = tensor[j][k] = tensor[j][k] / n;
    }
    auto const eigen = symmetricEigenpairs(tensor);
    if (!(eigen.values[0] > 0))
        return {};
    Shape result;
    result.bToA = std::sqrt(std::max(0., eigen.values[1] / eigen.values[0]));
    result.cToA = std::sqrt(std::max(0., eigen.values[2] / eigen.values[0]));
    for (int d = 0; d < 3; ++d)
        result.axis[d] = std::sqrt(eigen.values[0]) * eigen.vectors[0][d];
    return result;
}

// Use freshly computed potentials for the final virial aperture. The one-half
// in U counts each pair once. Positions are comoving and velocities peculiar.
void dynamics(Halo &h, Points points, Indices ids, Context const &c) {
    auto const phi = potentials(points, ids, c);
    h.bulk = meanVelocity(points, ids);
    Vector offset{}, angular{};
    double speed2 = 0, potential = 0, x2 = 0, v2 = 0;
    for (std::size_t j = 0; j < ids.size(); ++j) {
        auto const &p = points[ids[j]];
        potential += phi[j];
        x2 += distance2(p.x, h.center);
        v2 += distance2(p.v, h.core);
        speed2 += distance2(p.v, h.bulk);
        Vector dx, dv;
        for (int d = 0; d < 3; ++d) {
            dx[d] = p.x[d] - h.center[d];
            dv[d] = p.v[d] - h.bulk[d];
            offset[d] += dx[d];
        }
        angular[0] += dx[1] * dv[2] - dx[2] * dv[1];
        angular[1] += dx[2] * dv[0] - dx[0] * dv[2];
        angular[2] += dx[0] * dv[1] - dx[1] * dv[0];
    }
    double const n = ids.size();
    h.kinetic = 0.5 * c.mass * speed2;
    h.potential = 0.5 * c.mass * potential;
    h.sigmaX = std::sqrt(x2 / n);
    h.sigmaV = std::sqrt(v2 / n);
    h.sigmaBulk = std::sqrt(speed2 / n);
    h.xOffset = std::sqrt(distance2(offset, {})) / n;
    h.vOffset = std::sqrt(distance2(h.bulk, h.core));
    for (int d = 0; d < 3; ++d)
        h.angularMomentum[d] = c.mass * c.a * angular[d];
    // Eqs. (9)-(10), using sums in units of a single particle mass.
    double const j = c.a * std::sqrt(distance2(angular, {}));
    h.spin = j * std::sqrt(0.5 * std::abs(speed2 + potential)) / (c.gm * n * n * std::sqrt(n));
    h.spinBullock = j / (n * std::sqrt(2 * c.gm * n * c.a * h.rVir));
}

void measure(Halo &h, Seed const &seed, Points points, Indices ids, Context const &c,
    SphericalOverdensity virial, std::vector<double> &radii) {
    h.count = seed.members.size();
    h.system = ids.size() > h.count;
    h.center = seed.center;
    h.rVir = virial.radius;
    h.mVir = c.mass * virial.count;
    h.core = coreVelocity(points, seed.members, h.center, h.rVir);
    auto const so500 = sphericalOverdensity(radii, 500 * c.referenceDensity);
    h.m500 = c.mass * so500.count;
    h.m200 = c.mass * sphericalOverdensity(radii, 200 * c.referenceDensity).count;
    h.m2500 = c.mass * sphericalOverdensity(radii, 2500 * c.referenceDensity).count;
    h.shape = shape(points, seed, h.rVir);
    h.shape500 = shape(points, seed, so500.radius);

    // Retain complete shells inside Rvir, including all coincident particles
    // in an enclosed count. The origin itself has no defined circular speed.
    radii.resize(virial.count);
    h.rMax = radii.back();
    double maxSquared = 0;
    for (std::size_t j = 0; j < radii.size();) {
        double const radius = radii[j];
        do {
            ++j;
        } while (j < radii.size() && radii[j] == radius);
        if (radius > 0) {
            double const speed2 = c.gm * j / (c.a * radius);
            if (speed2 > maxSquared) {
                maxSquared = speed2;
                h.rVMax = radius;
            }
        }
    }
    h.vMax = std::sqrt(maxSquared);
    h.rs = nfwFit(radii).scaleRadius;
    h.rkly = klypinScaleRadius(h.vMax, c.a * h.rVir, c.gm * virial.count) / c.a;

    Members inside;
    if (virial.count != ids.size()) {
        inside.reserve(virial.count);
        for (Index id : ids) {
            if (std::sqrt(distance2(points[id].x, h.center)) <= h.rVir)
                inside.push_back(id);
        }
        ids = inside;
    }
    dynamics(h, points, ids, c);
}

// The geometric catalogue parent is independent of the binding hierarchy.
void assignHosts(std::vector<Halo> &halos) {
    for (auto &h : halos) {
        double closest = std::numeric_limits<double>::max();
        for (std::size_t j = 0; j < halos.size(); ++j) {
            auto const &host = halos[j];
            if (host.mVir <= h.mVir)
                continue;
            double const d2 = distance2(h.center, host.center);
            if (d2 < host.rVir * host.rVir && d2 < closest) {
                h.host = j;
                closest = d2;
            }
        }
    }
}

}    // namespace

std::vector<Halo> finalize(Groups &groups, Points points, Context const &context) {
    std::erase_if(groups, [](Seed const &seed) { return seed.members.empty(); });
    if (groups.empty())
        return {};
    internalHierarchy(groups, points);
    unbind(groups, points, context);

    // Reject undersized apertures, donate to the nearest retained ancestor
    // and repeat. Donations can improve a center and change the SO crossing.
    std::vector<double> radii;
    while (!groups.empty()) {
        Tree const tree(groups);
        std::vector<bool> keep(groups.size());
        std::vector<Halo> halos(groups.size());
        bool removed = false;
        for (std::size_t i = 0; i < groups.size(); ++i) {
            auto &seed = groups[i];
            updateCenter(seed, points);
            auto const ids = tree.inclusive(i);
            radii.clear();
            radii.reserve(ids.size());
            for (Index id : ids)
                radii.push_back(std::sqrt(distance2(points[id].x, seed.center)));
            std::sort(radii.begin(), radii.end());
            auto const virial = sphericalOverdensity(radii, context.virialDensity);
            keep[i] = virial.count >= minGroup;
            removed |= !keep[i];
            if (!removed)
                measure(halos[i], seed, points, ids, context, virial, radii);
        }
        if (!removed) {
            assignHosts(halos);
            return halos;
        }
        compact(groups, keep);
    }
    return {};
}

}    // namespace rockstar::detail
