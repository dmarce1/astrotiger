// Adapted from CosmicTiger tests/rockstar.cpp and tests/rockstar_properties.cpp.
// Copyright (C) 2026 Dominic C. Marcello. Boost Software License 1.0 (LICENSE_1_0.txt).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "rockstar_detail.hpp"
#include "rockstar_properties.hpp"

namespace {

using namespace rockstar;
using namespace rockstar::detail;

constexpr Context context{.a = 0.5, .gm = 3, .softening = 0.001, .mass = 2,
    .virialDensity = 3.e8, .referenceDensity = 1.e6};

void require(bool condition, char const *message) {
    if (!condition)
        throw std::runtime_error(message);
}

void close(double actual, double expected, char const *message) {
    require(std::abs(actual - expected) <= 2.e-12 * std::max(1., std::abs(expected)), message);
}

struct Fixture {
    std::vector<Point> points;
    std::vector<Seed> groups;

    void add(int count, double center, double radius = 0.0001) {
        auto &seed = groups.emplace_back();
        seed.center = {center, 0., 0.};
        seed.uncertainty = 0;
        for (int i = 0; i < count; ++i) {
            Point p{seed.center, {}, points.size()};
            p.x[(i / 2) % 3] += i % 2 ? -radius : radius;
            seed.members.push_back(static_cast<Index>(points.size()));
            points.push_back(p);
        }
    }

    std::vector<Halo> run(Context c = context) {
        for (auto &group : groups)
            update(group, points, c);
        return finalize(groups, points, c);
    }
};

void thresholds() {
    auto const eds = haloDensityThresholds(0.1, 1., 0., 0., 0.);
    close(eds.virialMeanMatter, 18 * std::numbers::pi * std::numbers::pi, "Einstein-de Sitter");
    auto const flat = haloDensityThresholds(1., 0.3, 0., 0.7, 0.);
    close(flat.virialMeanMatter, 337.14293073202816, "flat Bryan-Norman overdensity");
    close(flat.soReferenceMeanMatter, 1 / 0.3, "critical-density reference");
    auto const open = haloDensityThresholds(1., 0.3, 0., 0., 0.7);
    close(open.virialMeanMatter, (eds.virialMeanMatter - 42 - 15.68) / 0.3, "open overdensity");
    auto const closed = haloDensityThresholds(2., 2., 0., 0., -1.);
    close(closed.virialMeanMatter, 200., "turnaround overdensity");
    close(closed.soReferenceMeanMatter, 1., "turnaround reference");

    auto const so = sphericalOverdensity({0.1, 1.4, 1.4, 1.4, 10.}, 3 / (4 * std::numbers::pi));
    require(so.count == 4, "outermost SO crossing must keep a complete tied shell");
    close(so.radius, std::cbrt(4.), "SO density at outermost crossing");
}

void shells() {
    Fixture f;
    f.add(48, 0);
    for (int i = 0; i < 48; ++i) {
        auto &p = f.points[i];
        double const radius = i < 12 ? 0.0008 : i < 24 ? 0.0021 : i < 36 ? 0.0028 : 0.02;
        p.x[(i / 2) % 3] = i % 2 ? -radius : radius;
        if (i >= 36)
            p.v[0] = 100;
    }
    auto const halos = f.run();
    require(halos.size() == 1 && halos[0].count == 48, "retain exterior bound shell tags");
    auto const &h = halos[0];
    close(h.mVir, 36 * context.mass, "virial mass");
    close(h.m200, 36 * context.mass, "M200");
    close(h.m500, 24 * context.mass, "M500");
    close(h.m2500, 12 * context.mass, "M2500");
    close(h.rVir, std::cbrt(3 * 36 / (4 * std::numbers::pi * context.virialDensity)), "Rvir");
    close(h.bulk[0], 0., "exterior shell excluded from bulk velocity");
    close(h.kinetic, 0., "exterior shell excluded from energy");
    close(h.vMax, std::sqrt(context.gm * 12 / (context.a * 0.0008)), "epoch-scaled Vmax");
    close(h.rMax, 0.0028, "outer virial shell");
    close(h.rVMax, 0.0008, "radius at Vmax");
}

// Analytic central potential of distinct coincident particles, excluding self.
double depth(int n) {
    return (n - 1) * context.gm * 35 / (16 * context.softening * context.a);
}

void frozenBinding() {
    for (int kept : {10, 12}) {
        Fixture f;
        f.add(24, 0, 0);
        double const escape = std::sqrt(2 * depth(24));
        for (int i = 0; i < 24; ++i)
            f.points[i].v[0] = (i % 2 ? -escape : escape) * (i < kept ? 0.95 : 1.1);
        auto const h = f.run();
        if (kept == 10) {
            require(h.empty(), "fewer than half bound must fail");
        } else {
            require(h.size() == 1 && h[0].count == 12, "exactly half retained in one pass");
            close(h[0].kinetic, 12 * context.mass * depth(24) * 0.95 * 0.95, "final kinetic");
            close(h[0].potential, -6 * context.mass * depth(12), "recomputed pair energy");
        }
    }
}

void hierarchy() {
    Fixture f;
    f.add(36, 0.);
    f.add(18, 0.02);
    f.add(12, 0.019);
    auto const h = f.run();
    require(h.size() == 3 && f.groups[1].parent == 0 && f.groups[2].parent == 1,
        "nearest larger phase-space ancestor");
    require(h[1].host == none && h[2].host == 1, "geometric hosts differ from internal parents");
    close(h[0].mVir, context.mass * 36, "distant internal children outside aperture");
    close(h[1].mVir, context.mass * 30, "inclusive substructure mass");
    require(h[1].system && !h[2].system, "inclusive system flag");
    close(h[1].shape.cToA, 1., "shape excludes internal children");

    Fixture prior;
    prior.add(30, 0.);
    prior.add(40, 0.0004);
    for (auto &p : prior.points) {
        p.previousHalo = p.id < 30 ? 100 : 200;
        p.previousHost = p.id < 30 ? none : 100;
    }
    auto const kept = prior.run();
    require(kept.size() == 2 && prior.groups[0].parent == -1 && prior.groups[1].parent == 0,
        "core history preserves previous host");
    require(kept[1].host == 0 && kept[0].mVir == 70 * context.mass, "host after reversal");
}

void mergers() {
    for (int large : {36, 48}) {
        Fixture f;
        f.add(large, -0.000125, 0);
        f.add(12, 0.000125, 0);
        double const speed = std::sqrt(3 * depth(12));
        for (auto i : f.groups[1].members)
            f.points[i].v[0] = i % 2 ? speed : -speed;
        auto const h = f.run();
        if (large == 36)
            require(h.size() == 2 && h[1].count == 12, "combined binding at 1:3");
        else
            require(h.size() == 1 && h[0].count == 60, "recheck stripped child in host at 1:4");
    }
}

void prune() {
    Fixture f;
    f.add(100, 0.);
    f.add(12, 0.002);
    f.add(10, 0.001);
    for (auto &seed : f.groups)
        update(seed, f.points, context);
    // Stripped candidate with an old peak outside the retained host. The
    // grandchild still resolves independently and keeps its own particles.
    f.groups[1].center[0] = 0.02;
    f.groups[1].rDyn = 10;
    auto const h = finalize(f.groups, f.points, context);
    require(h.size() == 2 && h[0].count == 112 && h[1].count == 10,
        "SO donation moves only unresolved exclusive members");
    require(f.groups[1].parent == 0 && h[1].host == 0, "reconnect surviving grandchild");
    close(h[0].mVir, 122 * context.mass, "preserve inclusive mass through pruning");
}

void rotatedShape() {
    Fixture f;
    f.add(24, 0.);
    double const u = std::sqrt(0.5);
    Vector const radii{0.0006, 0.0004, 0.0002};
    for (int i = 0; i < 24; ++i) {
        auto &p = f.points[i];
        int const axis = (i / 2) % 3;
        double const r = radii[axis] * (i % 2 ? -1 : 1);
        p.x = axis == 0 ? Vector{u * r, u * r, 0} :
            axis == 1 ? Vector{-u * r, u * r, 0} : Vector{0, 0, r};
        p.v = {-p.x[1], p.x[0], 1.25};
    }
    auto const h = f.run();
    require(h.size() == 1, "rotating ellipsoid");
    close(h[0].shape.bToA, 2. / 3, "rotated b/a");
    close(h[0].shape500.cToA, 1. / 3, "rotated c/a");
    close(std::abs(h[0].shape.axis[0]), radii[0] / std::sqrt(6.), "major axis");
    close(h[0].angularMomentum[2],
        8 * context.a * context.mass * (radii[0] * radii[0] + radii[1] * radii[1]), "physical Jz");
    require(h[0].spin > 0 && h[0].spinBullock > 0, "both spin parameters");
}

void profiles() {
    constexpr int n = 1500;
    auto const mass = [](double x) { return std::log1p(x) - x / (1 + x); };
    std::vector<double> profile;
    profile.reserve(n);
    for (int i = 1; i <= n; ++i) {
        double lo = 0., hi = 10.;
        double const target = mass(10.) * (i - 0.5) / n;
        for (int k = 0; k < 50; ++k) {
            double const mid = (lo + hi) * 0.5;
            if (mass(mid) < target)
                lo = mid;
            else
                hi = mid;
        }
        profile.push_back((lo + hi) / 20.);
    }
    require(std::abs(nfwFit(profile).scaleRadius - 0.1) < 0.001, "NFW mass quantiles");
    require(nfwFit(std::vector<double>(100, 1.)).scaleRadius == 0, "unresolved profile");
    constexpr double peak = 2.1625815870646098;
    double const speed = std::sqrt(mass(peak) / peak * 10 / mass(10.));
    close(klypinScaleRadius(speed, 1., 1.), 0.1, "Klypin radius");
}

}    // namespace

int main() {
    thresholds();
    shells();
    frozenBinding();
    hierarchy();
    mergers();
    prune();
    rotatedShape();
    profiles();
}
