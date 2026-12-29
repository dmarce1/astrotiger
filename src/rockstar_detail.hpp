#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

#include "rockstar.hpp"

namespace rockstar::detail {

using Index = std::uint32_t;
using Members = std::vector<Index>;
inline constexpr int minGroup = 10;

struct Point {
    Vector x, v;    // Unwrapped comoving, peculiar.
    std::size_t id;
    std::size_t previousHalo = none, previousHost = none;
};
using Points = std::span<Point const>;

struct Context {
    double a, gm, softening;    // G times one mass, comoving support radius.
    double mass, virialDensity, referenceDensity;    // One mass, then comoving NUMBER densities.
};

struct Seed {
    Members members;    // Exclusive indices into Points.
    Vector center{}, bulk{}, core{};
    double sigmaX2 = 0, sigmaV2 = 0, rDyn = 0, rVir = 0;
    double uncertainty = std::numeric_limits<double>::max();
    int parent = -1;
};

// All operations below act on a single unwrapped spatial FOF group.
Vector coreVelocity(Points points, std::span<Index const> members, Vector const &center, double radius);
void updateCenter(Seed &seed, Points points);
void update(Seed &seed, Points points, Context const &context);
std::vector<Seed> seeds(Points points, Context const &context);
std::vector<double> potentials(Points points, std::span<Index const> members, Context const &context);

// Each surviving seed corresponds to one halo. Halo::host indexes the returned
// vector, and particle membership in the seeds remains exclusive.
std::vector<Halo> finalize(std::vector<Seed> &groups, Points points, Context const &context);

}    // namespace rockstar::detail
