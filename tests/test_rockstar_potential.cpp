#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "rockstar_detail.hpp"

namespace {

using namespace rockstar::detail;

constexpr Context context{.a = 0.375, .gm = 1.5, .softening = 0.125,
    .mass = 0.5, .virialDensity = 0, .referenceDensity = 0};

// Independent direct sum of the enclosed mass / r and exterior shells
// for a normalized density proportional to (1 - q^2)^2.
double pairPotential(rockstar::Vector const &x, rockstar::Vector const &y) {
    double const r = std::hypot(x[0] - y[0], x[1] - y[1], x[2] - y[2]);
    double const q = r / context.softening;
    if (q >= 1)
        return 1 / r;
    double const z = q * q;
    double const interior = z / 3 - 2 * z * z / 5 + z * z * z / 7;
    double const exterior = (1 - z) * (1 - z) * (1 - z) / 6;
    return (interior + exterior) * (105.0 / 8) / context.softening;
}

void check(char const *name, Points points, Members const &members, double tolerance) {
    auto const phi = potentials(points, members, context);
    if (phi.size() != members.size())
        throw std::runtime_error("Wrong Rockstar potential count");
    for (std::size_t i = 0; i < phi.size(); ++i) {
        double sum = 0;
        for (std::size_t j = 0; j < members.size(); ++j)
            if (i != j)
                sum += pairPotential(points[members[i]].x, points[members[j]].x);
        double const expected = -context.gm / context.a * sum;
        if (!(std::abs(phi[i] - expected) <= tolerance * std::abs(expected)))
            throw std::runtime_error(std::string(name) + " potential mismatch at member " +
                std::to_string(i) + ", got " + std::to_string(phi[i]) + ", expected " +
                std::to_string(expected));
    }
}

}    // namespace

int main() {
    std::vector<Point> points(685);
    for (std::size_t i = 0; i < points.size(); ++i)
        points[i].id = 100 + i;
    check("empty", points, {}, 0);
    check("self", points, {3}, 0);
    points[1].x[0] = 0.5 * context.softening;
    points[2].x[0] = context.softening;
    points[3].x[0] = 2 * context.softening;
    check("kernel and support", points, {2, 4, 0, 1, 3}, 2e-15);

    // A noncontiguous permutation verifies both the source selection and the
    // mapping back to the original order after the tree partitions its indices.
    std::mt19937 random(176119);
    Members members(points.size() - 4);
    std::iota(members.begin(), members.end(), Index{4});
    std::shuffle(members.begin(), members.end(), random);
    members.resize(641);
    check("coincident", points, members, 1e-13);
    std::uniform_real_distribution<double> coordinate(-0.25, 0.25);
    for (auto &point : points)
        for (auto &x : point.x)
            x = coordinate(random) * context.softening;
    check("overlapping support", points, members, 1e-13);
    for (auto &point : points)
        for (auto &x : point.x)
            x *= 128;
    check("extended", points, members, 0.04);
    for (auto &point : points) {
        point.x[1] *= 1e-4;
        point.x[2] *= 1e-4;
    }
    check("filament", points, members, 0.04);
}
