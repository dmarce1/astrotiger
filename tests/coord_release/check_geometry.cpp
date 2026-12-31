// Independent integral checks for the analytic map and the integer mortar plan.
// Build separately with the geometry and forest include directories on the path.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "coord/forest_geometry.hpp"

namespace {

using coord::Bounds;
using coord::FacePoint;
using coord::Point;
using coord::Root;
namespace forest = coord::forest;
constexpr long double pi = std::numbers::pi_v<long double>;
constexpr double a = 0.5, radius = 2., zMin = -0.75, zMax = 1.5;

void require(bool condition, char const *message) {
    if (!condition) throw std::runtime_error(message);
}

// Independent composite Gauss-Legendre integration. No DG or chart tables.
template <int D>
void integrate(auto const &visit) {
    constexpr double nodes[]{0.1834346424956498, 0.5255324099163290,
        0.7966664774136267, 0.9602898564975363};
    constexpr double weights[]{0.3626837833783620, 0.3137066458778873,
        0.2223810344533745, 0.1012285362903763};
    constexpr int panels = 8;
    Point<D> u{};
    auto const sweep = [&](auto const &self, int axis, long double weight) -> void {
        if (axis < 0) return visit(u, weight);
        for (int panel = 0; panel < panels; ++panel) {
            for (int k = 0; k < 4; ++k) {
                for (int sign : {-1, 1}) {
                    u[axis] = (2 * panel + 1 + sign * nodes[k]) / panels - 1.;
                    self(self, axis - 1, weight * weights[k] / panels);
                }
            }
        }
    };
    sweep(sweep, D - 1, 1.L);
}

struct Integral {
    long double sum = 0, magnitude = 0;

    void add(long double value) {
        sum += value;
        magnitude += std::abs(value);
    }

    bool matches(long double exact, long double scale) const {
        long double const tolerance = 256 * std::numeric_limits<double>::epsilon()
            * std::max({magnitude, std::abs(exact), scale});
        return std::isfinite(magnitude) && std::abs(sum - exact) <= tolerance;
    }

    void check(long double exact, long double scale, char const *name) const {
        if (!matches(exact, scale)) {
            std::fprintf(stderr, "%s got %.18Lg expected %.18Lg abs sum %.18Lg\n",
                name, sum, exact, magnitude);
            throw std::runtime_error("incorrect integral");
        }
    }
};

template <int D>
struct Surface {
    Integral area;
    Integral normal[D], first[D], flux[D][D];

    void add(FacePoint<D> const &p, long double weight) {
        long double const measure = p.measure() * weight;
        area.add(measure);
        for (int i = 0; i < D; ++i) {
            normal[i].add(p.area[i] * weight);
            first[i].add(p.x[i] * measure);
            for (int j = 0; j < D; ++j)
                flux[i][j].add(p.x[i] * weight * p.area[j]);
        }
    }
};

// The two sides of the divergence theorem are checked separately against
// the physical volume. A common error in J and all area vectors must fail.
template <int D>
void checkCell(Root<D> const &root, Bounds<D> const &bounds, long double volume,
    long double length, long double outerArea = 0) {
    Integral mass;
    integrate<D>([&](auto const &t, long double w) {
        double const jacobian = coord::evaluate(root, bounds, t).J;
        require(jacobian > 0, "nonpositive Jacobian");
        mass.add(w * jacobian);
    });
    mass.check(volume, volume, "volume");
    Surface<D> boundary{};
    Integral outer;
    for (int face = 0; face < 2 * D; ++face) {
        integrate<D - 1>([&](auto const &u, long double w) {
            auto const p = coord::facePoint(root, bounds, face, u);
            boundary.add(p, w);
            if (face == 1) outer.add(w * p.measure());
        });
    }
    if (outerArea > 0) outer.check(outerArea, outerArea, "outer surface");
    for (int i = 0; i < D; ++i) {
        boundary.normal[i].check(0, boundary.area.sum, "constant flux");
        for (int j = 0; j < D; ++j)
            boundary.flux[i][j].check(i == j ? volume : 0, length * boundary.area.sum,
                "linear flux");
    }
}

void checkCharts() {
    checkCell(Root<1>::stretch(0, -3., 2., .125), {}, 5, 3, 1);
    checkCell(Root<3>::affine(0, {-3., 2., 1.}, {1., 5., 3.}), {}, 24, 5, 6);
    // x = u + .05 sin(2 pi u) sin(2 pi v) over [0,1/4] x [0,1/2].
    checkCell(Root<2>::warp(0), {{-1., -1.}, {-.5, 0.}}, .125L + .05L / pi, 1);
    checkCell(Root<2>::annulus(0, a, radius), {}, pi * (radius * radius - a * a),
        radius, 2 * pi * radius);
    constexpr double height = zMax - zMin;
    checkCell(Root<3>::annulus(0, a, radius, zMin, zMax), {},
        height * pi * (radius * radius - a * a), radius, height * 2 * pi * radius);
    long double const disk = pi * radius * radius, square = 4 * a * a;
    for (unsigned id = 0; id <= 4; ++id) {
        long double const area = id ? (disk - square) / 4 : square;
        long double const arc = id ? pi * radius / 2 : 2 * a;
        checkCell(Root<2>::disk(id, a, radius), {}, area, radius, arc);
        checkCell(Root<3>::cylinder(id, a, radius, zMin, zMax), {}, height * area,
            radius, height * arc);
    }
    long double const ball = 4 * disk * radius / 3, cube = 8 * a * a * a;
    for (unsigned id = 0; id <= 6; ++id) {
        checkCell(Root<3>::ball(id, a, radius), {}, id ? (ball - cube) / 6 : cube,
            radius, id ? 4 * disk / 6 : square);
        if (id) checkCell(Root<3>::shell(id, radius, 3., id), {}, (36 * pi - ball) / 6,
            3, 6 * pi);
    }
}

template <int D>
std::array<Surface<D>, 2> sides(forest::Mortar<D> const &m,
    std::vector<forest::Leaf<D>> const &leaves, Root<D> const &owner, Root<D> const &peer) {
    std::array<Surface<D>, 2> result{};
    integrate<D - 1>([&](auto const &u, long double w) {
        auto const p = forest::ownerPoint(m, leaves[m.owner], owner, u);
        auto const q = forest::peerPoint(m, leaves[m.peer], peer, u);
        for (int d = 0; d < D; ++d) {
            require(std::abs(p.x[d] - q.x[d]) <= 64 * std::numeric_limits<double>::epsilon()
                * radius, "different mortar positions");
            require(std::abs(p.area[d] + q.area[d]) <= 64 * std::numeric_limits<double>::epsilon()
                * p.measure(), "inconsistent mortar normals");
        }
        result[0].add(p, w);
        result[1].add(q, w);
    });
    return result;
}

void checkArc(int split) {
    // r = 1.25, theta in [0,pi]. Refine the inner or outer neighbor.
    auto const root = Root<2>::annulus(0, a, radius);
    std::vector<forest::Leaf<2>> leaves;
    for (auto const &leaf : forest::uniform<2>(std::array{1})) {
        if (leaf.lower[1] == 0 && leaf.lower[0] == split) {
            for (int child = 0; child < 4; ++child) leaves.push_back(leaf.child(child));
        } else leaves.push_back(leaf);
    }
    constexpr double r = (a + radius) / 2;
    int seen = 0;
    forest::plan(forest::polar<2>(), leaves, [&](forest::Mortar<2> const &m) {
        auto const &leaf = leaves[m.owner];
        if (leaf.level != 1 || leaf.lower[1] != 0 || m.ownerFace > 1) return;
        bool const inner = split != 0;
        require(leaf.lower[0] == int(!inner) && m.ownerFace == int(inner), "wrong radial owner");
        require(m.tile == (split < 0 ? -1 : seen), "wrong arc tile");
        ++seen;
        long double const angle = split < 0 ? pi : pi / 2;
        int const x = m.tile < 0 ? 0 : (m.tile ? -1 : 1), y = m.tile < 0 ? 2 : 1;
        int sign = inner ? 1 : -1;
        auto const pair = sides(m, leaves, root, root);
        for (auto const &side : pair) {
            side.area.check(r * angle, r, "arc length");
            side.normal[0].check(sign * r * x, r, "arc normal x");
            side.normal[1].check(sign * r * y, r, "arc normal y");
            side.first[0].check(r * r * x, r * r, "arc centroid x");
            side.first[1].check(r * r * y, r * r, "arc centroid y");
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j)
                    side.flux[i][j].check(sign * r * r * (i == j ? angle : x) / 2,
                        r * r, "arc linear flux");
            sign = -sign;
        }
    }, [](auto, auto) {});
    require(seen == (split < 0 ? 1 : 2), "missing arc tile");
}

// Core +Y meets wedge 3. Its first tangent runs along -X on the wedge.
void checkSquare(int split) {
    std::array<int, 7> levels{};
    if (split >= 0) levels[split] = 1;
    auto const leaves = forest::uniform<3>(levels);
    int seen = 0;
    forest::plan(forest::coreWedges<3>(), leaves, [&](forest::Mortar<3> const &m) {
        auto const i = leaves[m.owner].root, j = leaves[m.peer].root;
        if (!((i == 0 && j == 3) || (i == 3 && j == 0))) return;
        require(i == (split == 0 ? 3u : 0u), "wrong square owner");
        require(m.tile == (split < 0 ? -1 : seen), "wrong square tile");
        ++seen;
        auto const pair = sides(m, leaves, Root<3>::ball(i, a, radius), Root<3>::ball(j, a, radius));
        int sign = i == 0 ? 1 : -1;
        double const area = a * a * (split < 0 ? 4 : 1);
        Point<3> const center{split < 0 ? 0. : sign * (m.tile & 1 ? a : -a) / 2,
            a, split < 0 ? 0. : (m.tile & 2 ? a : -a) / 2};
        for (auto const &side : pair) {
            side.area.check(area, area, "square area");
            for (int k = 0; k < 3; ++k) {
                side.normal[k].check(k == 1 ? sign * area : 0., area, "square normal");
                side.first[k].check(area * center[k], area * a, "square first moment");
                side.flux[k][1].check(sign * area * center[k], area * a, "square linear flux");
            }
            sign = -sign;
        }
    }, [](auto, auto) {});
    require(seen == (split < 0 ? 1 : 4), "missing square tile");
}

}    // namespace

int main() {
    try {
        checkCharts();
        for (int split : {-1, 0, 1}) checkArc(split);
        for (int split : {-1, 0, 3}) checkSquare(split);
        std::puts("PASS analytic chart integrals and 1:1 / 2:1 arc and square moments");
    } catch (std::exception const &error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
}
