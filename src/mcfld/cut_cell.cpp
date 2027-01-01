#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "mcfld/cut_cell.hpp"
#include "volume_sampler.hpp"

namespace mcfld::cut_cell {
namespace {

    constexpr double geometricRoundoff = 16.0 * std::numeric_limits<double>::epsilon();

    template <class A, class B>
    auto dot(Vector3<A> const& a, Vector3<B> const& b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    template <class A, class B>
    auto cross(Vector3<A> const& a, Vector3<B> const& b) {
        using Product = decltype(a[0] * b[0]);
        return Vector3<Product>{
            a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    }

    Position difference(Position const& a, Position const& b) {
        return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    }

    template <class Q>
    Q norm(Vector3<Q> const& vector) {
        return units::hypot(vector[0], vector[1], vector[2]);
    }

    double norm(Vec3 const& vector) {
        return std::hypot(vector[0], vector[1], vector[2]);
    }

    Length scale(std::vector<Position> const& points) {
        if (points.empty()) {
            return {};
        }
        Position lower = points.front(), upper = points.front();
        for (auto const& point : points) {
            for (size_t axis = 0; axis < 3; ++axis) {
                lower[axis] = std::min(lower[axis], point[axis]);
                upper[axis] = std::max(upper[axis], point[axis]);
            }
        }
        return std::max({upper[0] - lower[0], upper[1] - lower[1], upper[2] - lower[2]});
    }

    std::vector<Position> allVertices(Polyhedron const& polyhedron) {
        std::vector<Position> points;
        for (auto const& face : polyhedron.faces) {
            points.insert(points.end(), face.vertices.begin(), face.vertices.end());
        }
        return points;
    }

    bool nearby(Position const& a, Position const& b, Length tolerance) {
        return abs(a[0] - b[0]) <= tolerance && abs(a[1] - b[1]) <= tolerance &&
            abs(a[2] - b[2]) <= tolerance;
    }

    void appendUnique(std::vector<Position>& points, Position const& point, Length tolerance) {
        if (std::none_of(points.begin(), points.end(),
                [&](auto const& previous) { return nearby(previous, point, tolerance); })) {
            points.push_back(point);
        }
    }

    Position average(std::vector<Position> const& points) {
        if (points.empty()) {
            throw std::invalid_argument("empty geometry has no reference point");
        }
        Position result = points.front();
        Position displacement{};
        for (auto const& point : points) {
            for (size_t axis = 0; axis < 3; ++axis) {
                displacement[axis] += point[axis] - result[axis];
            }
        }
        for (size_t axis = 0; axis < 3; ++axis) {
            result[axis] += displacement[axis] / static_cast<double>(points.size());
        }
        return result;
    }

    int classify(Length distance, Length tolerance) {
        return distance > tolerance ? 1 : (distance < -tolerance ? -1 : 0);
    }

    Position intersection(
        Position const& a, Position const& b, Length aDistance, Length bDistance) {
        // Adjacent faces traverse a shared edge in opposite directions. Computing
        // a+t*(b-a) from different endpoints can put their intersection one ulp
        // apart, opening the polyhedron. A later nearly parallel cut can amplify
        // that tiny discrepancy into a macroscopic gap. Choose the same endpoint
        // for either edge orientation, preferring the one nearer the cut plane.
        bool const reverse = abs(bDistance) < abs(aDistance) ||
            (abs(bDistance) == abs(aDistance) &&
                std::lexicographical_compare(b.begin(), b.end(), a.begin(), a.end()));
        Position const& start = reverse ? b : a;
        Position const& finish = reverse ? a : b;
        Length const startDistance = reverse ? bDistance : aDistance;
        Length const finishDistance = reverse ? aDistance : bDistance;
        double const fraction = startDistance / (startDistance - finishDistance);
        Position result;
        for (size_t axis = 0; axis < 3; ++axis) {
            result[axis] = make<Length>(
                std::fma(fraction, (finish[axis] - start[axis]).value(), start[axis].value()));
        }
        return result;
    }

    void clean(Polygon& polygon, Length tolerance) {
        std::vector<Position> unique;
        for (auto const& point : polygon.vertices) {
            appendUnique(unique, point, tolerance);
        }
        polygon.vertices = std::move(unique);
        bool changed = true;
        while (changed && polygon.vertices.size() > 3) {
            changed = false;
            for (size_t vertex = 0; vertex < polygon.vertices.size(); ++vertex) {
                auto const& previous =
                    polygon
                        .vertices[(vertex + polygon.vertices.size() - 1) % polygon.vertices.size()];
                auto const& current = polygon.vertices[vertex];
                auto const& next = polygon.vertices[(vertex + 1) % polygon.vertices.size()];
                Position const incoming = difference(current, previous);
                Position const outgoing = difference(next, current);
                if (norm(cross(incoming, outgoing)) <=
                    tolerance * (norm(incoming) + norm(outgoing))) {
                    polygon.vertices.erase(
                        polygon.vertices.begin() + static_cast<std::ptrdiff_t>(vertex));
                    changed = true;
                    break;
                }
            }
        }
        if (polygon.vertices.size() < 3 || area(polygon) == Area{}) {
            polygon.vertices.clear();
        }
    }

    void orderSection(Polygon& polygon, Length localScale, Length tolerance) {
        if (polygon.vertices.size() < 3) {
            polygon.vertices.clear();
            return;
        }
        Position const center = average(polygon.vertices);
        size_t const least =
            static_cast<size_t>(std::min_element(polygon.normal.begin(), polygon.normal.end(),
                                    [](double a, double b) { return std::abs(a) < std::abs(b); }) -
                polygon.normal.begin());
        Vec3 axis{};
        axis[least] = 1.0;
        Vec3 tangent = cross(axis, polygon.normal);
        double const tangentNorm = norm(tangent);
        for (double& component : tangent) {
            component /= tangentNorm;
        }
        Vec3 const bitangent = cross(polygon.normal, tangent);
        std::sort(polygon.vertices.begin(), polygon.vertices.end(),
            [&](Position const& a, Position const& b) {
                Position const da = difference(a, center), db = difference(b, center);
                double const angleA =
                    std::atan2(dot(da, bitangent) / localScale, dot(da, tangent) / localScale);
                double const angleB =
                    std::atan2(dot(db, bitangent) / localScale, dot(db, tangent) / localScale);
                return angleA < angleB;
            });
        clean(polygon, tolerance);
    }

    Polygon clipWithTolerance(Polygon const& polygon, Plane const& plane, Length tolerance) {
        Polygon result{{}, polygon.normal};
        if (polygon.vertices.empty()) {
            return result;
        }
        Position previous = polygon.vertices.back();
        Length previousDistance = plane.signedDistance(previous);
        int previousClass = classify(previousDistance, tolerance);
        if (previousClass == 0) {
            previousDistance = Length{};
        }
        for (auto const& current : polygon.vertices) {
            Length currentDistance = plane.signedDistance(current);
            int const currentClass = classify(currentDistance, tolerance);
            if (currentClass == 0) {
                currentDistance = Length{};
            }
            if ((previousClass < 0 && currentClass >= 0) ||
                (previousClass >= 0 && currentClass < 0)) {
                result.vertices.push_back(
                    intersection(previous, current, previousDistance, currentDistance));
            }
            if (currentClass >= 0) {
                result.vertices.push_back(current);
            }
            previous = current;
            previousDistance = currentDistance;
            previousClass = currentClass;
        }
        clean(result, tolerance);
        return result;
    }

    Volume tetrahedronVolume(
        Position const& origin, Position const& a, Position const& b, Position const& c) {
        return dot(difference(a, origin), cross(difference(b, origin), difference(c, origin))) /
            6.0;
    }

    Area triangleArea(Position const& a, Position const& b, Position const& c) {
        return 0.5 * norm(cross(difference(b, a), difference(c, a)));
    }

    void validateBox(Position const& lower, Position const& width) {
        for (size_t axis = 0; axis < 3; ++axis) {
            if (!isfinite(lower[axis]) || !isfinite(width[axis]) || !(width[axis] > Length{}) ||
                !isfinite(lower[axis] + width[axis]) || lower[axis] + width[axis] == lower[axis]) {
                throw std::invalid_argument(
                    "cut-cell box requires finite positive representable widths");
            }
        }
    }

    template <size_t Count>
    void validateRandom(std::array<double, Count> const& random) {
        for (double value : random) {
            if (
#ifndef NDEBUG
                !std::isfinite(value) ||
#endif
                !(value >= 0.0 && value <= 1.0)) {
                throw std::invalid_argument("geometry sampling uniforms must lie in [0,1]");
            }
        }
    }

}    // namespace

Plane::Plane(Vec3 planeNormal, Length planeOffset) {
    double const magnitude = norm(planeNormal);
    if (!(magnitude > 0.0) || !std::isfinite(magnitude) || !isfinite(planeOffset)) {
        throw std::invalid_argument("cut plane requires a finite nonzero normal and finite offset");
    }
    for (size_t axis = 0; axis < 3; ++axis) {
        normal[axis] = planeNormal[axis] / magnitude;
    }
    offset = planeOffset / magnitude;
}

Length Plane::signedDistance(Position const& position) const {
    // Compensated summation mitigates translated-coordinate cancellation. All
    // geometric decisions use tolerances based on local widths, never origin.
    Length sum = -offset, correction{};
    for (size_t axis = 0; axis < 3; ++axis) {
        Length const term = normal[axis] * position[axis];
        Length const next = sum + term;
        correction += abs(sum) >= abs(term) ? (sum - next) + term : (term - next) + sum;
        sum = next;
    }
    return sum + correction;
}

Plane Plane::flipped() const {
    // Negate exactly: renormalizing an already normalized plane could move a
    // translated interface by roundoff and spoil complementary partitions.
    Plane result;
    result.normal = {-normal[0], -normal[1], -normal[2]};
    result.offset = -offset;
    return result;
}

namespace {

Polygon validatedCartesianFace(Position const& lower, Position const& width, int axis, int side) {
    int const tangentA = (axis + 1) % 3, tangentB = (axis + 2) % 3;
    Polygon result;
    result.normal[axis] = static_cast<double>(side);
    for (auto const& corner : {std::array<int, 2>{0, 0}, {1, 0}, {1, 1}, {0, 1}}) {
        Position point = lower;
        if (side > 0) {
            point[axis] += width[axis];
        }
        point[tangentA] += static_cast<double>(corner[0]) * width[tangentA];
        point[tangentB] += static_cast<double>(corner[1]) * width[tangentB];
        result.vertices.push_back(point);
    }
    if (side < 0) {
        std::reverse(result.vertices.begin(), result.vertices.end());
    }
    return result;
}

}    // namespace

Polygon cartesianFace(Position const& lower, Position const& width, int axis, int side) {
    validateBox(lower, width);
    if (axis < 0 || axis >= 3 || (side != -1 && side != 1)) {
        throw std::invalid_argument("invalid Cartesian cut-cell face");
    }
    return validatedCartesianFace(lower, width, axis, side);
}

Polyhedron box(Position const& lower, Position const& width) {
    validateBox(lower, width);
    Polyhedron result;
    for (int axis = 0; axis < 3; ++axis) {
        for (int side : {-1, 1}) {
            result.faces.push_back(validatedCartesianFace(lower, width, axis, side));
        }
    }
    return result;
}

Polygon clip(Polygon const& polygon, Plane const& plane) {
    return clipWithTolerance(polygon, plane, geometricRoundoff * scale(polygon.vertices));
}

Polygon section(Polyhedron const& polyhedron, Plane const& plane) {
    auto const points = allVertices(polyhedron);
    Length const localScale = scale(points);
    Length const tolerance = geometricRoundoff * localScale;
    Polygon result{{}, {-plane.normal[0], -plane.normal[1], -plane.normal[2]}};
    for (auto const& face : polyhedron.faces) {
        for (size_t edge = 0; edge < face.vertices.size(); ++edge) {
            auto const& a = face.vertices[edge];
            auto const& b = face.vertices[(edge + 1) % face.vertices.size()];
            Length const da = plane.signedDistance(a), db = plane.signedDistance(b);
            int const ca = classify(da, tolerance), cb = classify(db, tolerance);
            if (ca == 0) {
                appendUnique(result.vertices, a, tolerance);
            }
            if (ca * cb == -1) {
                appendUnique(result.vertices, intersection(a, b, da, db), tolerance);
            }
        }
    }
    orderSection(result, localScale, tolerance);
    return result;
}

Polyhedron clip(Polyhedron const& polyhedron, Plane const& plane) {
    auto const points = allVertices(polyhedron);
    Length const localScale = scale(points), tolerance = geometricRoundoff * localScale;
    bool positive = false, negative = false;
    for (auto const& point : points) {
        int const side = classify(plane.signedDistance(point), tolerance);
        positive = positive || side > 0;
        negative = negative || side < 0;
    }
    if (!negative) {
        return polyhedron;
    }
    if (!positive) {
        return {};
    }
    Polyhedron result;
    Polygon cap{{}, {-plane.normal[0], -plane.normal[1], -plane.normal[2]}};
    for (auto const& face : polyhedron.faces) {
        Polygon clipped = clipWithTolerance(face, plane, tolerance);
        if (!clipped.vertices.empty()) {
            result.faces.push_back(std::move(clipped));
        }
        // Only edges that cross the clipping decision contribute to the open
        // boundary. A general section also includes on-plane vertices from
        // wholly retained faces; for nearly coincident cuts those can duplicate
        // a retained face in the new cap and make the volume exceed its parent.
        for (size_t edge = 0; edge < face.vertices.size(); ++edge) {
            Position const& a = face.vertices[edge];
            Position const& b = face.vertices[(edge + 1) % face.vertices.size()];
            Length da = plane.signedDistance(a), db = plane.signedDistance(b);
            int const ca = classify(da, tolerance), cb = classify(db, tolerance);
            if ((ca < 0 && cb >= 0) || (ca >= 0 && cb < 0)) {
                if (ca == 0) {
                    da = Length{};
                }
                if (cb == 0) {
                    db = Length{};
                }
                appendUnique(cap.vertices, intersection(a, b, da, db), tolerance);
            }
        }
    }
    orderSection(cap, localScale, tolerance);
    if (!cap.vertices.empty()) {
        result.faces.push_back(std::move(cap));
    }
    return result;
}

std::vector<Position> vertices(Polyhedron const& polyhedron) {
    auto const all = allVertices(polyhedron);
    Length const tolerance = geometricRoundoff * scale(all);
    std::vector<Position> result;
    for (auto const& point : all) {
        appendUnique(result, point, tolerance);
    }
    return result;
}

Area area(Polygon const& polygon) {
    Area result{};
    for (size_t vertex = 1; vertex + 1 < polygon.vertices.size(); ++vertex) {
        result += triangleArea(
            polygon.vertices[0], polygon.vertices[vertex], polygon.vertices[vertex + 1]);
    }
    return result;
}

Volume signedVolume(Polyhedron const& polyhedron) {
    auto const points = vertices(polyhedron);
    if (points.empty()) {
        return {};
    }
    Position const origin = average(points);
    Volume result{};
    for (auto const& face : polyhedron.faces) {
        for (size_t vertex = 1; vertex + 1 < face.vertices.size(); ++vertex) {
            result += tetrahedronVolume(
                origin, face.vertices[0], face.vertices[vertex], face.vertices[vertex + 1]);
        }
    }
    return result;
}

Volume volume(Polyhedron const& polyhedron) {
    return abs(signedVolume(polyhedron));
}

Position centroid(Polygon const& polygon) {
    Area const measure = area(polygon);
    if (!(measure > Area{})) {
        throw std::invalid_argument("zero-area polygon has no centroid");
    }
    Position const origin = polygon.vertices.front();
    Vector3<decltype(Area{} * Length{})> moment{};
    for (size_t vertex = 1; vertex + 1 < polygon.vertices.size(); ++vertex) {
        auto const& b = polygon.vertices[vertex];
        auto const& c = polygon.vertices[vertex + 1];
        Area const weight = triangleArea(origin, b, c);
        for (size_t axis = 0; axis < 3; ++axis) {
            moment[axis] += weight * ((b[axis] - origin[axis]) + (c[axis] - origin[axis])) / 3.0;
        }
    }
    Position result = origin;
    for (size_t axis = 0; axis < 3; ++axis) {
        result[axis] += moment[axis] / measure;
    }
    return result;
}

Position centroid(Polyhedron const& polyhedron) {
    auto const points = vertices(polyhedron);
    if (points.empty()) {
        throw std::invalid_argument("empty polyhedron has no centroid");
    }
    Position const origin = average(points);
    Vector3<decltype(Volume{} * Length{})> moment{};
    Volume measure{};
    for (auto const& face : polyhedron.faces) {
        for (size_t vertex = 1; vertex + 1 < face.vertices.size(); ++vertex) {
            auto const& a = face.vertices[0];
            auto const& b = face.vertices[vertex];
            auto const& c = face.vertices[vertex + 1];
            Volume const weight = tetrahedronVolume(origin, a, b, c);
            measure += weight;
            for (size_t axis = 0; axis < 3; ++axis) {
                moment[axis] += weight *
                    ((a[axis] - origin[axis]) + (b[axis] - origin[axis]) +
                        (c[axis] - origin[axis])) /
                    4.0;
            }
        }
    }
    if (measure == Volume{}) {
        throw std::invalid_argument("zero-volume polyhedron has no centroid");
    }
    Position result = origin;
    for (size_t axis = 0; axis < 3; ++axis) {
        result[axis] += moment[axis] / measure;
    }
    return result;
}

bool contains(Polyhedron const& polyhedron, Position const& position) {
    if (polyhedron.faces.empty() || std::any_of(position.begin(), position.end(), [](Length value) {
            return !isfinite(value);
        })) {
        return false;
    }
    Length const tolerance = geometricRoundoff * scale(allVertices(polyhedron));
    for (auto const& face : polyhedron.faces) {
        if (!face.vertices.empty() &&
            dot(difference(position, face.vertices.front()), face.normal) > tolerance) {
            return false;
        }
    }
    return true;
}

Position sampleArea(Polygon const& polygon, std::array<double, 3> const& random) {
    validateRandom(random);
    Area const total = area(polygon);
    if (!(total > Area{})) {
        throw std::invalid_argument("cannot sample a zero-area polygon");
    }
    Area const target = random[0] * total;
    Area cumulative{};
    size_t chosen = polygon.vertices.size() - 2;
    for (size_t vertex = 1; vertex + 1 < polygon.vertices.size(); ++vertex) {
        cumulative += triangleArea(
            polygon.vertices[0], polygon.vertices[vertex], polygon.vertices[vertex + 1]);
        if (target < cumulative) {
            chosen = vertex;
            break;
        }
    }
    double const root = std::sqrt(random[1]);
    double const weightB = root * (1.0 - random[2]), weightC = root * random[2];
    Position result = polygon.vertices[0];
    for (size_t axis = 0; axis < 3; ++axis) {
        result[axis] += weightB * (polygon.vertices[chosen][axis] - polygon.vertices[0][axis]) +
            weightC * (polygon.vertices[chosen + 1][axis] - polygon.vertices[0][axis]);
    }
    return result;
}

VolumeSampler::VolumeSampler(Polyhedron const &polyhedron)
  : origin(centroid(polyhedron)) {
    Volume total{};
    for (auto const& face : polyhedron.faces) {
        for (size_t vertex = 1; vertex + 1 < face.vertices.size(); ++vertex) {
            Volume const measure = abs(tetrahedronVolume(
                origin, face.vertices[0], face.vertices[vertex], face.vertices[vertex + 1]));
            if (measure > Volume{}) {
                total += measure;
                tetrahedra.push_back({&face.vertices.front(), &face.vertices[vertex], total});
            }
        }
    }
    if (!(total > Volume{})) {
        throw std::invalid_argument("cannot sample a zero-volume polyhedron");
    }
}

Position VolumeSampler::draw(std::array<double, 4> const &random) const {
#ifndef NDEBUG
    validateRandom(random);
#endif
    Volume const target = random[0] * tetrahedra.back().cumulative;
    Tetrahedron const *chosen = &tetrahedra.back();
    for (auto const &tetrahedron : tetrahedra) {
        if (target < tetrahedron.cumulative) {
            chosen = &tetrahedron;
            break;
        }
    }
    std::array<double, 3> sorted{random[1], random[2], random[3]};
    std::sort(sorted.begin(), sorted.end());
    std::array<double, 3> const weights{
        sorted[1] - sorted[0], sorted[2] - sorted[1], 1.0 - sorted[2]};
    Position result = origin;
    for (size_t axis = 0; axis < 3; ++axis) {
        result[axis] += weights[0] * (chosen->first[0][axis] - origin[axis]) +
            weights[1] * (chosen->edge[0][axis] - origin[axis]) +
            weights[2] * (chosen->edge[1][axis] - origin[axis]);
    }
    return result;
}

Position sampleVolume(Polyhedron const& polyhedron, std::array<double, 4> const& random) {
    validateRandom(random);
    return VolumeSampler(polyhedron).draw(random);
}

}    // namespace mcfld::cut_cell
