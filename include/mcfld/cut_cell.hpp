#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "mcfld/units.hpp"

namespace mcfld::cut_cell {

// The retained (diffusion) half-space satisfies normal.dot(position)>=offset.
// Construction normalizes both the normal and offset. Coordinates use the project CGS quantities.
struct Plane {
    Vec3 normal{1.0, 0.0, 0.0};
    Length offset{};

    Plane() = default;
    Plane(Vec3 normal, Length offset);
    Length signedDistance(Position const& position) const;
    Plane flipped() const;
};

// Vertices run counterclockwise when viewed from outside the retained volume.
struct Polygon {
    std::vector<Position> vertices;
    Vec3 normal{};
};

struct Polyhedron {
    std::vector<Polygon> faces;
};

Polygon cartesianFace(Position const& lower, Position const& width, int axis, int side);
Polyhedron box(Position const& lower, Position const& width);
Polygon clip(Polygon const& polygon, Plane const& plane);
Polyhedron clip(Polyhedron const& polyhedron, Plane const& plane);
// Section normal points out of the retained half-space, opposite plane.normal.
Polygon section(Polyhedron const& polyhedron, Plane const& plane);
std::vector<Position> vertices(Polyhedron const& polyhedron);

Area area(Polygon const& polygon);
Volume signedVolume(Polyhedron const& polyhedron);
Volume volume(Polyhedron const& polyhedron);
// Empty or zero-measure objects have no centroid and throw invalid_argument.
Position centroid(Polygon const& polygon);
Position centroid(Polyhedron const& polyhedron);
bool contains(Polyhedron const& polyhedron, Position const& position);

// Independent uniforms in [0,1] are supplied by the caller; no RNG is owned by
// geometry. The first selects an area/volume-weighted simplex. The remaining
// values give uniform barycentric coordinates within that simplex.
Position sampleArea(Polygon const& polygon, std::array<double, 3> const& random);
Position sampleVolume(Polyhedron const& polyhedron, std::array<double, 4> const& random);

}    // namespace mcfld::cut_cell
