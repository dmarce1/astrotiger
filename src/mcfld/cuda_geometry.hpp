#pragma once

#include <cstddef>

namespace mcfld::cuda_geometry {

// Plain CGS records. Adaptive leaves are cubes. Face jobs are generated
// in the same canonical order on a full grid and on sparse HPX patches.
struct Point {
    double v[3];
};

struct Plane {
    Point normal;
    double offset;
};

struct Cell {
    Point center, slope;
    double width, volume, mean;
};

struct Region {
    Plane plane;
    Point center;
    double fraction, regularized;
    int cut;    // Negative signals invalid geometry.
};

struct Aperture {
    Point lower;
    double width, shift;
    Plane planes[2];
    int count, axis, side;
    int image;    // 0 original, 1 reciprocal only, 2 both
};

// Two clips of a convex quadrilateral normally give at most six vertices.
// Leave space for extra crossings near roundoff. Never truncate a loop.
struct Surface {
    Point vertices[9], center, reciprocalCenter;
    double area;
    int count;
};

void reconstruct(Cell const *cells, Region *regions, std::size_t count, double threshold,
    double minimum, int fixed);
void apertures(Aperture const *faces, Surface *surfaces, std::size_t count);

}    // namespace mcfld::cuda_geometry
