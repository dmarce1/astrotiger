#include <limits>
#include <stdexcept>
#include <utility>

#include "distribution.hpp"
#include "mcfld/core.hpp"

namespace mcfld {
namespace {

    ExtinctionPolynomial extinction(Grid const& grid, Config const& config, size_t cell) {
        ExtinctionPolynomial result;
        if (usesMaterialOpacity(config)) {
            result.mean =
                grid.absorptionExtinction[cell].mean + grid.scatteringExtinction[cell].mean;
            for (size_t axis = 0; axis < 3; ++axis) {
                result.slope[axis] = grid.absorptionExtinction[cell].slope[axis] +
                    grid.scatteringExtinction[cell].slope[axis];
            }
        } else {
            result.mean =
                grid.gas[cell].density * (grid.kappaAbsorption[cell] + grid.kappaScattering[cell]);
        }
        return result;
    }

    Position regionCenter(Grid const& grid, size_t cell) {
        return grid.diffusionRegion.empty() || !grid.diffusionRegion[cell].cut ?
            grid.center(cell) :
            grid.diffusionRegion[cell].centroid;
    }

    Position imageShift(Grid const& grid, size_t cell, size_t other, int axis, int side) {
        Position result{};
        Position const ownerCenter = grid.center(cell), otherCenter = grid.center(other);
        result[axis] =
            ownerCenter[axis] + static_cast<double>(side) * grid.h[axis] - otherCenter[axis];
        return result;
    }

    cut_cell::Plane imagePlane(cut_cell::Plane const& plane, Position const& shift) {
        cut_cell::Plane result = plane;
        for (size_t axis = 0; axis < 3; ++axis) {
            result.offset += result.normal[axis] * shift[axis];
        }
        return result;
    }

    cut_cell::Polygon regionAperture(Grid const& grid, size_t cell,
        cut_cell::Polygon const& polygon, Position const& shift, bool diffusion) {
        double const fraction = diffusionFraction(grid, cell);
        if (fraction == 0.0) {
            return diffusion ? cut_cell::Polygon{} : polygon;
        }
        if (fraction == 1.0) {
            return diffusion ? polygon : cut_cell::Polygon{};
        }
        auto const plane = imagePlane(grid.diffusionRegion[cell].plane, shift);
        return cut_cell::clip(polygon, diffusion ? plane : plane.flipped());
    }

    cut_cell::Polygon reciprocalPolygon(cut_cell::Polygon polygon, Position const& shift) {
        for (auto& point : polygon.vertices) {
            for (size_t axis = 0; axis < 3; ++axis) {
                point[axis] -= shift[axis];
            }
        }
        for (double& component : polygon.normal) {
            component = -component;
        }
        std::reverse(polygon.vertices.begin(), polygon.vertices.end());
        return polygon;
    }

    DiffusionFace makeFace(Grid const& grid, Config const& config, size_t cell,
        cut_cell::Polygon polygon, int other, bool coupled, int axis, int side) {
        DiffusionFace result;
        result.polygon = std::move(polygon);
        result.area = cut_cell::area(result.polygon);
        result.centroid = cut_cell::centroid(result.polygon);
        result.normal = result.polygon.normal;
        result.other = other;
        result.coupled = coupled;
        result.axis = axis;
        result.side = side;
        Position const center = regionCenter(grid, cell);
        Position const cellCenter = grid.center(cell);
        Vec3 midpoint{};
        for (size_t dimension = 0; dimension < 3; ++dimension) {
            result.distance +=
                result.normal[dimension] * (result.centroid[dimension] - center[dimension]);
            midpoint[dimension] =
                (0.5 * (center[dimension] + result.centroid[dimension]) - cellCenter[dimension]) /
                grid.h[dimension];
        }
        // The centroid-to-aperture segment stays inside the convex fragment. P1
        // midpoint quadrature is exact on it. Project its length onto the normal
        // to obtain the resistance entering the normal two-point Fick closure.
        if (!(result.distance > Length{}) || !isfinite(result.distance)) {
            throw std::runtime_error("cut-cell face has no positive centroid normal distance");
        }
        result.opticalDepth = extinction(grid, config, cell).at(midpoint) * result.distance;
        if (!std::isfinite(result.opticalDepth) || result.opticalDepth < 0.0) {
            throw std::runtime_error("cut-cell face has invalid integrated optical resistance");
        }
        return result;
    }

}    // namespace

double diffusionFraction(Grid const& grid, size_t cell) {
    return grid.diffusionRegion.empty() ? (grid.diffusion[cell] ? 1.0 : 0.0) :
                                          grid.diffusionRegion[cell].fraction;
}

EnergyDensity radiationEnergyAverage(Grid const& grid, size_t cell) {
    // Before initialization the input radiation field has not been split
    // into an intrinsic reservoir and packets, in either storage mode.
    if (grid.radiationLab[cell] < EnergyDensity{}) {
        return grid.radiation[cell];
    }
    if (grid.diffusionRegion.empty()) {
        return grid.diffusion[cell] ? grid.radiation[cell] : grid.radiationLab[cell];
    }
    return diffusionFraction(grid, cell) * grid.radiation[cell] + grid.radiationLab[cell];
}

EnergyDensity comovingRadiationAverage(Grid const& grid, size_t cell) {
    if (grid.diffusionRegion.empty()) {
        return grid.radiation[cell];
    }
    return diffusionFraction(grid, cell) * grid.radiation[cell] + grid.radiationStreaming[cell];
}

Position cellLower(Grid const& grid, size_t cell) {
    Position result = grid.center(cell);
    for (size_t axis = 0; axis < 3; ++axis) {
        result[axis] -= 0.5 * grid.spacing(cell)[axis];
    }
    return result;
}

cut_cell::Polyhedron diffusionPolyhedron(Grid const& grid, size_t cell) {
    double const fraction = diffusionFraction(grid, cell);
    if (fraction == 0.0) {
        return {};
    }
    auto const cube = cut_cell::box(cellLower(grid, cell), grid.h);
    return fraction == 1.0 ? cube : cut_cell::clip(cube, grid.diffusionRegion[cell].plane);
}

cut_cell::Polyhedron streamingPolyhedron(Grid const& grid, size_t cell) {
    double const fraction = diffusionFraction(grid, cell);
    if (fraction == 1.0) {
        return {};
    }
    auto const cube = cut_cell::box(cellLower(grid, cell), grid.h);
    return fraction == 0.0 ? cube :
                             cut_cell::clip(cube, grid.diffusionRegion[cell].plane.flipped());
}

bool containsDiffusion(Grid const& grid, size_t cell, Position const& position) {
    double const fraction = diffusionFraction(grid, cell);
    return fraction == 1.0 ||
        (fraction > 0.0 && grid.diffusionRegion[cell].plane.signedDistance(position) >= Length{});
}

Area sharedDiffusionArea(Grid const& grid, Config const& config, size_t cell, int axis, int side) {
    auto polygon = cut_cell::cartesianFace(cellLower(grid, cell), grid.h, axis, side);
    polygon = regionAperture(grid, cell, polygon, {}, true);
    int const neighbor = grid.neighbor(cell, axis, side, config.boundary);
    if (neighbor >= 0) {
        auto const other = static_cast<size_t>(neighbor);
        polygon =
            regionAperture(grid, other, polygon, imageShift(grid, cell, other, axis, side), true);
    }
    return cut_cell::area(polygon);
}

DiffusionFaces buildDiffusionFaces(Grid const& grid, Config const& config) {
    DiffusionFaces faces(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                int const neighbor = grid.neighbor(cell, axis, side, config.boundary);
                if (neighbor >= 0 &&
                    (static_cast<size_t>(neighbor) < cell ||
                        (static_cast<size_t>(neighbor) == cell && side < 0))) {
                    continue;
                }
                auto const whole =
                    cut_cell::cartesianFace(cellLower(grid, cell), grid.h, axis, side);
                auto const owner = regionAperture(grid, cell, whole, {}, true);
                if (neighbor < 0) {
                    if (cut_cell::area(owner) > Area{}) {
                        faces[cell].push_back(
                            makeFace(grid, config, cell, owner, -1, false, axis, side));
                    }
                    continue;
                }
                auto const other = static_cast<size_t>(neighbor);
                Position const shift = imageShift(grid, cell, other, axis, side);
                auto const common = regionAperture(grid, other, owner, shift, true);
                if (cut_cell::area(common) > Area{}) {
                    DiffusionFace left =
                        makeFace(grid, config, cell, common, neighbor, true, axis, side);
                    DiffusionFace right =
                        makeFace(grid, config, other, reciprocalPolygon(common, shift),
                            static_cast<int>(cell), true, axis, -side);
                    // Copy the paired area, rather than recomputing roundoff in
                    // translated coordinates. Exactly one conservative flux uses it.
                    right.area = left.area;
                    left.neighborOpticalDepth = right.opticalDepth;
                    right.neighborOpticalDepth = left.opticalDepth;
                    faces[cell].push_back(std::move(left));
                    faces[other].push_back(std::move(right));
                }
                auto const ownerMc = regionAperture(grid, other, owner, shift, false);
                if (cut_cell::area(ownerMc) > Area{}) {
                    faces[cell].push_back(
                        makeFace(grid, config, cell, ownerMc, neighbor, false, axis, side));
                }
                auto const neighborAperture = regionAperture(grid, other, whole, shift, true);
                auto const neighborMc = regionAperture(grid, cell, neighborAperture, {}, false);
                if (cut_cell::area(neighborMc) > Area{}) {
                    faces[other].push_back(
                        makeFace(grid, config, other, reciprocalPolygon(neighborMc, shift),
                            static_cast<int>(cell), false, axis, -side));
                }
            }
        }
        if (!grid.diffusionRegion.empty() && grid.diffusionRegion[cell].cut &&
            diffusionFraction(grid, cell) > 0.0 && diffusionFraction(grid, cell) < 1.0) {
            auto const polygon = cut_cell::section(
                cut_cell::box(cellLower(grid, cell), grid.h), grid.diffusionRegion[cell].plane);
            if (cut_cell::area(polygon) > Area{}) {
                faces[cell].push_back(
                    makeFace(grid, config, cell, polygon, static_cast<int>(cell), false, -1, 0));
            }
        }
    }
    return faces;
}

// A transport patch knows only its own cells and the cells across their
// faces. Reconstruct just the apertures a local flight can hit. Clip in the
// original Cartesian index order, including the two images of periodic seams,
// so an owner change cannot change a grazing ray's decision by a rounding bit.
DiffusionFaces buildEntryFaces(Grid const& grid, Config const& config, size_t owned) {
    DiffusionFaces faces(grid.size());
    auto index = [&](size_t cell) {
        auto const [x, y, z] = grid.coordinates(cell);
        return (z * grid.ny + y) * grid.nx + x;
    };
    for (size_t i = 0; i < owned; ++i) {
        if (diffusionFraction(grid, i) == 1.)
            continue;
        auto const& region = grid.diffusionRegion[i];
        if (region.cut) {
            auto section = cut_cell::section(cut_cell::box(cellLower(grid, i), grid.h), region.plane);
            if (cut_cell::area(section) > Area{})
                faces[i].push_back(makeFace(grid, config, i, std::move(section), int(i), false, -1, 0));
        }
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                int const next = grid.adjacent(i, axis, side).front();
                if (next < 0 || diffusionFraction(grid, next) == 0.)
                    continue;
                size_t const j = size_t(next);
                bool const reverse = index(j) < index(i) || (i == j && side < 0);
                auto const first = reverse ? j : i;
                int const sign = reverse ? -side : side;
                auto const face = cut_cell::cartesianFace(cellLower(grid, first), grid.h, axis, sign);
                auto const shift = imageShift(grid, first, reverse ? i : j, axis, sign);
                auto const aperture = regionAperture(grid, j, face, reverse ? Position{} : shift, true);
                auto entry = regionAperture(grid, i, aperture, reverse ? shift : Position{}, false);
                if (cut_cell::area(entry) > Area{}) {
                    if (!reverse)
                        entry = reciprocalPolygon(std::move(entry), shift);
                    faces[j].push_back(makeFace(grid, config, j, std::move(entry), int(i),
                        false, axis, -side));
                }
            }
        }
    }
    return faces;
}

DiffusionRegion reconstructDiffusionRegion(Grid const& grid, Config const& config, size_t cell) {
    DiffusionRegion result;
    result.centroid = grid.center(cell);
    if (config.mode == RadiationMode::imc) {
        return result;
    }
    if (config.mode == RadiationMode::diffusion) {
        result.fraction = 1.0;
        return result;
    }
    auto const polynomial = extinction(grid, config, cell);
    Length const width = std::min({grid.h[0], grid.h[1], grid.h[2]});
    double const opticalDepth = polynomial.mean * width;
    if (!config.subcellInterface) {
        result.fraction = opticalDepth >= config.diffusionThreshold ? 1.0 : 0.0;
        return result;
    }
    Vector3<Extinction> gradient{};
    double excursion = 0.0;
    for (size_t axis = 0; axis < 3; ++axis) {
        gradient[axis] = polynomial.slope[axis] * width / grid.h[axis];
        excursion += 0.5 * abs(polynomial.slope[axis] * width);
    }
    if (opticalDepth - excursion >= config.diffusionThreshold) {
        result.fraction = 1.0;
        return result;
    }
    if (opticalDepth + excursion <= config.diffusionThreshold) {
        return result;
    }
    Extinction const magnitude = units::hypot(gradient[0], gradient[1], gradient[2]);
    if (!(magnitude > Extinction{})) {
        result.fraction = opticalDepth >= config.diffusionThreshold ? 1.0 : 0.0;
        return result;
    }
    Vec3 normal{};
    Length offset = (config.diffusionThreshold - opticalDepth) / magnitude;
    for (size_t axis = 0; axis < 3; ++axis) {
        normal[axis] = gradient[axis] / magnitude;
        offset += normal[axis] * result.centroid[axis];
    }
    result.plane = cut_cell::Plane(normal, offset);
    auto const cube = cut_cell::box(cellLower(grid, cell), grid.h);
    auto const region = cut_cell::clip(cube, result.plane);
    Volume const measure = cut_cell::volume(region);
    if (measure == Volume{}) {
        return result;
    }
    Volume const complement = cut_cell::volume(cut_cell::clip(cube, result.plane.flipped()));
    // Integrate the smaller fragment directly. Summing a nearly full clipped
    // cube can lose an ulp even when its true complement is orders of magnitude
    // below one ulp of the cell. Retaining that spurious 1-f creates an artificial
    // packet cavity. A complement unrepresentable in 1-f is a full cell at the
    // precision of our stored fraction; small diffusion fragments remain intact.
    double const fraction = measure <= complement ?
        static_cast<double>(measure / grid.volume) :
        1.0 - static_cast<double>(complement / grid.volume);
    if (!std::isfinite(fraction) || fraction < 0.0 ||
        fraction > 1.0 + 64.0 * std::numeric_limits<double>::epsilon()) {
        throw std::runtime_error("invalid reconstructed diffusion volume");
    }
    // A zero-measure complement is a full region. Tiny nonzero fragments are
    // retained; kinetic admissibility is decided from their exposed faces.
    if (fraction >= 1.0 || complement == Volume{}) {
        result.fraction = 1.0;
        return result;
    }
    double const streamingFraction = complement / grid.volume;
    if (config.subcellMinStreamingFraction > 0.0 &&
        streamingFraction <= config.subcellMinStreamingFraction) {
        // Explicit geometry approximation. Classification remaps old fields and
        // packets conservatively into this full region; no packet probability
        // or energy is clipped. The removed fraction remains visible in output.
        result.fraction = 1.0;
        result.regularizedStreamingFraction = streamingFraction;
        return result;
    }
    result.fraction = fraction;
    result.cut = true;
    result.centroid = cut_cell::centroid(region);
    return result;
}

}    // namespace mcfld
