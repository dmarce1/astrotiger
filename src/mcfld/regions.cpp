#include <algorithm>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>

#ifdef OCTOII_MCFLD_CUDA
#include "cuda_geometry.hpp"
#include "mcfld/cuda_transport.hpp"
#endif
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

    // Canonical first side for clipping, shared by serial and sparse HPX
    // patches. A coarse/fine pair uses one fine aperture. Local indices
    // and ghost order must not affect clipping roundoff at a grazing ray.
    bool reverseFace(Grid const& grid, size_t cell, size_t other, int side) {
        if (cell == other)
            return side < 0;
        if (!grid.mesh)
            return other < cell;
        if (grid.level(cell) != grid.level(other))
            return grid.level(cell) < grid.level(other);
        auto const a = grid.coordinates(cell);
        auto const b = grid.coordinates(other);
        for (int d = 2; d >= 0; --d)
            if (a[d] != b[d])
                return b[d] < a[d];
        throw std::logic_error("duplicate MCFLD face leaf");
    }

    Position imageShift(Grid const& grid, Config const& config, size_t cell, size_t other,
        int axis, int side) {
        Position result{};
        if (config.amrLevels) {
            if (grid.wraps(cell, axis, side))
                result[axis] = double(side) * config.length;
            return result;
        }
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
        cut_cell::Polygon polygon, int other, bool coupled, int axis, int side,
        Area measured = {}, Position centerOfFace = {}) {
        DiffusionFace result;
        result.polygon = std::move(polygon);
        result.area = measured > Area{} ? measured : cut_cell::area(result.polygon);
        result.centroid = measured > Area{} ? centerOfFace : cut_cell::centroid(result.polygon);
        result.normal = result.polygon.normal;
        result.other = other;
        result.coupled = coupled;
        result.axis = axis;
        result.side = side;
        Position const center = regionCenter(grid, cell);
        Position const cellCenter = grid.center(cell);
        auto const width = grid.spacing(cell);
        Vec3 midpoint{};
        for (size_t dimension = 0; dimension < 3; ++dimension) {
            result.distance +=
                result.normal[dimension] * (result.centroid[dimension] - center[dimension]);
            midpoint[dimension] =
                (0.5 * (center[dimension] + result.centroid[dimension]) - cellCenter[dimension]) /
                width[dimension];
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
    auto const cube = cut_cell::box(cellLower(grid, cell), grid.spacing(cell));
    return fraction == 1.0 ? cube : cut_cell::clip(cube, grid.diffusionRegion[cell].plane);
}

cut_cell::Polyhedron streamingPolyhedron(Grid const& grid, size_t cell) {
    double const fraction = diffusionFraction(grid, cell);
    if (fraction == 1.0) {
        return {};
    }
    auto const cube = cut_cell::box(cellLower(grid, cell), grid.spacing(cell));
    return fraction == 0.0 ? cube :
                             cut_cell::clip(cube, grid.diffusionRegion[cell].plane.flipped());
}

bool containsDiffusion(Grid const& grid, size_t cell, Position const& position) {
    double const fraction = diffusionFraction(grid, cell);
    return fraction == 1.0 ||
        (fraction > 0.0 && grid.diffusionRegion[cell].plane.signedDistance(position) >= Length{});
}

Area sharedDiffusionArea(Grid const& grid, Config const& config, size_t cell, int axis, int side) {
    int const single = grid.mesh ? -1 : grid.neighbor(cell, axis, side, config.boundary);
    auto const neighbors = grid.mesh ? grid.adjacent(cell, axis, side) :
                                       std::span<int const>(&single, 1);
    Area sum{};
    for (int neighbor : neighbors) {
        bool const reverse = grid.mesh && neighbor >= 0 &&
            reverseFace(grid, cell, size_t(neighbor), side);
        size_t const first = reverse ? size_t(neighbor) : cell;
        int const sign = reverse ? -side : side;
        auto polygon =
            cut_cell::cartesianFace(cellLower(grid, first), grid.spacing(first), axis, sign);
        polygon = regionAperture(grid, first, polygon, {}, true);
        if (neighbor >= 0) {
            size_t const other = reverse ? cell : size_t(neighbor);
            auto const shift = imageShift(grid, config, first, other, axis, sign);
            polygon = regionAperture(grid, other, polygon, shift, true);
        }
        sum += cut_cell::area(polygon);
    }
    return sum;
}

#ifdef OCTOII_MCFLD_CUDA
namespace {

    namespace geom = cuda_geometry;
    constexpr size_t chunk = 2048;

    geom::Point raw(Position const &p) {
        return {{p[0].value(), p[1].value(), p[2].value()}};
    }

    Position position(geom::Point const &p) {
        return {make<Length>(p.v[0]), make<Length>(p.v[1]), make<Length>(p.v[2])};
    }

    geom::Plane raw(cut_cell::Plane const &p) {
        return {{{p.normal[0], p.normal[1], p.normal[2]}}, p.offset.value()};
    }

    // The host owns connectivity and the order of the diffusion rows. Send
    // only nonempty candidate apertures, once for each reciprocal pair.
    class DeviceFaces {
        struct Target {
            int cell, other;
        };

        Grid const &grid;
        Config const &config;
        DiffusionFaces result;
        std::vector<geom::Aperture> tasks;
        std::vector<Target> targets;
        std::vector<geom::Surface> output;

        void flush() {
            if (tasks.empty())
                return;
            output.resize(tasks.size());
            geom::apertures(tasks.data(), output.data(), tasks.size());
            for (size_t k = 0; k < tasks.size(); ++k) {
                auto const &s = output[k];
                if (s.count < 0)
                    throw std::runtime_error("invalid CUDA cut-cell aperture");
                if (!s.count || s.area == 0.)
                    continue;
                auto const &job = tasks[k];
                auto const [i, j] = targets[k];
                int const axis = job.axis;
                int const side = job.image == 1 ? -job.side : job.side;
                cut_cell::Polygon poly;
                if (axis < 0)
                    poly.normal = grid.diffusionRegion[i].plane.flipped().normal;
                else
                    poly.normal[axis] = side;
                poly.vertices.reserve(s.count);
                for (int v = 0; v < s.count; ++v)
                    poly.vertices.push_back(position(s.vertices[v]));
                auto left = makeFace(grid, config, i, std::move(poly), j, job.image == 2,
                    axis, side, make<Area>(s.area), position(s.center));
                if (job.image == 2) {
                    Position shift{};
                    shift[axis] = make<Length>(job.shift);
                    auto right = makeFace(grid, config, j, reciprocalPolygon(left.polygon, shift),
                        i, true, axis, -side, left.area, position(s.reciprocalCenter));
                    left.neighborOpticalDepth = right.opticalDepth;
                    right.neighborOpticalDepth = left.opticalDepth;
                    result[i].push_back(std::move(left));
                    result[j].push_back(std::move(right));
                } else {
                    result[i].push_back(std::move(left));
                }
            }
            tasks.clear();
            targets.clear();
        }

        void append(size_t i, int j, geom::Aperture const &task) {
            tasks.push_back(task);
            targets.push_back({int(i), j});
            if (tasks.size() == chunk)
                flush();
        }

        void section(size_t i) {
            auto const &r = grid.diffusionRegion[i];
            if (!r.cut || r.fraction <= 0. || r.fraction >= 1.)
                return;
            geom::Aperture job{};
            job.lower = raw(cellLower(grid, i));
            job.width = grid.spacing(i)[0].value();
            job.axis = -1;
            job.planes[0] = raw(r.plane);
            append(i, int(i), job);
        }

        void face(size_t i, int next, int axis, int side, bool reverse, bool entries) {
            // In entry mode i is a local streaming source. Choose the
            // target's diffusion side first, then clip to the source MC side.
            double const a = diffusionFraction(grid, i);
            double const b = next < 0 ? 0. : diffusionFraction(grid, next);
            if (entries ? (b == 0. || a == 1.) : (a == 0. && b == 0.))
                return;
            size_t const first = reverse ? size_t(next) : i;
            int const sign = reverse ? -side : side;
            Position const shift = next < 0 ? Position{} :
                imageShift(grid, config, first, reverse ? i : size_t(next), axis, sign);
            geom::Aperture job{};
            job.lower = raw(cellLower(grid, first));
            job.width = grid.spacing(first)[0].value();
            job.axis = axis;
            job.side = sign;
            job.shift = shift[axis].value();
            auto plane = [&](size_t cell, bool shifted, bool keep) {
                auto const &r = grid.diffusionRegion[cell];
                if (r.fraction > 0. && r.fraction < 1.) {
                    auto const p = shifted ? imagePlane(r.plane, shift) : r.plane;
                    job.planes[job.count++] = raw(keep ? p : p.flipped());
                }
            };
            if (!entries && a > 0.) {
                plane(i, false, true);
                int const owner = job.count;
                if (b > 0.) {
                    plane(next, true, true);
                    job.image = 2;
                    append(i, next, job);
                }
                if (b < 1.) {
                    job.count = owner;
                    if (next >= 0)
                        plane(next, true, false);
                    job.image = 0;
                    append(i, next, job);
                }
            }
            if (b > 0. && a < 1.) {
                job.count = 0;
                plane(next, !reverse, true);
                plane(i, reverse, false);
                job.image = reverse ? 0 : 1;
                append(next, int(i), job);
            }
        }

    public:
        DeviceFaces(Grid const &g, Config const &c) : grid(g), config(c), result(g.size()) {}

        DiffusionFaces build(size_t owned, bool entries) {
            for (size_t i = 0; i < owned; ++i) {
                if (entries) {
                    if (diffusionFraction(grid, i) == 1.)
                        continue;
                    section(i);
                }
                for (int axis = 0; axis < 3; ++axis) {
                    for (int side : {-1, 1}) {
                        auto const adjacent = grid.adjacent(i, axis, side);
                        if (!entries && adjacent.size() > 1)
                            continue;
                        for (int next : adjacent) {
                            bool const reverse = next >= 0 && reverseFace(grid, i, next, side);
                            if (entries || !reverse)
                                face(i, next, axis, side, reverse, entries);
                        }
                    }
                }
                if (!entries)
                    section(i);
            }
            flush();
            return std::move(result);
        }
    };

}    // namespace

void reconstructDiffusionRegionsCuda(Grid &grid, Config const &config) {
    if (!grid.mesh || !config.subcellInterface || grid.diffusionRegion.size() != grid.size())
        throw std::invalid_argument("MCFLD CUDA geometry requires adaptive cut cells");
    if (config.mode == RadiationMode::hybrid && usesMaterialOpacity(config) &&
        (grid.absorptionExtinction.size() != grid.size() ||
            grid.scatteringExtinction.size() != grid.size()))
        throw std::invalid_argument("missing CUDA cut-cell extinction polynomials");
    auto const n = std::min(grid.size(), chunk);
    std::vector<geom::Cell> input(n);
    std::vector<geom::Region> regions(n);
    int const fixed = config.mode == RadiationMode::imc ? 0 :
        config.mode == RadiationMode::diffusion ? 1 : -1;
    for (size_t start = 0; start < grid.size(); start += chunk) {
        size_t const count = std::min(n, grid.size() - start);
        for (size_t k = 0; k < count; ++k) {
            auto const i = start + k;
            auto &v = input[k];
            v.center = raw(grid.center(i));
            v.width = grid.spacing(i)[0].value();
            v.volume = grid.cellVolume(i).value();
            if (fixed < 0) {
                auto const polynomial = extinction(grid, config, i);
                v.mean = polynomial.mean.value();
                for (int d = 0; d < 3; ++d)
                    v.slope.v[d] = polynomial.slope[d].value();
            }
        }
        geom::reconstruct(input.data(), regions.data(), count, config.diffusionThreshold,
            config.subcellMinStreamingFraction, fixed);
        for (size_t k = 0; k < count; ++k) {
            auto const &v = regions[k];
            if (v.cut < 0)
                throw std::runtime_error("invalid CUDA cut-cell volume");
            auto &r = grid.diffusionRegion[start + k];
            r.fraction = v.fraction;
            r.regularizedStreamingFraction = v.regularized;
            r.cut = v.cut != 0;
            r.centroid = position(v.center);
            r.plane.offset = make<Length>(v.plane.offset);
            std::copy_n(v.plane.normal.v, 3, r.plane.normal.begin());
            grid.diffusion[start + k] = v.fraction > 0.;
        }
    }
}
#endif

DiffusionFaces buildDiffusionFaces(Grid const& grid, Config const& config) {
#ifdef OCTOII_MCFLD_CUDA
    if (config.cuda && config.subcellInterface && grid.mesh)
        return DeviceFaces(grid, config).build(grid.size(), false);
#endif
    DiffusionFaces faces(grid.size());
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                int const single = grid.mesh ? -1 : grid.neighbor(cell, axis, side, config.boundary);
                auto const neighbors = grid.mesh ? grid.adjacent(cell, axis, side) :
                                                   std::span<int const>(&single, 1);
                // Each of the four finer neighbors handles its own aperture.
                if (neighbors.size() > 1)
                    continue;
                int const neighbor = neighbors.front();
                if (neighbor >= 0 && reverseFace(grid, cell, size_t(neighbor), side)) {
                    continue;
                }
                auto const whole =
                    cut_cell::cartesianFace(cellLower(grid, cell), grid.spacing(cell), axis, side);
                auto const owner = regionAperture(grid, cell, whole, {}, true);
                if (neighbor < 0) {
                    if (cut_cell::area(owner) > Area{}) {
                        faces[cell].push_back(
                            makeFace(grid, config, cell, owner, -1, false, axis, side));
                    }
                    continue;
                }
                auto const other = static_cast<size_t>(neighbor);
                Position const shift = imageShift(grid, config, cell, other, axis, side);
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
                cut_cell::box(cellLower(grid, cell), grid.spacing(cell)),
                grid.diffusionRegion[cell].plane);
            if (cut_cell::area(polygon) > Area{}) {
                faces[cell].push_back(
                    makeFace(grid, config, cell, polygon, static_cast<int>(cell), false, -1, 0));
            }
        }
    }
    return faces;
}

// A transport patch knows only its own cells and the cells across their
// faces. Reconstruct just the apertures a local flight can hit. Use the
// same fine-first clipping order on both images of periodic seams,
// so an owner change cannot change a grazing ray's decision by a rounding bit.
DiffusionFaces buildEntryFaces(Grid const& grid, Config const& config, size_t owned) {
#ifdef OCTOII_MCFLD_CUDA
    if (config.cuda && config.subcellInterface && grid.mesh)
        return DeviceFaces(grid, config).build(owned, true);
#endif
    DiffusionFaces faces(grid.size());
    for (size_t i = 0; i < owned; ++i) {
        if (diffusionFraction(grid, i) == 1.)
            continue;
        auto const& region = grid.diffusionRegion[i];
        if (region.cut) {
            auto section =
                cut_cell::section(cut_cell::box(cellLower(grid, i), grid.spacing(i)), region.plane);
            if (cut_cell::area(section) > Area{})
                faces[i].push_back(makeFace(grid, config, i, std::move(section), int(i), false, -1, 0));
        }
        for (int axis = 0; axis < 3; ++axis) {
            for (int side : {-1, 1}) {
                for (int next : grid.adjacent(i, axis, side)) {
                    if (next < 0 || diffusionFraction(grid, next) == 0.)
                        continue;
                    size_t const j = size_t(next);
                    bool const reverse = reverseFace(grid, i, j, side);
                    auto const first = reverse ? j : i;
                    int const sign = reverse ? -side : side;
                    auto const face = cut_cell::cartesianFace(
                        cellLower(grid, first), grid.spacing(first), axis, sign);
                    auto const shift = imageShift(grid, config, first, reverse ? i : j, axis, sign);
                    auto const aperture =
                        regionAperture(grid, j, face, reverse ? Position{} : shift, true);
                    auto entry =
                        regionAperture(grid, i, aperture, reverse ? shift : Position{}, false);
                    if (cut_cell::area(entry) > Area{}) {
                        if (!reverse)
                            entry = reciprocalPolygon(std::move(entry), shift);
                        faces[j].push_back(makeFace(grid, config, j, std::move(entry), int(i),
                            false, axis, -side));
                    }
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
    auto const spacing = grid.spacing(cell);
    Length const width = std::min({spacing[0], spacing[1], spacing[2]});
    double const opticalDepth = polynomial.mean * width;
    if (!config.subcellInterface) {
        result.fraction = opticalDepth >= config.diffusionThreshold ? 1.0 : 0.0;
        return result;
    }
    Vector3<Extinction> gradient{};
    double excursion = 0.0;
    for (size_t axis = 0; axis < 3; ++axis) {
        gradient[axis] = polynomial.slope[axis] * width / spacing[axis];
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
    auto const cube = cut_cell::box(cellLower(grid, cell), grid.spacing(cell));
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
    auto const volume = grid.cellVolume(cell);
    double const fraction = measure <= complement ?
        static_cast<double>(measure / volume) :
        1.0 - static_cast<double>(complement / volume);
    if (
#ifndef NDEBUG
        !std::isfinite(fraction) ||
#endif
        !(fraction >= 0.0 && fraction <= 1.0 + 64.0 * std::numeric_limits<double>::epsilon())) {
        throw std::runtime_error("invalid reconstructed diffusion volume");
    }
    // A zero-measure complement is a full region. Tiny nonzero fragments are
    // retained; kinetic admissibility is decided from their exposed faces.
    if (fraction >= 1.0 || complement == Volume{}) {
        result.fraction = 1.0;
        return result;
    }
    double const streamingFraction = complement / volume;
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
