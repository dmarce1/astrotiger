// Frozen-state packet histories from MCFLD. Positions, directions and weights
// stay double precision across replays and coarse/fine face crossings.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>
#include <math_constants.h>

#include "../cuda_common.cuh"
#include "mcfld/cuda_transport.hpp"

namespace mcfld {

bool cudaTransportAvailable() {
    int device = 0;
    cudaDeviceProp properties{};
    return cudaGetDevice(&device) == cudaSuccess &&
        cudaGetDeviceProperties(&properties, device) == cudaSuccess && properties.major >= 6;
}

namespace cuda_detail {
    namespace {

        constexpr double pi = 3.141592653589793238462643383279502884;
        constexpr unsigned eventLimit = 1000000;

        struct Control {
            Summary total;
            unsigned long long cursor;
            std::size_t packet;
            int failure, cell;
        };

        // Launches require SM 6.0. Retain an integer CAS implementation for
        // toolchains that include an earlier virtual architecture by default.
        __device__ void accumulate(double* destination, double value) {
            if (value == 0.) {
                return;
            }
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ < 600
            auto* bits = reinterpret_cast<unsigned long long*>(destination);
            auto current = *bits;
            unsigned long long expected;
            do {
                expected = current;
                current = atomicCAS(
                    bits, expected, __double_as_longlong(value + __longlong_as_double(expected)));
            } while (current != expected);
#else
            atomicAdd(destination, value);
#endif
        }

        struct MaterialTransfer {
            double energy, momentum[3];

            __device__ void deposit(double weight, double const* direction, double c) {
                energy += weight;
                for (int d = 0; d < 3; ++d) {
                    momentum[d] += weight * direction[d] / c;
                }
            }

            __device__ void flush(Tally& destination) {
                accumulate(&destination.energy, energy);
                for (int d = 0; d < 3; ++d) {
                    accumulate(&destination.momentum[d], momentum[d]);
                }
                *this = {};
            }
        };

        struct History {
            Ray ray;
            MaterialTransfer local;
        };

        __device__ double dot3(double const* a, double const* b) {
            return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        }

        __device__ uint64_t mix(uint64_t x) {
            x += 0x9e3779b97f4a7c15ULL;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            return x ^ (x >> 31);
        }

        __device__ double uniform(uint64_t& state) {
            state += 0x9e3779b97f4a7c15ULL;
            return (static_cast<double>(mix(state) >> 12) + 0.5) * 0x1.0p-52;
        }

        __device__ void isotropic(uint64_t& state, double* direction) {
            double const mu = 2.0 * uniform(state) - 1.0;
            double const phi = 2.0 * pi * uniform(state);
            double const sine = sqrt(fmax(0.0, 1.0 - mu * mu));
            double sinePhi, cosinePhi;
            sincos(phi, &sinePhi, &cosinePhi);
            direction[0] = mu;
            direction[1] = sine * cosinePhi;
            direction[2] = sine * sinePhi;
        }

        __device__ double doppler(Material const& cell, double c, double const* direction) {
            return cell.gamma * (1.0 - dot3(cell.velocity, direction) / c);
        }

        __device__ double boostDirection(
            Material const& cell, double c, double const* rest, double* lab) {
            double beta[3];
            for (int d = 0; d < 3; ++d)
                beta[d] = cell.velocity[d] / c;
            double const projection = dot3(beta, rest);
            double const factor = cell.gamma * (1.0 + projection);
            double const coefficient =
                cell.gamma + cell.gamma * cell.gamma / (cell.gamma + 1.0) * projection;
            for (int axis = 0; axis < 3; ++axis) {
                lab[axis] = (rest[axis] + coefficient * beta[axis]) / factor;
            }
            return factor;
        }

        __device__ void interfaceDirection(Material const& cell, double c, int axis, int side,
            uint64_t& state, double* direction) {
            double beta[3];
            for (int d = 0; d < 3; ++d)
                beta[d] = cell.velocity[d] / c;
            double const normalBeta = side * beta[axis];
            double const b = cell.gamma * normalBeta;
            double const a = sqrt(1.0 + b * b);
            double const coefficient = cell.gamma * cell.gamma / (cell.gamma + 1.0) * normalBeta;
            double normal[3], tangent[3] = {}, bitangent[3];
            for (int d = 0; d < 3; ++d) {
                normal[d] = coefficient * beta[d];
            }
            normal[axis] += side;
            for (int d = 0; d < 3; ++d) {
                normal[d] /= a;
            }
            int const pivot = fabs(normal[0]) < 0.8 ? 0 : 1;
            tangent[pivot] = 1.0;
            double const projection = normal[pivot];
            for (int d = 0; d < 3; ++d) {
                tangent[d] -= projection * normal[d];
            }
            double const inverse = 1.0 / sqrt(dot3(tangent, tangent));
            for (int d = 0; d < 3; ++d) {
                tangent[d] *= inverse;
            }
            bitangent[0] = normal[1] * tangent[2] - normal[2] * tangent[1];
            bitangent[1] = normal[2] * tangent[0] - normal[0] * tangent[2];
            bitangent[2] = normal[0] * tangent[1] - normal[1] * tangent[0];
            double const minimum = -b / a;
            // Preserve the established seeded CPU draw order explicitly. Direction
            // generation must consume the same stream on both transport backends.
            double const azimuthSample = uniform(state);
            double const radialSample = uniform(state);
            double const mu = minimum + (1.0 - minimum) * sqrt(radialSample);
            double const sine = sqrt(fmax(0.0, 1.0 - mu * mu));
            double const phi = 2.0 * pi * azimuthSample;
            double sinePhi, cosinePhi;
            sincos(phi, &sinePhi, &cosinePhi);
            for (int d = 0; d < 3; ++d) {
                direction[d] =
                    mu * normal[d] + sine * (cosinePhi * tangent[d] + sinePhi * bitangent[d]);
            }
        }

        __device__ double opticalDepth(double start, double gradient, double distance) {
            return fmax(0.0, (start + 0.5 * gradient * distance) * distance);
        }

        __device__ double inverseFlight(
            double start, double gradient, double depth, double maximum) {
            if (!(depth < opticalDepth(start, gradient, maximum))) {
                return CUDART_INF;
            }
            if (depth == 0.0) {
                return 0.0;
            }
            double const scale = fmax(fabs(start), fabs(start + gradient * maximum));
            if (!(scale > 0.0) || !isfinite(scale)) {
                return CUDART_NAN;
            }
            double const normalizedStart = start / scale;
            double const normalizedDepth = depth / scale;
            double const discriminant =
                normalizedStart * normalizedStart + 2.0 * (gradient / scale) * normalizedDepth;
            double const denominator = normalizedStart + sqrt(fmax(0.0, discriminant));
            if (!(denominator > 0.0)) {
                return CUDART_NAN;
            }
            return fmin(maximum, 2.0 * normalizedDepth / denominator);
        }

        struct MeshView {
            Geometry geometry;
            DeviceLeaf const* leaves;
            int const* fine;

            __device__ double width(int cell, int axis) const {
                return leaves ? leaves[cell].width(geometry.width[0]) : geometry.width[axis];
            }

            __device__ void coordinates(int cell, int* index) const {
                if (leaves) {
                    for (int d = 0; d < 3; ++d) {
                        index[d] = leaves[cell].index[d];
                    }
                } else {
                    index[0] = cell % geometry.cells[0];
                    cell /= geometry.cells[0];
                    index[1] = cell % geometry.cells[1];
                    index[2] = cell / geometry.cells[1];
                }
            }

            __device__ int across(
                Ray const& ray, int const* index, int axis, int side, bool& wraps) const {
                if (leaves) {
                    auto const& leaf = leaves[ray.cell];
                    int const face = 2 * axis + (side > 0);
                    wraps = (leaf.wraps & (1u << face)) != 0;
                    int const target = leaf.next[face];
                    if (target >= -1) {
                        return target;
                    }
                    int const a = (axis + 1) % 3, b = (axis + 2) % 3;
                    double const h = leaf.width(geometry.width[0]);
                    int const slot =
                        int(ray.position[a] >= geometry.lower[a] + (index[a] + .5) * h) +
                        2 * int(ray.position[b] >= geometry.lower[b] + (index[b] + .5) * h);
                    return fine[-2 - target + slot];
                }
                int const stride = axis == 0 ? 1 :
                    axis == 1                ? geometry.cells[0] :
                                               geometry.cells[0] * geometry.cells[1];
                int const next = index[axis] + side;
                wraps = next < 0 || next >= geometry.cells[axis];
                if (!wraps) {
                    return ray.cell + side * stride;
                }
                return geometry.periodic ? ray.cell - side * stride * (geometry.cells[axis] - 1) :
                                           -1;
            }

            __device__ void placeInside(Ray& ray, int const* index) const {
                for (int d = 0; d < 3; ++d) {
                    double const h = width(ray.cell, d);
                    double const lo = geometry.lower[d] + index[d] * h;
                    double const hi = geometry.lower[d] + (index[d] + 1) * h;
                    ray.position[d] =
                        fmin(fmax(ray.position[d], ::nextafter(lo, hi)), ::nextafter(hi, lo));
                }
            }
        };

        // Marshak current at the receiving diffusion leaf. Use the receiving half
        // resistance, including for a photon arriving from a differently sized leaf.
        __device__ bool convert(Ray& ray, Material const& target, Slopes const* slopes, int next,
            int axis, int side, double width, Geometry const& geometry, Tally& tally,
            Summary& summary) {
            double const c = geometry.lightSpeed;
            double const velocity = side * target.velocity[axis];
            double const b = target.gamma * velocity / c;
            double const a = sqrt(1. + b * b);
            double const outgoing = c * (a + b) * (a + b) / (4. * a * target.gamma);
            double const incoming = c * (a - b) * (a - b) / (4. * a * target.gamma);
            double sigma = target.absorption + target.scattering;
            if (slopes) {
                sigma +=
                    .25 * side * (slopes[next].absorption[axis] + slopes[next].scattering[axis]);
            }
            if (!(sigma > 0.)) {
                return false;
            }
            double const k = 2. * c / (3. * sigma * width);
            double const inward = fmin(velocity, 0.);
            double const probability = 2. * (k - inward) / (k + outgoing + incoming - inward);
            if (!(probability >= 0. && probability <= 1.)) {
                return false;
            }
            double const restEnergy = ray.energy * doppler(target, c, ray.direction);
            double const accepted = probability * restEnergy;
            double const converted = accepted / target.gamma;
            accumulate(&tally.incoming, converted);
            accumulate(&tally.incomingMoment, converted * (ray.remaining / geometry.dt));
            summary.converted += converted;
            MaterialTransfer recoil{};
            recoil.deposit(ray.energy, ray.direction, c);
            recoil.energy -= converted;
            double rest[3];
            interfaceDirection(target, c, axis, side, ray.randomState, rest);
            ray.energy = (restEnergy - accepted) * boostDirection(target, c, rest, ray.direction);
            recoil.deposit(-ray.energy, ray.direction, c);
            recoil.flush(tally);
            return true;
        }

        // Advance one collision, face crossing or census event. Cache the material
        // transfer across successive collisions in one cell. Only the cell change
        // and history endpoint need atomic material updates.
        __device__ int advance(History& history, MeshView const& mesh, Material const* cells,
            Slopes const* slopes, Tally* tallies, Summary& summary) {
            Ray& ray = history.ray;
            if (ray.remaining == 0. || ray.energy == 0.) {
                return 0;
            }
            if (ray.events >= eventLimit) {
                return 1;
            }
            ++ray.events;
            auto const& geometry = mesh.geometry;
            double const c = geometry.lightSpeed;
            int const cell = ray.cell;
            auto const& material = cells[cell];
            int index[3];
            mesh.coordinates(cell, index);
            double const factor = doppler(material, c, ray.direction);
            double absorption = material.absorption, scattering = material.scattering;
            double absorptionGradient = 0., scatteringGradient = 0.;
            double faceDistance = CUDART_INF;
            int axis = 0, side = 1;
            for (int d = 0; d < 3; ++d) {
                double const h = mesh.width(cell, d);
                if (slopes) {
                    double const center = geometry.lower[d] + (index[d] + .5) * h;
                    double const offset = (ray.position[d] - center) / h;
                    absorption += slopes[cell].absorption[d] * offset;
                    scattering += slopes[cell].scattering[d] * offset;
                    absorptionGradient += slopes[cell].absorption[d] * ray.direction[d] / h;
                    scatteringGradient += slopes[cell].scattering[d] * ray.direction[d] / h;
                }
                if (ray.direction[d] == 0.) {
                    continue;
                }
                int const sign = ray.direction[d] > 0. ? 1 : -1;
                double const face = geometry.lower[d] + (index[d] + (sign > 0)) * h;
                double const distance = fmax(0., (face - ray.position[d]) / ray.direction[d]);
                if (distance < faceDistance) {
                    faceDistance = distance;
                    axis = d;
                    side = sign;
                }
            }
            absorption = fmax(0., absorption);
            scattering = factor * (fmax(0., scattering) + (1. - material.fleck) * absorption);
            scatteringGradient =
                factor * (scatteringGradient + (1. - material.fleck) * absorptionGradient);
            absorption *= factor * material.fleck;
            absorptionGradient *= factor * material.fleck;
            double const census = c * ray.remaining;
            double const maximum = fmin(faceDistance, census);
            double const collision = opticalDepth(scattering, scatteringGradient, maximum) > 0. ?
                inverseFlight(
                    scattering, scatteringGradient, -log(uniform(ray.randomState)), maximum) :
                CUDART_INF;
            if (isnan(collision)) {
                return 2;
            }
            double const distance = fmin(maximum, collision);
            double const absorbed =
                ray.energy * -expm1(-opticalDepth(absorption, absorptionGradient, distance));
            if (absorbed != 0.) {
                history.local.deposit(absorbed, ray.direction, c);
                ray.energy -= absorbed;
            }
            for (int d = 0; d < 3; ++d) {
                ray.position[d] += ray.direction[d] * distance;
            }
            ray.remaining = fmax(0., ray.remaining - distance / c);
            if (faceDistance <= collision && faceDistance <= census) {
                ++summary.crossings;
                bool wraps;
                int const next = mesh.across(ray, index, axis, side, wraps);
                if (next < 0) {
                    if (geometry.outflow) {
                        summary.escaped += ray.energy;
                        ray.energy = 0.;
                    } else {
                        ray.direction[axis] = -ray.direction[axis];
                        mesh.placeInside(ray, index);
                    }
                } else if (cells[next].diffusion) {
                    if (!convert(ray, cells[next], slopes, next, axis, -side,
                            mesh.width(next, axis), geometry, tallies[next], summary)) {
                        return 3;
                    }
                    mesh.placeInside(ray, index);
                } else {
                    history.local.flush(tallies[cell]);
                    ray.cell = next;
                    if (wraps) {
                        ray.position[axis] =
                            geometry.lower[axis] + (side > 0 ? 0. : geometry.length);
                    }
                    mesh.coordinates(next, index);
                    mesh.placeInside(ray, index);
                }
            } else if (collision < census) {
                history.local.deposit(ray.energy, ray.direction, c);
                double rest[3];
                isotropic(ray.randomState, rest);
                ray.energy = ray.energy * factor * boostDirection(material, c, rest, ray.direction);
                history.local.deposit(-ray.energy, ray.direction, c);
            } else {
                ray.remaining = 0.;
                mesh.placeInside(ray, index);
            }
            if (!(ray.energy >= 0.) || !isfinite(ray.energy) || !isfinite(ray.remaining)) {
                return 4;
            }
            return 0;
        }

        // All 32 lanes stay in the ballot until the warp drains. A queue ticket
        // retains its input slot, so variable path lengths do not permute the census.
        __global__ void transportHistories(Ray* __restrict__ rays, std::size_t count,
            Material const* __restrict__ materials, Slopes const* __restrict__ slopes,
            MeshView mesh, Tally* __restrict__ tallies, Control* control) {
            constexpr unsigned fullWarp = 0xffffffffu;
            unsigned const lane = threadIdx.x & 31u;
            unsigned const lower = (1u << lane) - 1u;
            bool assigned = false, exhausted = false;
            std::size_t ticket = 0;
            Summary summary{};
            History history{};
            for (;;) {
                unsigned const free = __ballot_sync(fullWarp, !assigned);
                if (!exhausted && free != 0) {
                    unsigned const slots = __popc(free);
                    unsigned long long start = 0;
                    if (lane == 0) {
                        start = atomicAdd(&control->cursor, static_cast<unsigned long long>(slots));
                    }
                    start = __shfl_sync(fullWarp, start, 0);
                    exhausted = start + slots >= count;
                    if (!assigned) {
                        ticket = start + __popc(free & lower);
                        if (ticket < count) {
                            history = History{rays[ticket], {}};
                            assigned = true;
                        }
                    }
                }
                if (!__any_sync(fullWarp, assigned)) {
                    break;
                }
                int error = 0;
                if (assigned) {
                    error = advance(history, mesh, materials, slopes, tallies, summary);
                    auto const& ray = history.ray;
                    if (error) {
                        if (atomicCAS(&control->failure, 0, error) == 0) {
                            control->packet = ticket;
                            control->cell = ray.cell;
                        }
                    } else if (ray.remaining == 0. || ray.energy == 0. ||
                        ray.cell >= mesh.geometry.owned) {
                        // The old cell was flushed before crossing. A ghost
                        // has geometry and opacity but no outgoing faces.
                        if (ray.cell < mesh.geometry.owned)
                            history.local.flush(tallies[ray.cell]);
                        rays[ticket] = ray;
                        assigned = false;
                    }
                }
                if (__any_sync(fullWarp, error)) {
                    return;
                }
            }
            if (summary.crossings != 0) {
                atomicAdd(&control->total.crossings, summary.crossings);
            }
            accumulate(&control->total.escaped, summary.escaped);
            accumulate(&control->total.converted, summary.converted);
        }

    }    // namespace

    struct Patch {
        Geometry geometry;
        astro_cuda::Buffer<Material> material;
        astro_cuda::Buffer<Slopes> gradient;
        astro_cuda::Buffer<DeviceLeaf> topology;
        astro_cuda::Buffer<int> neighbors;
        std::size_t cells = 0;
        int device = 0, capacity = 0;
    };

    constexpr int threads = 128;

    std::shared_ptr<Patch> makePatch(Geometry geometry, std::vector<DeviceLeaf> const& leaves,
        std::vector<int> const& fine) {
        using astro_cuda::check;
        int device = 0;
        cudaDeviceProp properties{};
        check(cudaGetDevice(&device), "MCFLD query CUDA device");
        check(cudaGetDeviceProperties(&properties, device), "MCFLD query CUDA device properties");
        if (properties.major < 6) {
            throw std::runtime_error("MCFLD requires CUDA compute capability >= 6.0");
        }
        int resident = 0;
        check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(
                  &resident, transportHistories, threads, 0),
            "MCFLD query packet occupancy");
        int const capacity = properties.multiProcessorCount * resident;
        if (capacity <= 0) {
            throw std::runtime_error("MCFLD packet kernel cannot reside on this GPU");
        }
        auto patch = std::make_shared<Patch>();
        patch->geometry = geometry;
        patch->device = device;
        patch->capacity = capacity;
        patch->topology.upload(leaves.data(), leaves.size());
        patch->neighbors.upload(fine.data(), fine.size());
        return patch;
    }

    Summary transport(Patch& patch, double dt, std::vector<Ray>& rays,
        std::vector<Material> const& cells, std::vector<Slopes> const& slopes,
        std::vector<Tally>& tallies) {
        using astro_cuda::Buffer;
        using astro_cuda::check;
        int device = 0;
        check(cudaGetDevice(&device), "MCFLD query transport device");
        if (device != patch.device)
            throw std::runtime_error("MCFLD transport device changed within a locality");
        if (!cells.empty()) {
            patch.material.upload(cells.data(), cells.size());
            patch.gradient.upload(slopes.data(), slopes.size());
            patch.cells = cells.size();
        }
        if (patch.cells != tallies.size() || !patch.cells || rays.empty())
            throw std::logic_error("Missing MCFLD CUDA packet batch or material");
        auto geometry = patch.geometry;
        geometry.dt = dt;
        int const blocks = static_cast<int>(
            std::min<std::size_t>(patch.capacity, (rays.size() + threads - 1) / threads));

        // Keep temporary storage proportional to this batch, even when a
        // later migration round contains only a few histories.
        Buffer<Ray> photons;
        Buffer<Tally> exchange(tallies.size());
        Buffer<Control> status(1);
        photons.upload(rays.data(), rays.size());
        check(
            cudaMemset(exchange.data(), 0, tallies.size() * sizeof(Tally)), "MCFLD clear tallies");
        check(cudaMemset(status.data(), 0, sizeof(Control)), "MCFLD clear packet queue");
        MeshView const mesh{geometry, patch.topology.data(), patch.neighbors.data()};
        transportHistories<<<blocks, threads>>>(photons.data(), rays.size(), patch.material.data(),
            patch.gradient.data(), mesh, exchange.data(), status.data());
        check(cudaGetLastError(), "MCFLD launch photon transport");
        Control result{};
        status.download(&result, 1);
        if (result.failure) {
            char const* reason = result.failure == 1 ? "packet exceeded one million events" :
                result.failure == 2                  ? "invalid affine optical-depth inverse" :
                result.failure == 3                  ? "inadmissible moving diffusion interface" :
                                                       "nonfinite photon endpoint";
            std::ostringstream message;
            message << "MCFLD CUDA " << reason << ", packet=" << result.packet
                    << ", cell=" << result.cell;
            throw CudaTransportRetry(message.str());
        }
        exchange.download(tallies.data(), tallies.size());
        photons.download(rays.data(), rays.size());
        return result.total;
    }

}    // namespace cuda_detail
}    // namespace mcfld
