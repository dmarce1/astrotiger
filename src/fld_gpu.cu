#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

#include <cuda_runtime.h>

#include "amr_collectives.hpp"
#include "cuda_common.hpp"
#include "fld_euler_gpu.cuh"
#include "fld_gpu.hpp"
#include "fld_gpu_reduce.cuh"

namespace fld::detail {
std::array<double, 2> globalSum(std::array<double, 2>);
std::array<double, 2> peerSum(std::array<double, 2>);
std::vector<Vector> peerExchange(std::vector<Vector>);
}

namespace fld::gpu {

using astro_cuda::Buffer;
using astro_cuda::check;
using detail::Vector;
namespace dist = amr::distributed;

bool available() noexcept {
    int count = 0;
    if (cudaGetDeviceCount(&count) == cudaSuccess)
        return count > 0;
    cudaGetLastError();
    return false;
}

namespace {

Index narrow(std::size_t count) {
    if (count >= detail::absent)
        throw std::length_error("CUDA FLD graph exceeds 32-bit indices");
    return static_cast<Index>(count);
}

struct Stream {
    int device = 0;
    cudaStream_t handle{};

    Stream() {
        check(cudaGetDevice(&device), "FLD device");
        check(cudaStreamCreateWithFlags(&handle, cudaStreamNonBlocking), "FLD stream");
    }

    ~Stream() { cudaStreamDestroy(handle); }
    Stream(Stream const &) = delete;
    Stream &operator=(Stream const &) = delete;
};

// Invert a many-to-one map into ordered, contiguous child lists once.
// Interior faces disappearing inside a parent have no coarse counterpart.
struct Children {
    Index count = 0;
    Buffer<Index> begin, child;

    void build(std::size_t rows, std::vector<Index> const &map) {
        count = narrow(rows);
        if (!count) return;
        narrow(map.size());
        std::vector<Index> offset(rows + 1);
        for (auto p : map)
            if (p != detail::absent) ++offset[p + 1];
        std::partial_sum(offset.begin(), offset.end(), offset.begin());
        begin.upload(offset.data(), offset.size());
        std::vector<Index> list(offset.back());
        for (Index i = 0; i < map.size(); ++i)
            if (map[i] != detail::absent) list[offset[map[i]]++] = i;
        child.upload(list.data(), list.size());
    }

    void sum(double const *from, double *to, cudaStream_t stream) const {
        if (count)
            restrictSum<<<blocks(count), threads, 0, stream>>>(count, begin.data(), child.data(), from, to);
    }
};

struct Level {
    Matrix a{};
    Buffer<Index> begin, parent;
    Buffer<Link> links;
    Buffer<double> weights, rows;
    Children cells, faces;

    void build(Topology const &graph, Topology const *next,
        std::vector<detail::Edge> const *boundary) {
        auto const n = narrow(graph.rows);
        if (!n) return;
        auto const internal = graph.edges.size();
        auto const external = boundary ? boundary->size() : 0;
        narrow(2 * internal + external);
        std::vector<Index> offset(graph.rows + 1);
        for (auto const &face : graph.edges) {
            ++offset[face.a + 1];
            ++offset[face.b + 1];
        }
        if (boundary)
            for (auto const &face : *boundary) ++offset[face.a + 1];
        std::partial_sum(offset.begin(), offset.end(), offset.begin());
        begin.upload(offset.data(), offset.size());
        std::vector<Link> adjacent(offset.back());
        Index index = 0;
        for (auto const &face : graph.edges) {
            adjacent[offset[face.a]++] = {face.b, index};
            adjacent[offset[face.b]++] = {face.a, index++};
        }
        if (boundary)
            for (auto const &face : *boundary)
                adjacent[offset[face.a]++] = {face.b, index++};
        links.upload(adjacent.data(), adjacent.size());
        weights.reserve(internal + external);
        rows.reserve(5 * graph.rows);
        auto *ptr = rows.data();
        a = {n, begin.data(), links.data(), weights.data(), ptr, ptr + n, ptr + 2ull * n,
            ptr + 3ull * n, ptr + 4ull * n};
        if (next) {
            parent.upload(graph.parent.data(), graph.parent.size());
            cells.build(next->rows, graph.parent);
            faces.build(next->edges.size(), graph.coarseFace);
        }
    }
};

// The last few grids fit one block. Reuse its scratch space for the
// Jacobi iterate and the defect. Never change row or child summation order.
struct SmallCycle {
    struct Grid {
        Matrix a;
        Index const *begin, *child, *parent;
    };
    static constexpr unsigned capacity = 3;
    Grid grid[capacity];
    Matrix bottom;
    unsigned count;
};

__global__ void smallCycle(SmallCycle grids) {
    __shared__ double work[threads];
    auto const i = threadIdx.x;
    for (unsigned l = 0; l < grids.count; ++l) {
        auto const &fine = grids.grid[l];
        auto const &a = fine.a;
        auto const &coarse = l + 1 < grids.count ? grids.grid[l + 1].a : grids.bottom;
        if (i < a.size) work[i] = a.inverse[i] * a.rhs[i];
        __syncthreads();
        if (i < a.size) a.phi[i] = fma(a.inverse[i], a.defect(i, work), work[i]);
        __syncthreads();
        if (i < a.size) work[i] = a.defect(i, a.phi);
        __syncthreads();
        if (i < coarse.size) {
            double sum = 0;
            for (Index k = fine.begin[i]; k < fine.begin[i + 1]; ++k)
                sum += work[fine.child[k]];
            coarse.rhs[i] = sum;
        }
        __syncthreads();
    }
    if (i == 0) grids.bottom.phi[0] = grids.bottom.rhs[0] / grids.bottom.mass[0];
    __syncthreads();
    auto const *correction = grids.bottom.phi;
    for (unsigned l = grids.count; l; --l) {
        auto const &fine = grids.grid[l - 1];
        auto const &a = fine.a;
        if (i < a.size) a.phi[i] += correction[fine.parent[i]];
        __syncthreads();
        if (i < a.size) work[i] = fma(a.inverse[i], a.defect(i, a.phi), a.phi[i]);
        __syncthreads();
        if (i < a.size) a.phi[i] = fma(a.inverse[i], a.defect(i, work), work[i]);
        __syncthreads();
        correction = a.phi;
    }
}

struct Map {
    std::vector<std::size_t> offset;
    Buffer<Index> indices;

    void build(std::vector<detail::Peer> const &peers, bool send, [[maybe_unused]] Index owned) {
        std::vector<Index> all;
        offset.reserve(peers.size() + 1);
        offset.push_back(0);
        for (auto const &peer : peers) {
            auto const &ids = send ? peer.send : peer.receive;
            // With one remote owner, Mesh appends every newly discovered
            // ghost to its only receive list in slot order.
            if (send || peers.size() != 2) {
                all.insert(all.end(), ids.begin(), ids.end());
            } else {
#ifndef NDEBUG
                for (std::size_t i = 0; i < ids.size(); ++i)
                    assert(ids[i] == owned + offset.back() + i);
#endif
            }
            offset.push_back(offset.back() + ids.size());
        }
        narrow(offset.back());
        if (!all.empty()) indices.upload(all.data(), all.size());
    }

    Index count() const { return static_cast<Index>(offset.back()); }
};

}    // namespace

struct Engine::Impl {
    Stream execution;
    cudaStream_t stream = execution.handle;
    Controls opts;
    std::size_t sites;
    Index n;
    Buffer<detail::Width> side;
    Buffer<double> x, scratch, wire;
    Buffer<uint2> cells;
    Buffer<unsigned char> axis;
    Buffer<int> status;
    Buffer<double2> partial;
    std::vector<Level> levels;
    Faces faces{};
    Map send, receive;
    Vector staging;
    std::size_t packets = 0, bytes = 0;
    std::exception_ptr failure;
    Buffer<double> values, spatial;
    Buffer<MaterialBand> bands;
    double maxAbsorption = 0.;
    bool varying = false, material = false, interleaved = false, moving = false;
    MaterialUnits units{};
    std::size_t groups = 0, size = 0;

    Impl(std::vector<Topology> const &graph, std::vector<detail::Peer> const &peers,
        std::vector<detail::Width> const &widths, std::vector<detail::Edge> const &boundary,
        std::vector<unsigned char> const &axes, std::vector<unsigned char> const &borderAxes,
        Controls controls)
      : opts(controls), sites(peers.size()), n(narrow(graph.front().rows)), levels(graph.size()) {
        send.build(peers, true, n);
        receive.build(peers, false, n);
        staging.resize(3ull * std::max(send.count(), receive.count()));
        wire.reserve(staging.size());
        if (!n) return;
        for (std::size_t l = 0; l < graph.size(); ++l)
            levels[l].build(graph[l], l + 1 < graph.size() ? &graph[l + 1] : nullptr,
                l == 0 ? &boundary : nullptr);
        auto const count = narrow(graph.front().edges.size() + boundary.size());
        std::vector<uint2> endpoints;
        endpoints.reserve(count);
        for (auto const &e : graph.front().edges) endpoints.push_back(make_uint2(e.a, e.b));
        for (auto const &e : boundary) endpoints.push_back(make_uint2(e.a, e.b));
        cells.upload(endpoints.data(), count);
        auto directions = axes;
        directions.insert(directions.end(), borderAxes.begin(), borderAxes.end());
        axis.upload(directions.data(), count);
        side.upload(widths.data(), widths.size());
        faces = {count, cells.data(), axis.data(), side.data()};
        x.reserve(widths.size());
        scratch.reserve(3 * widths.size());
        partial.reserve(std::min(maxPartials, blocks(n)));
        status.reserve(1);
        check(cudaStreamSynchronize(nullptr), "FLD graph upload");
    }

    // HPX may resume this task on a different worker. A CUDA error on one
    // owner must not strand another in its next exchange or reduction.
    template <class F>
    void local(F &&work) {
        if (failure || !n) return;
        try {
            int device;
            check(cudaGetDevice(&device), "FLD current device");
            if (device != execution.device)
                check(cudaSetDevice(execution.device), "FLD resume device");
            work();
            check(cudaGetLastError(), "FLD kernel");
        } catch (...) {
            failure = std::current_exception();
        }
    }

    void sync() {
        check(cudaStreamSynchronize(stream), "FLD stream completion");
    }

    template <class T>
    void read(T *host, T const *device, std::size_t count) {
        check(cudaMemcpyAsync(host, device, count * sizeof(T), cudaMemcpyDeviceToHost, stream),
            "FLD download");
        astro_cuda::recordTransfer(cudaMemcpyDeviceToHost, count * sizeof(T));
        sync();
    }

    void vote() {
        bool bad = bool(failure);
        if (sites > 1) bad = dist::maximum({double(bad), 0., 0., 0.})[0] != 0;
        if (failure) std::rethrow_exception(failure);
        if (bad) {
            failure = std::make_exception_ptr(std::runtime_error("FLD CUDA error on another locality"));
            std::rethrow_exception(failure);
        }
    }

    // Scatter only the unique boundary donors requested by each peer.
    // Use one buffer per destination, including all three slopes together.
    void halos(double *data, int fields = 1) {
        if (sites <= 1) return;
        std::vector<Vector> out(sites);
        if (send.count()) {
            local([&] {
                transfer<true><<<blocks(send.count()), threads, 0, stream>>>(
                    send.count(), send.indices.data(), fields, data, wire.data());
                read(staging.data(), wire.data(), std::size_t(fields) * send.count());
                for (std::size_t p = 0; p < sites; ++p) {
                    auto const first = fields * send.offset[p];
                    auto const end = fields * send.offset[p + 1];
                    if (first != end) {
                        out[p].assign(staging.begin() + first, staging.begin() + end);
                        bytes += (end - first) * sizeof(double);
                        ++packets;
                    }
                }
            });
        }
        auto in = sites == 2 ? detail::peerExchange(std::move(out)) : dist::exchange(std::move(out));
        if (receive.count()) {
            local([&] {
                for (std::size_t p = 0; p < sites; ++p) {
                    auto const first = fields * receive.offset[p];
                    auto const end = fields * receive.offset[p + 1];
                    if (in[p].size() != end - first)
                        throw std::runtime_error("FLD CUDA halo size mismatch");
                    std::copy(in[p].begin(), in[p].end(), staging.begin() + first);
                }
                std::size_t const length = std::size_t(fields) * receive.count() * sizeof(double);
                auto *target = sites == 2 ? data + std::size_t(fields) * n : wire.data();
                check(cudaMemcpyAsync(target, staging.data(), length, cudaMemcpyHostToDevice,
                    stream), "FLD halo upload");
                astro_cuda::recordTransfer(cudaMemcpyHostToDevice, length);
                if (sites == 2) return;
                transfer<false><<<blocks(receive.count()), threads, 0, stream>>>(
                    receive.count(), receive.indices.data(), fields, data, wire.data());
            });
        }
    }

    template <Measure what>
    double2 measure(Band field = {}, double peak = 0.) {
        constexpr bool maximum = what == Measure::range;
        double2 pair = make_double2(0., maximum ? -INFINITY : 0.);
        local([&] {
            auto const count = std::min(maxPartials, blocks(n));
            reduceRows<what><<<count, threads, 0, stream>>>(levels.front().a, field, x.data(),
                side.data(), scratch.data(), peak, partial.data());
            finish<maximum><<<1, threads, 0, stream>>>(count, partial.data(),
                what == Measure::verified ? status.data() : nullptr);
            read(&pair, partial.data(), 1);
        });
        if (sites > 1) {
            if constexpr (maximum) {
                auto const range = dist::maximum({pair.x, pair.y, double(bool(failure)), 0.});
                pair = make_double2(range[2] ? INFINITY : range[0], range[1]);
            } else {
                // Propagate a failure in the already scheduled reduction.
                std::array<double, 2> const localDots{failure ? NAN : pair.x, pair.y};
                auto const sums = sites == 2 ? detail::peerSum(localDots) : detail::globalSum(localDots);
                pair = make_double2(sums[0], sums[1]);
            }
        }
        if (failure) std::rethrow_exception(failure);
        if (!std::isfinite(pair.x) || (!maximum && !std::isfinite(pair.y)))
            throw std::runtime_error("CUDA FLD reduction failed or produced a nonfinite value");
        return pair;
    }

    void rebuild() {
        prepare<<<blocks(n), threads, 0, stream>>>(levels.front().a, side.data());
        for (std::size_t l = 1; l < levels.size(); ++l) {
            auto const &fine = levels[l - 1];
            auto const coarse = levels[l].a;
            fine.cells.sum(fine.a.mass, coarse.mass, stream);
            fine.faces.sum(fine.a.weight, coarse.weight, stream);
            prepare<<<blocks(coarse.size), threads, 0, stream>>>(coarse, nullptr);
        }
    }

    void cycle() {
        std::size_t const bottomLevel = levels.size() - 1;
        std::size_t cut = bottomLevel;
        while (cut && bottomLevel - cut < SmallCycle::capacity && levels[cut - 1].a.size <= threads)
            --cut;
        for (std::size_t l = 0; l < cut; ++l) {
            auto const &fine = levels[l];
            auto const a = fine.a;
            auto const count = blocks(a.size);
            jacobi<<<count, threads, 0, stream>>>(a, nullptr, a.work);
            jacobi<<<count, threads, 0, stream>>>(a, a.work, a.phi);
            defect<<<count, threads, 0, stream>>>(a);
            fine.cells.sum(a.work, levels[l + 1].a.rhs, stream);
        }
        if (cut == bottomLevel) {
            bottom<<<1, 1, 0, stream>>>(levels.back().a);
        } else {
            SmallCycle grids{};
            grids.bottom = levels.back().a;
            for (auto l = cut; l < bottomLevel; ++l) {
                auto const &fine = levels[l];
                grids.grid[grids.count++] = {fine.a, fine.cells.begin.data(),
                    fine.cells.child.data(), fine.parent.data()};
            }
            smallCycle<<<1, threads, 0, stream>>>(grids);
        }
        for (std::size_t l = cut; l; --l) {
            auto const &fine = levels[l - 1];
            auto const a = fine.a;
            auto const count = blocks(a.size);
            correct<<<count, threads, 0, stream>>>(a, fine.parent.data(), levels[l].a.phi);
            jacobi<<<count, threads, 0, stream>>>(a, a.phi, a.work);
            jacobi<<<count, threads, 0, stream>>>(a, a.work, a.phi);
        }
    }

    void solve(Band field, double chi, double const *opacity, double courant, Stats &stats) {
        auto const range = measure<Measure::range>(field);
        double const peak = range.x;
        if (peak == -range.y) return;
        auto const initial = measure<Measure::initial>(field, peak);
        double const target = opts.tolerance * opts.tolerance * initial.y;
        auto const a = n ? levels.front().a : Matrix{};
        auto const count = blocks(n);
        auto const residual = [&] {
            apply<true><<<count, threads, 0, stream>>>(a, side.data(), x.data(), a.rhs, field, peak);
        };
        halos(x.data());
        local([&] { slopes<<<count, threads, 0, stream>>>(a, faces, x.data(), scratch.data()); });
        halos(scratch.data(), 3);
        local([&] {
            if (faces.count)
                conductance<<<blocks(faces.count), threads, 0, stream>>>(faces, x.data(),
                    scratch.data(), a.weight, opts.dx, courant, opts.maxDiffusionLength, chi, opacity);
            rebuild();
            residual();
        });

        // The direction reuses gradient storage after conductance is frozen.
        // Likewise the product uses the fine V-cycle scratch between cycles.
        auto *p = scratch.data();
        double previous = 0;
        int cycles = 0;
        for (;;) {
            bool const last = cycles >= opts.maxCycles;
            if (!last) {
                local([&] { cycle(); });
                ++cycles;
                ++stats.cycles;
            }
            auto const dots = measure<Measure::dots>();
            if (dots.y <= target) {
                double const mass = measure<Measure::positive>().x;
                if (!(mass > 0)) break;
                double const factor = initial.x / mass;
                if (!(factor > 0 && std::isfinite(factor))) break;
                local([&] { normalize<<<count, threads, 0, stream>>>(n, x.data(), factor); });
                halos(x.data());
                local([&] {
                    residual();
                    check(cudaMemsetAsync(status.data(), 0, sizeof(int), stream), "FLD limit flag");
                    if (faces.count)
                        limitFlux<<<blocks(faces.count), threads, 0, stream>>>(
                            faces, x.data(), a.weight, courant, status.data());
                });
                auto const verified = measure<Measure::verified>();
                if (!verified.y && verified.x <= target) {
                    local([&] { commit<<<count, threads, 0, stream>>>(n, field, x.data(), peak); });
                    stats.relativeResidual = std::max(stats.relativeResidual,
                        std::sqrt(verified.x / initial.y));
                    return;
                }
                if (cycles >= opts.maxCycles) break;
                if (verified.y) {
                    local([&] {
                        rebuild();
                        residual();
                    });
                }
                previous = 0;
                continue;
            }
            if (last || !(dots.x > 0)) break;
            double const beta = previous ? dots.x / previous : 0.;
            local([&] { directionStep<<<count, threads, 0, stream>>>(a, p, beta); });
            halos(p);
            local([&] {
                apply<false><<<count, threads, 0, stream>>>(a, side.data(), p, a.work, field, peak);
            });
            double const denominator = measure<Measure::product>().x;
            if (!(denominator > 0)) break;
            double const alpha = dots.x / denominator;
            if (!(alpha > 0 && std::isfinite(alpha))) break;
            local([&] { update<<<count, threads, 0, stream>>>(a, x.data(), p, a.work, alpha); });
            previous = dots.x;
        }
        throw std::runtime_error("Composite FLD CUDA multigrid PCG did not converge");
    }
};

Engine::Engine(std::vector<Topology> const &graph, std::vector<detail::Peer> const &peers,
    std::vector<detail::Width> const &side, std::vector<detail::Edge> const &boundary,
    std::vector<unsigned char> const &axes, std::vector<unsigned char> const &borderAxes,
    Controls controls)
  : impl_(std::make_unique<Impl>(graph, peers, side, boundary, axes, borderAxes, controls)) {}

Engine::~Engine() = default;

std::size_t Engine::bytes() const { return impl_->bytes; }
std::size_t Engine::packets() const { return impl_->packets; }

void Engine::load(double const *values, std::size_t groups, bool interleaved, double const *spatial,
    MaterialBand const *bands, MaterialUnits units, LoadCheck checkMode) {
    auto &d = *impl_;
    d.groups = groups;
    d.interleaved = interleaved;
    d.varying = spatial != nullptr;
    d.moving = false;
    d.material = bands != nullptr;
    d.units = units;
    d.size = 0;
    d.failure = {};
    d.local([&] {
        if (!groups || groups > std::numeric_limits<std::size_t>::max() / d.n - interleaved)
            throw std::length_error("CUDA FLD invalid group count");
        d.size = d.n * (groups + interleaved);
        d.values.upload(values, d.size);
        if (spatial) d.spatial.upload(spatial, groups * d.n);
        if (bands) {
            d.maxAbsorption = 0.;
            for (std::size_t g = 0; g < groups; ++g) {
                double const absorption = bands[g].absorption;
                if (!(absorption >= 0. && std::isfinite(absorption))) {
                    // Reject at the existing step vote, including after a local load.
                    d.maxAbsorption = std::numeric_limits<double>::infinity();
                    break;
                }
                d.maxAbsorption = std::max(d.maxAbsorption, absorption);
            }
            d.bands.upload(bands, groups);
        }
        check(cudaStreamSynchronize(nullptr), "FLD initial upload");
    });
    if (checkMode == LoadCheck::collective)
        d.vote();
    else if (d.failure)
        std::rethrow_exception(d.failure);
}

Stats Engine::step(double const *extinction, double travel) {
    auto &d = *impl_;
    Stats stats{};
    double const courant = travel / d.opts.dx;
    if (!(courant > 0 && std::isfinite(courant)))
        throw std::invalid_argument("Invalid CUDA FLD step");
    for (std::size_t g = 0; g < d.groups; ++g) {
        Band field{};
        if (d.n) {
            auto const offset = d.interleaved ? g : g * d.n;
            field = {d.values.data() + offset, d.interleaved ? d.groups + 1 : 1};
        }
        auto const *opacity = d.varying && d.n ? d.spatial.data() + g * d.n : nullptr;
        d.solve(field, d.varying ? 0. : extinction[g], opacity, courant, stats);
    }
    if (d.material) {
        d.local([&] {
            // Positive travel makes the largest depth sufficient for every cell.
            if (!std::isfinite(travel * d.maxAbsorption))
                throw std::runtime_error("CUDA FLD material solve failed");
            check(cudaMemsetAsync(d.status.data(), 0, sizeof(int), d.stream), "FLD source flag");
            couple(d.values.data(), d.n, d.bands.data(), d.groups, d.units, travel, d.status.data(),
                d.stream, d.moving ? d.spatial.data() : nullptr);
            int failed;
            d.read(&failed, d.status.data(), 1);
            if (failed)
                throw std::runtime_error("CUDA FLD material solve failed");
        });
        // A failed source may have written trial bands. Quarantine the whole
        // batch on every owner until a fresh load replaces its contents.
        d.vote();
    }
    return stats;
}

void Engine::store(double *values) {
    auto &d = *impl_;
    d.local([&] { d.read(values, d.values.data(), d.size); });
    d.vote();
}

Stats Engine::moving(double *pack, std::vector<MaterialBand> const &bands, double const *extinction,
    MaterialUnits units, double dt, double travel, bool fixed, bool absorbs) {
    auto &d = *impl_;
    auto const groups = bands.size();
    auto const fields = groups + 3;
    d.interleaved = true;
    d.varying = false;
    d.material = absorbs;
    d.units = units;
    d.groups = groups;
    d.failure = {};
    d.local([&] {
        auto const limit = std::numeric_limits<std::size_t>::max() / sizeof(double);
        if (!groups || fields > std::numeric_limits<int>::max() ||
            groups + 5 > limit / (std::size_t(d.n) + d.receive.count()))
            throw std::length_error("Moving FLD CUDA buffer size");
        d.size = (groups + 5) * d.n;
        d.values.reserve(d.size);
        d.spatial.reserve(d.size + fields * d.receive.count());
        d.spatial.upload(pack, d.size);
        if (!d.moving) {
            // The moving solver has immutable frequency edges and opacities
            // for the lifetime of this hierarchy.
            d.bands.upload(bands.data(), groups);
            d.maxAbsorption = 0.;
            for (auto const &b : bands)
                d.maxAbsorption = std::max(d.maxAbsorption, b.absorption);
            if (!fixed) {
                d.staging.resize(fields * std::max(d.send.count(), d.receive.count()));
                d.wire.reserve(d.staging.size());
            }
        }
        check(cudaStreamSynchronize(nullptr), "Moving FLD upload");
        d.moving = true;
    });
    d.vote();
    if (!fixed) d.halos(d.n ? d.spatial.data() + 2ull * d.n : nullptr, int(fields));
    d.local([&] {
        check(cudaMemsetAsync(d.status.data(), 0, sizeof(int), d.stream), "Moving FLD status");
        movingFaces<<<blocks(d.n), threads, 0, d.stream>>>(d.levels.front().a, d.faces,
            d.spatial.data(), d.values.data(), d.bands.data(), groups, dt / d.opts.dx, fixed,
            d.status.data());
        int failed;
        d.read(&failed, d.status.data(), 1);
        if (failed) throw std::runtime_error("Invalid moving FLD trial");
    });
    d.vote();
    auto const result = step(extinction, travel);
    store(pack);
    return result;
}

Stats Engine::transport(double *values, double const *extinction, double travel) {
    // The public transport API commits each converged band independently.
    // Only copy back after a normal numerical failure, never a CUDA error.
    std::exception_ptr rejected;
    Stats stats;
    try {
        stats = step(extinction, travel);
    } catch (...) {
        rejected = std::current_exception();
    }
    if (rejected) impl_->vote();
    store(values);
    if (rejected) std::rethrow_exception(rejected);
    return stats;
}

}    // namespace fld::gpu
