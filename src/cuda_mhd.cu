#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_common.hpp"
#include "cuda_mhd.hpp"
#include "cuda_mhd_faces.hpp"
#include "cuda_mhd_flux.cuh"

namespace astro_cuda::mhd {
namespace {
    template <int D, int N>
    using B = Basis<D, N>;

    template <int D, int N>
    struct Traces {
        State u[D][2][B<D, N>::plane];
    };

    template <int D>
    struct Grid {
        Geometry<D> const *cells;
        double inverseRoot;
        __device__ Geometry<D> const &operator[](int c) const { return cells[c]; }
        __device__ double inverseH(int c) const { return cells[c].inverseH(inverseRoot); }
    };

    template <int D, int N>
    struct Packed {
        struct Modal {
            double const *data;
            bool ct;
            __device__ double const *operator[](int f) const {
                // The only evolved CT magnetic component is B_z in 2D.
                int const slot = D == 2 && ct && f == 7 ? 5 : f;
                return data + slot * B<D, N>::modes;
            }
        };
        struct Cell {
            Modal modal;
            double const *potential;
            double inverseH;
        };
        double const *data;
        Grid<D> geometry;
        bool ct;
        __device__ Cell operator[](int c) const {
            int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
            auto const *start = data + c * width;
            return {{start, ct}, start + (8 - D) * B<D, N>::modes, geometry.inverseH(c)};
        }
    };

    __device__ bool interior(State const &state, double meanDensity) {
        constexpr double eps = 0x1p-26;
        double const scale = state.scale();
        return state.u[3] > eps * meanDensity &&
            state.margin(scale) > (2 * eps) * (state.u[3] * scale) * (state.u[4] * scale);
    }

    template <int D, int N, class Cell>
    __device__ State sample(Basis<D, N> const &b, Cell const &x, Parameters const &p, int q) {
        using T = B<D, N>;
        State u{};
        for (int f = 0; f < 9; ++f) {
            if (p.ct && (f == 8 || (f >= 5 && f < 5 + D)))
                continue;
            for (int m = 0; m < T::modes; ++m)
                u.u[f] += x.modal[f][m] * b.synthesis[m][q];
        }
        if (p.ct) {
            for (int i = 0; i < D; ++i) {
                u.u[5 + i] += p.background[i];
                for (int j = i + 1; j < D; ++j) {
                    int const pair = i + j - 1;
                    double a = 0, d = 0;
                    for (int k = 0; k < T::block; ++k) {
                        double const v = x.potential[pair * T::block + k];
                        a += v * b.curl[pair][0][k][q];
                        d += v * b.curl[pair][1][k][q];
                    }
                    u.u[5 + i] += a * x.inverseH;
                    u.u[5 + j] += d * x.inverseH;
                }
            }
        }
        return u;
    }

#include "cuda_mhd_ader.cuh"

    // Within a substep only one interval of sorted levels advances.
    // The neighboring rings still contribute to the shared electric edges.
    struct Window {
        int first = 0, end = 0, parent = 0, children = 0;
        unsigned char const *mask = nullptr;

        __device__ bool active(int c) const { return !mask || (c >= first && c < end); }
        __device__ bool adjacent(int c) const {
            return c >= parent && c < children && (mask[c] & (c < first ? 1 : 2));
        }
        __device__ bool face(int c, int axis, bool ct) const {
            return active(c) || (ct && c >= parent && c < children &&
                (mask[c] & (1u << (axis + (c < first ? 2 : 5)))));
        }
    };

    template <int D, int N, bool cfl, class Cells, bool ader = false>
    __global__ void volume(B<D, N> const *table, Cells cells, Parameters p,
        Result<D, N> *out, Traces<D, N> *traces, double *speed, int *failed,
        Slab<D, N> slab = {}, Window window = {}, bool meansOnly = false) {
        using T = B<D, N>;
        auto const &b = *table;
        int const c = blockIdx.x;
        if (!window.active(c) && !window.adjacent(c))
            return;
        decltype(auto) x = cells[c];
        int const span = ader && !p.ct ? slab.period(c) : 1;
        if constexpr (ader)
            if (p.ct && slab.tick % slab.period(c))
                x.potential = slab.history + c * Device<D, N>::ctSize + (8 - D) * T::modes;
        int const q = threadIdx.x;
        __shared__ double flux[9][T::nodes];
        auto const base = sample<D, N>(b, x, p, q);
        auto u = base;
        State other{};
        bool const evaluate = !ader || !(slab.tick % span);
        if constexpr (ader) {
            if (evaluate) {
                u = slab.modes[c].at(base, b, q, slab.fraction(c, span, 0));
                other = slab.modes[c].at(base, b, q, slab.fraction(c, span, 1));
                if (!other.valid())
                    atomicExch(failed, 1);
            }
        }
        if (window.active(c) ? !u.valid() : (p.ct && !(u.u[3] > 0)))
            atomicExch(failed, 1);
        double const pressure = u.pressure(p.gamma);
        if constexpr (cfl) {
            for (int d = 0; d < D; ++d)
                flux[d][q] = u.speed(d, p.gamma, pressure);
            __syncthreads();
            if (q < D) {
                double high = 0;
                for (int k = 0; k < T::nodes; ++k)
                    high = fmax(high, flux[q][k]);
                // Nonnegative binary64 values have the same integer ordering.
                atomicMax(reinterpret_cast<unsigned long long *>(speed + q),
                    static_cast<unsigned long long>(__double_as_longlong(high)));
            }
            return;
        }
        auto &y = out[c];
        if constexpr (std::is_same_v<Cells, Packed<D, N>>) {
            // The first flux barrier makes these stores visible before
            // accumulation. The packed path never reads absent face slots.
            if (meansOnly) {
                // The constant test has zero spatial derivative. GLM
                // damping is the only fluid contribution in the volume.
                if (q < 9)
                    y.residual[q][0] = q == 8 && !p.ct ?
                        -p.damping * p.ch * x.inverseH * x.modal[8][0] : 0.;
            } else {
                for (int k = q; k < 9 * T::modes; k += T::nodes)
                    y.residual[k / T::modes][k % T::modes] = 0.;
            }
        }
        for (int i = 0; i < D; ++i) {
            int const stride = i == 0 ? T::plane : (i == D - 1 ? 1 : N + 1);
            int const digit = (q / stride) % (N + 1);
            if (digit == 0 || digit == N) {
                int const t = q / (stride * (N + 1)) * stride + q % stride;
                traces[c].u[i][digit == N][t] = base;
            }
            if (!evaluate || (meansOnly && !p.ct))
                continue;
            auto v = u.flux(i, p.ch, pressure);
            if constexpr (ader) {
                auto const w = other.flux(i, p.ch, other.pressure(p.gamma));
                for (int f = 0; f < 9; ++f)
                    v.u[f] = .5 * (v.u[f] + w.u[f]);
            }
            for (int f = 0; f < 9; ++f)
                flux[f][q] = v.u[f];
            __syncthreads();
            for (int k = q; !meansOnly && k < 9 * T::lower; k += T::nodes) {
                int const f = k / T::lower, m = k % T::lower;
                double a = 0;
                for (int t = 0; t < T::nodes; ++t)
                    a += b.derivative[i][m][t] * flux[f][t];
                y.residual[f][b.target[i][m]] += (2 * span * x.inverseH) * a;
            }
            if (p.ct) {
                for (int j = i + 1; j < D; ++j) {
                    int const pair = i + j - 1;
                    if (q < T::block) {
                        double a = 0;
                        for (int t = 0; t < T::nodes; ++t)
                            a += b.electric[pair][q][t] * flux[5 + j][t];
                        y.electric[pair * T::block + q] = a;
                    }
                }
            }
            __syncthreads();
        }
        if (evaluate && !meansOnly && !p.ct && q < T::modes) {
            double psi = x.modal[8][q];
            if constexpr (ader)
                if (q < T::lower) {
                    auto const &a = slab.modes[c];
                    psi += .5 * (a.increment(8, q, slab.fraction(c, span, 0)) +
                        a.increment(8, q, slab.fraction(c, span, 1)));
                }
            y.residual[8][q] -= span * p.damping * p.ch * x.inverseH * psi;
        }
    }

    template <int D, int N>
    __device__ int rightCell(Input<D, N> const &x, int, int i) {
        return x.neighbor[i];
    }

    template <int D>
    __device__ int rightCell(Geometry<D> const &x, int c, int i) {
        return x.next[i] ? c + x.next[i] : -1;
    }

    template <int D, int N, class Cells, bool ader = false>
    __global__ void faces(Cells const *cells, int count, Parameters p,
        Traces<D, N> const *traces, Result<D, N> *out, Slab<D, N> slab = {},
        int *failed = nullptr, Window window = {}) {
        constexpr int plane = B<D, N>::plane;
        int const k = blockIdx.x * blockDim.x + threadIdx.x;
        int const c = k / (D * plane);
        if (c >= count)
            return;
        int const i = (k / plane) % D, q = k % plane;
        int const right = rightCell(cells[c], c, i);
        if (right < 0 || right >= count)
            return;
        if (!window.face(c, i, p.ct))
            return;
        auto const l = traces[c].u[i][1][q];
        auto r = traces[right].u[i][0][q];
        State f;
        if constexpr (ader) {
            f = slab.faceFlux(l, r, c, right, i, q, -1, -1, p, failed);
        } else {
            if (!window.active(c) && (!l.valid() || !r.valid()))
                atomicExch(failed, 1);
            if (p.ct)
                r.u[5 + i] = l.u[5 + i];
            f = solve(l, r, i, p.ch, p.gamma, p.hlld);
        }
        for (int j = 0; j < 9; ++j)
            out[c].flux[i][j][q] = f.u[j];
    }

    // The same tangential moments as MHD::applyFlux on an unsplit face.
    // Endpoint rows select a node. Interior rows project onto P_(m-1).
    template <int D, int N>
    __device__ double edgeMoment(Basis<D, N> const &b, double const *flux,
        int axis, int tangent, int m, int k) {
        constexpr int Q = N + 1;
        int const sj = D == 3 && tangent < 3 - axis - tangent ? Q : 1;
        int const sk = sj == 1 ? Q : 1;
        auto const line = [&](int q) {
            if constexpr (D == 2) {
                return flux[q];
            } else {
                double value = 0;
                for (int r = 0; r < Q; ++r)
                    value += b.edge[k][r] * flux[q * sj + r * sk];
                return value;
            }
        };
        if (m == 0 || m == N)
            return line(m);
        double value = 0;
        for (int q = 0; q < Q; ++q)
            value += b.edge[m - 1][q] * line(q);
        return value;
    }

    // Preserve the host DG contraction order and its explicit scalar fma.
    template <int D, int N>
    __device__ double projectFace(Basis<D, N> const &b, int mode, double const *flux) {
        auto const line = [&](int q) {
            auto const *weights = b.project[mode][D - 2];
            double value = weights[0] * flux[q];
            for (int r = 1; r <= N; ++r)
                value = __fma_rn(weights[r], flux[q + r], value);
            return value;
        };
        if constexpr (D == 2) {
            return line(0);
        } else {
            auto const *weights = b.project[mode][0];
            double value = weights[0] * line(0);
            for (int q = 1; q <= N; ++q)
                value = __fma_rn(weights[q], line(q * (N + 1)), value);
            return value;
        }
    }

    // A single thread owns each residual or electric moment. Gather the
    // shared Riemann solve in host order (axis, low face, high face).
    template <int D, int N>
    __global__ void gather(Basis<D, N> const *table, Grid<D> geometry,
        bool ct, Result<D, N> const *terms, int const *failed, double *output, Window window,
        bool meansOnly) {
        using T = B<D, N>;
        auto const &b = *table;
        int const c = blockIdx.x, t = threadIdx.x;
        auto const &cell = geometry[c];
        auto const hasFace = [&](int d, bool high) {
            int const stride = high ? cell.next[d] : cell.previous[d];
            return stride > 0 && stride <= (high ? int(gridDim.x) - 1 - c : c) &&
                window.face(high ? c : c - stride, d, ct);
        };
        int const fluid = (ct ? 8 - D : 9) * (meansOnly ? 1 : T::modes);
        int const width = fluid + (ct ? T::dofs : 0);
        auto *result = output + c * width;
        if (!c && !t)
            output[gridDim.x * width] = *failed;
        if (!window.active(c) && (!ct || !window.adjacent(c))) {
            if (ct)
                for (int slot = t; slot < T::dofs; slot += blockDim.x)
                    result[fluid + slot] = 0.;
            return;
        }
        for (int slot = t; window.active(c) && slot < fluid; slot += blockDim.x) {
            int const field = meansOnly ? slot : slot / T::modes;
            int const m = meansOnly ? 0 : slot % T::modes;
            int const f = D == 2 && ct && field == 5 ? 7 : field;
            double value = terms[c].residual[f][m];
            for (int d = 0; d < D; ++d) {
                for (int side = 0; side < 2; ++side) {
                    if (!hasFace(d, side))
                        continue;
                    int const owner = side ? c : c - cell.previous[d];
                    auto const *flux = terms[owner].flux[d][f];
                    double const modal = projectFace(b, b.trace[d][m], flux);
                    double const scale = (side ? -2. : 2.) * geometry.inverseH(c);
                    value += scale * (b.lift[d][side][m] * modal);
                }
            }
            result[slot] = value;
        }
        if (!ct)
            return;
        constexpr int depth = D == 3 ? N : 1, Q = N + 1;
        for (int slot = t; slot < T::dofs; slot += blockDim.x) {
            int const pair = slot / T::block;
            int const i = pair == 2 ? 1 : 0, j = pair == 0 ? 1 : 2;
            int const node = (slot % T::block) / depth, k = slot % depth;
            int const a = node / Q, h = node % Q;
            double value = terms[c].electric[slot];
            if ((a == 0 || a == N) && hasFace(i, a == N)) {
                int const owner = a == 0 ? c - cell.previous[i] : c;
                value += edgeMoment(b, terms[owner].flux[i][5 + j], i, j, h, k);
            }
            if ((h == 0 || h == N) && hasFace(j, h == N)) {
                int const owner = h == 0 ? c - cell.previous[j] : c;
                value -= edgeMoment(b, terms[owner].flux[j][5 + i], j, i, a, k);
            }
            result[fluid + slot] = value;
        }
    }

    // Patch interfaces and coarse-fine subfaces.
    constexpr int seamsPerBlock = 8;

    template <int D, int N>
    __device__ State subface(FaceOperators<D, N> const &op, State const *native,
        int half, int q) {
        State result{};
        for (int i = 0; i < Basis<D, N>::plane; ++i) {
            double const w = op.interpolate[half][q][i];
            for (int f = 0; f < 9; ++f)
                result.u[f] += w * native[i].u[f];
        }
        return result;
    }

    // Native nodes cover the fine trace. On a coarse side, reconstruct
    // just the face in shared memory for CFL and post-stage checks.
    template <int D, int N, bool warp>
    __global__ void checkSubfaces(Basis<D, N> const *basis, Packed<D, N> cells,
        Parameters p, Seam const *faces, int mixed, FaceOperators<D, N> const *op,
        int *failed, double *speed, int first = 0, int end = 0) {
        constexpr int plane = Basis<D, N>::plane;
        int const row = threadIdx.x / plane, q = threadIdx.x % plane;
        int const i = blockIdx.x * seamsPerBlock + row;
        __shared__ State native[seamsPerBlock][plane];
        if (i < mixed) {
            auto const f = faces[i];
            int const c = f.coarseLeft ? f.left : f.right;
            int const stride = f.axis == 0 ? plane : (f.axis == D - 1 ? 1 : N + 1);
            int const t = (q / stride * (N + 1) + (f.coarseLeft ? N : 0)) * stride + q % stride;
            native[row][q] = sample<D, N>(*basis, cells[c], p, t);
        }
        __syncthreads();
        // Ignored and failed nodes contribute zero and still participate
        // in the shuffle. A null speed selects the post-stage check only.
        unsigned long long high[D]{};
        if (i < mixed) {
            auto const f = faces[i];
            int const c = f.coarseLeft ? f.left : f.right;
            if (!end || (first <= c && c < end)) {
                auto const u = subface(*op, native[row], f.half, q);
                if (!interior(u, cells[c].modal[3][0])) {
                    atomicExch(failed, 1);
                } else if (speed) {
                    double const pressure = u.pressure(p.gamma);
                    for (int d = 0; d < D; ++d) {
                        auto const value = static_cast<unsigned long long>(
                            __double_as_longlong(u.speed(d, p.gamma, pressure)));
                        if constexpr (warp)
                            high[d] = value;
                        else
                            atomicMax(reinterpret_cast<unsigned long long *>(speed + d), value);
                    }
                }
            }
        }
        if constexpr (warp) {
            // The P1 2D block has 24 threads, so use three complete 8-lane
            // groups there. All other supported blocks contain full warps.
            constexpr int threads = plane * seamsPerBlock;
            static_assert(threads == 24 || threads % 32 == 0);
            constexpr int width = threads == 24 ? 8 : 32;
            constexpr unsigned lanes = threads == 24 ? 0x00ffffffu : 0xffffffffu;
            for (int d = 0; d < D; ++d) {
                auto value = high[d];
                for (int delta = width / 2; delta; delta /= 2)
                    value = max(value, __shfl_down_sync(lanes, value, delta, width));
                if (threadIdx.x % width == 0 && value)
                    atomicMax(reinterpret_cast<unsigned long long *>(speed + d), value);
            }
        }
    }

    // PTX compiled for compute_80 can also execute on later devices.
    // Query the actual device once when constructing a mixed mesh.
    bool useWarpCfl() {
        int const device = deviceIndex();
        int major, minor;
        check(cudaDeviceGetAttribute(&major, cudaDevAttrComputeCapabilityMajor, device),
            "MHD device capability major");
        if (major != 8)
            return false;
        check(cudaDeviceGetAttribute(&minor, cudaDevAttrComputeCapabilityMinor, device),
            "MHD device capability minor");
        return minor == 0 || minor == 6;
    }

    template <int D, int N>
    auto subfaceKernel(bool warp, bool cfl) {
        return warp && cfl ? checkSubfaces<D, N, true> : checkSubfaces<D, N, false>;
    }

    template <int D, int N>
    __host__ __device__ constexpr int seamSize(bool ct) {
        using T = Basis<D, N>;
        // Store each fluid projection once. CT also needs tangential
        // induction fluxes at Lobatto points, including the endpoints.
        return ct ? (8 - D) * T::surface + (D - 1) * T::plane : 9 * T::surface;
    }

#include "cuda_mhd_seams.cuh"

#include "cuda_mhd_stages.cuh"

#include "cuda_mhd_subcycle.cuh"

    thread_local std::size_t acceptedSteps = 0;
    thread_local WenoWork acceptedWeno;

    // Include the final validation bit in the single state download.
    __global__ void stamp(double *destination, int const *failed) {
        *destination = *failed;
    }

    template <int D, int N>
    struct Stages {
        FaceSolver<D, N> seams;
        Buffer<double> state;
        Buffer<StagePlan::Member> members;
        Buffer<StagePlan::Group> groups;
        Buffer<StagePlan::Copy> copies, rim;
        Buffer<StagePlan::Hanging> hanging;
        Buffer<StagePlan::Stencil> stencils;
        Buffer<StagePlan::Fine> fine;
        int shared, sameLevel;
        std::vector<int> hangingEnds, levels;
        Buffer<TimeModes<D, N>> prediction;
        Buffer<SubcyclePlan::Donor> coarse;
        Buffer<int> fineCells;
        Buffer<unsigned char> mask;
        std::vector<SubcyclePlan::Band> bands;
        Buffer<double> dense, temporary;

        Stages(StagePlan const &plan, FacePlan<D, N> const &faces)
          : shared(int(plan.groups.size())), sameLevel(int(plan.copies.size())),
            hangingEnds(plan.hangingEnds), levels(plan.levels) {
            seams.configure(faces);
            members.upload(plan.members.data(), plan.members.size());
            groups.upload(plan.groups.data(), shared);
            copies.upload(plan.copies.data(), sameLevel);
            hanging.upload(plan.hanging.data(), plan.hanging.size());
            stencils.upload(plan.stencils.data(), plan.stencils.size());
            fine.upload(plan.fine.data(), plan.fine.size());
        }

        template <bool electric>
        void synchronize(Basis<D, N> const *basis, double *values, int level = -1,
            bool mixedOnly = false) const {
            constexpr int depth = Basis<D, N>::depth;
            TraceRange range{};
            if (level >= 0)
                range = {levels[level] * Device<D, N>::ctSize,
                    levels[level + 1] * Device<D, N>::ctSize, mixedOnly};
            if (!electric && sameLevel && !mixedOnly)
                copyTraces<depth><<<(sameLevel * depth + 127) / 128, 128>>>(
                    values, copies.data(), sameLevel, range);
            if (shared)
                shareEdges<D, N, electric><<<(shared + 127) / 128, 128>>>(
                    values, members.data(), groups.data(), shared, range);
            int first = 0;
            for (int end : hangingEnds) {
                int const count = end - first;
                int const work = count * (N + 1) * depth;
                prolongTraces<D, N><<<(work + 127) / 128, 128>>>(
                    basis, values, hanging.data() + first, count, range);
                first = end;
            }
            check(cudaGetLastError(), "MHD constrained transport");
        }
    };

    template <int D, int N>
    class Batch final : public Device<D, N> {
        struct Block {
            Buffer<Geometry<D>> geometry;
            Buffer<double> state;
            double inverseRoot;
            int count;
            bool ct, keep, pending = false;
        };
        struct Status {
            double speed[D];
            int failed;
        };
        Buffer<B<D, N>> basis;
        Buffer<Input<D, N>> cells;
        Buffer<Result<D, N>> result;
        Buffer<double> scratch;
        Buffer<Status> status{1};
        std::vector<Block> blocks;
        Buffer<double> streaming;
        std::unique_ptr<Stages<D, N>> stages;
        std::size_t remaining;

        template <bool ader = false, class Data, class Layout>
        void terms(Data data, Layout const *layout, int n, Parameters p, int *failed, bool resident,
            Slab<D, N> slab = {}, Window window = {}, Register reg = {}, bool meansOnly = false) {
            result.reserve(n);
            // The seam and interior solves are the last readers of the
            // traces. Reuse their allocation for all compact stage rates.
            constexpr auto words = sizeof(Traces<D, N>) / sizeof(double);
            static_assert(words * sizeof(double) == sizeof(Traces<D, N>));
            static_assert(words > Device<D, N>::ctSize && words > Device<D, N>::glmSize);
            scratch.reserve(n * words);
            auto *traces = reinterpret_cast<Traces<D, N> *>(scratch.data());
            constexpr bool packed = std::is_same_v<Data, Packed<D, N>>;
            if constexpr (!packed)
                check(cudaMemset(result.data(), 0, n * sizeof(Result<D, N>)), "MHD residuals");
            volume<D, N, false, Data, ader><<<n, B<D, N>::nodes>>>(basis.data(), data, p,
                result.data(), traces, nullptr, failed, slab, window, meansOnly);
            check(cudaGetLastError(), "MHD volume integration");
            int const work = n * D * B<D, N>::plane;
            faces<D, N, Layout, ader><<<(work + 127) / 128, 128>>>(
                layout, n, p, traces, result.data(), slab, failed, window);
            check(cudaGetLastError(), "MHD numerical fluxes");
            if constexpr (packed) {
                if (resident)
                    stages->seams.template flux<ader>(basis.data(), p, traces, failed, slab, window, reg);
                constexpr int threads = D == 3 ? 128 : 64;
                gather<D, N><<<n, threads>>>(basis.data(), data.geometry, p.ct,
                    result.data(), failed, scratch.data(), window, meansOnly);
                check(cudaGetLastError(), "MHD interior lifts");
                if (resident)
                    stages->seams.add(basis.data(), data.geometry, p, scratch.data(), window);
            }
        }

        template <class Data, class Layout, class Output>
        bool run(Data data, Layout const *layout, int n, Parameters p,
            Output *out, double *maximum, bool meansOnly = false) {
            check(cudaMemset(status.data(), 0, sizeof(Status)), "MHD validation and speed bounds");
            int *failed = &status.data()->failed;
            if (maximum) {
                volume<D, N, true><<<n, B<D, N>::nodes>>>(basis.data(), data, p,
                    nullptr, nullptr, status.data()->speed, failed);
                check(cudaGetLastError(), "MHD wave speeds");
                if constexpr (std::is_same_v<Output, double>) {
                    if (stages)
                        stages->seams.check(basis.data(), data.geometry, p, data.data,
                            failed, status.data()->speed);
                }
            } else {
                terms(data, layout, n, p, failed, false, {}, {}, {}, meansOnly);
                if constexpr (std::is_same_v<Output, double>) {
                    int const width = Device<D, N>::rateSize(p.ct, meansOnly);
                    scratch.download(out, n * width + 1);
                    return !out[n * width];
                } else {
                    result.download(out, n);
                }
            }
            Status host;
            status.download(&host, 1);
            if (maximum)
                for (int d = 0; d < D; ++d)
                    maximum[d] = host.speed[d];
            return !host.failed;
        }

    public:
        Batch(B<D, N> const &b, int n)
          : remaining(n * (sizeof(Result<D, N>) + sizeof(Traces<D, N>))) {
            basis.upload(&b, 1);
        }

        bool apply(Input<D, N> const *x, int n, Parameters p, Result<D, N> *out,
            double *maximum) override {
            invalidate();
            cells.upload(x, n);
            return run(cells.data(), cells.data(), n, p, out, maximum);
        }

        void addBatch(Geometry<D> const *geometry, int n, bool ct, double inverseRoot) override {
            if (stages)
                throw std::logic_error("Cannot extend a prepared MHD stage layout");
            auto &block = blocks.emplace_back();
            block.geometry.upload(geometry, n);
            block.inverseRoot = inverseRoot;
            block.count = n;
            block.ct = ct;
            // Bound retained mutable data by one batch of solver scratch.
            // Larger hierarchies stream the excess through a shared buffer.
            auto const bytes = n * sizeof(double) *
                (ct ? Device<D, N>::ctSize : Device<D, N>::glmSize);
            block.keep = bytes <= remaining;
            if (block.keep)
                remaining -= bytes;
        }

        bool retained(std::size_t batch) const override {
            return blocks.at(batch).pending;
        }

        void invalidate() noexcept override {
            for (auto &block : blocks)
                block.pending = false;
        }

        bool applyPacked(std::size_t batch, int first, int n, double const *state,
            Parameters p, double *out, double *maximum, PackedOutput output, double fineDt) override {
            auto &block = blocks.at(batch);
            bool const pending = std::exchange(block.pending, false);
            bool const whole = !first && n == block.count;
            if (block.ct != p.ct || first < 0 || n <= 0 || first > block.count - n)
                throw std::logic_error("Mismatched MHD batch geometry");
            if ((!maximum && !out) || (maximum && output != PackedOutput::modal))
                throw std::logic_error("Mismatched MHD batch output");
            if (stages && maximum && !whole)
                throw std::logic_error("MHD stage CFL requires the full layout");
            auto &values = block.keep ? block.state : streaming;
            if (state) {
                values.upload(state, n * (p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize));
            } else if (!pending || maximum || !whole) {
                throw std::logic_error("No unchanged MHD state from CFL");
            }
            auto const *geometry = block.geometry.data() + first;
            Packed<D, N> const data{values.data(), {geometry, block.inverseRoot}, p.ct};
            if (output == PackedOutput::predictor || output == PackedOutput::localPredictor) {
                // The caller selects only levels starting a new interval,
                // so every cell in the slice starts at local phase zero.
                constexpr int stride = Device<D, N>::predictorSize;
                static_assert(sizeof(TimeModes<D, N>) == stride * sizeof(double));
                int const length = n * stride;
                scratch.reserve(length + 1);
                int *failed = &status.data()->failed;
                check(cudaMemset(failed, 0, sizeof(int)), "MHD predictor validation");
                predictTime<D, N><<<n, B<D, N>::nodes>>>(basis.data(), data, p, fineDt,
                    output == PackedOutput::localPredictor, 0,
                    reinterpret_cast<TimeModes<D, N> *>(scratch.data()), failed);
                check(cudaGetLastError(), "MHD streamed ADER predictor");
                stamp<<<1, 1>>>(scratch.data() + length, failed);
                check(cudaGetLastError(), "MHD predictor acceptance");
                scratch.download(out, length + 1);
                if (out[length])
                    return false;
                acceptedWeno.predictorCells += n;
                return true;
            }
            bool const meansOnly = output == PackedOutput::means;
            bool const accepted = run(data, geometry, n, p, out, maximum, meansOnly);
            if (accepted && !maximum && meansOnly)
                acceptedWeno.rkCells += n;
            block.pending = accepted && maximum && whole && block.keep;
            return accepted;
        }

        void prepare(StagePlan const &plan, FacePlan<D, N> const &faces) override {
            if (blocks.size() != 1 || !blocks[0].keep || blocks[0].ct != faces.ct)
                throw std::logic_error("MHD stages require a single complete layout");
            // Either buffer can be the final output (including its status).
            auto &block = blocks.front();
            int const width = faces.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
            block.state.reserve(block.count * width + 1);
            stages = std::make_unique<Stages<D, N>>(plan, faces);
        }

        void prepareLocal(SubcyclePlan const &plan) override {
            if (!stages || stages->levels.size() != plan.bands.size() + 2 ||
                plan.mask.size() != size_t(blocks.front().count))
                throw std::logic_error("Missing MHD hierarchy for subcycling");
            auto &s = *stages;
            int const width = blocks[0].ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
            s.bands = plan.bands;
            s.rim.upload(plan.rim.data(), plan.rim.size());
            s.coarse.upload(plan.coarse.data(), plan.coarse.size());
            s.fineCells.upload(plan.fine.data(), plan.fine.size());
            s.mask.upload(plan.mask.data(), plan.mask.size());
            s.dense.reserve(plan.coarse.size() * N * width);
            int largest = 0;
            for (auto const &band : s.bands)
                if (band.neighbors > largest)
                    largest = band.neighbors;
            s.temporary.reserve(largest * width);
        }

        bool advance(Parameters p, double dt, bool limited, double *out,
            bool local, bool ader) override {
            if (!stages || p.ct != blocks.front().ct || !std::exchange(blocks.front().pending, false))
                throw std::logic_error("MHD stages require unchanged CFL data");
            auto &block = blocks.front();
            auto const *layout = block.geometry.data();
            Grid<D> const grid{layout, block.inverseRoot};
            int const n = block.count;
            int const width = p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
            int const length = n * width;
            auto &s = *stages;
            if (local && (s.levels.size() < 3 || s.levels.size() > 32 ||
                    (!ader && s.bands.size() + 2 != s.levels.size())))
                throw std::logic_error("Unprepared local MHD stage clock");
            s.state.reserve(length + 1);
            // ADER advances the CFL input in place. The alternate buffer
            // holds the frozen parent potential and pending corrector sums.
            if (ader)
                std::swap(s.state, block.state);
            auto *base = block.state.data();
            auto *state = s.state.data();
            int *failed = &status.data()->failed;
            int const last = local ? int(s.levels.size()) - 2 : 0;
            int const ticks = 1 << last;
            double const fineDt = dt / ticks;
            Slab<D, N> slab{nullptr, layout, basis.data(), base, 0, local};
            // Carry one rejection bit through the complete interval. The
            // original host fields remain available for a rejected attempt.
            auto const finish = [&](int level, bool mixedOnly = false) {
                int const first = level < 0 ? 0 : s.levels[level];
                int const end = level < 0 ? n : s.levels[level + 1];
                if (end == first)
                    return;
                if constexpr (D == 2 && N == 2) {
                    if (limited && !mixedOnly)
                        limitSlopes<<<(end - first + 127) / 128, 128>>>(state, end - first, p.ct,
                            s.stencils.data(), s.fine.data(), first, slab);
                }
                if (p.ct)
                    s.template synchronize<false>(basis.data(), state, level, mixedOnly);
                Grid<D> const slice{layout + first, grid.inverseRoot};
                checkStage<D, N><<<end - first, B<D, N>::nodes>>>(basis.data(), slice,
                    state + first * width, p, limited, failed);
                check(cudaGetLastError(), "MHD stage positivity");
                s.seams.check(basis.data(), grid, p, state, failed, nullptr, first, end);
            };

            if (ader) {
                s.prediction.reserve(n);
                slab.modes = s.prediction.data();
                for (int tick = 0; tick < ticks; ++tick) {
                    slab.tick = tick;
                    Packed<D, N> const input{state, grid, p.ct};
                    predictTime<D, N><<<n, B<D, N>::nodes>>>(basis.data(), input, p, fineDt,
                        local, tick, s.prediction.data(), failed);
                    check(cudaGetLastError(), "MHD local ADER predictor");
                    terms<true>(input, layout, n, p, failed, true, slab);
                    if (p.ct)
                        s.template synchronize<true>(basis.data(), scratch.data());
                    advanceTime<D, N><<<n, D == 3 ? 128 : 64>>>(state, base,
                        scratch.data(), slab, p.ct, fineDt);
                    check(cudaGetLastError(), "MHD ADER corrector");
                    slab.tick = tick + 1;
                    if (slab.tick == ticks)
                        finish(-1);
                    else
                        for (int l = 1; l <= last; ++l)
                            if (!(slab.tick % (ticks >> l)))
                                finish(l);
                }
            } else if (local) {
                auto const window = [&](int l, int high) {
                    return Window{s.levels[l], s.levels[high + 1], l ? s.levels[l - 1] : 0,
                        high < last ? s.levels[high + 2] : n, s.mask.data()};
                };
                auto const derivative = [&](int l, int stage, double step, bool initial) {
                    double const b = N == 2 ? .5 : (stage == 2 ? 2. / 3 : 1. / 6);
                    Packed<D, N> const input{initial ? base : state, grid, p.ct};
                    terms(input, layout, n, p, failed, true, slab, window(l, stage ? l : last),
                        Register{nullptr, step * b, stage == 0});
                    if (p.ct)
                        s.template synchronize<true>(basis.data(), scratch.data());
                };
                auto const save = [&](int l, int stage) {
                    auto const band = s.bands[l];
                    if (band.count)
                        saveBand<<<(band.count * width + 127) / 128, 128>>>(s.coarse.data(),
                            scratch.data(), s.dense.data(), band.coarse, band.count, width, N,
                            stage, dt / (1 << l));
                };
                auto const start = [&](int l) {
                    derivative(l, 0, dt / (1 << l), !l);
                    for (int k = l; k < last; ++k)
                        save(k, 0);
                    int const count = n - s.levels[l];
                    startLevels<<<(count * width + 127) / 128, 128>>>(layout, base, state,
                        scratch.data(), s.levels[l], count, width, fineDt, l != 0);
                    check(cudaGetLastError(), "MHD joint Euler stages");
                };
                // Each rim entry is a disjoint destination on an idle cell.
                auto const copyRim = [&](int first, int end) {
                    constexpr int depth = B<D, N>::depth;
                    int const count = end - first;
                    if (count)
                        copyTraces<depth><<<(count * depth + 127) / 128, 128>>>(
                            state, s.rim.data() + first, count, TraceRange{});
                };
                auto const complete = [&](auto const &recurse, int l, bool second) -> void {
                    double const step = dt / (1 << l);
                    auto const parent = [&](int next, double weight) {
                        if (!l)
                            return;
                        auto const band = s.bands[l - 1];
                        if (band.count)
                            parentValues<D, N><<<(band.count * width + 127) / 128, 128>>>(
                                s.coarse.data(), band.coarse, band.count, width, base, state,
                                scratch.data(), s.dense.data(), step, weight, next, second);
                        copyRim(band.coarseBegin, band.fineBegin);
                        if (band.overlapsParent)
                            s.template synchronize<false>(basis.data(), state, l - 1, true);
                    };
                    auto const provisional = [&](int stage, bool restore) {
                        if (l == last)
                            return;
                        auto const band = s.bands[l];
                        if (band.neighbors)
                            fineValues<<<(band.neighbors * width + 127) / 128, 128>>>(
                                s.fineCells.data() + band.fine, band.neighbors, width,
                                base, state, s.temporary.data(), stage == 1, restore);
                        copyRim(band.fineBegin, band.end);
                        if (p.ct && !restore) {
                            int const top = stage == 1 ? last :
                                (l + 1 < last && s.bands[l + 1].overlapsParent ? l + 2 : l + 1);
                            for (int child = l + 1; child <= top; ++child)
                                s.template synchronize<false>(basis.data(), state, child, true);
                        }
                    };
                    parent(1, second ? 1. : 0.);
                    for (int stage = 1; stage < N; ++stage) {
                        finish(l);
                        provisional(stage, false);
                        derivative(l, stage, step, false);
                        provisional(stage, true);
                        if (l < last && stage == 1 && N == 3)
                            save(l, 1);
                        int const offset = s.levels[l] * width;
                        int const count = s.levels[l + 1] * width - offset;
                        double const weight = N == 2 ? .5 : (stage == 1 ? .25 : 2. / 3);
                        if (count)
                            updateStage<<<(count + 127) / 128, 128>>>(base + offset,
                                scratch.data() + offset, state + offset, count, step, weight, false);
                        parent(stage + 1, weight);
                    }
                    if (l < last) {
                        recurse(recurse, l + 1, false);
                        start(l + 1);
                        recurse(recurse, l + 1, true);
                        s.seams.template add<true>(basis.data(), grid, p, state, window(l, l));
                    }
                    finish(l);
                    if (limited && p.ct && l < last)
                        finish(l + 1, true);
                };
                start(0);
                complete(complete, 0, false);
            } else {
                for (int stage = 0; stage < N; ++stage) {
                    Packed<D, N> const data{stage ? state : base, grid, p.ct};
                    terms(data, layout, n, p, failed, true);
                    if (p.ct)
                        s.template synchronize<true>(basis.data(), scratch.data());
                    double const weight = !stage ? 1. : (N == 2 ? .5 : (stage == 1 ? .25 : 2. / 3));
                    updateStage<<<(length + 127) / 128, 128>>>(base, scratch.data(), state,
                        length, dt, weight, !stage);
                    finish(-1);
                }
            }
            stamp<<<1, 1>>>(state + length, failed);
            check(cudaGetLastError(), "MHD stage acceptance");
            stages->state.download(out, length + 1);
            if (out[length])
                return false;
            ++acceptedSteps;
            return true;
        }
    };
}    // namespace

std::size_t completedSteps() noexcept {
    return acceptedSteps;
}

WenoWork wenoWork() noexcept {
    return acceptedWeno;
}

template <int D, int N>
bool Device<D, N>::fits(std::size_t count, std::size_t interfaces, bool ct, bool mixed) {
    // Check both packed offset ranges before any products. Reserve headroom
    // for other modules and concurrent allocations on this device.
    std::size_t const width = ct ? ctSize : glmSize;
    std::size_t const seam = seamSize<D, N>(ct);
    constexpr std::size_t limit = std::numeric_limits<int>::max() - 128;
    if (!count || count > limit / width || interfaces > limit / seam)
        return false;
    std::size_t available, total;
    check(cudaMemGetInfo(&available, &total), "MHD stage memory budget");
    // A cell can belong to at most one coarse and one fine band. Budget
    // for changing integrators on a warm hierarchy without evicting data.
    // Each face-interior or edge line is a destination at most once
    // per donor role. Reserve both roles for overlapping rings.
    constexpr int lines = 2 * D * (D - 1) * (N - 1) + 4 * B<D, N>::pairs;
    std::size_t const bands = mixed ? sizeof(SubcyclePlan::Donor) + sizeof(int) + 1 +
        (N + 1) * width * sizeof(double) + (ct ? 2 * lines * sizeof(StagePlan::Copy) : 0) : 0;
    std::size_t const cellBytes = sizeof(Result<D, N>) + sizeof(Traces<D, N>) +
        sizeof(TimeModes<D, N>) + bands +
        2 * width * sizeof(double) + sizeof(Geometry<D>) + sizeof(SeamRow) +
        (ct ? 512 : 0) + (N == 2 ? 80 : 0);
    std::size_t const faceBytes = sizeof(Seam) + 2 * sizeof(int) +
        (mixed ? 2 : 1) * seam * sizeof(double) +
        (ct ? (D - 1) * sizeof(StagePlan::Hanging) : 0);
    return sizeof(Basis<D, N>) + sizeof(FaceOperators<D, N>) +
        count * cellBytes + interfaces * faceBytes <= available - available / 4;
}

template <int D, int N>
std::unique_ptr<Device<D, N>> Device<D, N>::create(Basis<D, N> const &basis, int batch) {
    return std::make_unique<Batch<D, N>>(basis, batch);
}

template struct Device<2, 2>;
template struct Device<2, 3>;
template struct Device<3, 3>;
}    // namespace astro_cuda::mhd
