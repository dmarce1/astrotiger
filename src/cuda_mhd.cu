#include <cstddef>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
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
        Geometry<D> const *geometry;
        bool ct;
        __device__ Cell operator[](int c) const {
            int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
            auto const *start = data + c * width;
            return {{start, ct}, start + (8 - D) * B<D, N>::modes, geometry[c].inverseH};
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

    template <int D, int N, bool cfl, class Cells>
    __global__ void volume(B<D, N> const *table, Cells cells, Parameters p,
        Result<D, N> *out, Traces<D, N> *traces, double *speed, int *failed) {
        using T = B<D, N>;
        auto const &b = *table;
        int const c = blockIdx.x;
        auto const &x = cells[c];
        int const q = threadIdx.x;
        __shared__ double flux[9][T::nodes];
        auto const u = sample<D, N>(b, x, p, q);
        if (!u.valid())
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
            for (int k = q; k < 9 * T::modes; k += T::nodes)
                y.residual[k / T::modes][k % T::modes] = 0.;
        }
        for (int i = 0; i < D; ++i) {
            int const stride = i == 0 ? T::plane : (i == D - 1 ? 1 : N + 1);
            int const digit = (q / stride) % (N + 1);
            if (digit == 0 || digit == N) {
                int const t = q / (stride * (N + 1)) * stride + q % stride;
                traces[c].u[i][digit == N][t] = u;
            }
            auto const v = u.flux(i, p.ch, pressure);
            for (int f = 0; f < 9; ++f)
                flux[f][q] = v.u[f];
            __syncthreads();
            for (int k = q; k < 9 * T::lower; k += T::nodes) {
                int const f = k / T::lower, m = k % T::lower;
                double a = 0;
                for (int t = 0; t < T::nodes; ++t)
                    a += b.derivative[i][m][t] * flux[f][t];
                y.residual[f][b.target[i][m]] += (2 * x.inverseH) * a;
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
        if (!p.ct && q < T::modes)
            y.residual[8][q] -= p.damping * p.ch * x.inverseH * x.modal[8][q];
    }

    template <int D, int N>
    __device__ int rightCell(Input<D, N> const &x, int, int i) {
        return x.neighbor[i];
    }

    template <int D>
    __device__ int rightCell(Geometry<D> const &x, int c, int i) {
        return x.next[i] ? c + x.next[i] : -1;
    }

    template <int D, int N, class Cells>
    __global__ void faces(Cells const *cells, int count, Parameters p,
        Traces<D, N> const *traces, Result<D, N> *out) {
        constexpr int plane = B<D, N>::plane;
        int const k = blockIdx.x * blockDim.x + threadIdx.x;
        int const c = k / (D * plane);
        if (c >= count)
            return;
        int const i = (k / plane) % D, q = k % plane;
        int const right = rightCell(cells[c], c, i);
        if (right < 0 || right >= count)
            return;
        auto const l = traces[c].u[i][1][q];
        auto r = traces[right].u[i][0][q];
        if (p.ct)
            r.u[5 + i] = l.u[5 + i];
        auto const f = solve(l, r, i, p.ch, p.gamma, p.hlld);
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
    __global__ void gather(Basis<D, N> const *table, Geometry<D> const *geometry,
        bool ct, Result<D, N> const *terms, int const *failed, double *output) {
        using T = B<D, N>;
        auto const &b = *table;
        int const c = blockIdx.x, t = threadIdx.x;
        auto const &cell = geometry[c];
        auto const hasFace = [&](int d, bool high) {
            int const stride = high ? cell.next[d] : cell.previous[d];
            return stride > 0 && stride <= (high ? int(gridDim.x) - 1 - c : c);
        };
        int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
        int const fluid = (ct ? 8 - D : 9) * T::modes;
        auto *result = output + c * width;
        if (!c && !t)
            output[gridDim.x * width] = *failed;
        for (int slot = t; slot < fluid; slot += blockDim.x) {
            int const field = slot / T::modes, m = slot % T::modes;
            int const f = D == 2 && ct && field == 5 ? 7 : field;
            double value = terms[c].residual[f][m];
            for (int d = 0; d < D; ++d) {
                for (int side = 0; side < 2; ++side) {
                    if (!hasFace(d, side))
                        continue;
                    int const owner = side ? c : c - cell.previous[d];
                    auto const *flux = terms[owner].flux[d][f];
                    double const modal = projectFace(b, b.trace[d][m], flux);
                    double const scale = (side ? -2. : 2.) * cell.inverseH;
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
    template <int D, int N>
    __global__ void checkSubfaces(Basis<D, N> const *basis, Packed<D, N> cells,
        Parameters p, Seam const *faces, int mixed, FaceOperators<D, N> const *op,
        int *failed, double *speed) {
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
        if (i >= mixed)
            return;
        auto const f = faces[i];
        int const c = f.coarseLeft ? f.left : f.right;
        auto const u = subface(*op, native[row], f.half, q);
        // Leave the existing positivity bisection and cold-cell repairs
        // to the host if even one of these extra points needs limiting.
        if (!interior(u, cells[c].modal[3][0])) {
            atomicExch(failed, 1);
        } else if (speed) {
            double const pressure = u.pressure(p.gamma);
            for (int d = 0; d < D; ++d) {
                double const value = u.speed(d, p.gamma, pressure);
                atomicMax(reinterpret_cast<unsigned long long *>(speed + d),
                    static_cast<unsigned long long>(__double_as_longlong(value)));
            }
        }
    }

    template <int D, int N>
    __host__ __device__ constexpr int seamSize(bool ct) {
        using T = Basis<D, N>;
        // Store each fluid projection once. CT also needs tangential
        // induction fluxes at Lobatto points, including the endpoints.
        return ct ? (8 - D) * T::surface + (D - 1) * T::plane : 9 * T::surface;
    }

    template <int D, int N>
    __global__ void seamFlux(Basis<D, N> const *basis, Traces<D, N> const *traces,
        Parameters p, Seam const *faces, int count, FaceOperators<D, N> const *op,
        double *moments, int *failed) {
        using T = Basis<D, N>;
        int const row = threadIdx.x / T::plane, q = threadIdx.x % T::plane;
        int const i = blockIdx.x * seamsPerBlock + row;
        __shared__ double nodal[seamsPerBlock][9][T::plane];
        int const fields = p.ct ? 8 - D : 9;
        if (i < count) {
            auto const f = faces[i];
            int const axis = f.axis;
            auto const *l = traces[f.left].u[axis][1];
            auto const *r = traces[f.right].u[axis][0];
            auto const left = f.coarseLeft ? subface(*op, l, f.half, q) : l[q];
            auto right = f.half >= 0 && !f.coarseLeft ? subface(*op, r, f.half, q) : r[q];
            State flux{};
            if (!left.valid() || !right.valid()) {
                atomicExch(failed, 1);
            } else {
                if (p.ct)
                    right.u[5 + axis] = left.u[5 + axis];
                flux = solve(left, right, axis, p.ch, p.gamma, p.hlld);
            }
            for (int k = 0; k < fields; ++k) {
                int const field = D == 2 && p.ct && k == 5 ? 7 : k;
                nodal[row][k][q] = flux.u[field];
            }
            if (p.ct) {
                auto *electric = moments + i * seamSize<D, N>(true) + fields * T::surface;
                for (int j = 0; j < D; ++j)
                    if (j != axis)
                        electric[(j - int(j > axis)) * T::plane + q] = flux.u[5 + j];
            }
        }
        __syncthreads();
        if (i >= count)
            return;
        auto *dest = moments + i * seamSize<D, N>(p.ct);
        for (int slot = q; slot < fields * T::surface; slot += T::plane)
            dest[slot] = projectFace(*basis, slot % T::surface, nodal[row][slot / T::surface]);
    }

    // A hanging edge inside the parent face is a dependent trace. Only
    // children touching the corresponding parent endpoint contribute there.
    template <int D, int N>
    __device__ double subfaceEdge(FaceOperators<D, N> const &op, double const *flux,
        int axis, int tangent, int m, int k, int half) {
        auto const part = [&](int d) { return (half >> (d - int(d > axis))) & 1; };
        int const child = part(tangent);
        if ((m == 0 && child) || (m == N && !child))
            return 0;
        auto const line = [&](int q) {
            if constexpr (D == 2) {
                return flux[q];
            } else {
                int const other = 3 - axis - tangent;
                int const sj = tangent < other ? N + 1 : 1, sk = sj == 1 ? N + 1 : 1;
                double value = 0;
                for (int r = 0; r <= N; ++r)
                    value += op.edge[part(other)][k][r] * flux[q * sj + r * sk];
                return value;
            }
        };
        if (m == 0 || m == N)
            return line(m);
        double value = 0;
        for (int q = 0; q <= N; ++q)
            value += op.edge[child][m - 1][q] * line(q);
        return value;
    }

    // One writer per packed degree of freedom. The interior gather has
    // completed, so these additions follow the same ordering as applyFlux.
    template <int D, int N>
    __global__ void seamLift(Basis<D, N> const *basis, Geometry<D> const *geometry,
        bool ct, Seam const *faces, SeamRow const *rows, int const *links,
        FaceOperators<D, N> const *op, double const *moments, double *rates) {
        using T = Basis<D, N>;
        auto const row = rows[blockIdx.x];
        auto const &b = *basis;
        int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
        int const fields = ct ? 8 - D : 9, fluid = fields * T::modes;
        auto *dest = rates + row.cell * width;
        double const scale = 2 * geometry[row.cell].inverseH;
        for (int slot = threadIdx.x; slot < fluid; slot += blockDim.x) {
            int const field = slot / T::modes, mode = slot % T::modes;
            double value = dest[slot];
            for (int t = row.first; t < row.end; ++t) {
                int const link = links[t], i = link / 2, high = link & 1;
                auto const f = faces[i];
                auto const *modal = moments + i * seamSize<D, N>(ct) + field * T::surface;
                int const m = b.trace[f.axis][mode];
                double projected = modal[m];
                if (f.half >= 0 && f.coarseLeft == bool(high)) {
                    projected = 0;
                    for (int k = 0; k < T::surface; ++k)
                        projected += op->restrictMode[f.half][m][k] * modal[k];
                }
                value += (high ? -scale : scale) * (b.lift[f.axis][high][mode] * projected);
            }
            dest[slot] = value;
        }
        if (!ct)
            return;
        constexpr int depth = D == 3 ? N : 1;
        for (int slot = threadIdx.x; slot < T::dofs; slot += blockDim.x) {
            int const pair = slot / T::block, k = slot % depth;
            int const i = pair == 2 ? 1 : 0, j = pair == 0 ? 1 : 2;
            int const node = (slot % T::block) / depth;
            int const a = node / (N + 1), h = node % (N + 1);
            if (a && a != N && h && h != N)
                continue;
            double value = dest[fluid + slot];
            for (int t = row.first; t < row.end; ++t) {
                int const link = links[t], index = link / 2, high = link & 1;
                auto const f = faces[index];
                if (!((f.axis == i && a == high * N) || (f.axis == j && h == high * N)))
                    continue;
                int const tangent = f.axis == i ? j : i, m = f.axis == i ? h : a;
                auto const *flux = moments + index * seamSize<D, N>(true) + fields * T::surface +
                    (tangent - int(tangent > f.axis)) * T::plane;
                double const v = f.half >= 0 && f.coarseLeft == bool(high)
                    ? subfaceEdge(*op, flux, f.axis, tangent, m, k, f.half)
                    : edgeMoment(b, flux, f.axis, tangent, m, k);
                value += f.axis == i ? v : -v;
            }
            dest[fluid + slot] = value;
        }
    }

    template <int D, int N>
    class FaceSolver {
        Buffer<Seam> faces_;
        Buffer<SeamRow> rows_;
        Buffer<int> links_;
        Buffer<FaceOperators<D, N>> operators_;
        Buffer<double> moments_;
        int count_ = 0, affected_ = 0, mixed_ = 0;
        static constexpr int threads = Basis<D, N>::plane * seamsPerBlock;

    public:
        void configure(FacePlan<D, N> const &plan) {
            count_ = int(plan.faces.size());
            affected_ = int(plan.rows.size());
            mixed_ = plan.mixed;
            faces_.upload(plan.faces.data(), count_);
            rows_.upload(plan.rows.data(), affected_);
            links_.upload(plan.links.data(), plan.links.size());
            if (mixed_)
                operators_.upload(&plan.operators, 1);
            moments_.reserve(plan.faces.size() * seamSize<D, N>(plan.ct));
        }

        void check(Basis<D, N> const *basis, Geometry<D> const *geometry,
            Parameters p, double const *state, int *failed, double *speed = nullptr) {
            if (!mixed_)
                return;
            Packed<D, N> const input{state, geometry, p.ct};
            int const blocks = (mixed_ + seamsPerBlock - 1) / seamsPerBlock;
            checkSubfaces<<<blocks, threads>>>(basis, input, p, faces_.data(), mixed_,
                operators_.data(), failed, speed);
            astro_cuda::check(cudaGetLastError(), "MHD hanging trace checks");
        }

        void flux(Basis<D, N> const *basis, Parameters p, Traces<D, N> const *traces,
            int *failed) {
            if (!count_)
                return;
            int const blocks = (count_ + seamsPerBlock - 1) / seamsPerBlock;
            seamFlux<<<blocks, threads>>>(basis, traces, p, faces_.data(), count_,
                operators_.data(), moments_.data(), failed);
            astro_cuda::check(cudaGetLastError(), "MHD seam Riemann fluxes");
        }

        void add(Basis<D, N> const *basis, Geometry<D> const *geometry,
            Parameters p, double *rates) {
            if (!affected_)
                return;
            seamLift<<<affected_, D == 3 ? 128 : 64>>>(basis, geometry, p.ct, faces_.data(),
                rows_.data(), links_.data(), operators_.data(), moments_.data(), rates);
            astro_cuda::check(cudaGetLastError(), "MHD seam lifts");
        }
    };

    // Face-interior CT moments have exactly one owner. Edge corners are
    // handled separately because all incident quadrants contribute there.
    template <int depth>
    __global__ void copyTraces(double *values, StagePlan::Copy const *copies, int count) {
        int const t = blockIdx.x * blockDim.x + threadIdx.x;
        if (t < count * depth) {
            auto const move = copies[t / depth];
            values[move.to + t % depth] = values[move.from + t % depth];
        }
    }

    template <int D, int N, bool electric>
    __global__ void shareEdges(double *values, StagePlan::Member const *members,
        StagePlan::Group const *groups, int count) {
        int const t = blockIdx.x * blockDim.x + threadIdx.x;
        if (t >= count)
            return;
        constexpr int depth = Basis<D, N>::depth;
        auto const group = groups[t];
        double common[depth]{};
        if constexpr (electric) {
            for (int j = group.begin; j < group.end; ++j) {
                auto const member = members[j];
                auto const *value = values + member.slot;
                if constexpr (D == 3) {
                    static_assert(N == 3);
                    // restrictChild<1,3>, including the half-segment Jacobian.
                    if (member.half >= 0) {
                        double const sign = member.half ? 1. : -1.;
                        double const a = .5 * value[0], b = .5 * value[1], c = .5 * value[2];
                        common[0] += .25 * a;
                        common[1] += .25 * (.5 * b + 1.5 * sign * a);
                        common[2] += .25 * (.25 * c + 1.25 * sign * b);
                        continue;
                    }
                }
                for (int k = 0; k < depth; ++k)
                    common[k] += .25 * value[k];
            }
        } else {
            for (int k = 0; k < depth; ++k)
                common[k] = values[group.source + k];
        }
        for (int j = group.begin; j < group.end; ++j) {
            auto const member = members[j];
            auto *value = values + member.slot;
            if constexpr (D == 3) {
                if (member.half >= 0) {
                    double const sign = member.half ? 1. : -1.;
                    value[0] = common[0] + .5 * sign * common[1];
                    value[1] = .5 * common[1] + .75 * sign * common[2];
                    value[2] = .25 * common[2];
                    continue;
                }
            }
            for (int k = 0; k < depth; ++k)
                value[k] = common[k];
        }
    }

    // The layout schedule makes each pass conflict free. Contract the two
    // tangential sweeps in the same order as PotentialBasis::prolongTrace.
    template <int D, int N>
    __global__ void prolongTraces(Basis<D, N> const *table, double *values,
        StagePlan::Hanging const *faces, int count) {
        constexpr int depth = Basis<D, N>::depth;
        int const t = blockIdx.x * blockDim.x + threadIdx.x;
        int const i = t / ((N + 1) * depth);
        if (i >= count)
            return;
        int const m = t / depth % (N + 1), k = t % depth;
        auto const face = faces[i];
        auto const *weights = table->tangential[face.tangential][m];
        auto const line = [&](int j) {
            auto const *x = values + face.from + j;
            double sum = weights[0] * x[0];
            for (int a = 1; a <= N; ++a)
                sum = __fma_rn(weights[a], x[a * face.stride], sum);
            return sum;
        };
        double value = line(0);
        if constexpr (D == 3) {
            auto const *axial = table->axial[face.axial][k];
            value *= axial[0];
            for (int j = 1; j < depth; ++j)
                value = __fma_rn(axial[j], line(j), value);
        }
        values[face.to + m * face.stride + k] = value;
    }

    __global__ void updateStage(double const *base, double const *rates, double *state,
        int count, double dt, double weight, bool first) {
        int const i = blockIdx.x * blockDim.x + threadIdx.x;
        if (i < count) {
            double const start = base[i];
            double const delta = first ? 0. : state[i] - start;
            state[i] = start + weight * (delta + dt * rates[i]);
        }
    }

    // Only 2D order two uses the slope limiter. The four neighboring means
    // stay fixed while each cell modifies its own slopes and potential.
    __global__ void limitSlopes(double *state, int count, bool ct,
        StagePlan::Stencil const *stencils, StagePlan::Fine const *fine) {
        int const c = blockIdx.x * blockDim.x + threadIdx.x;
        if (c >= count)
            return;
        constexpr int width = Device<2, 2>::ctSize;
        static_assert(width == Device<2, 2>::glmSize);
        auto *value = state + c * width;
        for (int d = 0; d < 2; ++d) {
            for (int f = 0; f < (ct ? 6 : 9); ++f) {
                auto const neighbor = [&](int side) {
                    int const donor = stencils[c].donor[d][side];
                    if (donor >= 0)
                        return state[donor * width + 3 * f];
                    double sum = 0;
                    for (int i = 0; i < 4; ++i)
                        sum += .25 * state[fine[-1 - donor].cells[i] * width + 3 * f];
                    return sum;
                };
                double const center = value[3 * f];
                // Graded 2D modes are 1, y, x.
                auto &slope = value[3 * f + 2 - d];
                double const sign = copysign(1., slope);
                double const lo = .5 * sign * (center - neighbor(0));
                double const hi = .5 * sign * (neighbor(1) - center);
                slope = sign * fmax(0., fmin(fabs(slope), fmin(lo, hi)));
            }
        }
        if (ct) {
            auto *a = value + 6 * 3;
            a[1] = .5 * (a[0] + a[2]);
            a[7] = .5 * (a[6] + a[8]);
            a[3] = .5 * (a[0] + a[6]);
            a[5] = .5 * (a[2] + a[8]);
            a[4] = .5 * (a[1] + a[7]);
        }
    }

    template <int D, int N>
    __device__ double magneticMode(Basis<D, N> const &b, typename Packed<D, N>::Cell const &x,
        Parameters const &p, int d, int m) {
        double value = 0;
        for (int i = 0; i < D; ++i) {
            if (i == d && !m)
                value += p.background[d];
            if (i == d)
                continue;
            int const pair = d + i - 1;
            double term = 0;
            for (int k = 0; k < b.block; ++k)
                term += x.potential[pair * b.block + k] * b.magnetic[pair][i < d][k][m];
            value += x.inverseH * term;
        }
        return value;
    }

    template <int D, int N>
    __global__ void checkStage(Basis<D, N> const *table, Geometry<D> const *geometry,
        double *state, Parameters p, bool limited, int *failed) {
        using T = Basis<D, N>;
        int const q = threadIdx.x, c = blockIdx.x;
        auto const &b = *table;
        if constexpr (D == 3 && N == 3) {
            if (p.ct) {
                // Complete the CT projection only after the shared traces are
                // final. Every row must read the same unmodified potential.
                auto const &op = b.interior;
                auto *a = state + c * Device<D, N>::ctSize + (8 - D) * T::modes;
                double change = 0;
                if (q < op.count)
                    for (int k = 0; k < op.length[q]; ++k)
                        change = __fma_rn(op.coefficient[k][q], a[op.source[k][q]], change);
                __syncthreads();
                if (q < op.count)
                    a[op.target[q]] += change;
                __syncthreads();
            }
        }
        auto const x = Packed<D, N>{state, geometry, p.ct}[c];
        __shared__ State mean;
        __shared__ double theta[T::nodes];
        if (q < 9) {
            if (p.ct && q == 8)
                mean.u[q] = 0;
            else if (p.ct && q >= 5 && q < 5 + D)
                mean.u[q] = magneticMode(b, x, p, q - 5, 0);
            else
                mean.u[q] = x.modal[q][0];
        }
        State const trial = sample<D, N>(b, x, p, q);
        __syncthreads();
        if (q == 0 && !mean.valid())
            atomicExch(failed, 1);
        double factor = 1;
        if (!interior(trial, mean.u[3])) {
            State anchor = mean;
            if (p.ct) {
                for (int d = 0; d < D; ++d) {
                    anchor.u[5 + d] = trial.u[5 + d];
                    if (limited)
                        anchor.u[4] += mean.u[5 + d] * (trial.u[5 + d] - mean.u[5 + d]);
                }
            }
            if (!anchor.valid()) {
                // Leave the exceptional cold-cell anchor decision to checkNodes.
                atomicExch(failed, 1);
            } else {
                double lo = 0, hi = 1;
                for (int step = 0; step < 24; ++step) {
                    double const t = .5 * (lo + hi);
                    State u{};
                    for (int f = 0; f < 8; ++f)
                        u.u[f] = anchor.u[f] + t * (trial.u[f] - anchor.u[f]);
                    if (interior(u, anchor.u[3]))
                        lo = t;
                    else
                        hi = t;
                }
                factor = lo;
            }
        }
        theta[q] = factor;
        __syncthreads();
        if (!q)
            for (int i = 1; i < T::nodes; ++i)
                theta[0] = fmin(theta[0], theta[i]);
        __syncthreads();
        factor = theta[0];
        if (factor < 1.) {
            int const width = p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
            int const fluid = (p.ct ? 8 - D : 9) * T::modes;
            for (int i = q; i < fluid; i += T::nodes) {
                int const m = i % T::modes;
                if (!m)
                    continue;
                auto &v = state[c * width + i];
                v *= factor;
                if constexpr (D == 2 && N == 2) {
                    if (p.ct && limited && i / T::modes == 4)
                        for (int d = 0; d < D; ++d)
                            v += (1 - factor) * mean.u[5 + d] * magneticMode(b, x, p, d, m);
                }
            }
            __syncthreads();
            if (!sample<D, N>(b, x, p, q).valid())
                atomicExch(failed, 1);
        }
    }

    thread_local std::size_t acceptedSteps = 0;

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
        Buffer<StagePlan::Copy> copies;
        Buffer<StagePlan::Hanging> hanging;
        Buffer<StagePlan::Stencil> stencils;
        Buffer<StagePlan::Fine> fine;
        int shared, sameLevel;
        std::vector<int> hangingEnds;

        Stages(StagePlan const &plan, FacePlan<D, N> const &faces)
          : shared(int(plan.groups.size())), sameLevel(int(plan.copies.size())),
            hangingEnds(plan.hangingEnds) {
            seams.configure(faces);
            members.upload(plan.members.data(), plan.members.size());
            groups.upload(plan.groups.data(), shared);
            copies.upload(plan.copies.data(), sameLevel);
            hanging.upload(plan.hanging.data(), plan.hanging.size());
            stencils.upload(plan.stencils.data(), plan.stencils.size());
            fine.upload(plan.fine.data(), plan.fine.size());
        }

        template <bool electric>
        void synchronize(Basis<D, N> const *basis, double *values) const {
            constexpr int depth = Basis<D, N>::depth;
            if (!electric && sameLevel)
                copyTraces<depth><<<(sameLevel * depth + 127) / 128, 128>>>(
                    values, copies.data(), sameLevel);
            if (shared)
                shareEdges<D, N, electric><<<(shared + 127) / 128, 128>>>(
                    values, members.data(), groups.data(), shared);
            int first = 0;
            for (int end : hangingEnds) {
                int const count = end - first;
                int const work = count * (N + 1) * depth;
                prolongTraces<D, N><<<(work + 127) / 128, 128>>>(
                    basis, values, hanging.data() + first, count);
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

        template <class Data, class Layout>
        void terms(Data data, Layout const *layout, int n, Parameters p, int *failed, bool resident) {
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
            volume<D, N, false><<<n, B<D, N>::nodes>>>(basis.data(), data, p,
                result.data(), traces, nullptr, failed);
            check(cudaGetLastError(), "MHD volume integration");
            int const work = n * D * B<D, N>::plane;
            faces<D, N><<<(work + 127) / 128, 128>>>(layout, n, p, traces, result.data());
            check(cudaGetLastError(), "MHD numerical fluxes");
            if constexpr (packed) {
                if (resident)
                    stages->seams.flux(basis.data(), p, traces, failed);
                constexpr int threads = D == 3 ? 128 : 64;
                gather<D, N><<<n, threads>>>(basis.data(), layout, p.ct,
                    result.data(), failed, scratch.data());
                check(cudaGetLastError(), "MHD interior lifts");
                if (resident)
                    stages->seams.add(basis.data(), layout, p, scratch.data());
            }
        }

        template <class Data, class Layout, class Output>
        bool run(Data data, Layout const *layout, int n, Parameters p,
            Output *out, double *maximum) {
            check(cudaMemset(status.data(), 0, sizeof(Status)), "MHD validation and speed bounds");
            int *failed = &status.data()->failed;
            if (maximum) {
                volume<D, N, true><<<n, B<D, N>::nodes>>>(basis.data(), data, p,
                    nullptr, nullptr, status.data()->speed, failed);
                check(cudaGetLastError(), "MHD wave speeds");
                if constexpr (std::is_same_v<Output, double>) {
                    if (stages)
                        stages->seams.check(basis.data(), layout, p, data.data,
                            failed, status.data()->speed);
                }
            } else {
                terms(data, layout, n, p, failed, false);
                if constexpr (std::is_same_v<Output, double>) {
                    int const width = p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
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

        void addBatch(Geometry<D> const *geometry, int n, bool ct) override {
            if (stages)
                throw std::logic_error("Cannot extend a prepared MHD stage layout");
            auto &block = blocks.emplace_back();
            block.geometry.upload(geometry, n);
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
            Parameters p, double *out, double *maximum) override {
            auto &block = blocks.at(batch);
            bool const pending = std::exchange(block.pending, false);
            bool const whole = !first && n == block.count;
            if (block.ct != p.ct || first < 0 || n <= 0 || first > block.count - n)
                throw std::logic_error("Mismatched MHD batch geometry");
            if (stages && maximum && !whole)
                throw std::logic_error("MHD stage CFL requires the full layout");
            auto &values = block.keep ? block.state : streaming;
            if (state) {
                values.upload(state, n * (p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize));
            } else if (!pending || maximum || !whole) {
                throw std::logic_error("No unchanged MHD state from CFL");
            }
            auto const *geometry = block.geometry.data() + first;
            Packed<D, N> const data{values.data(), geometry, p.ct};
            bool const accepted = run(data, geometry, n, p, out, maximum);
            block.pending = accepted && maximum && whole && block.keep;
            return accepted;
        }

        void prepare(StagePlan const &plan, FacePlan<D, N> const &faces) override {
            if (blocks.size() != 1 || !blocks[0].keep || blocks[0].ct != faces.ct)
                throw std::logic_error("MHD stages require a single complete layout");
            stages = std::make_unique<Stages<D, N>>(plan, faces);
        }

        bool advance(Parameters p, double dt, bool limited, double *out) override {
            if (!stages || p.ct != blocks.front().ct || !std::exchange(blocks.front().pending, false))
                throw std::logic_error("MHD stages require unchanged CFL data");
            auto const &block = blocks.front();
            auto const *base = block.state.data();
            auto const *layout = block.geometry.data();
            int const n = block.count;
            int const length = n * (p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize);
            stages->state.reserve(length + 1);
            auto *state = stages->state.data();
            // The just-accepted CFL pass left this flag clear. Accumulate
            // rejection across all stages without synchronizing the host.
            int *failed = &status.data()->failed;
            for (int stage = 0; stage < N; ++stage) {
                Packed<D, N> const data{stage ? state : base, layout, p.ct};
                terms(data, layout, n, p, failed, true);
                if (p.ct)
                    stages->template synchronize<true>(basis.data(), scratch.data());
                double const weight = !stage ? 1. : (N == 2 ? .5 : (stage == 1 ? .25 : 2. / 3));
                updateStage<<<(length + 127) / 128, 128>>>(base, scratch.data(), state,
                    length, dt, weight, !stage);
                if constexpr (D == 2 && N == 2) {
                    if (limited)
                        limitSlopes<<<(n + 127) / 128, 128>>>(state, n, p.ct,
                            stages->stencils.data(), stages->fine.data());
                }
                check(cudaGetLastError(), "MHD RK update and limiting");
                if (p.ct)
                    stages->template synchronize<false>(basis.data(), state);
                checkStage<D, N><<<n, B<D, N>::nodes>>>(basis.data(), layout, state,
                    p, limited, failed);
                check(cudaGetLastError(), "MHD stage positivity");
                stages->seams.check(basis.data(), layout, p, state, failed);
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

template <int D, int N>
bool Device<D, N>::fits(std::size_t count, std::size_t interfaces, bool ct) {
    // Check both packed offset ranges before any products. Reserve headroom
    // for other modules and concurrent allocations on this device.
    std::size_t const width = ct ? ctSize : glmSize;
    std::size_t const seam = seamSize<D, N>(ct);
    constexpr std::size_t limit = std::numeric_limits<int>::max() - 128;
    if (!count || count > limit / width || interfaces > limit / seam)
        return false;
    std::size_t available, total;
    check(cudaMemGetInfo(&available, &total), "MHD stage memory budget");
    std::size_t const cellBytes = sizeof(Result<D, N>) + sizeof(Traces<D, N>) +
        2 * width * sizeof(double) + sizeof(Geometry<D>) + sizeof(SeamRow) +
        (ct ? 512 : 0) + (N == 2 ? 80 : 0);
    std::size_t const faceBytes = sizeof(Seam) + 2 * sizeof(int) + seam * sizeof(double) +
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
