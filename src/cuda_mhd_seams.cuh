#pragma once

// Mixed-resolution face registers, flux projection and lifting.
// Included inside the private namespace in cuda_mhd.cu.

    struct Register {
        double *data = nullptr;
        double weight = 0;
        bool start = false;
    };

    template <int D, int N, bool ader = false>
    __global__ void seamFlux(Basis<D, N> const *basis, Traces<D, N> const *traces,
        Parameters p, Seam const *faces, int count, FaceOperators<D, N> const *op,
        double *moments, int *failed, Slab<D, N> slab = {}, Window window = {},
        Register reg = {}) {
        using T = Basis<D, N>;
        int const row = threadIdx.x / T::plane, q = threadIdx.x % T::plane;
        int const i = blockIdx.x * seamsPerBlock + row;
        __shared__ double nodal[seamsPerBlock][9][T::plane];
        int const fields = p.ct ? 8 - D : 9;
        bool selected = false;
        if (i < count) {
            auto const f = faces[i];
            int const axis = f.axis;
            selected = f.half < 0 ? window.face(f.left, axis, p.ct) :
                window.active(f.left) || window.active(f.right);
            State flux{};
            if (selected) {
                auto const *l = traces[f.left].u[axis][1];
                auto const *r = traces[f.right].u[axis][0];
                auto const left = f.coarseLeft ? subface(*op, l, f.half, q) : l[q];
                auto right = f.half >= 0 && !f.coarseLeft ? subface(*op, r, f.half, q) : r[q];
                if constexpr (ader) {
                    flux = slab.faceFlux(left, right, f.left, f.right, axis, q,
                        f.coarseLeft ? f.half : -1, f.coarseLeft ? -1 : f.half, p, failed);
                } else if (!left.valid() || !right.valid()) {
                    atomicExch(failed, 1);
                } else {
                    if (p.ct)
                        right.u[5 + axis] = left.u[5 + axis];
                    flux = solve(left, right, axis, p.ch, p.gamma, p.hlld);
                }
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
        auto const f = faces[i];
        for (int slot = q; slot < fields * T::surface; slot += T::plane) {
            double const modal = projectFace(*basis, slot % T::surface,
                nodal[row][slot / T::surface]);
            dest[slot] = modal;
            if (reg.data && selected && f.half >= 0) {
                int const parent = f.coarseLeft ? f.left : f.right;
                bool const coarse = window.active(parent);
                auto &v = reg.data[i * fields * T::surface + slot];
                // At a joint start this solve serves both levels. Only the
                // half-step deficit goes into the new register.
                if (coarse && reg.start)
                    v = -.5 * reg.weight * (double(slab.geometry[parent].period) /
                        slab.geometry[window.first].period) * modal;
                else
                    v += (coarse ? -reg.weight : reg.weight) * modal;
            }
        }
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
    template <int D, int N, bool reflux = false>
    __global__ void seamLift(Basis<D, N> const *basis, Geometry<D> const *geometry,
        bool ct, Seam const *faces, SeamRow const *rows, int const *links,
        FaceOperators<D, N> const *op, double const *moments, double *rates,
        Window window = {}) {
        using T = Basis<D, N>;
        auto const row = rows[blockIdx.x];
        auto const &b = *basis;
        int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
        int const fields = ct ? 8 - D : 9, fluid = fields * T::modes;
        auto *dest = rates + row.cell * width;
        double const scale = 2 * geometry[row.cell].inverseH;
        for (int slot = threadIdx.x; window.active(row.cell) && slot < fluid; slot += blockDim.x) {
            int const field = slot / T::modes, mode = slot % T::modes;
            double value = dest[slot];
            for (int t = row.first; t < row.end; ++t) {
                int const link = links[t], i = link / 2, high = link & 1;
                auto const f = faces[i];
                if (reflux && (f.half < 0 || f.coarseLeft != bool(high)))
                    continue;
                int const step = reflux ? fields * T::surface : seamSize<D, N>(ct);
                auto const *modal = moments + i * step + field * T::surface;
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
        if (reflux || !ct || (!window.active(row.cell) && !window.adjacent(row.cell)))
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
        Buffer<double> moments_, registers_;
        int count_ = 0, affected_ = 0, mixed_ = 0;
        bool warpCfl_ = false;
        static constexpr int threads = Basis<D, N>::plane * seamsPerBlock;

    public:
        void configure(FacePlan<D, N> const &plan) {
            count_ = int(plan.faces.size());
            affected_ = int(plan.rows.size());
            mixed_ = plan.mixed;
            warpCfl_ = mixed_ && useWarpCfl();
            faces_.upload(plan.faces.data(), count_);
            rows_.upload(plan.rows.data(), affected_);
            links_.upload(plan.links.data(), plan.links.size());
            if (mixed_)
                operators_.upload(&plan.operators, 1);
            moments_.reserve(plan.faces.size() * seamSize<D, N>(plan.ct));
        }

        void check(Basis<D, N> const *basis, Geometry<D> const *geometry,
            Parameters p, double const *state, int *failed, double *speed = nullptr,
            int first = 0, int end = 0) {
            if (!mixed_)
                return;
            Packed<D, N> const input{state, geometry, p.ct};
            int const blocks = (mixed_ + seamsPerBlock - 1) / seamsPerBlock;
            auto const kernel = subfaceKernel<D, N>(warpCfl_, speed != nullptr);
            kernel<<<blocks, threads>>>(basis, input, p, faces_.data(), mixed_,
                operators_.data(), failed, speed, first, end);
            astro_cuda::check(cudaGetLastError(), "MHD hanging trace checks");
        }

        template <bool ader = false>
        void flux(Basis<D, N> const *basis, Parameters p, Traces<D, N> const *traces,
            int *failed, Slab<D, N> slab = {}, Window window = {}, Register reg = {}) {
            if (!count_)
                return;
            if (window.mask && mixed_) {
                registers_.reserve(mixed_ * (p.ct ? 8 - D : 9) * Basis<D, N>::surface);
                reg.data = registers_.data();
            }
            int const blocks = (count_ + seamsPerBlock - 1) / seamsPerBlock;
            seamFlux<D, N, ader><<<blocks, threads>>>(basis, traces, p, faces_.data(), count_,
                operators_.data(), moments_.data(), failed, slab, window, reg);
            astro_cuda::check(cudaGetLastError(), "MHD seam Riemann fluxes");
        }

        template <bool reflux = false>
        void add(Basis<D, N> const *basis, Geometry<D> const *geometry,
            Parameters p, double *rates, Window window = {}) {
            if (!affected_)
                return;
            seamLift<D, N, reflux><<<affected_, D == 3 ? 128 : 64>>>(basis, geometry, p.ct, faces_.data(),
                rows_.data(), links_.data(), operators_.data(),
                reflux ? registers_.data() : moments_.data(), rates, window);
            astro_cuda::check(cudaGetLastError(), "MHD seam lifts");
        }
    };
