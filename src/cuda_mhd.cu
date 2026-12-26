#include <cstddef>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_mhd.hpp"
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

    template <int D, int N, bool cfl, class Cells>
    __global__ void volume(B<D, N> const *table, Cells cells, Parameters p,
        Result<D, N> *out, Traces<D, N> *traces, double *speed, int *failed) {
        using T = B<D, N>;
        auto const &b = *table;
        int const c = blockIdx.x;
        auto const &x = cells[c];
        int const q = threadIdx.x;
        __shared__ double flux[9][T::nodes];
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
        std::size_t remaining;

        template <class Data, class Layout, class Output>
        bool run(Data data, Layout const *layout, int n, Parameters p,
            Output *out, double *maximum) {
            check(cudaMemset(status.data(), 0, sizeof(Status)), "MHD validation and speed bounds");
            int *failed = &status.data()->failed;
            if (maximum) {
                volume<D, N, true><<<n, B<D, N>::nodes>>>(basis.data(), data, p,
                    nullptr, nullptr, status.data()->speed, failed);
                check(cudaGetLastError(), "MHD wave speeds");
            } else {
                result.reserve(n);
                // The faces kernel is the last reader of the traces. Reuse
                // that device allocation for the subsequent compact gather.
                constexpr auto words = sizeof(Traces<D, N>) / sizeof(double);
                static_assert(words * sizeof(double) == sizeof(Traces<D, N>));
                static_assert(words > Device<D, N>::ctSize && words > Device<D, N>::glmSize);
                scratch.reserve(n * words);
                auto *traces = reinterpret_cast<Traces<D, N> *>(scratch.data());
                if constexpr (!std::is_same_v<Output, double>)
                    check(cudaMemset(result.data(), 0, n * sizeof(Result<D, N>)), "MHD residuals");
                volume<D, N, false><<<n, B<D, N>::nodes>>>(basis.data(), data, p,
                    result.data(), traces, nullptr, failed);
                check(cudaGetLastError(), "MHD volume integration");
                int const work = n * D * B<D, N>::plane;
                faces<D, N><<<(work + 127) / 128, 128>>>(layout, n, p, traces,
                    result.data());
                check(cudaGetLastError(), "MHD numerical fluxes");
                if constexpr (std::is_same_v<Output, double>) {
                    int const width = p.ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
                    constexpr int threads = D == 3 ? 128 : 64;
                    gather<D, N><<<n, threads>>>(basis.data(), layout, p.ct,
                        result.data(), failed, scratch.data());
                    check(cudaGetLastError(), "MHD interior lifts");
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
    };
}    // namespace

template <int D, int N>
std::unique_ptr<Device<D, N>> Device<D, N>::create(Basis<D, N> const &basis, int batch) {
    return std::make_unique<Batch<D, N>>(basis, batch);
}

template struct Device<2, 2>;
template struct Device<2, 3>;
template struct Device<3, 3>;
}    // namespace astro_cuda::mhd
