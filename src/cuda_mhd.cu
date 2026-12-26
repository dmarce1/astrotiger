#include <cstddef>
#include <memory>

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

    template <int D, int N, bool cfl>
    __global__ void volume(B<D, N> const *table, Input<D, N> const *cells, Parameters p,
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
    __global__ void faces(Input<D, N> const *cells, int count, Parameters p,
        Traces<D, N> const *traces, Result<D, N> *out) {
        constexpr int plane = B<D, N>::plane;
        int const k = blockIdx.x * blockDim.x + threadIdx.x;
        int const c = k / (D * plane);
        if (c >= count)
            return;
        int const i = (k / plane) % D, q = k % plane;
        int const right = cells[c].neighbor[i];
        if (right < 0)
            return;
        auto const l = traces[c].u[i][1][q];
        auto r = traces[right].u[i][0][q];
        if (p.ct)
            r.u[5 + i] = l.u[5 + i];
        auto const f = solve(l, r, i, p.ch, p.gamma, p.hlld);
        for (int j = 0; j < 9; ++j)
            out[c].flux[i][j][q] = f.u[j];
    }

    template <int D, int N>
    class Batch final : public Device<D, N> {
        Buffer<B<D, N>> basis;
        Buffer<Input<D, N>> cells;
        Buffer<Result<D, N>> result;
        Buffer<Traces<D, N>> traces;
        Buffer<double> speed{D};
        Buffer<int> failed{1};

    public:
        Batch(B<D, N> const &b, int n)
          : cells(n) {
            basis.upload(&b, 1);
        }
        bool apply(Input<D, N> const *x, int n, Parameters p, Result<D, N> *out,
            double *maximum) override {
            cells.upload(x, n);
            check(cudaMemset(failed.data(), 0, sizeof(int)), "MHD validation flag");
            if (maximum) {
                check(cudaMemset(speed.data(), 0, D * sizeof(double)), "MHD speed bounds");
                volume<D, N, true><<<n, B<D, N>::nodes>>>(basis.data(), cells.data(), p,
                    nullptr, nullptr, speed.data(), failed.data());
                check(cudaGetLastError(), "MHD wave speeds");
                speed.download(maximum, D);
            } else {
                result.reserve(n);
                traces.reserve(n);
                check(cudaMemset(result.data(), 0, n * sizeof(*out)), "MHD residuals");
                volume<D, N, false><<<n, B<D, N>::nodes>>>(basis.data(), cells.data(), p,
                    result.data(), traces.data(), nullptr, failed.data());
                check(cudaGetLastError(), "MHD volume integration");
                int const work = n * D * B<D, N>::plane;
                faces<D, N><<<(work + 127) / 128, 128>>>(cells.data(), n, p, traces.data(),
                    result.data());
                check(cudaGetLastError(), "MHD numerical fluxes");
                result.download(out, n);
            }
            int flag;
            failed.download(&flag, 1);
            return !flag;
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
