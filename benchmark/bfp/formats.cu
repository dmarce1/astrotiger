#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include <bfp/cuda.cuh>

#include "formats.hpp"

namespace formats {

namespace gpu = bfp::gpu;

void check(cudaError_t code) {
    if (code != cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}

template <class T>
struct array {
    T *p;
    explicit array(std::size_t n, T const *data = nullptr) {
        check(cudaMalloc(&p, n * sizeof(T)));
        if (data) check(cudaMemcpy(p, data, n * sizeof(T), cudaMemcpyHostToDevice));
    }
    array(array const &) = delete;
    array &operator=(array const &) = delete;
    ~array() { cudaFree(p); }

    std::vector<T> read(std::size_t n) const {
        std::vector<T> v(n);
        check(cudaMemcpy(v.data(), p, n * sizeof(T), cudaMemcpyDeviceToHost));
        return v;
    }
};

struct timer {
    cudaEvent_t start, stop;
    timer() {
        check(cudaEventCreate(&start));
        check(cudaEventCreate(&stop));
    }
    ~timer() {
        cudaEventDestroy(start);
        cudaEventDestroy(stop);
    }

    template <class F>
    sample timed(std::size_t n, F fn) {
        return [=] {
            check(cudaEventRecord(start));
            for (int i = 0; i < 8; ++i) check(fn());
            check(cudaEventRecord(stop));
            check(cudaEventSynchronize(stop));
            float ms;
            check(cudaEventElapsedTime(&ms, start, stop));
            return ms * 1e6 / (8.0 * n);
        };
    }
};

template <op O, class T>
__global__ void flat(native<T> p, std::size_t n) {
    std::size_t const i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) element<O>(p, i);
}

template <op O, class T>
sample plain(timer &t, native<T> p, std::size_t n) {
    return t.timed(n, [=] {
        flat<O><<<(n + 255) / 256, 256>>>(p, n);
        return cudaGetLastError();
    });
}

template <std::size_t N>
struct blocks {
    array<std::int32_t> m;
    array<std::int16_t> e;
    explicit blocks(std::size_t count) : m(count * N), e(count) {}
    gpu::view<N> view() { return {m.p, e.p}; }
};

template <std::size_t N>
struct device {
    static constexpr std::size_t count = (4u << 20) / N;
    static constexpr std::size_t n = count * N;
    timer t;
    inputs src{n};
    array<float> x{n, src.x.data()}, y{n, src.y.data()}, f{n}, df{n}, bf{n};
    array<double> dx{n, src.dx.data()}, dy{n, src.dy.data()}, d{n}, fd{n}, bd{n};
    blocks<N> xbuf{count}, ybuf{count}, zbuf{count};
    gpu::view<N> a = xbuf.view(), b = ybuf.view(), out = zbuf.view();
    array<unsigned> status{1};

    device() {
        check(cudaMemset(status.p, 0, sizeof(unsigned)));
        check(gpu::pack(dx.p, a, count, status.p));
        check(gpu::pack(dy.p, b, count, status.p));
        check(cudaDeviceSynchronize());
    }

    template <op O>
    cudaError_t launch() {
        auto const s = status.p;
        if constexpr (O == pack_f32) return gpu::pack(x.p, out, count, s);
        if constexpr (O == pack_f64) return gpu::pack(dx.p, out, count, s);
        if constexpr (O == unpack_f32) return gpu::unpack(a, bf.p, count);
        if constexpr (O == unpack_f64) return gpu::unpack(a, bd.p, count);
        if constexpr (O == mul_f64) return gpu::multiply(a, -1.3123456789, out, count, s);
        if constexpr (O == div_f64) return gpu::divide(a, -1.3123456789, out, count, s);
        if constexpr (O == mul_f32) return gpu::multiply(a, 1.625f, out, count, s);
        if constexpr (O == div_f32) return gpu::divide(a, 1.625f, out, count, s);
        if constexpr (O == mul_i32) return gpu::multiply(a, -37, out, count, s);
        if constexpr (O == div_i32) return gpu::divide(a, -37, out, count, s);
        if constexpr (O == add_block) return gpu::add(a, b, out, count, s);
        if constexpr (O == sub_block) return gpu::subtract(a, b, out, count, s);
        if constexpr (O == mul_block) return gpu::multiply(a, b, out, count, s);
        if constexpr (O == div_block) return gpu::divide(a, b, out, count, s);
    }

    template <op O>
    void run() {
        native<float> const fp32{x.p, y.p, f.p, x.p, dx.p, f.p, fd.p};
        native<double> const fp64{dx.p, dy.p, d.p, x.p, dx.p, df.p, d.p};
        auto blocked = t.timed(n, [this] { return launch<O>(); });
        measure(N, O, plain<O>(t, fp32, n), plain<O>(t, fp64, n), blocked);
        if (status.read(1)[0]) throw std::runtime_error("GPU arithmetic error");

        // Validate the same complete blocks used by the CPU after timing.
        constexpr auto rows = 4096 / N;
        constexpr auto size = rows * N;
        if constexpr (O == unpack_f32) {
            auto const a1 = f.read(size), a2 = df.read(size), a3 = bf.read(size);
            for (std::size_t i = 0; i < size; ++i)
                check_result<O>(src, i, a1[i], a2[i], a3[i]);
        } else if constexpr (O == unpack_f64) {
            auto const a1 = fd.read(size), a2 = d.read(size), a3 = bd.read(size);
            for (std::size_t i = 0; i < size; ++i)
                check_result<O>(src, i, a1[i], a2[i], a3[i]);
        } else {
            auto const a1 = f.read(size);
            auto const a2 = d.read(size);
            auto const m = zbuf.m.read(size);
            auto const e = zbuf.e.read(rows);
            for (std::size_t i = 0; i < size; ++i)
                check_result<O>(src, i, a1[i], a2[i], std::ldexp(double(m[i]), e[i / N]));
        }
    }
};

template <std::size_t N>
void test() {
    device<N> runner;
    operations(runner);
}
} // namespace formats

int main() {
    formats::header();
    formats::test<1>();
    formats::test<3>();
    formats::test<7>();
    formats::test<16>();
    formats::test<32>();
    formats::test<37>();
    formats::test<64>();
    formats::test<100>();
}
