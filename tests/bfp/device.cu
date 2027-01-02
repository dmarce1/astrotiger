#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <cuda_runtime.h>

#include <bfp/bfp.hpp>
#include <bfp/cuda.cuh>

namespace {

namespace gpu = bfp::gpu;

void check(cudaError_t err) {
    if (err != cudaSuccess)
        throw std::runtime_error(cudaGetErrorString(err));
}

template <class T>
struct buffer {
    T *ptr = nullptr;
    std::size_t size;

    explicit buffer(std::size_t n) : size(n) {
        check(cudaMalloc(&ptr, size * sizeof(T)));
    }
    buffer(buffer const &) = delete;
    buffer &operator=(buffer const &) = delete;
    ~buffer() { cudaFree(ptr); }

    std::vector<T> read() const {
        std::vector<T> v(size);
        check(cudaMemcpy(v.data(), ptr, size * sizeof(T), cudaMemcpyDeviceToHost));
        return v;
    }
};

template <std::size_t N>
struct blocks {
    buffer<std::int32_t> m;
    buffer<std::int16_t> e;
    explicit blocks(std::size_t n) : m(n * N), e(n) {}
    gpu::view<N> view() { return {m.ptr, e.ptr}; }

    template <class Reference>
    void verify(char const *name, Reference ref) const {
        auto const exponents = e.read();
        auto const mantissas = m.read();
        for (std::size_t i = 0; i < e.size; ++i) {
            auto const expected = ref(i);
            if (expected.exponent != exponents[i] ||
                !std::equal(expected.mantissa.begin(), expected.mantissa.end(),
                            mantissas.data() + i * N)) {
                throw std::runtime_error(std::string(name) + " mismatch at width " +
                                         std::to_string(N) + ", block " + std::to_string(i));
            }
        }
    }
};

template <class Launch>
void execute(bool bench, char const *name, std::size_t width, std::size_t count, Launch launch) {
    check(launch());
    if (!bench)
        return;
    cudaEvent_t start, stop;
    check(cudaEventCreate(&start));
    check(cudaEventCreate(&stop));
    constexpr int repeats = 8;
    std::array<float, 7> samples{};
    for (auto &ms : samples) {
        check(cudaEventRecord(start));
        for (int j = 0; j < repeats; ++j)
            check(launch());
        check(cudaEventRecord(stop));
        check(cudaEventSynchronize(stop));
        check(cudaEventElapsedTime(&ms, start, stop));
    }
    check(cudaEventDestroy(start));
    check(cudaEventDestroy(stop));
    std::sort(samples.begin(), samples.end());
    double const ns = samples[samples.size() / 2] * 1e6 / (repeats * count * width);
    std::cout << width << ',' << name << ',' << ns << '\n';
}

template <std::size_t N>
void run(bool bench) {
    using block = bfp::block<N>;
    std::size_t const count = bench ? (4u << 20) / N : 257;
    blocks<N> lhs(count), rhs(count), result(count);
    auto const a = lhs.view();
    auto const b = rhs.view();
    auto const out = result.view();
    buffer<unsigned> status(1);
    check(cudaMemset(status.ptr, 0, sizeof(unsigned)));
    std::mt19937 rng(0xBF032 + N);

    auto conversions = [&](auto sample, blocks<N> &dst, char const *pack, char const *unpack) {
        using T = decltype(sample);
        buffer<T> device(count * N);
        std::vector<T> data(count * N);
        std::uniform_real_distribution<T> dist(T(0.25), T(1));
        for (auto &v : data)
            v = (rng() & 1) ? dist(rng) : -dist(rng);
        if (!bench) {
            // Keep the float denominator nonzero in every lane.
            if constexpr (sizeof(T) == 8) {
                std::fill_n(data.data(), N, T(0));
                std::fill_n(data.data() + N, N, std::numeric_limits<T>::denorm_min());
                std::fill_n(data.data() + 2 * N, N, -std::numeric_limits<T>::max());
                data[3 * N] = -2147483647.5;
                data[4 * N] = 0x1p30;
                for (std::size_t j = 1; j < N; ++j)
                    data[4 * N + j] = T(j) - T(2.5);
            } else {
                std::fill_n(data.data(), N, std::numeric_limits<T>::denorm_min());
                std::fill_n(data.data() + N, N, -std::numeric_limits<T>::max());
            }
        }
        check(cudaMemcpy(device.ptr, data.data(), data.size() * sizeof(T), cudaMemcpyHostToDevice));
        execute(bench, pack, N, count, [&] {
            return gpu::pack(device.ptr, dst.view(), count, status.ptr);
        });
        std::vector<block> refs;
        if (!bench) {
            refs.reserve(count);
            for (std::size_t i = 0; i < count; ++i)
                refs.push_back(block::load(data.data() + i * N));
            dst.verify(pack, [&](auto i) { return refs[i]; });
        }
        execute(bench, unpack, N, count, [&] {
            return gpu::unpack(dst.view(), device.ptr, count);
        });
        if (!bench) {
            auto const actual = device.read();
            for (std::size_t i = 0; i < count; ++i) {
                refs[i].store(data.data() + i * N);
                if (std::memcmp(data.data() + i * N, actual.data() + i * N, N * sizeof(T)))
                    throw std::runtime_error(std::string(unpack) + " mismatch at width " +
                                             std::to_string(N) + ", block " + std::to_string(i));
            }
        }
        return refs;
    };
    auto const x = conversions(0.0, lhs, "pack_f64", "unpack_f64");
    auto const y = conversions(0.0f, rhs, "pack_f32", "unpack_f32");

    auto operation = [&](char const *name, auto launch, auto reference) {
        execute(bench, name, N, count, launch);
        if (!bench)
            result.verify(name, reference);
    };
    auto scale = [&](auto k, char const *mul, char const *div) {
        operation(mul, [&] { return gpu::multiply(a, k, out, count, status.ptr); },
                  [&](auto i) { return x[i] * k; });
        operation(div, [&] { return gpu::divide(a, k, out, count, status.ptr); },
                  [&](auto i) { return x[i] / k; });
    };
    scale(-1.3123456789, "mul_f64", "div_f64");
    scale(1.625f, "mul_f32", "div_f32");
    scale(-37, "mul_i32", "div_i32");
    operation("add_block", [&] { return gpu::add(a, b, out, count, status.ptr); },
              [&](auto i) { return x[i] + y[i]; });
    operation("sub_block", [&] { return gpu::subtract(a, b, out, count, status.ptr); },
              [&](auto i) { return x[i] - y[i]; });
    operation("mul_block", [&] { return gpu::multiply(a, b, out, count, status.ptr); },
              [&](auto i) { return x[i] * y[i]; });
    operation("div_block", [&] { return gpu::divide(a, b, out, count, status.ptr); },
              [&](auto i) { return x[i] / y[i]; });
    if (status.read()[0] != 0)
        throw std::runtime_error("unexpected GPU error flag at width " + std::to_string(N));
    if (!bench) {
        // The first block in a is zero, guaranteeing a domain error.
        check(gpu::divide(b, a, out, count, status.ptr));
        if (status.read()[0] == 0)
            throw std::runtime_error("missing zero denominator flag");
        std::cout << "CUDA width " << N << " passed\n";
    }
}

} // namespace

int main(int argc, char **argv) try {
    bool const bench = argc == 2 && std::string(argv[1]) == "--bench";
    if (argc != 1 && !bench)
        throw std::runtime_error("usage: bfp_cuda [--bench]");
    if (bench)
        std::cout << "width,operation,ns_per_value\n" << std::fixed << std::setprecision(6);
    run<1>(bench);
    run<3>(bench);
    run<7>(bench);
    run<16>(bench);
    run<32>(bench);
    run<37>(bench);
    run<64>(bench);
    run<100>(bench);
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
