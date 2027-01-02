// In-place local P3M. cuFFT uses the same padded last dimension as FFTW.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <cuda_runtime.h>
#include <cufft.h>

#include "physical_constants.hpp"
#include "cuda_common.hpp"
#include "cuda_p3m_mesh.hpp"
#include "cuda_p3m_multiplier.hpp"

namespace astro_cuda {
namespace {

constexpr double pi = PhysicalConstants::pi<double>();
constexpr int threads = 128;

void checkFft(cufftResult result, char const *operation) {
    if (result != CUFFT_SUCCESS)
        throw std::runtime_error(std::string(operation) + " failed with cuFFT status " +
            std::to_string(int(result)));
}

struct Plan {
    cufftHandle handle{};

    Plan() { checkFft(cufftCreate(&handle), "P3M plan creation"); }
    Plan(Plan const &) = delete;
    Plan &operator=(Plan const &) = delete;
    ~Plan() { cufftDestroy(handle); }

    std::size_t prepare(int m, cufftType type) {
        checkFft(cufftSetAutoAllocation(handle, 0), "P3M workspace selection");
        std::size_t bytes = 0;
        checkFft(cufftMakePlan3d(handle, m, m, m, type, &bytes), "P3M 3D FFT plan");
        return bytes;
    }
};

std::size_t cube(int n) {
    return std::size_t(n) * n * n;
}

dim3 blocks(int side, int last) {
    return dim3((last + threads - 1) / threads, side, side);
}

struct Weights {
    double w[9];
};

// Sample the even extension of the isolated Green octant. Incorporating
// the real-space stencil here also corrects the self value and every
// isolated ghost, without an extra mesh or a second density transfer.
__global__ void isolatedKernel(double *data, int m, double split, double scale, Weights weights) {
    int const k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= m)
        return;
    int const i = blockIdx.z, j = blockIdx.y;
    int const x = min(i, m - i), y = min(j, m - j), z = min(k, m - k);
    double const r2 = double(x) * x + double(y) * y + double(z) * z;
    double const r = sqrt(r2);
    double const smooth = r >= 8 ? 1. : erf(r / (2 * split));
    double const far = r ? -smooth / r : -1. / (sqrt(pi) * split);
    double const near = r2 < 9 ? weights.w[int(r2)] : 0.;
    data[(std::size_t(i) * m + j) * (m + 2) + k] = scale * (far + near);
}

// The transform is real and even in all three axes. Fold its negligible
// imaginary roundoff away and retain only (m/2+1)^3 real coefficients.
__global__ void storeOctant(double *dest, cufftDoubleComplex const *src, int m, int r) {
    int const k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= r)
        return;
    std::size_t const i = blockIdx.z, j = blockIdx.y;
    dest[(i * r + j) * r + k] = src[(i * m + j) * r + k].x;
}

void uploadFilters(Buffer<double> &kernel, int n, std::vector<double> &cloud,
    std::vector<double> const &grid, std::array<double, 9> const &weights) {
    int const r = n / 2 + 1;
    if (!grid.empty()) {
        // Keep the particle window available for a correction on
        // the same plans. Only O(n) coefficients are transferred.
        cloud.reserve(3 * r + 9);
        cloud.insert(cloud.end(), grid.begin(), grid.end());
        for (int k = 0; k < r; ++k)
            cloud.push_back(2 * std::cos(2 * pi * k / n));
        cloud.insert(cloud.end(), weights.begin(), weights.end());
    }
    kernel.upload(cloud.data(), cloud.size());
}

template <bool isolated, bool slab = false>
__global__ void multiply(cufftDoubleComplex *modes, int m, double factor, double inverseVolume,
    double const *kernel, double const *grid, double const *cloud,
    std::size_t row = 0, int first = 0) {
    int const r = m / 2 + 1;
    int const k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= r)
        return;
    // A slab batch can start or end in the middle of a plane. Local
    // cuFFT uses the native 3D launch and avoids the extra division.
    int const i = slab ? int((row + blockIdx.y) / m) : int(blockIdx.z);
    int const j = slab ? int((row + blockIdx.y) % m) : int(blockIdx.y);
    int const x = slab && isolated ? i : min(i + first, m - i - first);
    int const y = min(j, m - j);
    double weight;
    if constexpr (isolated) {
        weight = kernel[(std::size_t(x) * r + y) * r + k];
    } else {
        auto const *cosine = grid ? grid + r : nullptr;
        auto const *weights = grid ? grid + 2 * r : nullptr;
        weight = p3m_mesh::periodic(x, y, k, factor, inverseVolume, grid, cloud, cosine, weights);
    }
    std::size_t const line = slab ? blockIdx.y : std::size_t(i) * m + j;
    auto &value = modes[line * r + k];
    value.x *= weight;
    value.y *= weight;
}

// Copy the interior once, then extend k, j, i in that order. Each stage
// includes already filled directions, so edges and corners wrap exactly.
void wrap(double *phi, int n, int g) {
    int const pitch = n + 2 * g;
    std::size_t const plane = std::size_t(pitch) * pitch;
    auto const extend = [=](double *line, std::size_t stride) {
        std::copy_n(line + n * stride, g * stride, line);
        std::copy_n(line + g * stride, g * stride, line + (n + g) * stride);
    };
    for (int i = g; i < n + g; ++i) {
        auto *base = phi + i * plane;
        for (int j = g; j < n + g; ++j)
            extend(base + std::size_t(j) * pitch, 1);
        extend(base, pitch);
    }
    extend(phi, plane);
}

}    // namespace

struct P3mMesh::Impl {
    int const n, m, g, device = deviceIndex();
    bool const clouds;
    Buffer<double> work, kernel;
    Buffer<unsigned char> scratch;
    Plan forward, inverse;

    cufftDoubleComplex *spectrum() {
        return reinterpret_cast<cufftDoubleComplex *>(work.data());
    }

    Impl(int width, int padded, int layers, double split, std::array<double, 9> const &weights,
        std::vector<double> cloud, std::vector<double> const &grid)
      : n(width), m(padded), g(layers), clouds(m == n && grid.empty()) {
        // CUDA y and z block indices address the two slow dimensions.
        if (m > 65535 || m < n || n < 2 || (n & (n - 1)) || g < 1 || g > 3 || n < 2 * g ||
            (m != n && ((m & 1) || m / 2 < n - 1 + g)) || !(split > 0 && std::isfinite(split)))
            throw std::invalid_argument("Invalid CUDA P3M mesh geometry");
        int const r = m / 2 + 1;
        if (m == n && (cloud.size() != std::size_t(r) || (!clouds && grid.size() != cloud.size())))
            throw std::invalid_argument("Invalid CUDA P3M filter lengths");

        // Forward and inverse execute serially on one stream. The shared
        // work area never holds two plans' scratch allocations at once.
        auto const a = forward.prepare(m, CUFFT_D2Z);
        auto const b = inverse.prepare(m, CUFFT_Z2D);
        scratch.reserve(std::max(a, b));
        if (a)
            checkFft(cufftSetWorkArea(forward.handle, scratch.data()), "P3M forward workspace");
        if (b)
            checkFft(cufftSetWorkArea(inverse.handle, scratch.data()), "P3M inverse workspace");
        work.reserve(std::size_t(m) * m * (m + 2));
        if (m == n) {
            uploadFilters(kernel, n, cloud, grid, weights);
        } else {
            kernel.reserve(cube(r));
            Weights w;
            std::copy_n(weights.data(), 9, w.w);
            isolatedKernel<<<blocks(m, m), threads>>>(work.data(), m, split, 1. / cube(m), w);
            check(cudaGetLastError(), "P3M isolated kernel");
            transform();
            storeOctant<<<blocks(r, r), threads>>>(kernel.data(), spectrum(), m, r);
            check(cudaGetLastError(), "P3M isolated spectrum");
        }
    }

    void transform() {
        checkFft(cufftExecD2Z(forward.handle, work.data(), spectrum()), "P3M forward FFT");
    }

    void solve(double const *density, double *phi, bool correction) {
        if (device != deviceIndex())
            throw std::runtime_error("CUDA device changed during a P3M solve");
        if (correction && (m != n || clouds))
            throw std::invalid_argument("A mesh correction requires a periodic P3M grid");
        // Shift isolated sources by g. All requested ghosts then lie in
        // one contiguous box of the inverse transform, starting at zero.
        auto const gpu = make_cudaPitchedPtr(work.data(), (m + 2) * sizeof(double),
            m * sizeof(double), m);
        auto const offset = make_cudaPos(g * sizeof(double), g, g);
        cudaMemcpy3DParms input{};
        input.srcPtr = make_cudaPitchedPtr(const_cast<double *>(density),
            n * sizeof(double), n * sizeof(double), n);
        input.dstPtr = gpu;
        if (m != n) {
            check(cudaMemset(work.data(), 0, std::size_t(m) * m * (m + 2) * sizeof(double)),
                "P3M zero padding");
            input.dstPos = offset;
        }
        input.extent = make_cudaExtent(n * sizeof(double), n, n);
        input.kind = cudaMemcpyHostToDevice;
        check(cudaMemcpy3D(&input), "P3M density upload");
        recordTransfer(input.kind, cube(n) * sizeof(double));
        transform();

        int const r = m / 2 + 1;
        auto const shape = blocks(m, r);
        if (m == n) {
            double const factor = -double(n) * n / (pi * cube(n));
            auto const *grid = clouds ? nullptr : kernel.data() + r;
            auto const *cloud = clouds || correction ? kernel.data() : nullptr;
            multiply<false><<<shape, threads>>>(spectrum(), m, factor, 1. / cube(n),
                nullptr, grid, cloud);
        } else {
            multiply<true><<<shape, threads>>>(spectrum(), m, 0., 0., kernel.data(), nullptr, nullptr);
        }
        check(cudaGetLastError(), "P3M spectral multiplier");
        checkFft(cufftExecZ2D(inverse.handle, spectrum(), work.data()), "P3M inverse FFT");

        int const pitch = n + 2 * g;
        int const side = m == n ? n : pitch;
        cudaMemcpy3DParms output{};
        output.srcPtr = gpu;
        output.dstPtr = make_cudaPitchedPtr(phi, pitch * sizeof(double), pitch * sizeof(double), pitch);
        if (m == n)
            output.dstPos = offset;
        output.extent = make_cudaExtent(side * sizeof(double), side, side);
        output.kind = cudaMemcpyDeviceToHost;
        check(cudaMemcpy3D(&output), "P3M potential download");
        recordTransfer(output.kind, cube(side) * sizeof(double));
        if (m == n)
            wrap(phi, n, g);
    }
};

P3mMesh::P3mMesh(int n, int transformWidth, int layers, double split,
    std::array<double, 9> const &weights, std::vector<double> cloud, std::vector<double> const &grid)
  : impl_(std::make_unique<Impl>(n, transformWidth, layers, split, weights, std::move(cloud), grid)) {}

P3mMesh::~P3mMesh() = default;

void P3mMesh::solve(double const *density, double *potential, bool correction) {
    impl_->solve(density, potential, correction);
}

struct P3mSlab::Impl {
    int const m, first, device = deviceIndex();
    std::size_t const rows;
    bool const isolated, clouds;
    Buffer<double> kernel, work;

    Impl(int width, int begin, int count, std::array<double, 9> const &weights,
        std::vector<double> cloud, std::vector<double> const &grid)
      : m(width), first(begin), rows(std::size_t(count) * m),
        isolated(cloud.empty()), clouds(grid.empty()) {
        if (isolated)
            kernel.upload(grid.data(), grid.size());
        else
            uploadFilters(kernel, m, cloud, grid, weights);
    }
};

P3mSlab::P3mSlab(int width, int first, int count, std::array<double, 9> const &weights,
    std::vector<double> cloud, std::vector<double> const &grid)
  : impl_(std::make_unique<Impl>(width, first, count, weights, std::move(cloud), grid)) {}

P3mSlab::~P3mSlab() = default;

void P3mSlab::multiply(double *modes, bool correction) {
    auto &s = *impl_;
    if (deviceIndex() != s.device)
        throw std::runtime_error("CUDA device changed during a P3M slab solve");
    int const m = s.m, r = m / 2 + 1;
    double const factor = -double(m) * m / (pi * cube(m));
    auto const *grid = s.clouds || s.isolated ? nullptr : s.kernel.data() + r;
    auto const *cloud = s.clouds || correction ? s.kernel.data() : nullptr;
    // Stage complete rows directly from FFTW, bounding reusable scratch
    // at 8 MiB (or one row) regardless of the local slab size.
    std::size_t const batch = std::clamp<std::size_t>((1u << 19) / r, 1, 65535);
    for (std::size_t row = 0; row < s.rows; row += batch) {
        auto const lines = std::min(batch, s.rows - row);
        auto const count = 2 * lines * r;
        s.work.upload(modes, count);
        auto *data = reinterpret_cast<cufftDoubleComplex *>(s.work.data());
        dim3 const shape((r + threads - 1) / threads, lines);
        if (s.isolated)
            astro_cuda::multiply<true, true><<<shape, threads>>>(data, m, 0., 0.,
                s.kernel.data(), nullptr, nullptr, row, s.first);
        else
            astro_cuda::multiply<false, true><<<shape, threads>>>(data, m, factor, 1. / cube(m),
                nullptr, grid, cloud, row, s.first);
        check(cudaGetLastError(), "P3M slab multiplier");
        s.work.download(modes, count);
        modes += count;
    }
}

}    // namespace astro_cuda
