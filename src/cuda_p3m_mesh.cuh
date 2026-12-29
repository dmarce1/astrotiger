// Shared periodic multiplier for cuFFT and transposed distributed slabs.
#pragma once

#include <cuda_runtime.h>

namespace astro_cuda::p3m_mesh {

// The Fourier symbol of all offsets |delta| < 3, including repeated
// images on a small grid. Opposite unit shifts give x = 2 cos(theta),
// opposite double shifts X = x^2 - 2. The weights are unnormalized.
__device__ inline double stencil(double const *w, double x, double y, double z) {
    double const X = x * x - 2, Y = y * y - 2;
    double const sum = x + y, product = x * y, outer = X + Y, cross = x * Y + y * X;
    double const c0 = w[0] + w[1] * sum + w[2] * product + w[4] * outer +
        w[5] * cross + w[8] * X * Y;
    double const c1 = w[1] + w[2] * sum + w[3] * product + w[5] * outer + w[6] * cross;
    double const c2 = w[4] + w[5] * sum + w[6] * product + w[8] * outer;
    return (c2 * z + c1) * z + (c0 - 2 * c2);
}

// Fold the three indices into [0,n/2] before calling. Both filters are
// present only for the particle mesh correction to a combined grid solve.
__device__ inline double periodic(int i, int j, int k, double factor, double inverseVolume,
    double const *grid, double const *cloud, double const *cosine, double const *weights) {
    double const norm = double(i) * i + double(j) * j + double(k) * k;
    if (norm == 0.)
        return 0.;
    double const particles = cloud ? factor * cloud[i] * cloud[j] * cloud[k] : 0.;
    if (!grid)
        return particles / norm;
    double const smooth = factor * grid[i] * grid[j] * grid[k];
    double const pairs = inverseVolume * stencil(weights, cosine[i], cosine[j], cosine[k]);
    return cloud ? (particles - smooth) / norm - pairs : smooth / norm + pairs;
}

}    // namespace astro_cuda::p3m_mesh
