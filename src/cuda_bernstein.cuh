#pragma once

namespace astro_cuda {

// Degree-two total-order modes follow dg_detail::gradedPowers. Contract
// axes in the order used by visitValues. Each base-three control digit
// selects one row of the Legendre-to-Bernstein matrix [1, x, 3x²-2].
template <int D>
__device__ inline double bernstein(double const *u, int control, double theta = 1.) {
    static_assert(D == 2 || D == 3);
    int const y = control / 3 % 3 - 1;
    int const z = control % 3 - 1;
    double a = u[0], b = theta * u[1], c = theta * u[2];
    if constexpr (D == 3) {
        int const x = control / 9 - 1;
        a += x * (theta * u[3]);
        a += (3 * x * x - 2) * (theta * u[9]);
        b += x * (theta * u[7]);
        c += x * (theta * u[8]);
    }
    a += y * c;
    a += (3 * y * y - 2) * (theta * u[D + 3]);
    b += y * (theta * u[D + 2]);
    a += z * b;
    return a + (3 * z * z - 2) * (theta * u[D + 1]);
}

}    // namespace astro_cuda
