// Prantzos, Arnould & Arcoragi (1987), as specialized by net90's eigen.
// The first six unknowns (T, p, n, He-4, C-12, O-16) couple to the full
// network. Outside that border only eleven off-diagonals per side are used.
#pragma once

#include <cmath>

#include <helmholtz/device.hpp>

#include "gpu90_data.hpp"

namespace nuclear::gpu90 {

inline constexpr int iso = 91;
inline constexpr int border = 6;
inline constexpr int band = 11;

struct Matrix {
    static constexpr int stride = border + 1 + 2 * band;
    double values[border * iso + (iso - border) * stride];

    HELMHOLTZ_HD double* row(int i) {
        return values + (i <= border ? (i - 1) * iso : border * iso + (i - border - 1) * stride);
    }

    HELMHOLTZ_HD double& operator()(int i, int j) {
        int const slot = i <= border || j <= border ? j - 1 : border + band + j - i;
        return row(i)[slot];
    }
};

struct Scratch {
    Matrix phi;
    Rates rate;
    double y0[iso + 1], y1[iso + 1], y[iso + 1];
    double rhs[iso + 1], slope[iso + 1], div[iso + 1];
    double trial[iso - 2];
};

HELMHOLTZ_HD inline void eliminateBorder(Matrix& phi, double* rhs, int i, int pivot, double factor) {
    for (int k = 1; k <= border; ++k) {
        phi(i, k) += factor * phi(pivot, k);
    }
    rhs[i] += factor * rhs[pivot];
}

// In-place elimination of the band, the upper coupling and then the dense
// corner. The solve never needs storage outside the original band.
HELMHOLTZ_HD inline bool solve(Matrix& phi, double* rhs, double* div) {
    for (int pivot = border + 1; pivot <= iso; ++pivot) {
        if (phi(pivot, pivot) == 0.)
            return false;
        div[pivot] = -1. / phi(pivot, pivot);
        int const end = pivot + band < iso ? pivot + band : iso;
        for (int i = pivot + 1; i <= end; ++i) {
            double const factor = div[pivot] * phi(i, pivot);
            if (factor == 0.)
                continue;
            eliminateBorder(phi, rhs, i, pivot, factor);
            for (int k = pivot + 1; k <= end; ++k)
                phi(i, k) += factor * phi(pivot, k);
        }
    }

    for (int pivot = iso; pivot > border; --pivot) {
        int const first = pivot - band > border ? pivot - band : border + 1;
        for (int i = first; i < pivot; ++i) {
            if (phi(i, pivot) != 0.)
                eliminateBorder(phi, rhs, i, pivot, div[pivot] * phi(i, pivot));
        }
        for (int i = 1; i <= border; ++i) {
            if (phi(i, pivot) != 0.)
                eliminateBorder(phi, rhs, i, pivot, div[pivot] * phi(i, pivot));
        }
    }

    for (int pivot = 1; pivot <= border; ++pivot) {
        if (phi(pivot, pivot) == 0.)
            return false;
        div[pivot] = -1. / phi(pivot, pivot);
        for (int i = pivot + 1; i <= border; ++i) {
            if (phi(i, pivot) == 0.)
                continue;
            double const factor = div[pivot] * phi(i, pivot);
            for (int k = pivot + 1; k <= border; ++k)
                phi(i, k) += factor * phi(pivot, k);
            rhs[i] += factor * rhs[pivot];
        }
    }

    for (int i = border; i >= 1; --i) {
        double sum = 0.;
        for (int k = border; k > i; --k)
            sum += phi(i, k) * rhs[k];
        rhs[i] = div[i] * (sum - rhs[i]);
    }
    for (int i = iso; i > border; --i) {
        double sum = 0.;
        for (int k = 1; k <= border; ++k)
            sum += phi(i, k) * rhs[k];
        rhs[i] = div[i] * (sum - rhs[i]);
    }
    return true;
}

}    // namespace nuclear::gpu90
