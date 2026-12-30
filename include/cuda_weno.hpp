// Compact CWENO on cell averages. Only the nonconstant Legendre rows
// cross back to the host, leaving the conserved means bitwise intact.
#pragma once

#include <cstddef>
#ifndef __CUDACC__
#include <algorithm>
#include <array>
#include <limits>
#include <memory>
#include <stdexcept>
#endif

#include "cuda_backend.hpp"
#ifndef __CUDACC__
#include "dg/dg_tables.hpp"
#endif

namespace astro_cuda::weno {

struct Layout {
    int span[3], slope[3], curvature[3], cross[3][3];
    int cells, inputs, fields, rows;
    bool halo;
    double epsilon;
};

std::size_t completedBlocks() noexcept;

namespace detail {

struct Pool;

// A complete synchronous block owns one slot, including the host copies.
// Pack and row callbacks must be local, non-suspending and non-recursive.
class Lease {
    Pool &pool_;
    int slot_;

public:
    Lease();
    ~Lease();
    Lease(Lease const &) = delete;
    Lease &operator=(Lease const &) = delete;

    template <int D, int N>
    void run(Layout const &layout, double const *means, double *higher) const;
};

}    // namespace detail

template <int D, int N>
void execute(Layout const &layout, double const *means, double *higher) {
    detail::Lease{}.run<D, N>(layout, means, higher);
}

#ifndef __CUDACC__
// The host determines the solver's mode ordering. The input is either
// periodic or already extended by one ghost layer, including diagonals.
template <int D, int N>
Layout layout(auto const &box, bool halo, int fields, double h) {
    static_assert(D > 0 && D <= 3 && (N == 2 || N == 3));
    Layout a{};
    auto const inputs = halo ? box.pad(1).volume() : box.volume();
    constexpr int rows = kModeSize<D, N> - 1;
    if (fields <= 0 || box.empty() || inputs > std::numeric_limits<int>::max() / fields ||
        box.volume() > std::numeric_limits<int>::max() / fields / rows)
        throw std::length_error("Invalid CUDA WENO block size");
    a.inputs = int(inputs);
    a.cells = int(box.volume());
    a.fields = fields;
    a.rows = rows;
    a.halo = halo;
    a.epsilon = std::max(std::numeric_limits<double>::epsilon(), h * h);
    for (int d = 0; d < D; ++d) {
        a.span[d] = int(box.span(d));
        std::array<int, D> powers{};
        powers[d] = 1;
        a.slope[d] = dg_detail::gradedIndex(powers) - 1;
        if constexpr (N == 3) {
            for (int e = 0; e < d; ++e) {
                powers[e] = 1;
                a.cross[d][e] = dg_detail::gradedIndex(powers) - 1;
                powers[e] = 0;
            }
            powers[d] = 2;
            a.curvature[d] = dg_detail::gradedIndex(powers) - 1;
        }
    }
    return a;
}

// Acquire before allocating so waiting patches do not hold staging arrays.
// Share one array across both transfers, then free it before returning the slot.
template <int D, int N>
void block(Layout const &a, auto const &fill, auto const &row) {
    detail::Lease const lease;
    auto data = std::make_unique_for_overwrite<double[]>(
        std::max(a.inputs, a.cells * a.rows) * a.fields);
    fill(data.get());
    lease.run<D, N>(a, data.get(), data.get());
    auto const *p = data.get();
    for (int f = 0; f < a.fields; ++f)
        for (int m = 1; m <= a.rows; ++m) {
            std::copy_n(p, a.cells, row(f, m));
            p += a.cells;
        }
}
#endif

}    // namespace astro_cuda::weno
