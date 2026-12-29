// Geometry shared by a batch. Keep h and 2 dt / h in their original precision.
#pragma once

#include <cstdint>
#include <type_traits>
#ifndef __CUDACC__
#include <bit>
#include <stdexcept>
#endif

namespace astro_cuda::hydro {

struct CellMetric {
    double h, scale;
    int rotationSlot;
    bool imported;
};

struct CellMetrics {
    // Fifteen AMR levels, with distinct initial scales for imported cells.
    CellMetric rows[30];
    int count = 0;

#ifndef __CUDACC__
    CellMetric const *get(double h, double scale, int slot, bool imported = false) {
        for (int i = 0; i < count; ++i) {
            auto const &row = rows[i];
            if (row.rotationSlot == slot && row.imported == imported && row.h == h &&
                std::bit_cast<std::uint64_t>(row.scale) == std::bit_cast<std::uint64_t>(scale))
                return &row;
        }
        if (count == 30)
            throw std::length_error("Too many CUDA hydro level metrics");
        rows[count] = {h, scale, slot, imported};
        return &rows[count++];
    }
#endif
};

struct CellIndices {
    std::uint16_t x[3];
    bool absent;

#ifndef __CUDACC__
    void set(int d, int value) {
        if (value < 0 || value > UINT16_MAX)
            throw std::out_of_range("CUDA hydro cell outside the lattice");
        x[d] = std::uint16_t(value);
    }
#endif
};
// Empty base optimization works with both the C++17 device compiler
// and the C++23 host. Planar kernels never use a cell center.
template <int D>
struct CellLocation {};
template <>
struct CellLocation<3> {
    CellIndices lattice;
};

template <int D>
struct Cell : CellLocation<D> {
    int low[D], high[D];    // Negative at a mortar, encoding -1 - limiter ghost index.
    unsigned short transverse;
    unsigned short rotationSlot;
    int mortar;             // one-based boundary history or ADER halo slot
    CellMetric const *metric;

#ifdef __CUDACC__
    __host__ __device__
#endif
    double center(int d) const {
        static_assert(D == 3);
        return this->lattice.absent ? 0. : (this->lattice.x[d] + .5) * metric->h - .5;
    }
};

static_assert(std::is_trivially_copyable_v<Cell<2>> && std::is_trivially_copyable_v<Cell<3>>);
static_assert(sizeof(Cell<2>) == 32 && sizeof(Cell<3>) == 48);

}    // namespace astro_cuda::hydro
