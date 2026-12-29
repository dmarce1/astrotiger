// Geometry shared by the CPU hierarchy builder and CUDA uploader.
#pragma once

#include <cstdint>
#include <limits>
#include <vector>

namespace fld::detail {

using Vector = std::vector<double>;
using Index = std::uint32_t;
constexpr Index absent = std::numeric_limits<Index>::max();

// Widths are integer multiples of the finest spacing, including ghosts.
// fitsHierarchy bounds h by 32768. Even h^3 is exact in binary64 for
// non-dyadic refinement, provided the products are widened first.
using Width = std::uint16_t;
#ifdef __CUDACC__
__host__ __device__
#endif
constexpr double cellVolume(Width h) {
    return double(h) * h * h;
}

struct Edge {
    Index a, b;
    double weight = 0;
};

struct Peer {
    std::vector<Index> send, receive;
};

}    // namespace fld::detail
