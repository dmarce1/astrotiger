// Geometry shared by the CPU hierarchy builder and CUDA uploader.
#pragma once

#include <cstdint>
#include <limits>
#include <vector>

namespace fld::detail {

using Vector = std::vector<double>;
using Index = std::uint32_t;
constexpr Index absent = std::numeric_limits<Index>::max();

struct Edge {
    Index a, b;
    double weight = 0;
};

struct Peer {
    std::vector<Index> send, receive;
};

}    // namespace fld::detail
