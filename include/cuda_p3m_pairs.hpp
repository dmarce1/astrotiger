// Compact host staging and CUDA gather for the periodic P3M complement.
// This interface is shared by C++20 callers and CUDA C++17 kernels.
#pragma once

#include <cstddef>

#include "treepm_walk.hpp"

namespace astro_cuda::p3m {

// Negative mass marks a source-only halo. The same host rows receive
// the acceleration and potential after the sources have been uploaded.
using PairRow = treepm::Body;

struct PairGrid {
    int bins;
    double length, inverse, scale, reach;
    double unit, acceleration, small;
    double cutoff2, refinement, shift, inverseSqrtPi;
};

// The input is sorted by bin and then by particle ID. False requests
// the host's extended-range arithmetic before committing any kicks.
bool gatherPairs(PairGrid grid, unsigned const *starts, std::size_t offsets, PairRow *rows,
    std::size_t count);

// Tree leaves index the spatially sorted bodies directly.
bool gatherTree(PairGrid grid, treepm::Node const *nodes, std::size_t nodeCount,
    treepm::Body *rows, std::size_t count);

}    // namespace astro_cuda::p3m
