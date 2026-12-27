#pragma once

#include <vector>

namespace mcfld {

// Positive coupling magnitudes, with the diagonal stored separately.
// The off-diagonal contribution to Ax is -weight[k] * x[column[k]].
struct DiffusionMatrix {
    std::vector<int> offset, column;
    std::vector<double> weight;
};

struct CgResult {
    int iterations;
    double initialNorm, recursiveNorm;
};

// The packed vector contains b on entry and the stage solution on return.
// The caller checks b - Ax independently using the original dimensional rows.
CgResult solveDiffusionCuda(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
    std::vector<double>& values, double target, int maxIterations);

CgResult solveDiffusionHpx(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
    std::vector<double>& values, double target, int maxIterations,
    std::vector<unsigned> const& owners, unsigned sites);

}    // namespace mcfld
