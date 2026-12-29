#pragma once

#include <array>
#include <cstdint>
#include <memory>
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
    unsigned cudaSites = 0;
    std::uint64_t ghostValues = 0, ghostReads = 0;
};

// The packed vector contains b on entry and the stage solution on return.
// The caller checks b - Ax independently using the original dimensional rows.
CgResult solveDiffusionCuda(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
    std::vector<double>& values, double target, int maxIterations);

CgResult solveDiffusionHpx(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
    std::vector<double>& values, double target, int maxIterations,
    std::vector<unsigned> const& owners, unsigned sites, bool cuda);

namespace pcg {

// The HPX component owns this workspace for one solve. Keep CUDA types out
// of the component and the HPX runtime out of the CUDA translation unit.
class CudaOwner {
    struct State;
    std::unique_ptr<State> state_;

public:
    CudaOwner(DiffusionMatrix const& rows, std::vector<double> const& diagonal,
        std::vector<double> const& rhs, std::vector<std::vector<int>> const& exports, int ghosts);
    ~CudaOwner();

    std::vector<double> read(unsigned slot, bool restart, double beta) const;
    std::array<double, 2> apply(bool restart, double beta, std::vector<double> const& ghosts);
    std::array<double, 2> update(double alpha);
    std::vector<double> solution() const;
};

}    // namespace pcg

}    // namespace mcfld
