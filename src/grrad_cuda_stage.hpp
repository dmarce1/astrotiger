#pragma once

#include <cstddef>

#include "grrad_cuda_moment_data.hpp"
#ifndef __CUDACC__
#include "grrad_cuda_moments.hpp"
#endif
#include "grrad_stencil.hpp"

namespace grrad::gpu {

// One owner per transport stage, including any HPX suspension at the speed
// vote and face exchange. No buffer escapes the stage or survives a retry.
class ResidentStage {
    double *data = nullptr;
    std::size_t size = 0;
    int device = -1;
    bool spectral = false;

public:
    ResidentStage() = default;
    ResidentStage(ResidentStage const &) = delete;
    ResidentStage &operator=(ResidentStage const &) = delete;
    ~ResidentStage();

    void allocate(std::size_t fields, bool grouped);
    moments::Output slice(std::size_t offset) const {
        return {data + offset, data + size + 3 * offset,
            spectral ? data + 4 * size + offset : nullptr,
            spectral ? data + 5 * size + offset : nullptr, nullptr};
    }

    void copyFaces(detail::Grid const &grid, double *traces) const;
    void apply(detail::Grid const &grid, double const *input, double const *halo,
        detail::Projection const *projection, detail::EdgeWeights const *edge, double *result);
};

#ifndef __CUDACC__
void evaluateStage(ResidentStage &stage, Transport const &transport, std::size_t bands,
    std::span<fo_ccz4::State const> geometry, std::span<double const> input,
    std::span<Material const> matter, std::span<State> gasGain, std::span<Moments> stress,
    bool fixedOpacity);
#endif

} // namespace grrad::gpu
