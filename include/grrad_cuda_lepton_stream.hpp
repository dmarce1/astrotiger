#pragma once

#include <cstddef>
#include <cstring>
#include <span>
#include <stdexcept>

#include "lepton_transport.hpp"

namespace grrad::gpu {

namespace lepton_detail {

void sweep(void const *initial, void *next, std::size_t count, std::size_t width,
    int dimensions, double courant);

void streamRank(void const *initial, void *next, std::size_t count, std::size_t width,
    int dimensions, int rank, double courant);

} // namespace lepton_detail

// One periodic finite-volume sweep for a single lab-frame M1–M4 shell.
// The host spans contain width^dimensions states in row-major
// order, last dimension fastest. Input is staged on the calling thread's
// current CUDA device before output is copied back, so the spans may alias.
// Supply courant = dt/dx * c * sqrt(gamma^2 - 1)/gamma for this shell.
template <int dimensions, int rank = 1>
void streamLeptons(std::span<typename radiation::MultigroupExchange<rank>::Moments const> initial,
    std::span<typename radiation::MultigroupExchange<rank>::Moments> next, std::size_t width, double courant) {
    static_assert(dimensions >= 1 && dimensions <= 3);
    static_assert(rank >= 1 && rank <= 4);
    static_assert(sizeof(typename radiation::MultigroupExchange<rank>::Moments) ==
        (rank + 1) * (rank + 1) * sizeof(double));
    if (initial.size() != next.size() || width == 0 ||
        !(courant >= 0 && dimensions * courant <= 1 + 1.e-13)) {
        throw std::invalid_argument("Invalid CUDA lepton transport grid or time step");
    }
    std::size_t count = 1;
    for (int d = 0; d < dimensions; ++d) {
        if (count > initial.size() / width) {
            throw std::invalid_argument("Expected a Cartesian CUDA lepton grid");
        }
        count *= width;
    }
    if (count != initial.size()) {
        throw std::invalid_argument("Expected a Cartesian CUDA lepton grid");
    }
    if (width == 1 || courant == 0) {
        std::memmove(next.data(), initial.data(), initial.size_bytes());
    } else if constexpr (rank == 1) {
        lepton_detail::sweep(initial.data(), next.data(), count, width, dimensions, courant);
    } else {
        lepton_detail::streamRank(initial.data(), next.data(), count, width, dimensions, rank, courant);
    }
}

} // namespace grrad::gpu
