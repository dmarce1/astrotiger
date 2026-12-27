#pragma once

#include <cstddef>
#include <span>

#include "grrad_transport.hpp"

namespace grrad::gpu {

// Synchronous pointwise CUDA operator for host arrays. Leading order is cell,
// band, field. For flux insert the coordinate axis just before the field.
// Geometry and material broadcast from one element or vary per cell. The
// optional gas gains and stress are summed over bands, one result per cell.
// Supply both signed frequency projections or omit both. As in
// Transport::evaluate they are undensitized and in the local angular basis.
// Arrays must be disjoint. A failed operation may leave partial results.
void evaluate(Transport const& transport, std::size_t bands,
    std::span<fo_ccz4::State const> geometry, std::span<double const> input, std::span<double> rhs,
    std::span<double> flux, std::span<Material const> matter = {}, std::span<State> gasGain = {},
    std::span<Moments> stress = {}, std::span<double> positive = {},
    std::span<double> negative = {});

}    // namespace grrad::gpu
