// The radiation table follows its own patch order, independent of gas ownership.
#pragma once

#include <algorithm>
#include <cstddef>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>

#include <H5Cpp.h>

#include "amr_light.hpp"
#include "checkpoint.hpp"

namespace amr::detail {

template <bool writing, class Light>
void transferLight(Light &light, std::vector<PatchBox<3>> const &layout, hsize_t total,
    auto const &dataset, char const *name = "radiation_moments") {
    constexpr auto fields = distributed::ResidentLight::fields;
    constexpr auto limit = distributed::ResidentLight::maxCells;
    auto count = layout.size();
    if constexpr (writing) count = light.size();
    auto const cells = [&](std::size_t p) {
        if constexpr (writing) {
            return std::size_t(light.region(p).box.volume());
        } else {
            return std::size_t(layout[p].box.volume());
        }
    };

    // Small octree blocks need only one block of scratch. A large rectangular
    // patch is split into consecutive slabs, never mixing owners in one call.
    std::size_t capacity = 0;
    for (std::size_t p = 0; p < count && capacity < limit; ++p)
        capacity = std::max(capacity, cells(p));
    capacity = std::min(capacity, limit);
    if (!capacity) throw std::runtime_error("Empty M1 checkpoint layout");
    auto const buffer = std::make_unique_for_overwrite<double[]>(capacity * fields);
    auto const &type = checkpoint::dataType<double>();
    hsize_t const dims[]{total, fields};
    auto data = dataset(name, type, H5::DataSpace(2, dims));
    auto space = data.getSpace();
    if constexpr (!writing) light.beginLightRead(layout);
    hsize_t offset[]{0, 0};
    for (std::size_t p = 0; p < count; ++p) {
        auto const volume = cells(p);
        for (std::size_t first = 0; first < volume; ) {
            auto const n = std::min(capacity, volume - first);
            std::span<double> const block(buffer.get(), n * fields);
            hsize_t const rows[]{n, fields};
            space.selectHyperslab(H5S_SELECT_SET, rows, offset);
            H5::DataSpace const memory(2, rows);
            if constexpr (writing) {
                light.fetchLight(p, first, block);
                data.write(block.data(), type, memory, space);
            } else {
                data.read(block.data(), type, memory, space);
                light.acceptLight(p, first, block);
            }
            first += n;
            offset[0] += n;
        }
    }
    if (offset[0] != total) throw std::runtime_error("Mismatched M1 checkpoint cell count");
    data.close();
    if constexpr (!writing) light.finishLightRead();
}

}    // namespace amr::detail
