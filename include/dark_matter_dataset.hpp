// Shared by the particle-only and mixed AMR checkpoint formats.
#pragma once

#include <cstddef>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <H5Cpp.h>

#include "dark_matter.hpp"

namespace dark_matter::detail {

// One contiguous row per particle in stable order: x,y,z,px,py,pz,mass.
static_assert(std::is_standard_layout_v<Particle> && std::is_trivially_copyable_v<Particle>);
static_assert(offsetof(Particle, position) == 0 &&
    offsetof(Particle, momentum) == 3 * sizeof(double) &&
    offsetof(Particle, mass) == 6 * sizeof(double) && sizeof(Particle) == 7 * sizeof(double));

template <bool writing>
void transferParticles(H5::H5File &file, std::string const &path, double length,
    std::conditional_t<writing, std::span<Particle const>, std::vector<Particle> &> particles) {
    auto const &countType = H5::PredType::NATIVE_HSIZE;
    hsize_t count = particles.size();
    if constexpr (!writing) {
        auto const attr = file.openAttribute("particle_count");
        if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR || attr.getDataType() != countType) {
            throw std::runtime_error("Invalid particle_count in " + path);
        }
        attr.read(countType, &count);
    }
    if (count == 0 || count > std::vector<Particle>().max_size()) {
        throw std::runtime_error("Invalid particle count in " + path);
    }
    hsize_t const shape[] = {count, 7};
    H5::DataSpace const space(2, shape);
    auto const &type = H5::PredType::NATIVE_DOUBLE;
    if constexpr (writing) {
        validate(particles, length);
        file.createAttribute("particle_count", countType, H5::DataSpace(H5S_SCALAR))
            .write(countType, &count);
        auto data = file.createDataSet("particles", type, space);
        data.write(particles.data(), type);
        data.close();
    } else {
        auto data = file.openDataSet("particles");
        if (H5Sextent_equal(data.getSpace().getId(), space.getId()) <= 0 ||
            data.getDataType() != type || data.getStorageSize() != count * sizeof(Particle)) {
            throw std::runtime_error("Incompatible particle data in " + path);
        }
        particles.resize(count);
        data.read(particles.data(), type);
        data.close();
        validate(particles, length);
    }
}

}    // namespace dark_matter::detail
