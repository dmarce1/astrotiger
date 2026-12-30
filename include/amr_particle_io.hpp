// Joint checkpoint metadata and local star particle birth records.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <H5Cpp.h>

#include "dark_matter_dataset.hpp"
#include "options.hpp"
#include "star_formation.hpp"

namespace amr {

// Visit consecutive global particle IDs. A reader stages the incoming blocks
// until the enclosing gas and particle restart has succeeded.
struct ParticleStream {
    virtual ~ParticleStream() = default;
    virtual std::size_t count() const = 0;
    virtual void beginRead(std::size_t count) = 0;
    // Safe before the first block and after a partially successful beginRead.
    virtual void cancelRead() noexcept = 0;
    virtual void load(std::size_t first, std::span<dark_matter::Particle const> block) = 0;
    virtual void fetch(std::size_t first, std::span<dark_matter::Particle> block) = 0;

    std::size_t blockSize() const {
        auto const n = count();
        return std::min<std::size_t>(8192, n / 2 + n % 2);
    }
};

struct GravityCheckpoint {
    double length;
    double constant;
    // A non-null vector selects a joint checkpoint, even when empty before a read.
    std::vector<dark_matter::Particle> *particles = nullptr;
    gravity::Method method = gravity::Method::multigrid;
    // A stream selects the same joint format and takes precedence over the vector.
    ParticleStream *stream = nullptr;
    star_formation::Population *stars = nullptr;
    bool isolated = false;
};

namespace detail {

    template <bool writing>
    void transferStars(H5::H5File &file, std::string const &path, double time,
        std::size_t particles, star_formation::Population &stars, auto const &attribute,
        auto const &require) {
        using star_formation::Birth;
        static_assert(std::is_trivially_copyable_v<Birth> && sizeof(Birth) == 3 * sizeof(double));
        auto const &opts = getOptions();
        auto const &s = opts.starFormation;
        require("star_efficiency", s.efficiency);
        require("star_minimum_mass", s.minimumMass);
        require("star_minimum_time", s.minimumTime);
        require("star_overdensity", s.overdensityThreshold);
        require("star_temperature", s.temperatureThreshold);
        require("star_cooling_time", s.coolingTime);
        require("star_jeans", int(s.useJeans));
        require("star_cosmology", int(opts.run.mode == "2lpt"));
        require("star_epoch", opts.lptEpoch);
        require("star_density_unit", opts.hydro.densityUnit);
        require("star_velocity_unit", opts.hydro.velocityUnit);
        double const reference = attribute("star_reference_density", stars.referenceDensity);
        auto const &type = H5::PredType::NATIVE_HSIZE;
        hsize_t count = stars.births.size();
        if constexpr (writing) {
            file.createAttribute("star_count", type, H5::DataSpace(H5S_SCALAR)).write(type, &count);
        } else {
            auto const attr = file.openAttribute("star_count");
            if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR || attr.getDataType() != type)
                throw std::runtime_error("Invalid star_count in " + path);
            attr.read(type, &count);
        }
        // At least one original dark matter particle must remain.
        if (count >= particles || !(reference > 0 && std::isfinite(reference)) ||
            (!writing && file.nameExists("star_births") != (count != 0)))
            throw std::runtime_error("Invalid star population in " + path);
        if constexpr (!writing) stars.referenceDensity = reference;
        if (!count) return;

        hsize_t const shape[]{count, 3};
        H5::DataSpace const space(2, shape);
        auto const &real = H5::PredType::NATIVE_DOUBLE;
        if constexpr (!writing) {
            auto const data = file.openDataSet("star_births");
            checkpoint::requireDataset(data, space, real, "star_births", path);
            stars.births.resize(count);
            data.read(stars.births.data(), real);
        }
        double previous = 0;
        for (auto const &birth : stars.births) {
            if (!(birth.time >= previous && birth.time <= time && birth.dynamicalTime > 0 &&
                    std::isfinite(birth.dynamicalTime) && birth.metallicity >= 0 && birth.metallicity <= 1))
                throw std::runtime_error("Invalid stellar birth record in " + path);
            previous = birth.time;
        }
        if constexpr (writing)
            file.createDataSet("star_births", real, space).write(stars.births.data(), real);
    }

}    // namespace detail
}    // namespace amr
