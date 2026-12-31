// Joint checkpoint metadata and local star particle birth records.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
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

    // The birth span covers only the stellar suffix of the same ID block.
    // Keep legacy particle-only streams usable for version 8.
    virtual std::size_t starCount() const { return 0; }
    virtual void beginStarRead(std::size_t, std::size_t) {
        throw std::logic_error("This particle stream cannot restore stars");
    }
    virtual void loadWithBirths(std::size_t, std::span<dark_matter::Particle const>,
        std::span<star_formation::Birth const>) {
        throw std::logic_error("This particle stream cannot load stars");
    }
    virtual void fetchWithBirths(std::size_t, std::span<dark_matter::Particle>,
        std::span<star_formation::Birth>) {
        throw std::logic_error("This particle stream cannot fetch stars");
    }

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

    inline int stellarVersion(bool stellar) {
        if (!stellar) return 0;
        auto const &s = getOptions().starFormation;
        return s.interacts() ? 17 : s.extendedFeedback() ? 16 : s.feedback ? 13 : 12;
    }

    inline void checkStellarFormat(H5::H5File &file, std::string const &path, bool writing,
        int format, int expected, bool light) {
        bool const uv = expected >= 16 && getOptions().starFormation.radiativeFeedback;
        if (uv != light) throw std::invalid_argument("Missing or unexpected stellar M1 mesh");
        if ((format == 12 || format == 13 || format == 16 || format == 17) != bool(expected) ||
                (!writing && !expected && (file.attrExists("star_count") ||
                    file.attrExists("star_reference_density") || file.nameExists("star_births"))))
            throw std::runtime_error("Incompatible AMR star formation in " + path);
        if ((expected && format != expected) || (!writing && (
                (expected <= 12 && (file.attrExists("star_thermal_efficiency") ||
                    file.attrExists("star_ejection_fraction") || file.attrExists("star_metal_yield"))) ||
                (expected != 17 && (file.attrExists("star_ionization") || file.attrExists("star_pressure") ||
                    file.attrExists("star_initial_hii") || file.attrExists("star_helium"))) ||
                (expected < 16 && (file.attrExists("star_dist_radius") ||
                    file.attrExists("star_dist_step") || file.attrExists("star_radiative"))) ||
                (!uv && (file.attrExists("star_uv_efficiency") || file.attrExists("star_uv_opacity") ||
                    file.attrExists("star_light_ratio"))) || file.nameExists("stellar_uv_moments") != uv)))
            throw std::runtime_error("Incompatible AMR stellar feedback in " + path);
    }

    // Both I/O paths use the same stellar metadata, dataset and validation.
    // The previous creation time carries across streamed block boundaries.
    template <bool writing>
    class StarRows {
        using Birth = star_formation::Birth;
        static_assert(std::is_trivially_copyable_v<Birth> && sizeof(Birth) == 3 * sizeof(double));
        std::string const &path_;
        double time_, previous_ = 0;
        std::optional<H5::DataSet> data_;
        std::size_t count_ = 0;

    public:
        StarRows(H5::H5File &file, std::string const &path, double time,
            std::size_t particles, std::size_t total, star_formation::Population &stars,
            auto const &attribute, auto const &require) : path_(path), time_(time) {
            auto const &opts = getOptions();
            auto const &s = opts.starFormation;
            require("star_efficiency", s.efficiency);
            if (s.feedback) {
                require("star_thermal_efficiency", s.thermalEfficiency);
                require("star_ejection_fraction", s.ejectionFraction);
                require("star_metal_yield", s.metalYield);
            }
            if (s.extendedFeedback()) {
                require("star_dist_radius", s.feedbackDistRadius);
                require("star_dist_step", s.feedbackDistCellStep);
                require("star_radiative", int(s.radiativeFeedback));
                if (s.radiativeFeedback) {
                    require("star_uv_efficiency", s.stellarUV);
                    require("star_uv_opacity", s.uvOpacity);
                    require("star_light_ratio", opts.radiation.clightRsla);
                    if (s.interacts()) {
                        require("star_ionization", int(s.ionizationChemistry));
                        require("star_pressure", int(s.radiationPressure));
                        require("star_initial_hii", s.initialIonizedFraction);
                        require("star_helium", s.heliumFraction);
                    }
                }
            }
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
            hsize_t count = total;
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
            count_ = count;
            if (!count) return;
            hsize_t const shape[]{count, 3};
            H5::DataSpace const space(2, shape);
            auto const &real = H5::PredType::NATIVE_DOUBLE;
            if constexpr (writing) {
                data_.emplace(file.createDataSet("star_births", real, space));
            } else {
                data_.emplace(file.openDataSet("star_births"));
                checkpoint::requireDataset(*data_, space, real, "star_births", path);
            }
        }

        std::size_t count() const { return count_; }

        void transfer(std::size_t first, std::span<Birth> block) {
            if (block.empty()) return;
            auto space = data_->getSpace();
            hsize_t const shape[]{block.size(), 3}, offset[]{first, 0};
            space.selectHyperslab(H5S_SELECT_SET, shape, offset);
            H5::DataSpace const memory(2, shape);
            auto const &real = H5::PredType::NATIVE_DOUBLE;
            if constexpr (!writing) data_->read(block.data(), real, memory, space);
            for (auto const &birth : block) {
                if (!(birth.time >= previous_ && birth.time <= time_ && birth.dynamicalTime > 0 &&
                        std::isfinite(birth.dynamicalTime) && birth.metallicity >= 0 && birth.metallicity <= 1))
                    throw std::runtime_error("Invalid stellar birth record in " + path_);
                previous_ = birth.time;
            }
            if constexpr (writing) data_->write(block.data(), real, memory, space);
        }
    };

    template <bool writing>
    void transferStars(H5::H5File &file, std::string const &path, double time,
        std::size_t particles, star_formation::Population &stars, auto const &attribute,
        auto const &require) {
        StarRows<writing> table(file, path, time, particles, stars.births.size(), stars, attribute, require);
        if constexpr (!writing) stars.births.resize(table.count());
        table.transfer(0, stars.births);
    }

    template <bool writing>
    void streamParticles(H5::H5File &file, std::string const &path, double length,
        ParticleStream &stream, double time, star_formation::Population *stars,
        auto const &attribute, auto const &require) {
        std::size_t count = 0;
        if constexpr (writing) count = stream.count();
        auto data = dark_matter::detail::particleDataset<writing>(file, path, count);
        std::optional<StarRows<writing>> table;
        if (stars)
            table.emplace(file, path, time, count, stream.starCount(), *stars, attribute, require);
        auto const stellar = table ? table->count() : 0;
        if constexpr (!writing) {
            if (stellar) stream.beginStarRead(count, stellar);
            else stream.beginRead(count);
        }
        if (stream.count() != count || stream.starCount() != stellar)
            throw std::runtime_error("Inconsistent AMR particle count in " + path);
        auto const cold = count - stellar;
        auto space = data.getSpace();
        auto const &type = H5::PredType::NATIVE_DOUBLE;
        std::vector<dark_matter::Particle> buffer(stream.blockSize());
        std::vector<star_formation::Birth> births(std::min(stellar, buffer.size()));
        for (std::size_t first = 0; first < count; ) {
            auto const block = std::span(buffer).first(std::min(buffer.size(), count - first));
            auto const end = first + block.size();
            auto const n = end > cold ? end - std::max(cold, first) : 0;
            auto const suffix = std::span(births).first(n);
            hsize_t const rows[]{block.size(), 7}, offset[]{first, 0};
            space.selectHyperslab(H5S_SELECT_SET, rows, offset);
            H5::DataSpace const memory(2, rows);
            if constexpr (writing) {
                if (n) stream.fetchWithBirths(first, block, suffix);
                else stream.fetch(first, block);
                dark_matter::validate(block, length);
                data.write(block.data(), type, memory, space);
                if (n) table->transfer(end - cold - n, suffix);
            } else {
                data.read(block.data(), type, memory, space);
                dark_matter::validate(block, length);
                if (n) {
                    table->transfer(end - cold - n, suffix);
                    stream.loadWithBirths(first, block, suffix);
                } else {
                    stream.load(first, block);
                }
            }
            first = end;
        }
        data.close();
    }

}    // namespace detail
}    // namespace amr
