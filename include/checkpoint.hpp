// Restart a completed DG step without storing RK scratch space or full mesh coordinates.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <valarray>
#include <vector>

#include <H5Cpp.h>

#include "amr_apex.hpp"
#include "checkpoint_dataset.hpp"
#include "dg/dg_layout.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "util.hpp"

namespace checkpoint {

struct Step {
    int cycle;
    double time;
};

inline int nextCycle(int cycle) {
    if (cycle == std::numeric_limits<int>::max()) {
        throw std::overflow_error("Checkpoint cycle limit reached");
    }
    return cycle + 1;
}

inline bool willAdvance(Step step, std::optional<double> finalTime) {
    if (!finalTime) {
        return false;
    }
    if (!std::isfinite(*finalTime) || step.time > *finalTime) {
        throw std::invalid_argument("Invalid final time for checkpoint restart");
    }
    if (step.time == *finalTime) {
        return false;
    }
    nextCycle(step.cycle);
    return true;
}

template <typename T>
H5::PredType const& dataType() {
    static_assert(std::is_same_v<T, int> || std::is_same_v<T, float> || std::is_same_v<T, double>);
    if constexpr (std::is_same_v<T, int>) {
        return H5::PredType::NATIVE_INT;
    } else if constexpr (std::is_same_v<T, float>) {
        return H5::PredType::NATIVE_FLOAT;
    } else {
        return H5::PredType::NATIVE_DOUBLE;
    }
}

// The canonical text is stored once per file, in transported field order.
// Compare before loading any fields, including when the new run is anonymous.
template <bool writing>
void compositionMetadata(H5::H5File const& file, std::string const& path, int count) {
    constexpr auto name = "species_composition";
    auto const expected = getOptions().hydro.composition.metadata(count);
    if constexpr (!writing) {
        if (file.nameExists(name) != !expected.empty()) {
            throw std::runtime_error("Incompatible species_composition in " + path);
        }
    }
    if (expected.empty()) {
        return;
    }
    hsize_t const length = expected.size();
    H5::DataSpace const space(1, &length);
    auto const& type = H5::PredType::NATIVE_UCHAR;
    if constexpr (writing) {
        file.createDataSet(name, type, space).write(expected.data(), type);
    } else {
        auto const data = file.openDataSet(name);
        requireDataset(data, space, type, name, path);
        std::string stored(expected.size(), '\0');
        data.read(stored.data(), type);
        if (stored != expected) {
            throw std::runtime_error("Incompatible species_composition in " + path);
        }
    }
}

// Legacy checkpoints carry neither the species count nor a density dataset.
// Require both for a mixture so restarting with transport disabled cannot
// silently discard the composition.
template <bool writing>
bool speciesMetadata(
    H5::H5File const& file, std::string const& path, int count, int modes, auto const& require) {
    bool modal = count > 0 && modes > 1;
    if constexpr (!writing) {
        if (file.attrExists("species_count") != (count > 0) ||
            file.nameExists("species") != (count > 0)) {
            throw std::runtime_error("Incompatible species_count in " + path);
        }
        // A mean-only species file predates both the mode count and dataset.
        bool const stored = file.attrExists("species_mode_count");
        if (stored != file.nameExists("species_modes") || (stored && !modal)) {
            throw std::runtime_error("Incompatible species_modes in " + path);
        }
        modal = stored;
    }
    compositionMetadata<writing>(file, path, count);
    auto const& options = getOptions();
    auto const& abel = options.abel;
    if constexpr (!writing) {
        if (file.attrExists("abel_version") != abel.hydro)
            throw std::runtime_error("Incompatible Abel hydro source in " + path);
    }
    if (abel.hydro) {
        require("abel_version", abel.modern ? 2 : 1);
        if (abel.modern)
            require("abel_shielding_length", abel.field.shieldingLength);
        require("abel_density_unit", options.hydro.densityUnit);
        require("abel_velocity_unit", options.hydro.velocityUnit);
        require("abel_time_unit", abel.timeUnit);
        require("abel_redshift", abel.field.redshift);
        require("abel_tolerance", abel.tolerance);
        require("abel_max_energy_fraction", abel.maxEnergyFraction);
        for (std::size_t i = 0; i < abel.field.photo.size(); ++i)
            require(("abel_k" + std::to_string(i + 20)).c_str(), abel.field.photo[i]);
        for (std::size_t i = 0; i < abel.field.heating.size(); ++i)
            require(("abel_heating_" + std::to_string(i)).c_str(), abel.field.heating[i]);
    }
    if (count) {
        require("species_count", count);
    }
    if (modal) {
        require("species_mode_count", modes);
    }
    return modal;
}

inline void checkSpecies(
    std::span<double const> partial, int count, auto const& rho, std::string const& path) {
    std::size_t const cells = rho.size();
    if (partial.size() != cells * count) {
        throw std::runtime_error("Invalid species storage in " + path);
    }
    double const tolerance = (128. + 4. * count) * std::numeric_limits<double>::epsilon();
    for (std::size_t i = 0; i < cells; ++i) {
        // Legacy restarts divide by this mean to recover mass fractions.
        if (!(rho[i] > 0 && std::isfinite(rho[i]))) {
            throw std::runtime_error("Invalid mixture density in " + path);
        }
        long double sum = 0;
        for (int s = 0; s < count; ++s) {
            double const value = partial[s * cells + i];
            if (!(value >= 0 && std::isfinite(value))) {
                throw std::runtime_error("Invalid species density in " + path);
            }
            sum += value;
        }
        if (std::abs(sum - rho[i]) > tolerance * rho[i]) {
            throw std::runtime_error("Inconsistent species density sum in " + path);
        }
    }
}

inline void checkSpeciesModeSize(
    std::size_t means, std::size_t higher, int modes, std::string const& path) {
    if (means == 0 ? higher != 0 : higher % means || higher / means != std::size_t(modes - 1)) {
        throw std::runtime_error("Invalid species_modes storage in " + path);
    }
}

// Nonconstant partial densities are signed. Even when they cancel exactly,
// roundoff in their sum scales with the mean density in the cell.
template <bool writing>
void speciesModes(bool stored, std::span<double const> means,
    std::span<std::conditional_t<writing, double const, double>> higher, int count, auto const& rho,
    std::string const& path) {
    std::size_t const cells = rho[0].size();
    std::size_t const stride = (rho.size() - 1) * cells;
    if constexpr (!writing) {
        if (!stored) {
            // Recover a constant mass fraction within each legacy cell.
            for (int s = 0; s < count; ++s) {
                for (std::size_t i = 0; i < cells; ++i) {
                    double const fraction = means[s * cells + i] / rho[0][i];
                    for (std::size_t m = 1; m < rho.size(); ++m) {
                        higher[s * stride + (m - 1) * cells + i] = fraction * rho[m][i];
                    }
                }
            }
        }
    }
    double const tolerance = (128. + 4. * count) * std::numeric_limits<double>::epsilon();
    for (std::size_t m = 1; m < rho.size(); ++m) {
        for (std::size_t i = 0; i < cells; ++i) {
            long double sum = 0;
            for (int s = 0; s < count; ++s) {
                double const value = higher[s * stride + (m - 1) * cells + i];
                if (!std::isfinite(value)) {
                    throw std::runtime_error("Invalid species mode in " + path);
                }
                sum += value;
            }
            double const scale = std::max(double(rho[0][i]), std::abs(double(rho[m][i])));
            if (!(std::isfinite(sum) && std::isfinite(rho[m][i]) &&
                    std::abs(sum - rho[m][i]) <= tolerance * scale)) {
                throw std::runtime_error("Inconsistent species_modes density sum in " + path);
            }
        }
    }
}

template <bool writing, int dimensions, int width, int order, Quadrature rule, Degree degree,
    typename T>
Step transfer(std::string const& filename, T h, auto& fields, std::vector<std::string> const& names,
    Step step = {}, std::span<std::conditional_t<writing, T const, T>> ctMagnetic = {},
    std::span<std::conditional_t<writing, double const, double>> species = {},
    std::span<std::conditional_t<writing, double const, double>> higher = {},
    std::conditional_t<writing, std::array<int, dimensions> const,
        std::array<int, dimensions>>* origin = nullptr) {
    OCTOII_APEX_IO(checkpointTime, writing, "grid");
    // Publish a checkpoint only after all datasets have closed successfully.
    output_detail::PendingOutput pending(writing ? filename + ".tmp" : filename);
    auto const& path = pending.prepare(writing);
    try {
        H5::H5File file(path, writing ? H5F_ACC_EXCL : H5F_ACC_RDONLY);
        pending.claim(writing);
        auto const attribute = [&]<typename V>(char const* name, V value) {
            auto const& type = dataType<V>();
            if constexpr (writing) {
                file.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
            } else {
                auto const attr = file.openAttribute(name);
                if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR ||
                    attr.getDataType() != type) {
                    throw std::runtime_error(
                        "Invalid attribute " + std::string(name) + " in " + path);
                }
                attr.read(type, &value);
            }
            return value;
        };
        auto const require = [&](char const* name, auto expected) {
            if (attribute(name, expected) != expected) {
                throw std::runtime_error("Incompatible " + std::string(name) + " in " + path);
            }
        };
        auto const key = versionKey<writing>(
            file, "octoII_checkpoint_version", "astro" "tiger_checkpoint_version");
        // Euler's entropy tracer depends on the compiled gamma and the
        // two recovery switches. Other models retain their version 1 schema.
        constexpr bool euler = requires { fields.kGamma; fields.getTau(); };
        int const version = attribute(key, euler ? 2 : 1);
        if (version != 1 && !(euler && version == 2)) {
            throw std::runtime_error("Incompatible " + std::string(key) + " in " + path);
        }
        require("order", order);
        require("quadrature", int(rule));
        require("degree", int(degree));
        require("cell_width", h);
        // Legacy uniform grids start at cell zero. Store signed cell offsets,
        // keeping the zero-origin file layout unchanged.
        constexpr char const* originName = "cell_origin";
        hsize_t const axes = dimensions;
        auto const& indexType = dataType<int>();
        if constexpr (writing) {
            if (origin && *origin != std::array<int, dimensions>{}) {
                file.createAttribute(originName, indexType, H5::DataSpace(1, &axes))
                    .write(indexType, origin->data());
            }
        } else if (file.attrExists(originName)) {
            auto const attr = file.openAttribute(originName);
            if (!origin || attr.getDataType() != indexType ||
                H5Sextent_equal(attr.getSpace().getId(), H5::DataSpace(1, &axes).getId()) <= 0) {
                throw std::runtime_error("Incompatible cell_origin in " + path);
            }
            attr.read(indexType, origin->data());
        } else if (origin) {
            *origin = {};
        }
        require("fields", int(fields.size()));
        if constexpr (euler) {
            if (version == 2) {
                require("fluid_gamma", fields.kGamma);
                require("pressure_switch", getOptions().hydro.dualEnergy.pressureSwitch);
                require("update_switch", getOptions().hydro.dualEnergy.updateSwitch);
                if (writing || file.attrExists("fu_shu_threshold"))
                    require("fu_shu_threshold", getOptions().hydro.fuShuThreshold);
            } else if (file.attrExists("fluid_gamma") || file.attrExists("pressure_switch") ||
                file.attrExists("update_switch")) {
                // Legacy Euler files had none of these attributes.
                throw std::runtime_error("Unexpected Euler metadata in " + path);
            }
        }
        if constexpr (requires { fields.adiabaticIndex(); }) {
            require("fluid_gamma", fields.adiabaticIndex());
        }
        if constexpr (requires { fields.checkpointEos(require); }) {
            fields.checkpointEos(require);
        }
        step.cycle = attribute("cycle", step.cycle);
        step.time = attribute("time", step.time);
        if (step.cycle < 0 || !std::isfinite(step.time) || step.time < 0) {
            throw std::runtime_error("Invalid checkpoint cycle or time in " + path);
        }

        // The staggered magnetic field cannot be reconstructed from the DG modes.
        // Its presence distinguishes CT from legacy checkpoints, including GLM.
        constexpr char const *ctName = "ct_magnetic";
        bool const hasCt = !ctMagnetic.empty();
        if constexpr (!writing) {
            if (file.nameExists(ctName) != hasCt) {
                throw std::runtime_error("Incompatible CT magnetic field presence in " + path);
            }
        }
        if (hasCt) {
            auto const& type = dataType<T>();
            hsize_t const size = ctMagnetic.size();
            H5::DataSpace const ctSpace(1, &size);
            auto const &ctType = dataType<double>();
            auto const data = writing ? file.createDataSet(ctName, ctType, ctSpace) :
                                        file.openDataSet(ctName);
            if constexpr (!writing) {
                requireDataset(data, ctSpace, ctType, ctName, path);
                data.read(ctMagnetic.data(), type);
            }
            for (T const value : ctMagnetic) {
                if (!std::isfinite(value)) {
                    throw std::runtime_error("Nonfinite ct_magnetic value in " + path);
                }
            }
            if constexpr (writing) {
                data.write(ctMagnetic.data(), type);
            }
        }

        using Value = std::iter_value_t<decltype(std::begin(fields[0][0]))>;
        auto const& type = dataType<Value>();
        constexpr auto kCells = ipow(std::size_t(width), dimensions);
        if (species.size() % kCells || species.size() / kCells > std::numeric_limits<int>::max()) {
            throw std::runtime_error("Invalid species storage in " + path);
        }
        int const speciesCount = int(species.size() / kCells);
        constexpr int modes = kModeSize<dimensions, order, degree>;
        checkSpeciesModeSize(species.size(), higher.size(), modes, path);
        bool const modal = speciesMetadata<writing>(file, path, speciesCount, modes, require);
        // Each field has shape [mode, x, y, ...]. Each mode is already contiguous.
        std::array<hsize_t, dimensions + 1> shape, count, offset{};
        shape.fill(width);
        shape[0] = modes;
        count = shape;
        count[0] = 1;
        H5::DataSpace const memory(dimensions, shape.data() + 1);
        H5::DataSpace const space(shape.size(), shape.data());
        for (size_t field = 0; field < fields.size(); ++field) {
            auto const& name = names.at(field);
            if (fields[field].size() != shape[0]) {
                throw std::runtime_error("Invalid mode count for " + name + " in " + path);
            }
            auto const data =
                writing ? file.createDataSet(name, type, space) : file.openDataSet(name);
            if constexpr (!writing) {
                requireDataset(data, space, type, name, path);
            }
            for (size_t mode = 0; mode < shape[0]; ++mode) {
                offset[0] = mode;
                space.selectHyperslab(H5S_SELECT_SET, count.data(), offset.data());
                auto* values = output_detail::modeData(fields[field][mode], kCells);
                if constexpr (writing) {
                    data.write(values, type, memory, space);
                } else {
                    data.read(values, type, memory, space);
                    for (Value value : fields[field][mode]) {
                        if (!std::isfinite(value)) {
                            throw std::runtime_error("Nonfinite field " + name + " in " + path);
                        }
                    }
                }
            }
        }
        if (speciesCount) {
            if constexpr (requires { fields.getDensity(); }) {
                shape[0] = speciesCount;
                H5::DataSpace const planes(shape.size(), shape.data());
                auto const& scalar = dataType<double>();
                if constexpr (writing) {
                    checkSpecies(species, speciesCount, fields.getDensity()[0], path);
                    file.createDataSet("species", scalar, planes).write(species.data(), scalar);
                } else {
                    auto const data = file.openDataSet("species");
                    requireDataset(data, planes, scalar, "species", path);
                    data.read(species.data(), scalar);
                    checkSpecies(species, speciesCount, fields.getDensity()[0], path);
                }
                if constexpr (modes > 1) {
                    std::array<hsize_t, dimensions + 2> sizes;
                    sizes.fill(width);
                    sizes[0] = speciesCount;
                    sizes[1] = modes - 1;
                    H5::DataSpace const modalSpace(sizes.size(), sizes.data());
                    if constexpr (!writing) {
                        if (modal) {
                            auto const data = file.openDataSet("species_modes");
                            requireDataset(data, modalSpace, scalar, "species_modes", path);
                            data.read(higher.data(), scalar);
                        }
                    }
                    speciesModes<writing>(
                        modal, species, higher, speciesCount, fields.getDensity(), path);
                    if constexpr (writing) {
                        file.createDataSet("species_modes", scalar, modalSpace)
                            .write(higher.data(), scalar);
                    }
                }
            } else {
                throw std::runtime_error("Species require a fluid density in " + path);
            }
        }
        file.close();
    } catch (H5::Exception const& error) {
        throw std::runtime_error("Checkpoint " + path + ": " + error.getDetailMsg());
    }
    if constexpr (writing) {
        pending.publish(filename);
    }
    return step;
}

}    // namespace checkpoint
