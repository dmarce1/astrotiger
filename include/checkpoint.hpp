// Restart a completed DG step without storing RK scratch space or mesh coordinates.
#pragma once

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

// An unwritten dataset with the correct shape and type supplies fill values
// on read. Every checkpoint field must have actual storage, even when zero.
inline void requireDataset(H5::DataSet const& data, H5::DataSpace const& space,
    H5::PredType const& type, std::string const& name, std::string const& path) {
    if (H5Sextent_equal(data.getSpace().getId(), space.getId()) <= 0 ||
        data.getDataType() != type || data.getStorageSize() == 0) {
        throw std::runtime_error("Incompatible dataset " + name + " in " + path);
    }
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

template <bool writing, int dimensions, int width, int order, Quadrature rule, Degree degree,
    typename T>
Step transfer(std::string const& filename, T h, auto& fields, std::vector<std::string> const& names,
    Step step = {}, std::span<std::conditional_t<writing, T const, T>> ctMagnetic = {}) {
    // Publish a checkpoint only after all datasets have closed successfully.
    output_detail::PendingOutput pending(writing ? filename + ".tmp" : filename);
    auto const& path = pending.path;
    try {
        H5::H5File file(path, writing ? H5F_ACC_EXCL : H5F_ACC_RDONLY);
        pending.owned = writing;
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
        if constexpr (!writing) {
            if (!file.attrExists("astrotiger_checkpoint_version")) {
                throw std::runtime_error("Expected an AstroTiger checkpoint in " + path);
            }
        }
        // Euler's entropy tracer depends on the compiled gamma and the
        // two recovery switches. Other models retain their version 1 schema.
        constexpr bool euler = requires { fields.kGamma; fields.getTau(); };
        int const version = attribute("astrotiger_checkpoint_version", euler ? 2 : 1);
        if (version != 1 && !(euler && version == 2)) {
            throw std::runtime_error("Incompatible astrotiger_checkpoint_version in " + path);
        }
        require("order", order);
        require("quadrature", int(rule));
        require("degree", int(degree));
        require("cell_width", h);
        require("fields", int(fields.size()));
        if constexpr (euler) {
            if (version == 2) {
                require("fluid_gamma", fields.kGamma);
                require("pressure_switch", getOptions().hydro.dualEnergy.pressureSwitch);
                require("update_switch", getOptions().hydro.dualEnergy.updateSwitch);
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
        // Each field has shape [mode, x, y, ...]. Each mode is already contiguous.
        std::array<hsize_t, dimensions + 1> shape, count, offset{};
        shape.fill(width);
        shape[0] = kModeSize<dimensions, order, degree>;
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
