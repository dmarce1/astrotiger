#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <H5Cpp.h>

#include "dark_matter_io.hpp"
#include "pending_output.hpp"

namespace dark_matter {
namespace {

    // One contiguous row per particle in stable order: x,y,z,px,py,pz,mass.
    // Check the memory layout before transferring the array directly.
    static_assert(std::is_standard_layout_v<Particle> && std::is_trivially_copyable_v<Particle>);
    static_assert(offsetof(Particle, position) == 0 &&
        offsetof(Particle, momentum) == 3 * sizeof(double) &&
        offsetof(Particle, mass) == 6 * sizeof(double) && sizeof(Particle) == 7 * sizeof(double));

    void checkStep(Parameters const &config, Snapshot state) {
        auto const [a, adot] = state.expansion;
        if (state.cycle < 0 || !(state.time >= 0 && std::isfinite(state.time)) ||
            !(a > 0 && std::isfinite(a) && std::isfinite(adot))) {
            throw std::runtime_error("Invalid dark matter checkpoint time or expansion state");
        }
        // Check the constraint on the stored state, preserving its exact bits.
        // A separate integration from zero can differ slightly near a turnaround.
        config.scale.advance(state.expansion, 0.);
        auto const reference = config.scale.at(state.time);
        if (std::abs(a - reference.a) > 1.e-9 * std::max(config.scale.initial, reference.a) ||
            std::abs(adot - reference.adot) >
                1.e-9 * reference.a * config.scale.stepFrequency(reference.a)) {
            throw std::runtime_error("Inconsistent dark matter checkpoint expansion");
        }
    }

    template <bool writing>
    Snapshot transfer(std::string const &path, Parameters const &config, Snapshot state,
        double finalTime, auto &particles) {
        output_detail::PendingOutput pending(writing ? path + ".tmp" : path);
        try {
            H5::H5File file(pending.path, writing ? H5F_ACC_EXCL : H5F_ACC_RDONLY);
            pending.owned = writing;
            auto const attribute = [&]<typename T>(char const *name, T value) {
                static_assert(std::is_same_v<T, double> || std::is_same_v<T, int> ||
                    std::is_same_v<T, hsize_t>);
                auto const &type = std::is_same_v<T, double> ? H5::PredType::NATIVE_DOUBLE :
                    std::is_same_v<T, int>                   ? H5::PredType::NATIVE_INT :
                                                               H5::PredType::NATIVE_HSIZE;
                if constexpr (writing) {
                    file.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
                } else {
                    auto const attr = file.openAttribute(name);
                    if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR ||
                        attr.getDataType() != type) {
                        throw std::runtime_error("Invalid " + std::string(name) + " in " + path);
                    }
                    attr.read(type, &value);
                }
                return value;
            };
            auto const require = [&](char const *name, auto value) {
                if (attribute(name, value) != value) {
                    throw std::runtime_error("Incompatible " + std::string(name) + " in " + path);
                }
            };
            require("astrotiger_dm_version", 1);
            require("width", config.width);
            require("order", config.order);
            require("gravity_box_length", config.length);
            require("gravity_constant", config.constant);
            auto const &scale = config.scale;
            require("scale_initial", scale.initial);
            require("scale_rate", scale.rate);
            require("hubble_constant", scale.hubbleConstant);
            require("omega_radiation", scale.omegaRadiation);
            require("omega_matter", scale.omegaMatter);
            require("omega_curvature", scale.omegaCurvature);
            require("omega_lambda", scale.omegaLambda);
            require("contracting", int(scale.contracting));
            state.cycle = attribute("cycle", state.cycle);
            state.time = attribute("time", state.time);
            state.expansion.a = attribute("scale_factor", state.expansion.a);
            state.expansion.adot = attribute("scale_derivative", state.expansion.adot);
            if constexpr (!writing) {
                if (!(finalTime >= state.time && std::isfinite(finalTime))) {
                    throw std::invalid_argument("Checkpoint time exceeds requested final time");
                }
                if (state.time < finalTime && state.cycle == std::numeric_limits<int>::max()) {
                    throw std::overflow_error("Checkpoint cycle limit reached");
                }
            }
            checkStep(config, state);
            hsize_t const count = attribute("particle_count", hsize_t(particles.size()));
            if (count == 0 || count > std::vector<Particle>().max_size()) {
                throw std::runtime_error("Invalid particle count in " + path);
            }
            hsize_t const shape[] = {count, 7};
            H5::DataSpace const space(2, shape);
            auto const &type = H5::PredType::NATIVE_DOUBLE;
            if constexpr (writing) {
                validate(particles, config.length);
                auto data = file.createDataSet("particles", type, space);
                data.write(particles.data(), type);
                data.close();
            } else {
                auto data = file.openDataSet("particles");
                if (H5Sextent_equal(data.getSpace().getId(), space.getId()) <= 0 ||
                    data.getDataType() != type ||
                    data.getStorageSize() != count * sizeof(Particle)) {
                    throw std::runtime_error("Incompatible particle data in " + path);
                }
                particles.resize(count);
                data.read(particles.data(), type);
                data.close();
                validate(particles, config.length);
            }
            file.close();
        } catch (H5::Exception const &error) {
            throw std::runtime_error("Dark matter checkpoint " + path + " " + error.getDetailMsg());
        }
        if constexpr (writing) {
            pending.publish(path);
        }
        return state;
    }

}    // namespace

void writeCheckpoint(std::string const &path, Parameters const &config, Snapshot state,
    std::span<Particle const> particles) {
    transfer<true>(path, config, state, 0., particles);
}

Snapshot readCheckpoint(std::string const &path, Parameters const &config, double finalTime,
    std::vector<Particle> &particles) {
    std::vector<Particle> incoming;
    auto const state = transfer<false>(path, config, {}, finalTime, incoming);
    particles.swap(incoming);
    return state;
}

}    // namespace dark_matter
