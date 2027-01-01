#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <H5Cpp.h>

#include "amr_apex.hpp"
#include "dark_matter_dataset.hpp"
#include "dark_matter_io.hpp"
#include "pending_output.hpp"

namespace dark_matter {
namespace {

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
        // The initial branch is known exactly. Near linear collapse, allow
        // roundoff in the elapsed time, not a fixed fraction of the initial box.
        double const absolute = config.scale.hubbleConstant == 0 ?
            std::min(1.e-9, (64. + state.cycle) * std::numeric_limits<double>::epsilon()) *
                config.scale.initial :
            1.e-9 * config.scale.initial;
        if ((state.time == 0 && (a != reference.a || adot != reference.adot)) ||
            std::abs(a - reference.a) > std::max(absolute, 1.e-9 * reference.a) ||
            std::abs(adot - reference.adot) >
                1.e-9 * reference.a * config.scale.stepFrequency(reference.a)) {
            throw std::runtime_error("Inconsistent dark matter checkpoint expansion");
        }
    }

    auto checkpointIO(std::string const &path, auto const &operation) {
        try {
            return operation();
        } catch (H5::Exception const &error) {
            throw std::runtime_error("Dark matter checkpoint " + path + " " + error.getDetailMsg());
        }
    }

}    // namespace

namespace detail {

    template <bool writing>
    struct CheckpointFile {
        std::string const path;
        output_detail::PendingOutput pending;
        H5::H5File file;
        double const length;
        Snapshot state;
        std::size_t size;
        H5::DataSet data;

        CheckpointFile(std::string const &name, Parameters const &config, Snapshot snapshot,
            std::size_t total, double finalTime)
          : path(name)
          , pending(writing ? path + ".tmp" : path)
          , file(pending.prepare(writing), writing ? H5F_ACC_EXCL : H5F_ACC_RDONLY)
          , length(config.length)
          , state(snapshot)
          , size(total)
          , data(open(config, finalTime)) {}

        H5::DataSet open(Parameters const &config, double finalTime) {
            pending.claim(writing);
            auto const attribute = [&]<typename T>(char const *name, T value) {
                static_assert(std::is_same_v<T, double> || std::is_same_v<T, int>);
                auto const &type = std::is_same_v<T, double> ? H5::PredType::NATIVE_DOUBLE :
                                                               H5::PredType::NATIVE_INT;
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
            auto const key = checkpoint::versionKey<writing>(
                file, "octoII_dm_version", "astro" "tiger_dm_version");
            require(key, 1);
            require("width", config.width);
            require("order", config.order);
            require("gravity_box_length", config.length);
            require("gravity_constant", config.constant);
            if (writing || file.attrExists("gravity_solver"))
                require("gravity_solver", int(config.method));
            else if (config.method != gravity::Method::multigrid)
                throw std::runtime_error("Legacy dark matter checkpoints use multigrid");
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
            return particleDataset<writing>(file, path, size);
        }

        void rows(std::size_t first,
            std::span<std::conditional_t<writing, Particle const, Particle>> particles) {
            if (first > size || particles.size() > size - first) {
                throw std::out_of_range("Particle range outside checkpoint");
            }
            if (particles.empty()) {
                return;
            }
            hsize_t const count[]{particles.size(), 7}, offset[]{first, 0};
            auto space = data.getSpace();
            space.selectHyperslab(H5S_SELECT_SET, count, offset);
            H5::DataSpace const memory(2, count);
            auto const &type = H5::PredType::NATIVE_DOUBLE;
            if constexpr (writing) {
                validate(particles, length);
                data.write(particles.data(), type, memory, space);
            } else {
                data.read(particles.data(), type, memory, space);
                validate(particles, length);
            }
        }
    };

}    // namespace detail

CheckpointWriter::CheckpointWriter(std::string const &path, Parameters const &config,
    Snapshot state, std::size_t total)
  : file_(checkpointIO(path, [&] { return std::make_unique<File>(path, config, state, total, 0.); })) {}

CheckpointWriter::~CheckpointWriter() = default;

void CheckpointWriter::append(std::span<Particle const> particles) {
    OCTOII_APEX_SCOPE(writeTime, "io.particles.write");
    // On failure discard the temporary file, even if the caller catches the error.
    auto file = std::move(file_);
    if (!file) {
        throw std::logic_error("Closed dark matter checkpoint");
    }
    checkpointIO(file->path, [&] { file->rows(next_, particles); });
    next_ += particles.size();
    file_ = std::move(file);
}

void CheckpointWriter::finish() {
    OCTOII_APEX_SCOPE(publishTime, "io.particles.publish");
    auto file = std::move(file_);
    if (!file || next_ != file->size) {
        throw std::logic_error("Incomplete dark matter checkpoint");
    }
    checkpointIO(file->path, [&] {
        file->data.close();
        file->file.close();
    });
    file->pending.publish(file->path);
}

CheckpointReader::CheckpointReader(std::string const &path, Parameters const &config,
    double finalTime)
  : file_(checkpointIO(path, [&] {
        return std::make_unique<File>(path, config, Snapshot{}, 0, finalTime);
    })) {}

CheckpointReader::~CheckpointReader() = default;

std::size_t CheckpointReader::size() const {
    return file_->size;
}

Snapshot CheckpointReader::state() const {
    return file_->state;
}

void CheckpointReader::read(std::size_t first, std::span<Particle> particles) const {
    OCTOII_APEX_SCOPE(readTime, "io.particles.read");
    checkpointIO(file_->path, [&] { file_->rows(first, particles); });
}

void writeCheckpoint(std::string const &path, Parameters const &config, Snapshot state,
    std::span<Particle const> particles) {
    CheckpointWriter writer(path, config, state, particles.size());
    writer.append(particles);
    writer.finish();
}

Snapshot readCheckpoint(std::string const &path, Parameters const &config, double finalTime,
    std::vector<Particle> &particles) {
    CheckpointReader reader(path, config, finalTime);
    std::vector<Particle> incoming(reader.size());
    reader.read(0, incoming);
    particles.swap(incoming);
    return reader.state();
}

}    // namespace dark_matter
