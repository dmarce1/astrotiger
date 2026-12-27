// Restart a synchronized particle step. The Poisson field is rebuilt from the particles.
#pragma once

#include <cstddef>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "cosmology.hpp"
#include "dark_matter.hpp"

namespace dark_matter {

struct Parameters {
    int width;
    int order;
    double length;
    double constant;
    cosmology::ScaleFactor scale;
    gravity::Method method = gravity::Method::multigrid;
};

struct Snapshot {
    int cycle;
    double time;
    cosmology::State expansion;
};

namespace detail {
template <bool writing>
struct CheckpointFile;
}

// The console streams consecutive blocks in global particle ID order.
// Only finish() publishes a checkpoint, after exactly total particles.
class CheckpointWriter {
    using File = detail::CheckpointFile<true>;
    std::unique_ptr<File> file_;
    std::size_t next_ = 0;

public:
    CheckpointWriter(std::string const &path, Parameters const &config, Snapshot state,
        std::size_t total);
    ~CheckpointWriter();
    void append(std::span<Particle const> particles);
    void finish();
};

class CheckpointReader {
    using File = detail::CheckpointFile<false>;
    std::unique_ptr<File> file_;

public:
    CheckpointReader(std::string const &path, Parameters const &config, double finalTime);
    ~CheckpointReader();
    std::size_t size() const;
    Snapshot state() const;
    void read(std::size_t first, std::span<Particle> particles) const;
};

void writeCheckpoint(std::string const &path, Parameters const &config, Snapshot state,
    std::span<Particle const> particles);

// The checkpoint supplies the particle count and masses. Replace the caller's
// particles only after validating the full state against the requested run.
Snapshot readCheckpoint(std::string const &path, Parameters const &config, double finalTime,
    std::vector<Particle> &particles);

}    // namespace dark_matter
