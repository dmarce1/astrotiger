// Shared boundary between the local driver and the distributed KDK workers.
#pragma once

#include <cstddef>
#include <fstream>
#include <random>
#include <span>
#include <string>

#include "dark_matter_run.hpp"
#include "pending_output.hpp"

namespace problems {

class ParticleCsv {
    std::string filename_;
    output_detail::PendingOutput pending_;
    std::ofstream out_;
    dark_matter::Snapshot step_;
    std::size_t id_ = 0;

public:
    ParticleCsv(std::string const &base, dark_matter::Snapshot step);
    void append(std::span<dark_matter::Particle const> particles);
    void finish();
};

std::size_t initialWaveWidth(Options const &options);
void initialParticleBlock(Options const &options, double length, std::size_t n, std::size_t first,
    std::span<dark_matter::Particle> particles, std::mt19937_64 *engine = nullptr);
void initialParticleBlock(Options const &options, double length, std::size_t n, std::size_t first,
    dark_matter::ParticleBlock &particles);
void reportParticles(dark_matter::Snapshot step, std::size_t count, ParticleTotals const &totals,
    double potential, double residual, gravity::Method method);
void runDistributedDarkMatter(dark_matter::Parameters const &config, double end);

}    // namespace problems
