// Console side of a distributed mixed AMR run.
#pragma once

#include <cstddef>
#include <functional>
#include <span>
#include <string>

#include "amr_io.hpp"
#include "dark_matter_run.hpp"

namespace problems {

class ResidentSession final : public amr::ParticleStream {
    using Particle = dark_matter::Particle;
    std::size_t count_ = 0, peak_ = 0;

public:
    using Cell = std::function<void(int, int, int, double const *)>;

    ResidentSession() = default;
    ResidentSession(ResidentSession const &) = delete;
    ResidentSession &operator=(ResidentSession const &) = delete;
    ~ResidentSession() override;
    void initialize(int width, double length, double gravity, double internal, Cell const &store);
    std::size_t count() const override { return count_; }
    std::size_t peak() const { return peak_; }
    void beginRead(std::size_t count) override;
    void load(std::size_t first, std::span<Particle const> block) override;
    void fetch(std::size_t first, std::span<Particle> block) override;
    ParticleTotals totals() const;
    ParticleTotals snapshot(std::string const &base, dark_matter::Snapshot step);
};

}    // namespace problems
