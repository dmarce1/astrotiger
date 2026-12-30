// Console side of a distributed mixed AMR run.
#pragma once

#include <cstddef>
#include <span>
#include <string>

#include "amr_io.hpp"
#include "dark_matter_run.hpp"
#include "rockstar.hpp"

namespace problems {

namespace mixed {
void reserveBirths(std::size_t extra);
void recordBirth(std::size_t id, star_formation::Birth birth);
}    // namespace mixed

class ResidentSession final : public amr::ParticleStream {
    using Particle = dark_matter::Particle;
    using Birth = star_formation::Birth;
    std::size_t cold_ = 0, peak_ = 0;
    mutable long double stellarMass_ = 0;

public:
    ResidentSession() = default;
    ResidentSession(ResidentSession const &) = delete;
    ResidentSession &operator=(ResidentSession const &) = delete;
    ~ResidentSession() override;
    void initialize(int width, double length, double gravity, double internal);
    std::size_t count() const override;
    std::size_t starCount() const override { return count() - cold_; }
    std::size_t peak() const { return peak_; }
    long double stellarMass() const { return stellarMass_; }
    void beginRead(std::size_t count) override;
    void beginStarRead(std::size_t count, std::size_t stars) override;
    void cancelRead() noexcept override;
    void load(std::size_t first, std::span<Particle const> block) override;
    void fetch(std::size_t first, std::span<Particle> block) override;
    void loadWithBirths(std::size_t first, std::span<Particle const> block,
        std::span<Birth const> births) override;
    void fetchWithBirths(std::size_t first, std::span<Particle> block, std::span<Birth> births) override;
    void fetchBirths(std::size_t first, std::span<Birth> births);
    ParticleTotals totals() const;
    ParticleTotals snapshot(std::string const &base, dark_matter::Snapshot step,
        rockstar::Series &halos);
};

}    // namespace problems
