#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string>
#include <vector>

#include "dark_matter_io.hpp"
#include "rockstar_settings.hpp"

namespace rockstar {

using Vector = std::array<double, 3>;
inline constexpr auto none = std::numeric_limits<std::size_t>::max();

struct Shape {
    Vector axis{};
    double bToA = 0, cToA = 0;
};

struct Halo {
    std::size_t id = none, fof = none, host = none;
    std::size_t count = 0;
    bool system = false;    // Internal children contribute to the candidate.
    Vector center{}, core{}, bulk{}, angularMomentum{};
    double mVir = 0, rVir = 0, m200 = 0, m500 = 0, m2500 = 0;
    double vMax = 0, rMax = 0, rVMax = 0, rs = 0, rkly = 0;
    double kinetic = 0, potential = 0, spin = 0, spinBullock = 0;
    double xOffset = 0, vOffset = 0, sigmaX = 0, sigmaV = 0, sigmaBulk = 0;
    Shape shape{}, shape500{};
};

struct Frame {
    double length, gravity;
    cosmology::ScaleFactor background;
    // The stationary coupled solver stores physical x, peculiar v and cold
    // mass. Set the cold fraction to zero for comoving x, p=a*v, total mass.
    double coldFraction = 0;
};

struct Descendant {
    std::size_t previous, id = none, overlap = 0;
};

struct Catalogue {
    static constexpr auto field = std::numeric_limits<std::uint32_t>::max();
    std::vector<Halo> halos;
    // Per-particle index in halos (field for no exclusive membership).
    std::vector<std::uint32_t> member;
    std::vector<Descendant> descendants;
};

// Consecutive particle IDs must be stable between snapshots. Coordinates,
// masses and velocities in the result are in the simulation's code units.
Catalogue find(std::span<dark_matter::Particle const> rows, Frame const &frame, double a,
    Settings const &settings = {}, Catalogue const *previous = nullptr);
Catalogue find(dark_matter::ParticleBlock const &rows, Frame const &frame, double a,
    Settings const &settings = {}, Catalogue const *previous = nullptr);

// One series per run on the output locality. Distributed output feeds the
// already ordered CSV chunks. Local snapshots use their existing storage.
class Series {
    Settings settings_;
    Frame frame_;
    Catalogue previous_;
    dark_matter::ParticleBlock buffer_;
    std::size_t next_ = 0;

    void publish(std::string const &base, dark_matter::Snapshot step, auto const &rows);

public:
    Series(Settings settings, Frame frame) : settings_(settings), frame_(frame) {}
    void write(std::string const &base, dark_matter::Snapshot step,
        std::span<dark_matter::Particle const> particles);
    void write(std::string const &base, dark_matter::Snapshot step,
        dark_matter::ParticleBlock const &particles);
    void begin(std::size_t count);
    void append(std::span<dark_matter::Particle const> rows);
    void finish(std::string const &base, dark_matter::Snapshot step);
};

}    // namespace rockstar
