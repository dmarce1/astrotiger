// Local, one-way exterior input. See docs/polar_cap_cascade.md for limits.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

#include "polar_cap_gap.hpp"

namespace radiation::cascade {

// One static planar open tube. Link turns are signed radians, measured
// along increasing s in the same flat orthonormal frame as the photons.
struct FieldLine {
    gap::Geometry geometry;
    std::vector<double> gauss, turn;
    bool outwardB = true;
};

struct Options {
    double dt;    // seconds, at most one light crossing of a link
    bool convert = true;
    // Default magnetic rates require E_parallel = 0. An explicit nonzero
    // tolerance permits the small-E approximation, subject to further gates.
    double electricRatio = 0;
    int bandsPerOctave = 4;
    int angleSteps = 1;    // subdivisions of each link along a ray
    double angleScale = 1;    // sensitivity study, not a parallel-field rate
    std::uint64_t seed = 42;
    std::size_t packetLimit = 200000;
};

struct Light {
    double number = 0, energy = 0;    // physical photons and erg
};

// Lower edges in m_e c^2. Independent of the internal emission quadrature.
inline constexpr std::array<double, 8> lower{0, 1, 10, 100, 300, 1000, 3000, 10000};
using Spectrum = std::array<Light, lower.size()>;

struct Record {
    gap::Flow supply, returned, escaped;
    Spectrum downward{}, upward{};
    Light curvature, cyclotron, absorbed;
    double driver = 0, work = 0, injected = 0;    // erg, rest energies included
    double fromDecay = 0;    // pairs from fundamental photons
    double maxRatio = 0, maxDelta = 0, maxElectric = 0;
    double firstTime = -1, firstPosition = 0, firstFlight = 0;
    double curvatureImpulse = 0;    // signed along s, in m_e c
    // Magnetic impulse in the local bend normal and binormal, in m_e c.
    double normalImpulse = 0, binormalImpulse = 0;
    std::size_t retries = 0;
};

// Fixed source cadence. The gap can subcycle independently. After a failed
// source or exhausted solver retry discard the run, never replay a source.
class Discharge {
public:
    Discharge(FieldLine line, double surfaceE, Options options,
        std::vector<gap::Particle> initial = {});
    ~Discharge();
    void supply(gap::Sign sign, double weight, double outwardMomentum);
    void advance(double current);    // total outward statC/s
    double time() const;
    gap::Tube const &tube() const;
    Record const &record() const;
    Light inFlight() const;    // independent inventory of unconsumed packets

private:
    struct State;
    std::unique_ptr<State> state_;
};

}    // namespace radiation::cascade
