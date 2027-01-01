// Equal-mass central vector Coulomb spectrum. Energies in electron masses.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>

#include "physical_constants.hpp"

namespace radiation {

inline constexpr double fineStructure = PhysicalConstants::fineStructure<double>();

namespace angular::pairs::ps {

inline constexpr double alpha = fineStructure;
inline constexpr double binding = alpha * alpha / 4;
enum class Level { ground, twoS, twoP, threeS, threeP, threeD };

struct Channel {
    Level level;
    bool relativistic, ortho;

    constexpr Channel(Level l, bool rel = false, bool triplet = false)
      : level(l), relativistic(rel), ortho(triplet) {}
};

inline constexpr Channel channel(std::size_t index, bool relativistic) {
    return {static_cast<Level>(index / 2), relativistic, index % 2 != 0};
}

inline constexpr int principal(Level level) {
    return level == Level::ground ? 1 : level < Level::threeS ? 2 : 3;
}

inline constexpr int multiplicity(Level level) {
    return level == Level::threeD ? 5 : level == Level::twoP || level == Level::threeP ? 3 : 1;
}

// Regular branch of the indicial equation. Keep the shift separate for
// adjacent-wave differences in the Laplace integral (src/ps_radial.hpp).
inline double shift(int l) {
    double const a = l + .5;
    return -alpha * alpha / (a + std::sqrt(a * a - alpha * alpha));
}

struct Spectrum {
    double effectiveN, kappa, defect;

    explicit Spectrum(Level level) {
        // Crater and Wong, arXiv:1403.6466 section 3.3. Rationalize
        // kappa² = 1 - M²/4 and B = 2 - M before evaluating either.
        effectiveN = principal(level) + shift(multiplicity(level) / 2);
        double const d = std::sqrt(effectiveN * effectiveN + alpha * alpha);
        double const k2 = alpha * alpha / (2 * d * (d + effectiveN));
        kappa = std::sqrt(k2);
        defect = 2 * k2 / (1 + std::sqrt(1 - k2));
    }
};

inline Spectrum const& spectrum(Level level) {
    static std::array const levels{Spectrum(Level::ground), Spectrum(Level::twoS),
        Spectrum(Level::twoP), Spectrum(Level::threeS), Spectrum(Level::threeP),
        Spectrum(Level::threeD)};
    return levels[static_cast<std::size_t>(level)];
}

inline constexpr double energyDefect(Level level) {
    int const n = principal(level);
    return binding / (n * n);
}

inline double energyDefect(Channel state) {
    return state.relativistic ? spectrum(state.level).defect : energyDefect(state.level);
}

inline double ionizationEdge(Channel state) {
    double const b = energyDefect(state);
    return b * (1 - b / 4) / (1 - b / 2);
}

}    // namespace angular::pairs::ps
}    // namespace radiation
