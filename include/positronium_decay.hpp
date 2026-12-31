// Vacuum decay data shared by the spin-resolved CPU and CUDA models.
#pragma once

#include "physical_constants.hpp"

namespace radiation::angular::pairs::ps {

inline constexpr double paraSeconds = PhysicalConstants::paraPositroniumLifetime<double>();
inline constexpr double orthoSeconds = PhysicalConstants::orthoPositroniumLifetime<double>();

namespace decay_rates {

// Nonrelativistic electric dipole rate, in s^-1. Evaluate the radial integral
// in the Ps Bohr radius (2a_0) and use E_n = -m_e c² alpha²/(4 n²).
// The squared integral, level spacing cubed and max(l,l')/(2l+1) give
// the rational factors below. The common factor is alpha^5 m_e c²/(12 ℏ).
// See TUM dissertation, Sec. 2.5.2, Eqs. (2.13)–(2.15), https://inspirehep.net/files/b601a8beaebac4dfc635382cd2941980
consteval long double electricDipoleScale() {
    constexpr long double alpha = PhysicalConstants::fineStructure();
    constexpr long double square = alpha * alpha;
    return square * square * alpha * PhysicalConstants::electronComptonFrequency() / 12.0L;
}
inline constexpr double twoPToGround = static_cast<double>((512.0L / 2187) * electricDipoleScale());
inline constexpr double threePToGround = static_cast<double>(electricDipoleScale() / 16.0L);
inline constexpr double threePToTwoS = static_cast<double>((16384.0L / 1953125) * electricDipoleScale());
inline constexpr double threeDToTwoP = static_cast<double>((1179648.0L / 48828125) * electricDipoleScale());
inline constexpr double threeSToTwoP = static_cast<double>((4608.0L / 1953125) * electricDipoleScale());
inline constexpr double twoPLifetime = static_cast<double>(2187.0L / (512 * electricDipoleScale()));

}    // namespace decay_rates

}    // namespace radiation::angular::pairs::ps
