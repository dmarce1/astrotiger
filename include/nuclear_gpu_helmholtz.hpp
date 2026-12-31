// Device EOS for a patch of fully ionized reacting gas.
#pragma once

#include <cstddef>
#include <span>

namespace nuclear::gpu {

// Four equal planes (rho, specific internal energy, abar, zbar) in code
// units. The first two are replaced by pressure and sound speed. A zero
// pressure requests the normal whole-cell admissibility fallback.
void closeHydro(std::span<double> data, double densityUnit, double velocityUnit);
std::size_t closedNodes() noexcept;

}    // namespace nuclear::gpu
