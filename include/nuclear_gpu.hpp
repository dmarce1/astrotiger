// Independent fixed-density burns. Keep CUDA runtime types and network
// headers out of the DG templates and HPX action declarations.
#pragma once

#include <cstddef>
#include <span>
#include <stdexcept>

namespace nuclear::gpu {

inline constexpr int blockSize = 64;
inline constexpr int batchSize = 4096;

enum class Input { temperature, specificEnergy, conserved };

struct Units {
    double density = 1;
    double velocitySquared = 1;
    double maxHeatFraction = 0;    // Zero disables the hydro timestep check.
    bool screenCold = false;
};

// Guarded aprox13 DG batches append one fractional sound-crossing bound per
// active cell. Retry in hydro time, converting to seconds after each cut.
struct Guard {
    int nodesPerCell = 0;
    double dt = 0;
    double timeUnit = 0;
};

// Only physical rejections may trigger a timestep retry. CUDA runtime errors
// must escape to the caller immediately.
struct Rejected : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// Consecutive planes of 'points' values in native isotope order.
// Conserved: rho, internal energy density, rho X -> T, heat/volume, rho X
// (code units, except T in kelvin). Other modes: rho, T or e, X -> T, q, X
// in CGS. Shock-vetoed cells must be omitted, including their bounds.
// Buffer contents are scratch until the whole call succeeds.
void solve(std::span<double> buffer, std::size_t points, double seconds, Input input,
    Units units = {}, Guard guard = {});

// Successful GPU points, including those in subsequently rejected hydro steps.
std::size_t completed() noexcept;

}    // namespace nuclear::gpu
