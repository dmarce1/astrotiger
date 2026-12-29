// Periodic second-order Lagrangian initial conditions for collisionless matter.
#pragma once

#include <cstddef>
#include <vector>

#include "dark_matter.hpp"
#include "lpt_parameters.hpp"

namespace dark_matter {

// One cold matter species samples the signed CDM+baryon transfer. Length is
// in Mpc, time in Mpc/c, and G in the corresponding code units. Use
// parameters.background.expansion(a) for the subsequent particle evolution.
// Count must be N^3 (2 N^3 for the two interleaved close-packed lattices).
std::vector<Particle> generate2Lpt(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant);
ParticleBlock generate2LptBlock(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant);

#ifdef OCTOII_DISTRIBUTED_2LPT
struct LptSlab {
    std::size_t firstId;
    std::vector<Particle> particles;    // Global ID = firstId + local index.
};

// Collective on the initial HPX localities. Call once per locality with
// identical arguments, in sequence, with no other active FFTW plans.
// Returns only this locality's original x rows, including both phases.
LptSlab generate2LptSlab(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant);

struct LptBlock {
    std::size_t firstId;
    ParticleBlock particles;
};
LptBlock generate2LptSlabBlock(cosmology::LptParameters const& parameters, double a,
    double length, std::size_t count, double gravityConstant);

// Console entry point for the standalone, single-array evolution driver.
// Dispatches the collective and collects only the completed particle rows.
// Bound each site's packet size independently of the mesh size. The default
// sends at most 12 MiB per site and round (six doubles per particle).
std::vector<Particle> generate2LptDistributed(cosmology::LptParameters const& parameters,
    double a, double length, std::size_t count, double gravityConstant,
    std::size_t batchParticles = 262144);
ParticleBlock generate2LptDistributedBlock(cosmology::LptParameters const& parameters,
    double a, double length, std::size_t count, double gravityConstant,
    std::size_t batchParticles = 262144);
#endif

}    // namespace dark_matter
