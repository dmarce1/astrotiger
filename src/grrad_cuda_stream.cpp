#include <limits>
#include <stdexcept>
#include <vector>

#include "grrad_angles.hpp"
#include "grrad_cuda_lepton_stream.hpp"
#include "grrad_cuda_stream.hpp"

namespace grrad::gpu::lepton_detail {

void streamRank(void const *initial, void *next, std::size_t count, std::size_t width,
    int dimensions, int rank, double courant) {
    int const n = rank == 2 ? OCTOII_M2_LATITUDES :
        rank == 3 ? OCTOII_M3_LATITUDES : OCTOII_M4_LATITUDES;
    Angles const angles(rank, false, n);
    if (angles.size() / 2 > std::numeric_limits<int>::max() - 32 ||
        count > std::numeric_limits<int>::max()) {
        throw std::length_error("CUDA lepton streaming batch too large");
    }
    // The inverse and the flux integrals use paired antipodal ordinates.
    // Align the polar axis with the slab normal for a one-dimensional mesh.
    std::vector<moments::Sample> samples(angles.size() / 2);
    for (std::size_t q = 0; q < samples.size(); ++q) {
        auto const [x, y, z] = angles.direction(q);
        moments::Vector const dir = dimensions == 1 ? moments::Vector{{z, x, y}} :
            moments::Vector{{x, y, z}};
        samples[q] = {dir, angles.weight(q)};
    }
    advect(initial, next, count, width, dimensions, rank, courant, samples.data(), int(samples.size()));
}

} // namespace grrad::gpu::lepton_detail
