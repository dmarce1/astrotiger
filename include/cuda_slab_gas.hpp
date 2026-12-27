// The CPU owns the HPX packets. The CUDA projection owns only the
// intersection of this site's Poisson slab with the hydro hierarchy.
#pragma once

#include <cstddef>
#include <memory>
#include <vector>

namespace astro_cuda {

struct GasPlane {
    std::size_t offset;    // Density packet in patch and x order.
    int n, x, y, z, ny, nz, depth;
};

class SlabGas {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    SlabGas(int width, int first, int planes, std::vector<GasPlane> const &rows);
    ~SlabGas();

    std::size_t size() const;
    std::size_t size(std::size_t depth) const;
    void deposit(double const *means, double *density);
    // The potential includes the two x ghosts. The residual contains
    // only the owned planes. Both are already on the device.
    void sample(std::size_t depth, double gradient, double const *potential,
        double const *residual, double *packet);
};

class SlabFieldWork {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    SlabFieldWork();
    ~SlabFieldWork();

    void finish(int width, int planes, double mean, double scale, bool step,
        double const *potential, double const *density);
    double const *data() const;
};

}    // namespace astro_cuda
