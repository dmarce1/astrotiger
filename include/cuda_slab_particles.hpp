// Particle operations for HPX patch and slab owners. All packet storage
// stays with the host. The CUDA implementation uses the owner's slab only.
#pragma once

#include <cstddef>
#include <memory>

namespace astro_cuda::slab {

struct Affine {
    double center[3], translation[3], rotation[3];
};

// Rows start at the indicated column in the host body. A pitch skips
// the ID and unused columns, preserving all original particle IDs.
class ParticleOwner {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    ParticleOwner();
    ~ParticleOwner();
    void kickDrift(void *position, std::size_t stride, std::size_t count,
        double const *forces, double dt, double length);
    void finish(void *position, std::size_t stride, std::size_t count,
        double *forces, Affine correction, double half, double *bounds);
    void energy(void const *momentum, std::size_t stride, std::size_t count,
        double const *forces, double half, double *out);
    void bindings(void const *mass, std::size_t stride, std::size_t count, double *potential);
    void driftWork(void const *mass, std::size_t stride, std::size_t count,
        double *before, double const *after);
};

struct Domain {
    int width, first, planes;
    double length;
};

struct Query {
    double x[3];
    int offset;    // negative for the old-position midpoint, encoded as -1 - offset
    int prefix;    // index of the preceding slab's normal acceleration, or -1
};

// ID-ordered pointers to unmodified [id, x, y, z, mass] HPX records.
double deposit(Domain slab, double const *const *sources, std::size_t count, double *rho);

// Current potential is device-resident with two ghosts. Previous potential
// is the host field-work snapshot, with just a left ghost for split slabs.
void prefixes(Domain slab, double const *potential, Query const *queries,
    std::size_t count, double *out);
void sample(Domain slab, double const *potential, double const *previous,
    Query const *queries, std::size_t count, double const *prefix, std::size_t prefixCount,
    double *out, std::size_t values);

}    // namespace astro_cuda::slab
