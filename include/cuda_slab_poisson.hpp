// Device storage and V-cycle operators for one HPX Poisson slab owner.
#pragma once

#include <cstddef>
#include <memory>

namespace astro_cuda {

class SlabPoisson {
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    struct Level {
        int width, first, planes;
    };

    SlabPoisson(Level const *levels, int count, std::size_t workspace);
    ~SlabPoisson();
    void begin(double const *source);
    void read(double *potential) const;
    void restore(double gauge, double units, double const *physical);
    double const *potential() const;

    // One pass per communicated color. An unsplit level can run all
    // colors locally, updating both periodic ghost planes on device.
    void smooth(int depth, int color, int passes);
    // A negative color packs the contracted z rows for adjoint restriction.
    // With a single neighbor 'right' is null and the faces share one packet.
    void pack(int depth, int color, double *left, double *right);
    void unpack(int depth, int color, double const *left, double const *right);
    void restrictSource(int depth, bool aligned, bool adjoint);
    void prolong(int depth, bool aligned);

    // Only intersections with a different owner cross the device boundary.
    // The forward transfer moves a restricted source into the coarse RHS.
    // The returning transfer moves coarse potential into a padded slice.
    void send(int depth, bool returning, std::size_t offset, std::size_t size, double *out);
    void receive(int depth, bool returning, std::size_t offset, std::size_t size, double const *in);
    void local(int depth, bool returning, std::size_t from, std::size_t to, std::size_t size);
};

}    // namespace astro_cuda
