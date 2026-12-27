#pragma once

#include <cstddef>

// Only fixed-size plain data cross the host/device boundary.
namespace grrad::gpu::packets {

struct Vector {
    double e[3];
#ifdef __CUDACC__
    __host__ __device__
#endif
    double &operator[](int i) {
        return e[i];
    }
#ifdef __CUDACC__
    __host__ __device__
#endif
    double operator[](int i) const {
        return e[i];
    }
};

struct Lower {
    double xx, yx, yy, zx, zy, zz;
};

struct Photon {
    Vector position, momentum;
};

struct Segment {
    Photon start, sample;
    Vector velocity;
    double duration;
    Lower inverse;
    double lapse;
    Vector shift, dLapse, dShift[3];
    double dSpatial[3][6];
};

struct Travel {
    Photon end;
    double path;
};

struct Collision {
    Vector incident, velocity;
    Lower inverse, lower;
    double survival, absorbed, mu, cosine, sine;
    bool scatter;
};

struct Exchange {
    Vector momentum;
    double energyGain;
    Vector impulse;
};

struct Match {
    Lower lower, inverse;
    Vector velocity, normal, incident;
    double fraction, capacity, cutoff, J, radial, cosine, sine;
    bool admit;
};

struct Transfer {
    Exchange exchange;
    double J;
};

struct Closure {
    double energy, opacity, normal;
    Vector velocity, spatial, acceleration;
    bool limited;
};

struct Radiation {
    double energy;
    Vector flux, pressure[3];
};

// Scratch allocations are reused across transport phases, then released
// before returning to the caller on the same current CUDA device.
class Device {
public:
    Device();
    ~Device();
    Device(Device const &) = delete;
    Device &operator=(Device const &) = delete;
    template <class Input, class Output>
    void run(Input const *input, Output *output, std::size_t size);

private:
    struct Storage;
    Storage *storage;
};

} // namespace grrad::gpu::packets
