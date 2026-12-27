#pragma once

#include <cstddef>

namespace grrad::gpu::collisions {

// Only the conformal spatial metric, lapse and conformal factor enter
// a local source solve. Omit the other 50 FO-CCZ4 fields from uploads.
struct Site {
    double metric[6], logAlpha, logPhi, gas[5];
};

struct Physics {
    double absorption, scattering, radiationConstant, gamma, dt;
};

struct Gray {
    Site site;
    double radiation[4];
};

struct Magnetized {
    Site site;
    double radiation[4], magnetic[3];
};

struct Result {
    double radiation[4];
    int iterations;
};

void solve(Gray const *input, Result *result, std::size_t count, Physics physics);
void solve(Magnetized const *input, Result *result, std::size_t count, Physics physics);

struct Local {
    double gas[4], density, lapse;
};

struct Layout {
    std::size_t count, width, abundances;
    int fields;
    bool rate;
};

struct Model;
using Callback = int (*)(void *, double *, double *, double *, std::size_t, double, double);
int transform(Site const *sites, Local *local, double *bands, double *pairs,
    Layout layout, double dt, Model const &model, Callback reaction, void *context);

} // namespace grrad::gpu::collisions
