#pragma once

#include <cstddef>

#include "grrad_cuda_exchange_data.hpp"

namespace grrad::gpu::collisions {

struct RuleNode {
    double x, w;
};

struct Table {
    RuleNode gauss4[4], gauss6[6], gauss8[8], gauss10[10], gauss12[12];
    double cosines[6];
    double axes[38][4];
};

struct Band {
    double photon, upper, absorption;
};

struct Ray {
    double lab[3], fluid[3], weight, doppler;
};

struct Node {
    double fraction, emission, loss, x, logWeight, occupation;
};

struct PsData;
struct ThreeData;

struct Shell {
    double gamma, density;
};

struct Model {
    int n, m, fields, bins; // groups, directions, moments per band, pair counts
    double gamma, c, mu, amu, kB, aR, rest, b, chi;
    bool rate;
    Band const *bands;
    double const *gammas; // null for thermal
    Table const *table;
    int freeBins;
    double cutoff, alpha, timeUnit, leptonScattering;
    double quantumMantissa;
    int quantumExponent;
    bool leptonTransport, photoionization, relativisticPositronium, anisotropicThreePhoton;
    bool inverseThreePhoton, anisotropicLeptons, cooling;
    PsData const *ps;
    ThreeData const *three;

#ifdef __CUDACC__
    __host__ __device__
#endif
    int packedBins() const {
        return bins + (leptonTransport ? freeBins * (fields - 1) : 0);
    }
};

struct Particle {
    double weight, out, parallel, transverse;
};

struct Zone {
    // Zero while active. On completion store iteration count + 1 or a negative error.
    int status;
    double dt, step, unit, initialGas[5], gas[5], previousEnergy, previousResidual;
    double beta[3], w, temperature, theta, bb, logBB, thermal, initialMass;
    double pole[3];
    Local *local;
    double *initial, *state, *rates, *answer; // n x fields, normalized except answer
    double *abundance, *z, *trial, *pairRates; // bins each. abundance is physical in/out.
    Ray *rays; // m
    double *moments; // m x fields
    Node *nodes; // n x m
    Particle *particles; // 96
    double *gain; // n x n x fields
    double *annihilation; // bins x (m / 2) x n
    double *injection, *output; // bins x n
    double *decay; // bins
    double *matrix, *energy, *inverse; // dense counts and row scratch
    double *pairScratch;
    double *absorption, *extra, *transitions;
    double *photonFlux, *photoFlux, *flux, *trialFlux, *fluxRate;
    double density, original[4];
    Shell *shells;
};

void launchCooling(Model, Zone *, int, double *, std::size_t);
void launchPairs(Model, Zone *, int, double *, std::size_t);
int react(Model model, Local *local, double *photons, double *pairs, int count, double dt);

} // namespace grrad::gpu::collisions
