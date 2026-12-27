#pragma once

#include <cstddef>

#include "grrad_cuda_exchange_data.hpp"

namespace grrad::gpu::collisions {

struct RuleNode {
    double x, w;
};

struct Table {
    RuleNode gauss6[6], gauss8[8], gauss12[12];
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

struct Model {
    int n, m, fields, bins; // groups, directions, moments per band, pair counts
    double gamma, c, mu, amu, kB, aR, rest, b, chi;
    bool rate;
    Band const *bands;
    double const *gammas; // null for thermal
    Table const *table;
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
};

void launchPairs(Model model, Zone *zones, int count);
int react(Model model, Local *local, double *photons, double *pairs, int count, double dt);

} // namespace grrad::gpu::collisions
