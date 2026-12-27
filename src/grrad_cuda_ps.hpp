// Flat model data for the spin-resolved Ps reactions in photon_pairs.hpp.
#pragma once

namespace grrad::gpu::collisions {

struct Model;
struct Zone;

struct PsData {
    struct Level {
        int n, l, nodes;
        double defect, edge, k, radialNorm, gamma[4], residue, contact;
        double laguerre[3], cascade[3];
    };
    struct Correction {
        double total, angular[12];
    };

    double mass[12], marginal[128], radial[20][2];
    double cotangent[32], shifts[4], logGamma[4], directions[32][4];
    Level levels[6];
    // Built on the device once per batch. Uniform spacing in log2(32 q).
    Correction projection[12][91];
};

void preparePs(PsData &data, Model const &model);
void launchPsProjection(Model model, PsData *data);
void launchPs(Model model, Zone *zones, int count);
void launchPhoto(Model model, Zone *zones, int count);

} // namespace grrad::gpu::collisions
