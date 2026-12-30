// Only scalar diagnostics cross back to the console. Each norm is weighted
// by physical leaf volume, including for comparison regions of mixed depth.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

#include "amr_static_sources.hpp"

namespace problems::static_gravity {

struct LeafNorm {
    long double ep = 0, np = 0, eg = 0, ng = 0;

    void serialize(auto &ar, unsigned) { ar & ep & np & eg & ng; }

    void add(LeafNorm const &b) {
        ep += b.ep;
        np += b.np;
        eg += b.eg;
        ng += b.ng;
    }

    static LeafNorm error(self_gravity::Field const &value, self_gravity::Field const &ref,
        long double volume) {
        auto const square = [volume](long double x) { return volume * x * x; };
        LeafNorm n;
        n.ep = square(static_cast<long double>(value.phi) - ref.phi);
        n.np = square(ref.phi);
        for (int d = 0; d < 3; ++d) {
            n.eg += square(static_cast<long double>(value.g[d]) - ref.g[d]);
            n.ng += square(ref.g[d]);
        }
        return n;
    }

    void print(char const *prefix) const {
        std::printf(" %sphi_relative_l2=%.17Lg %sg_relative_l2=%.17Lg", prefix,
            np ? std::sqrt(ep / np) : 0.L, prefix, ng ? std::sqrt(eg / ng) : 0.L);
    }
};

struct LeafReport {
    std::size_t patches = 0, coarse = 0, fine = 0, remote = 0, remoteCoarse = 0;
    std::size_t packets = 0, poissonBytes = 0, poissonPackets = 0;
    long double mass = 0, gridMass = 0;
    bool outside = false;
    std::array<LeafNorm, 2> levels{};
    // Populated only for the spheroid and binary cases respectively.
    std::vector<LeafNorm> regions;
    std::vector<self_gravity::Vec> forces;

    void serialize(auto &ar, unsigned) {
        ar & patches & coarse & fine & remote & remoteCoarse & packets & poissonBytes &
            poissonPackets & mass & gridMass & outside & levels & regions & forces;
    }

    void add(LeafReport const &b) {
        patches += b.patches;
        coarse += b.coarse;
        fine += b.fine;
        remote += b.remote;
        remoteCoarse += b.remoteCoarse;
        packets += b.packets;
        poissonBytes += b.poissonBytes;
        poissonPackets += b.poissonPackets;
        mass += b.mass;
        gridMass += b.gridMass;
        outside = outside || b.outside;
        for (int l = 0; l < 2; ++l)
            levels[l].add(b.levels[l]);
        regions.resize(b.regions.size());
        for (std::size_t r = 0; r < regions.size(); ++r)
            regions[r].add(b.regions[r]);
        forces.resize(b.forces.size());
        for (std::size_t i = 0; i < forces.size(); ++i)
            for (int d = 0; d < 3; ++d)
                forces[i][d] += b.forces[i][d];
    }

    void sample(int level, self_gravity::Vec const &x, double h,
        double density, double secondary, self_gravity::Field const &value,
        self_gravity::Field const &exact) {
        double const volume = h * h * h;
        auto const error = LeafNorm::error(value, exact, volume);
        levels[level].add(error);
        mass += static_cast<long double>(density) * volume;
        if (!regions.empty()) {
            regions[density == 0 ? 2 : density == 1 ? 0 : 1].add(error);
            if (std::abs(x[1]) < h) {
                if (std::abs(x[0]) < h) regions[3].add(error);
                if (std::abs(x[2]) < h) regions[4].add(error);
            }
        }
        if (!forces.empty()) {
            for (int d = 0; d < 3; ++d) {
                forces[0][d] += volume * (density - secondary) * value.g[d];
                forces[1][d] += volume * secondary * value.g[d];
                int const b = (d + 1) % 3, c = (d + 2) % 3;
                forces[2][d] += volume * density * (x[b] * value.g[c] - x[c] * value.g[b]);
            }
        }
    }

    void print(std::string const &label, double length) const {
        std::printf(" patches=%zu cells=%zu finest_level=%d coarse_cells=%zu fine_cells=%zu"
                    " mass=%.17Lg grid_mass=%.17Lg outside_expansion=%d"
                    " remote_source=%zu remote_field=%zu remote_coarse=%zu"
                    " transfer_bytes=%zu transfer_packets=%zu poisson_bytes=%zu poisson_packets=%zu",
            patches, coarse + fine, int(fine != 0), coarse, fine, mass, gridMass, int(outside),
            remote, remote, remoteCoarse, 5 * sizeof(double) * remote, packets, poissonBytes,
            poissonPackets);
        LeafNorm all = levels[0];
        all.add(levels[1]);
        all.print("");
        levels[0].print("coarse_");
        levels[1].print("fine_");
        char const *prefix[]{"interior_", "surface_", "exterior_", "polar_", "equatorial_"};
        for (std::size_t i = 0; i < regions.size(); ++i)
            regions[i].print(prefix[i]);
        if (!forces.empty()) {
            LiteratureSource const source(label, length);
            auto a = forces[0], b = forces[1];
            self_gravity::Vec net{};
            double const r = length / 8;
            double const expected = 2 / (9 * r * r);
            for (int d = 0; d < 3; ++d) {
                net[d] = a[d] + b[d];
                a[d] += expected * source.axis()[d];
                b[d] -= expected * source.axis()[d];
            }
            auto const norm = [](auto const &v) { return std::sqrt(self_gravity::norm2(v)); };
            if (!source.single())
                std::printf(" force_exact=%.17g force1_relative_error=%.17g force2_relative_error=%.17g",
                    expected, norm(a) / expected, norm(b) / expected);
            std::printf(" net_force=%.17g net_torque=%.17g", norm(net), norm(forces[2]));
        }
        std::puts("");
    }
};

}    // namespace problems::static_gravity
