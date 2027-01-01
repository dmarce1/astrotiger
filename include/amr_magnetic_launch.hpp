#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace amr::distributed {

// Resident mortar indices use the patch order in the interior batch.
// Negative patch numbers identify a compact donor row at level -1-patch.
using MagneticMortar = std::array<int, 6>;
struct MagneticPlan {
    std::vector<int> shape;
    std::vector<MagneticMortar> faces;
};
struct MagneticJob {
    int dimensions, order, width, finest, fineSteps, tick;
    double fineDt, cleaningSpeed;
    std::array<double, 3> background{};
    std::vector<int> shape;
    std::vector<double> data;
    bool recordMass = false;
    std::uint32_t token = 0;
    std::vector<MagneticMortar> faces{};

    void serialize(auto &ar, unsigned) {
        ar & dimensions & order & width & finest & fineSteps & tick & fineDt & cleaningSpeed &
            background & shape & data & recordMass & token;
        if (token)
            ar & faces;
    }

    size_t bytes() const {
        return sizeof(recordMass) + sizeof(token) + faces.size() * sizeof(MagneticMortar) +
            (6 + shape.size()) * sizeof(int) + (5 + data.size()) * sizeof(double);
    }
};

MagneticPlan const &magneticPlan(MagneticJob &job);

// For 2D vertices just four scalars per edge. For 3D lines each bit
// marks one quadrant containing r ordered fine segments instead of one.
struct ElectricJob {
    int ratio = 0;
    std::vector<unsigned char> split;
    std::vector<double> data;

    void serialize(auto &ar, unsigned) {
        ar & ratio & split & data;
    }

    size_t bytes() const {
        return sizeof(ratio) + split.size() + data.size() * sizeof(double);
    }
};

struct MagneticTraffic {
    size_t bytes = 0, buffers = 0, cells = 0;
    size_t faces = 0, donors = 0, plans = 0;
    // Subsets of total traffic. Interior edge sums ride the patch reply.
    size_t edgeBytes = 0, edgeBuffers = 0;
    size_t interiorEdges = 0, boundaryEdges = 0, mixedEdges = 0;
    size_t crossEdges = 0, crossMixedEdges = 0;
};

std::vector<std::vector<double>> magneticBatches(std::vector<MagneticJob> jobs,
    MagneticTraffic &traffic, std::function<void()> const &local);

std::vector<std::vector<double>> electricBatches(
    std::vector<ElectricJob> jobs, MagneticTraffic &traffic);

}    // namespace amr::distributed
