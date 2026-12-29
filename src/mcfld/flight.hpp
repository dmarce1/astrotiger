#pragma once

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace mcfld::flight {

// One packet can cross several owners before it reaches census. All
// quantities on the wire are CGS doubles, with no random stream reset.
struct Ray {
    std::array<double, 3> position, direction;
    double energy, remaining;
    uint64_t random;
    uint32_t cell, index, events;

    void serialize(auto& ar, unsigned) {
        ar & position & direction & energy & remaining & random & cell & index & events;
    }
};

struct Layout {
    bool cuda = false;
    int roots = 0;
    int boundary = 0;
    double length = 0, speed = 0;
    std::array<double, 3> lower{};
    // Uniform patches use level-zero records and explicit Cartesian dimensions.
    std::array<int, 3> shape{};
    bool affine = false, subcell = false;
    double tail = 0;
    std::vector<uint64_t> keys;
    std::vector<std::array<int, 6>> faces;
    std::vector<std::array<int, 4>> fans;

    void serialize(auto& ar, unsigned) {
        ar & roots;
        if (roots)
            ar & cuda & boundary & length & speed & lower & shape & affine & subcell & tail &
                keys & faces & fans;
    }
};

// Only mixed cells and nonconstant P1 coefficients need extra material data.
// Keep migration references out of the common first flight and octree paths.
struct Cut {
    uint32_t cell;
    double fraction, offset;
    std::array<double, 3> normal, centroid;

    void serialize(auto& ar, unsigned) {
        ar & cell & fraction & offset & normal & centroid;
    }
};

struct Slopes {
    uint32_t cell;
    std::array<double, 3> absorption, scattering;

    void serialize(auto& ar, unsigned) {
        ar & cell & absorption & scattering;
    }
};

struct Reference {
    double energy;
    std::array<double, 3> direction;

    void serialize(auto& ar, unsigned) {
        ar & energy & direction;
    }
};

struct Batch {
    uint64_t session = 0;
    bool close = false;
    double dt = 0;
    Layout topology;
    std::vector<std::array<double, 6>> material;
    // Prescribed cuts use rho*(ka+ks) on the face but rho*ka and rho*ks
    // on a flight. Preserve the original factors for both computations.
    std::vector<double> density;
    std::vector<Slopes> slopes;
    std::vector<Cut> cuts;
    std::vector<Reference> references;
    std::vector<Ray> rays;

    void serialize(auto& ar, unsigned) {
        ar & session & close & dt & topology & material & rays & references;
        if (!material.empty())
            ar & slopes & cuts & density;
    }
};

struct Deposit {
    uint32_t cell;
    std::array<double, 6> values;

    void serialize(auto& ar, unsigned) {
        ar & cell & values;
    }
};

struct Result {
    std::string retry;
    bool usedCuda = false;
    std::vector<Ray> rays;
    std::vector<Deposit> deposits;
    double escaped = 0, converted = 0;
    uint64_t crossings = 0, underflows = 0, encounters = 0, conversions = 0;

    void serialize(auto& ar, unsigned) {
        ar & retry & usedCuda & rays & deposits & escaped & converted & crossings &
            underflows & encounters & conversions;
    }
};

struct Worker {
    virtual ~Worker() = default;
    virtual Result run(Batch& job) = 0;
};

#ifdef OCTOII_MCFLD_CUDA
std::shared_ptr<Worker> makeCudaWorker(Layout const& layout);
#endif

}    // namespace mcfld::flight
