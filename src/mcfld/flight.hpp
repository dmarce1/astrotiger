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
    std::vector<uint64_t> keys;
    std::vector<std::array<int, 6>> faces;
    std::vector<std::array<int, 4>> fans;

    void serialize(auto& ar, unsigned) {
        ar & cuda & roots & boundary & length & speed & lower & keys & faces & fans;
    }
};

struct Batch {
    uint64_t session = 0;
    bool close = false;
    double dt = 0;
    Layout topology;
    std::vector<std::array<double, 6>> material;
    std::vector<Ray> rays;

    void serialize(auto& ar, unsigned) {
        ar & session & close & dt & topology & material & rays;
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
    uint64_t crossings = 0;

    void serialize(auto& ar, unsigned) {
        ar & retry & usedCuda & rays & deposits & escaped & converted & crossings;
    }
};

struct Worker {
    virtual ~Worker() = default;
    virtual Result run(Batch& job) = 0;
};

#ifdef ASTROTIGER_MCFLD_CUDA
std::shared_ptr<Worker> makeCudaWorker(Layout const& layout);
#endif

}    // namespace mcfld::flight
