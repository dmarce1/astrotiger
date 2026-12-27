#pragma once

#include <memory>

#include "grrad_cuda_kinetics.hpp"

namespace grrad::gpu::collisions {

// The cache belongs to one model and device for the lifetime of react().
class ThreeTables final {
    struct Storage;
    std::unique_ptr<Storage> storage;

public:
    ThreeTables(Model &m, double highest, int tile);
    ~ThreeTables();
};

void launchThree(Model m, Zone *zones, int count);
std::size_t inverseStride(Model const &m);
void launchInverse(Model m, Zone *zones, int count, double *scratch, std::size_t capacity);

} // namespace grrad::gpu::collisions
