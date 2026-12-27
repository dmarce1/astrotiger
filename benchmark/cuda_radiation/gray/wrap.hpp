#pragma once

#include <cstddef>

struct Audit {
    int allocations = 0, frees = 0, failedAllocation = 0, failedCopy = 0, shift = 0;
    int failedReset = 0;
    std::size_t bytes = 0, peak = 0;
};

extern Audit audit;
