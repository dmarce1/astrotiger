#include <cstddef>
#include <stdexcept>

#include "amr_collectives.hpp"
#include "amr_magnetic_launch.hpp"
#include "amr_parallel.hpp"

namespace amr {
size_t patchWorkers() { return 1; }

void runPatches(size_t count, size_t workers, void const *context,
    void (*visit)(void const *, size_t)) {
    if (workers != 1) throw std::logic_error("Not a serial run");
    for (size_t p = 0; p < count; ++p) visit(context, p);
}

namespace distributed {
size_t sites() { return 1; }
std::vector<std::vector<double>> magneticBatches(
    std::vector<MagneticJob>, MagneticTraffic &, std::function<void()> const &) {
    throw std::logic_error("Not a single-site run");
}
}    // namespace distributed
}    // namespace amr
