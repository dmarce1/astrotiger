#pragma once

#include <cstddef>

namespace astro_cuda {

// The default mode does not initialize a CUDA context. An explicit GPU
// request fails visibly if the runtime cannot supply a device.
enum class Mode { environment, cpu, gpu, automatic };
bool available() noexcept;
bool enabled(std::size_t work);
int deviceIndex();

// Synchronous host transfers issued by this thread. Kernel launches,
// device-local copies and allocations are excluded.
struct Transfers {
    std::size_t uploads = 0, downloads = 0;
    std::size_t bytesToDevice = 0, bytesToHost = 0;
};
Transfers transfers() noexcept;

// A thread-local override allows two runs of the same solver to be compared
// in one process without changing global environment variables.
class ScopedMode {
    Mode previous_;

public:
    explicit ScopedMode(Mode mode) noexcept;
    ~ScopedMode();
    ScopedMode(ScopedMode const &) = delete;
    ScopedMode &operator=(ScopedMode const &) = delete;
};

}    // namespace astro_cuda
