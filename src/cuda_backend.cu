#include <cstdlib>
#include <stdexcept>
#include <string_view>

#include "cuda_backend.hpp"
#include "cuda_common.cuh"

namespace astro_cuda {
namespace {
    thread_local Mode overrideMode = Mode::environment;

    Mode configuration() {
        char const *value = std::getenv("ASTROTIGER_CUDA");
        if (!value || !*value || std::string_view(value) == "0")
            return Mode::cpu;
        if (std::string_view(value) == "1")
            return Mode::gpu;
        if (std::string_view(value) == "auto")
            return Mode::automatic;
        throw std::invalid_argument("ASTROTIGER_CUDA must be 0, 1 or auto");
    }
}    // namespace

Transfers transfers() noexcept {
    return traffic;
}

int deviceIndex() {
    int device;
    check(cudaGetDevice(&device), "CUDA device selection");
    return device;
}

bool available() noexcept {
    static bool const present = [] {
        int count = 0;
        if (cudaGetDeviceCount(&count) != cudaSuccess) {
            cudaGetLastError();
            return false;
        }
        return count > 0;
    }();
    return present;
}

bool enabled(std::size_t work) {
    if (!work)
        return false;
    auto const mode = overrideMode == Mode::environment ? configuration() : overrideMode;
    if (mode == Mode::automatic)
        return work >= 4096 && available();
    if (mode == Mode::gpu && !available())
        throw std::runtime_error("ASTROTIGER_CUDA=1 requires an accessible CUDA device");
    return mode == Mode::gpu;
}

ScopedMode::ScopedMode(Mode mode) noexcept
  : previous_(std::exchange(overrideMode, mode)) {}
ScopedMode::~ScopedMode() {
    overrideMode = previous_;
}

}    // namespace astro_cuda
