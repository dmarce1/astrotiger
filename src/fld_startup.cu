#include <cuda_runtime_api.h>

namespace fld::gpu {

// The launcher assigns one visible GPU per locality. Its primary context
// is shared with HPX workers in this process. Keep discovery and error
// handling in the normal solve path, even when this hint fails.
void prepareContext() noexcept {
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count != 1)
        return;
#if CUDART_VERSION >= 12000
    (void)cudaInitDevice(0, 0, 0);
#else
    (void)cudaFree(nullptr);
#endif
}

}    // namespace fld::gpu
