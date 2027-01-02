// Optional instrumentation for the dedicated slab audit configuration only.
#pragma once

#include <cstddef>
#include <cstdio>
#include <stdexcept>

#include <cuda_runtime.h>

#include "../../src/cuda_common.hpp"
#include "../../src/cuda_radiation_exchange.hpp"

namespace astro_cuda {

class SlabAudit {
    struct Event {
        cudaEvent_t handle{};
        Event() { check(cudaEventCreate(&handle), "slab audit event"); }
        ~Event() { cudaEventDestroy(handle); }
        Event(Event const &) = delete;
        Event &operator=(Event const &) = delete;
    };

    Transfers before_ = transfers();
    Event start_, stop_;

public:
    void start() { check(cudaEventRecord(start_.handle), "slab audit start"); }
    void stop() { check(cudaEventRecord(stop_.handle), "slab audit stop"); }

    void report(void const *kernel, SlabCell const *cells, std::size_t count) const {
        auto const after = transfers();
        auto const sent = after.bytesToDevice - before_.bytesToDevice;
        auto const received = after.bytesToHost - before_.bytesToHost;
        if (after.uploads - before_.uploads != 1 || after.downloads - before_.downloads != 1 ||
            sent != count * sizeof(SlabCell) || received != sent)
            throw std::runtime_error("unexpected slab exchange traffic");
        check(cudaEventSynchronize(stop_.handle), "slab audit sync");
        float ms;
        check(cudaEventElapsedTime(&ms, start_.handle, stop_.handle), "slab audit elapsed time");
        cudaFuncAttributes attrs{};
        check(cudaFuncGetAttributes(&attrs, kernel), "slab audit attributes");
        std::size_t rejected = 0;
        for (std::size_t i = 0; i < count; ++i) rejected += !(cells[i].gas > 0);
        std::fprintf(stderr, "slab_audit h2d=%zu d2h=%zu rejected=%zu kernel_ms=%.9g "
            "registers=%d local_bytes=%zu shared_bytes=%zu\n", sent, received,
            rejected, double(ms), attrs.numRegs, attrs.localSizeBytes,
            attrs.sharedSizeBytes);
    }
};

}    // namespace astro_cuda
