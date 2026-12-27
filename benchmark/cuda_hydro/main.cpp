#include <cstdio>
#include <exception>
#include <experimental/simd>
#include <string>

#include <cuda_runtime.h>
#include <hpx/hpx_init.hpp>
#include <sched.h>

#include "bench.hpp"
#include "cuda_common.cuh"

void run_steps();

int main(int argc, char** argv) try {
    std::string const group = argc > 1 ? argv[1] : "multi";
    if (group != "check" && group != "multi")
        throw std::runtime_error("Expected check or multi");
    bench::verify_only = group == "check";
    int gpu = 0;
    cudaDeviceProp prop{};
    astro_cuda::check(cudaGetDevice(&gpu), "CUDA device");
    astro_cuda::check(cudaGetDeviceProperties(&prop, gpu), "GPU information");
    astro_cuda::check(cudaFree(nullptr), "GPU startup");
    cpu_set_t binding;
    if (sched_getaffinity(0, sizeof(binding), &binding) || CPU_COUNT(&binding) != 1)
        throw std::runtime_error("Pin one CPU thread before running");
    std::fprintf(stderr, "GPU=%s SM=%d%d CPU=%d native_double_lanes=%zu GCC=%s\n", prop.name,
        prop.major, prop.minor, sched_getcpu(), std::experimental::native_simd<double>::size(),
        __VERSION__);
    std::puts("family,kernel,variant,side,cells,scope,round,cpu_first,cpu_us,gpu_us,speedup,max_"
              "scaled_error,cpu_repeats,gpu_repeats,uploads,downloads,h2d_bytes,d2h_bytes");
    {
        // The production limiter fills periodic padding with hpx::async.
        // Start one worker on the existing process mask outside timing.
        char name[] = "resident_steps";
        char mask[] = "--hpx:use-process-mask";
        char* args[] = {name, mask, nullptr};
        hpx::init_params params;
        params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=2097152"};
        std::exception_ptr failure;
        auto const run = [&](int, char**) {
            try {
                cpu_set_t worker;
                if (sched_getaffinity(0, sizeof(worker), &worker) || !CPU_EQUAL(&worker, &binding))
                    throw std::runtime_error("HPX worker did not retain the selected CPU");
                run_steps();
            } catch (...) {
                failure = std::current_exception();
            }
            return hpx::local::finalize();
        };
        if (hpx::init(run, 2, args, params))
            throw std::runtime_error("HPX worker failed");
        if (failure)
            std::rethrow_exception(failure);
    }
    astro_cuda::check(cudaDeviceSynchronize(), "final sync");
    std::fprintf(stderr, "DONE %s\n", group.c_str());
    return 0;
} catch (std::exception const& e) {
    std::fprintf(stderr, "BENCHMARK FAILED: %s\n", e.what());
    return 1;
}
