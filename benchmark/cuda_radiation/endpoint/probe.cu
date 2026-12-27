// The same production translation unit supplies the isolated and whole-call
// kernels. Only the selected source differs between the two builds.
#include <cstddef>
#include <cstdio>
#include <stdexcept>

#include <cuda_runtime.h>

#include RADIATION_SOURCE

namespace astro_cuda {
constexpr int probeDim = ENDPOINT_DIM;

void endpointKernel(hydro::Basis<probeDim> const &basis, RadiationModes<probeDim> const *cells,
    RadiationModes<probeDim> *output, int width, double depth, int runs, int resident,
    double weight, double diagonal, double correction) {
    constexpr int threads = probeDim == 3 ? 64 : 32;
    int const count = width * width * (probeDim == 3 ? width : 1);
    Buffer<hydro::Basis<probeDim>> b;
    Buffer<RadiationModes<probeDim>> rows((resident ? 5 : 2) * count);
    Buffer<int> failed(1);
    b.upload(&basis, 1);
    rows.upload(cells, count);
    check(cudaMemset(failed.data(), 0, sizeof(int)), "status reset");
    ScatteringStage step{};
    step.scale = .04;
    step.invTau2 = 1. / fmax(1., depth);
    step.invTau2 *= step.invTau2;
    step.z = depth * .02;
    step.speedLimit = (1 - 0x1p-20) * 50 / (5 * probeDim);
    step.weight[0] = weight;
    step.damping = 1. / (1. + step.z * diagonal);
    step.correction[0] = correction;

    // Stage zero reads row 0, writes rows 1 and 3, and leaves row 0
    // unchanged. Repetitions all see exactly the same state.
    auto const launch = [&] {
        if (resident)
            scatterM1<probeDim><<<count, threads>>>(b.data(), rows.data(), width, step, failed.data());
        else
            dgM1<probeDim><<<count, threads>>>(b.data(), rows.data(), rows.data() + count, width,
                step.scale, step.invTau2, failed.data());
    };
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin), "begin event");
    check(cudaEventCreate(&end), "end event");
    launch();
    check(cudaEventRecord(begin), "begin");
    for (int i = 0; i < runs; ++i)
        launch();
    check(cudaEventRecord(end), "end");
    check(cudaGetLastError(), "M1 launch");
    check(cudaEventSynchronize(end), "M1 wait");
    float ms;
    check(cudaEventElapsedTime(&ms, begin, end), "elapsed");
    check(cudaEventDestroy(begin), "destroy begin event");
    check(cudaEventDestroy(end), "destroy end event");
    int status;
    failed.download(&status, 1);
    if (status)
        throw std::runtime_error("isolated endpoint kernel rejected input");
    if (output) {
        check(cudaMemcpy(output, rows.data() + count, sizeof(*cells) * count, cudaMemcpyDeviceToHost),
            "copy kernel result");
        if (resident)
            check(cudaMemcpy(output + count, rows.data() + 3 * count, sizeof(*cells) * count,
                cudaMemcpyDeviceToHost), "copy stage history");
    }
    std::printf("kernel,%s,%d,%d,%.0f,%d,%.6f,0,0,0,0\n",
        resident ? "resident" : "split", probeDim, width, depth, runs, 1.e3 * ms / runs);
}

}    // namespace astro_cuda
