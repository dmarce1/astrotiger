#pragma once

#include <array>
#include <memory>
#include <vector>

namespace astro_cuda {

// A single pair of in-place plans for a 3D P3M grid. Density and
// potential use the same dimensionless units as the CPU cell solver.
class P3mMesh {
public:
    // For an isolated solve supply the padded transform width and empty
    // filters. A periodic cloud-only solve omits the grid filter.
    P3mMesh(int n, int transformWidth, int layers, double split,
        std::array<double, 9> const &weights, std::vector<double> cloud,
        std::vector<double> const &grid);
    ~P3mMesh();

    // Input is compact, output includes all ghost layers. The correction
    // replaces the full grid contribution of a particle density by its
    // cloud mesh field, excluding direct particle pairs.
    void solve(double const *density, double *potential, bool correction);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Local slice of the transposed HPX FFT. The FFT and its exchanges
// remain on the host. Only the owned modes visit the device.
class P3mSlab {
public:
    P3mSlab(int width, int first, int count, std::array<double, 9> const &weights,
        std::vector<double> cloud, std::vector<double> const &grid);
    ~P3mSlab();
    void multiply(double *modes, bool correction);

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace astro_cuda
