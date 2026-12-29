#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>

#include "gravity.hpp"

namespace gravity::detail {

// Padded cell centers, with 1 to 3 ghost layers per face. Faces use
// cyclic axes (normal, row, column), e.g. (y,z,x) for a y face.
struct Mesh {
    int n, layers, pitch;
    std::array<std::size_t, 3> stride;
    std::vector<double> phi;

    Mesh(int width, int ghosts, int dimensions = 3)
      : n(width)
      , layers(ghosts)
      , pitch(n + 2 * layers)
      , stride{dimensions == 3 ? std::size_t(pitch) * pitch : std::size_t(pitch),
            dimensions == 3 ? std::size_t(pitch) : 1, dimensions == 3 ? 1u : 0u}
      , phi(stride[0] * pitch) {}

    // Zero-based public cell coordinates. In 2D the third stride vanishes.
    std::size_t cell(int i, int j, int k = 0) const {
        return (i + layers) * stride[0] + (j + layers) * stride[1] + (k + layers) * stride[2];
    }

    // Internal 3D multigrid indexing.
    std::size_t index(int i, int j, int k) const {
        return (i + layers - 1) * stride[0] + (j + layers - 1) * stride[1] + (k + layers - 1);
    }

    std::size_t face(int f, int row, int col, int depth = 0) const {
        int const axis = f / 2;
        return (f % 2 ? n + layers - depth : layers - 1 + depth) * stride[axis] +
            (row + layers) * stride[(axis + 1) % 3] + (col + layers) * stride[(axis + 2) % 3];
    }
};

// Scalar solvers operating directly on the finest mesh, in units of G h^2.
struct CellSolver {
    virtual ~CellSolver() = default;
    virtual void solve(Mesh &mesh, std::span<double const> density) = 0;
    virtual void solveP3mCorrection(Mesh &, std::span<double const>) {
        throw std::invalid_argument("A particle mesh correction requires a periodic P3M grid");
    }

    static void checkOptions(Options const &opts) {
        if ((opts.dimensions != 2 && opts.dimensions != 3) || opts.hermiteDegree ||
            opts.symmetricCycles || (opts.boundary != Boundary::periodic &&
                opts.boundary != Boundary::multipole && opts.boundary != Boundary::james))
            throw std::invalid_argument("FMM and Fourier solvers require scalar 2D or 3D gravity, "
                "a known boundary and no fixed multigrid cycles");
    }
};
std::unique_ptr<CellSolver> makeFmm(int n, int dimensions, bool periodic, FmmOptions tune);
#ifdef OCTOII_GRAVITY_FFTW
std::unique_ptr<CellSolver> makeFft(int n, Options const &opts);
#endif

// Fold the scaled density moments once. Each field differentiates the same
// truncated exterior potential with respect to physical target coordinates.
class Multipoles {
public:
    // Fold successive contiguous slabs in global source order. The wire
    // holds max radius squared followed by the (degree+1)^2 real coefficients.
    static void appendSlab(int n, int first, std::span<double const> source,
        int degree, std::span<double> wire);
    static bool fillSlab(int n, int first, int count, int degree, std::span<double const> wire,
        std::span<double> phi, std::span<double> transverse);
    static double peak(MultipoleMoments const &raw);
    Multipoles(int width, std::span<double const> source, int degree);
    Multipoles(int width, MultipoleMoments &&raw, int degree, double scale);
    bool outside() const {
        return outside_;
    }
    void fill(Mesh &mesh, std::array<int, 3> derivative, double length) const;

private:
    static MultipoleMoments unpack(int degree, std::span<double const> wire);
    static void accumulate(int n, int first, std::span<double const> source, MultipoleMoments &raw);
    static MultipoleMoments gridMoments(int n, std::span<double const> source, int degree);
    int width_, degree_;
    bool outside_ = false;
    std::vector<std::array<double, 2>> moments_;
    friend bool multipole(Mesh &mesh, std::span<double const> source, int degree);
};

// The scalar stencil needs face ghosts only.
bool multipole(Mesh &mesh, std::span<double const> source, int degree);

#ifdef OCTOII_JAMES
class James {
public:
    James(int n, int layers);
    ~James();
    void apply(Mesh& mesh);

private:
    struct Data;
    std::unique_ptr<Data> data_;
};
#endif

}    // namespace gravity::detail
