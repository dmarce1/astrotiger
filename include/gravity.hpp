#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <span>
#include <vector>

namespace gravity {

namespace detail {
    class Multipoles;
}

// Optional quadrature for the exterior field. Positions are measured in
// box lengths about the center. Weights are mass per gravity cell volume.
class MultipoleMoments {
public:
    explicit MultipoleMoments(int degree);
    void add(std::array<double, 3> const &position, double weightedDensity);

private:
    int degree_;
    double maxRadius2_ = 0;
    std::vector<std::array<double, 2>> terms_;
    friend class detail::Multipoles;
};

enum class Boundary { periodic, multipole, james };

struct Options {
    Boundary boundary = Boundary::multipole;
    int order = 2;    // Centered Laplacian and gradient, 2 or 4.
    double gravitationalConstant = 1;
    int degree = 4;    // Highest spherical harmonic in the exterior expansion.
    double tolerance = 1e-10;
    int maxCycles = 50;    // Adaptive limit per Poisson solve.
    // Positive selects fixed symmetric interior cycles. Only periodic and
    // James give a self-adjoint density-to-potential map.
    // Check tolerance only after this many V-cycles per Poisson solve.
    int symmetricCycles = 0;
    bool simdSmoother = true;    // Second- and fourth-order grids, when a whole pack fits.
    int hermiteDegree = 0;       // 1..3 solve differentiated equations, zero disables.
};

struct Convergence {
    int cycles = 0;
    double relativeResidual = 0;    // L2 residual relative to the RHS, including
                                    // boundary forcing for differentiated solves.
};

struct Result {
    Convergence final;
    Convergence screening;            // Zero unless using James.
    bool outsideExpansion = false;    // Mass outside the innermost evaluation sphere.
};

// Cell-centered Newtonian gravity on a uniform cube. Reuse one instance per mesh.
// solve() takes Box<3> order, with k contiguous and no ghosts. The fields
// stay in the solver until the next solve. A failed solve throws.
class Solver {
public:
    Solver(int width, double length, Options options = {});
    ~Solver();

    // Hermite mode takes (n+1)^3 planes of physical density derivatives,
    // in ((a*(n+1)+b)*(n+1)+c) order, one grid per plane. Returns the
    // maximum cycle count and maximum relative residual over all planes.
    Result solve(std::span<double const> density);

    // Hermite multipole runs may supply moments of the actual mass
    // quadrature independently of the center samples used in the stencil.
    Result solve(std::span<double const> density, MultipoleMoments moments);

    // Borrow the scalar RHS until the next solve. It may be passed back
    // directly to solve(), which consumes the contents in place.
    std::span<double> scalarSource();

    // Optional in-place input workspace. Invalidates prior Hermite fields.
    std::span<double> hermiteSources();

    struct Cell {
        double const *data;
        std::size_t pitch, volume;
        double operator()(int i, int j, int k, int component) const {
            return data[component * volume + (i * pitch + j) * pitch + k];
        }
    };
    // Lower center of a dual cell. Pass the view to Hermite<N>::jet or
    // evaluate. One layer including edges and corners is available.
    Cell hermiteCell(int i, int j, int k, int degree) const;

    int smootherWidth() const;    // One for the scalar path.

    // potential() also exposes order/2 ghost layers on each face.
    std::span<double const> potentialRow(int i, int j) const;
    double potential(int i, int j, int k) const;
    std::array<double, 3> acceleration(int i, int j, int k) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace gravity
