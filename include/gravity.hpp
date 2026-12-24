#pragma once

#include <array>
#include <memory>
#include <span>

namespace gravity {

enum class Boundary { periodic, multipole, james };

struct Options {
    Boundary boundary = Boundary::multipole;
    int order = 2;    // Centered Laplacian and gradient, 2 or 4.
    double gravitationalConstant = 1;
    int degree = 4;    // Highest spherical harmonic in the exterior expansion.
    double tolerance = 1e-10;
    int maxCycles = 50;    // Per Poisson solve.
};

struct Convergence {
    int cycles = 0;
    double relativeResidual = 0;    // L2 residual divided by L2 of the physical source.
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
    Result solve(std::span<double const> density);

    // potential() also exposes order/2 ghost layers on each face.
    double potential(int i, int j, int k) const;
    std::array<double, 3> acceleration(int i, int j, int k) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace gravity
