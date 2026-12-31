#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <vector>

namespace gravity {

namespace detail {
    class Multipoles;

    inline std::array<double, 3> narrowAcceleration(std::array<long double, 3> const &g) {
        std::array<double, 3> result;
        for (int axis = 0; axis < 3; ++axis) {
            long double const force = g[axis];
            constexpr double infinity = std::numeric_limits<double>::infinity();
            result[axis] = std::abs(force) > std::numeric_limits<double>::max() ?
                (force < 0 ? -infinity : infinity) : static_cast<double>(force);
        }
        return result;
    }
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
enum class Method { multigrid = 0, fmm = 1, fft = 2, p3m = 3, treepm = 4 };    // Checkpoint values.

constexpr bool particleSplit(Method method) {
    return method == Method::p3m || method == Method::treepm;
}

// TreePM changes only the short-range particle sum.
constexpr Method meshMethod(Method method) {
    return method == Method::treepm ? Method::p3m : method;
}

constexpr char const *methodName(Method method) {
    switch (method) {
    case Method::multigrid: return "multigrid";
    case Method::fmm: return "fmm";
    case Method::fft: return "fft";
    case Method::p3m: return "p3m";
    case Method::treepm: return "treepm";
    }
    return "unknown";
}

// Solver-local controls. Separation is measured in box widths. A zero leaf
// selects four cells per axis in 3D, eight in 2D. Only degree cuts vary in 2D.
struct FmmOptions {
    int degree = 12;        // Even Cartesian expansion degree, 6 through 14.
    int separation2 = 9;    // Open pairs with squared offset below this (4..16).
    int leaf = 0;           // 0, 4 or 8 cells per axis.
    bool smooth = false;    // Smooth volume sources, sixth-order quadrature and force.

    // Each nonzero squared box distance drops two ranks from the M2L
    // contraction. Increasing thresholds, then zeros. Empty keeps fixed order.
    std::array<int, 4> degreeCuts2{};

    bool operator==(FmmOptions const&) const = default;
};

struct Options {
    Boundary boundary = Boundary::multipole;
    int order = 2;    // Gradient order 2 or 4. FFT also accepts 6.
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
    Method method = Method::multigrid;
    int dimensions = 3;    // Scalar FMM and FFT also accept 2 for Poisson on a square.
    FmmOptions fmm{};
    bool p3mClouds = false;    // CIC long range only. Particle evolution supplies the pair term.
};

struct Convergence {
    int cycles = 0;
    double relativeResidual = 0;    // L2 residual relative to the RHS, including
                                    // boundary forcing for differentiated solves.
};

struct Result {
    Convergence final;                // Cycle counts and residuals are zero for FMM, FFT and P3M.
    Convergence screening;            // Zero unless using James screening.
    bool outsideExpansion = false;    // Mass outside the innermost evaluation sphere.
    bool gpuScalar = false;           // Completed scalar Poisson cycles on the device.
};

// Cell-centered cloud-in-cell support. Visit all eight corners in the
// same order for deposition, potential energy and forces, including seams.
struct CicStencil {
    int index[3][2];
    double weight[3][2];

    void visit(auto const &apply) const {
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < 2; ++j) {
                double const xy = weight[0][i] * weight[1][j];
                for (int k = 0; k < 2; ++k) {
                    apply(index[0][i], index[1][j], index[2][k], xy * weight[2][k]);
                }
            }
        }
    }

    std::array<double, 3> gather(auto const &sample) const {
        return accumulate<false>(sample);
    }

private:
    friend class Solver;

    template <bool fullSupport>
    std::array<double, 3> accumulate(auto const &sample) const {
        std::array<double, 3> result{};
        visit([&](int i, int j, int k, double w) {
            // A zero-weight neighbor can have an unrepresentable force.
            if constexpr (!fullSupport) {
                if (w == 0.)
                    return;
            }
            auto const g = sample(i, j, k);
            for (int d = 0; d < 3; ++d) {
                result[d] += w * g[d];
            }
        });
        return result;
    }
};

// Cell-centered Newtonian gravity on a uniform cube or square. Reuse one
// instance per mesh. solve() takes Box order, last index contiguous, no
// ghosts. In 2D use k=0, potentialRow(i) and the first two components of g. Fields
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

    // On a periodic P3M grid, consume the particle density in scalarSource()
    // and return the cloud mesh field minus the full cell-centered field.
    // Particle pairs are supplied separately. The next solve() is unchanged.
    void solveP3mCorrection();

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

    // potential() exposes order/2 ghost layers, three with smooth FMM.
    std::span<double const> potentialRow(int i, int j) const;
    std::span<double const> potentialRow(int i) const;    // 2D
    double potential(int i, int j, int k = 0) const;
    std::array<double, 3> acceleration(int i, int j, int k = 0) const;
    // Retain the derivative through the full weighted gather when individual
    // samples could exceed double range. Use wideAcceleration only in this mode.
    bool wideGather() const;
    std::array<long double, 3> wideAcceleration(int i, int j, int k) const;
    std::array<double, 3> interpolateAcceleration(CicStencil const &cloud) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}    // namespace gravity
