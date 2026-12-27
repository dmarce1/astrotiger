// Host interface to periodic radiation transport.
#pragma once

#include <cstddef>
#include <memory>

#include "gray_scattering.hpp"
#ifndef __CUDACC__
#include "imex_runge_kutta.hpp"
#endif

namespace astro_cuda {

struct RadiationGrid {
    int extent[3];
    // A reflected octant omits the outer halo on the device. On odd meshes
    // the low face cuts the central cell, so its image is the next cell.
    int mirror = -1;    // -1 periodic, 0 even octant, 1 odd octant
    bool packedOctant = false;    // compact host pitch for mirrored grids
};

struct AngularRule {
    int n;
    double const *data;    // (z, radius, weight) per latitude, then (cos, sin) per azimuth
};

AngularRule angularRule(int rank);

// One owner per sequence of single-step gray calls. Only the allocations
// and angular rule survive a step. Never share a workspace across callers.
class GrayWorkspace {
    struct Storage;
    std::shared_ptr<Storage> storage_;

public:
    GrayWorkspace() = default;
    GrayWorkspace(GrayWorkspace const &) = delete;
    GrayWorkspace &operator=(GrayWorkspace const &) = delete;
    GrayWorkspace(GrayWorkspace &&) noexcept = default;
    GrayWorkspace &operator=(GrayWorkspace &&) noexcept = default;
    void reset() noexcept {
        storage_.reset();
    }
    bool step(int rank, RadiationGrid grid, void const *input, void *output,
        double courant, radiation::ScatteringFactors factors, AngularRule rule);
    // Compatibility for callers that only supply a retention factor.
    bool step(int rank, RadiationGrid grid, void const *input, void *output,
        double courant, double damping, AngularRule rule) {
        return step(rank, grid, input, output, courant, {damping, 1 - damping}, rule);
    }
};

// Successful GPU transport steps or DG derivatives on this calling thread,
// excluding rejected fits.
std::size_t radiationSteps() noexcept;

// Input and output point at the first interior cell. A legacy octant has a
// one-cell host halo. Set packedOctant for an unpadded mirror. The two
// pointers may coincide for a resident evolution.
// A false return leaves output untouched for the CPU's full closure solver.
bool radiationTransport(int rank, RadiationGrid grid, void const *input, void *output,
    int steps, double courant, radiation::ScatteringFactors factors, double faceDepth,
    AngularRule rule);
inline bool radiationTransport(int rank, RadiationGrid grid, void const *input, void *output,
    int steps, double courant, double damping, double faceDepth, AngularRule rule) {
    return radiationTransport(rank, grid, input, output, steps, courant, {damping, 1 - damping},
        faceDepth, rule);
}

namespace hydro {
template <int D>
struct Basis;
}

template <int D>
struct RadiationModes {
    static constexpr int modes = D == 3 ? 10 : 6;
    double value[D + 1][modes];
};

// A split step still returns the derivative to the host. Only the scratch
// allocation and basis survive. Solver copies must not share writable storage.
template <int D>
class M1Cache {
    struct Storage;
    std::shared_ptr<Storage> storage_;

public:
    M1Cache() = default;
    M1Cache(M1Cache const &) noexcept {}
    M1Cache &operator=(M1Cache const &) noexcept {
        reset();
        return *this;
    }
    M1Cache(M1Cache &&) noexcept = default;
    M1Cache &operator=(M1Cache &&) noexcept = default;
    void reset() noexcept {
        storage_.reset();
    }
    bool run(hydro::Basis<D> const &basis, RadiationModes<D> const *cells,
        RadiationModes<D> *derivative, std::unique_ptr<double[]> &corrections,
        int width, int count, double scale, double depth);
};

template <int D>
bool radiationDerivative(hydro::Basis<D> const &basis, RadiationModes<D> const *cells,
    RadiationModes<D> *derivative, std::unique_ptr<double[]> &corrections, int width,
    int count, double scale, double depth) {
    return M1Cache<D>{}.run(basis, cells, derivative, corrections, width, count, scale, depth);
}

// Rows 0..2 form stages 1..3. The last row forms the final RK sum.
struct ScatteringTable {
    double weight[4][4], correction[3][3], diagonal[3];
};

template <int D>
bool radiationScattering(hydro::Basis<D> const &basis, RadiationModes<D> *cells, int width,
    int count, double dx, double dt, double chi, double depth, int steps, double lastDt,
    ScatteringTable const &table);

#include "gray_scattering.hpp"
#ifndef __CUDACC__
// In-place evolution is transactional. Only publish a derivative or a
// complete run of steps once every cell and intermediate stage succeeds.
template <int D>
bool packedM1(auto const &input, auto &output, int count, auto const &run) {
    using Cell = RadiationModes<D>;
    auto packed = std::make_unique_for_overwrite<Cell[]>(count);
    for (int i = 0; i < count; ++i) {
        for (int f = 0; f <= D; ++f) {
            for (int m = 0; m < Cell::modes; ++m) {
                packed[i].value[f][m] = input[f][m][i];
            }
        }
    }
    if (!run(packed.get())) {
        return false;
    }
    for (int i = 0; i < count; ++i) {
        for (int f = 0; f <= D; ++f) {
            for (int m = 0; m < Cell::modes; ++m) {
                output[f][m][i] = packed[i].value[f][m];
            }
        }
    }
    return true;
}

template <int D, typename Grid>
bool limitedM1(M1Cache<D> &cache, hydro::Basis<D> const &basis, Grid &input, Grid *stage, int width,
    int count, double scale, double depth, auto const &...onScale) {
    using Cell = RadiationModes<D>;
    auto cells = std::make_unique_for_overwrite<Cell[]>(count);
    for (int i = 0; i < count; ++i)
        for (int f = 0; f <= D; ++f)
            for (int m = 0; m < Cell::modes; ++m)
                cells[i].value[f][m] = input[f][m][i];
    std::unique_ptr<double[]> factors;
    if (!cache.run(basis, cells.get(), stage ? cells.get() : nullptr, factors,
            width, count, scale, depth))
        return false;
    // The host may still need the stage for a coupled gas source.
    if (factors) {
        for (int i = 0; i < count; ++i) {
            double const theta = factors[i];
            if (theta == 1)
                continue;
            (onScale(std::size_t(i), theta), ...);
            for (int f = 0; f <= D; ++f)
                for (int m = 1; m < Cell::modes; ++m)
                    input[f][m][i] *= theta;
        }
    }
    if (stage) {
        for (int i = 0; i < count; ++i)
            for (int f = 0; f <= D; ++f)
                for (int m = 0; m < Cell::modes; ++m)
                    (*stage)[f][m][i] = cells[i].value[f][m];
    }
    return true;
}

template <int D, typename Grid>
bool limitedM1(hydro::Basis<D> const &basis, Grid &input, Grid *stage, int width,
    int count, double scale, double depth, auto const &...onScale) {
    M1Cache<D> cache;
    return limitedM1(cache, basis, input, stage, width, count, scale, depth, onScale...);
}

template <int D>
bool uniformM1(hydro::Basis<D> const &basis, auto &input, auto &stage, int width,
    int count, double scale, double depth = 0) {
    return limitedM1(basis, input, &stage, width, count, scale, depth);
}

template <int D>
bool uniformScattering(hydro::Basis<D> const &basis, auto &state, int width, int count,
    double dx, double dt, double chi, double depth, int steps, double lastDt) {
    static constexpr auto table = [] {
        using RK = ImexTransport<3>;
        static_assert(RK::stageCount() == 4 && RK::cfl() == 1 && RK::implicitA(0, 0) == 0);
        ScatteringTable rk{};
        for (int s = 0; s < 3; ++s) {
            rk.diagonal[s] = RK::implicitA(s + 1, s + 1);
            for (int j = 0; j <= s; ++j) {
                rk.weight[s][j] = RK::a(s + 1, j);
                rk.correction[s][j] = RK::implicitA(s + 1, j) - rk.weight[s][j];
            }
        }
        for (int j = 0; j < 4; ++j) {
            rk.weight[3][j] = RK::b(j);
        }
        return rk;
    }();
    return packedM1<D>(state, state, count, [&](auto *cells) {
        return radiationScattering(basis, cells, width, count, dx, dt, chi, depth, steps,
            lastDt, table);
    });
}
#endif

}    // namespace astro_cuda
