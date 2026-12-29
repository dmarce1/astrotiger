// Compare identical CPU or GPU trajectories between two source trees.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string_view>
#include <utility>

#include <malloc.h>

#include "amr_hydro.hpp"
#include "amr_mhd.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "cuda_mhd.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"
#include "precision_cuda.hpp"

namespace {

void emit(std::ofstream &out, double x) {
    if (!std::isfinite(x)) throw std::runtime_error("Invalid fluid output");
    out.write(reinterpret_cast<char const *>(&x), sizeof(x));
}

template <class Mesh>
auto split() {
    using Region = amr::Region<Mesh::dimensions>;
    Region const corner(2);
    typename Mesh::Layout result;
    for (auto const &box : amr::subtract(Region(6), corner))
        result.push_back({0, box});
    result.push_back({1, amr::refine(corner)});
    return result;
}

template <int fields, class Mesh>
void evolve(Mesh &grid, amr::TimeStepping stepping, std::ofstream &out) {
    double time = 0.;
    for (int step = 0; step < 2; ++step) {
        double const dt = grid.advance(time, 1., stepping);
        time += dt;
        emit(out, dt);
        auto const &mesh = std::as_const(grid);
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            for (int f = 0; f < fields; ++f)
                for (auto const &mode : mesh.state(p)[f])
                    for (double value : mode)
                        emit(out, value);
            if constexpr (requires { mesh.potential(p); })
                for (auto const &cell : mesh.potential(p))
                    for (std::size_t i = 0; i < cell.size(); ++i)
                        emit(out, cell[i]);
        }
    }
}

template <class Mesh>
void gas(amr::TimeStepping stepping, std::ofstream &out) {
    Options::Grid grid;
    if constexpr (Mesh::dimensions == 3)
        grid.omega = {-0.75, 1.25, .5, RotationClock::physical};
    Mesh mesh(6, 1, amr::LayoutMode::patch, 2, grid.omega);
    mesh.reset(split<Mesh>());
    mesh.initialize([](auto const &x) {
        if constexpr (Mesh::dimensions == 2) {
            return problems::hydroState(1 + .08 * std::sin(7 * x[0] + x[1]),
                .1 + .02 * x[1], .13 * std::cos(5 * x[0]), 1 + .07 * std::sin(x[0] - 3 * x[1]));
        } else {
            typename Mesh::State state;
            double const rho = 1 + .1 * std::sin(3 * x[0] - 2 * x[1] + 5 * x[2]);
            state.setDensity(rho);
            state.setMomentum({.1 * x[1], -.2 * x[2], .3 * x[0]});
            state.setEnergy(1.5 + .05 * std::cos(8 * x[1] + x[2]));
            state.setTau(state.entropyTracer(state.energyResidual(1 / rho)));
            return state;
        }
    });
    evolve<Mesh::State::kFields>(mesh, stepping, out);
}

void fixed(std::ofstream &out) {
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    auto const used = [] {
        auto const m = mallinfo2();
        return static_cast<long long>(m.uordblks + m.hblkhd);
    };
    auto const start = used();
    HyperSubgrid<double, 3, 8, 2, Rk2Stage2<double>, MHDState> grid;
    std::printf("fixed_grid_size %zu heap_delta %lld\n", sizeof(grid), used() - start);
    for (int shift : {0, -17, 31}) {
        grid.initialize([](auto const &x) { return mhd::alfvenWave3D(x); }, {shift, 1, 3});
        for (auto const &field : grid.state())
            for (auto const &mode : field)
                for (double value : mode)
                    emit(out, value);
    }
}

void magnetic(std::ofstream &out) {
    globalOptions.hydro.integrator = "rk";
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    amr::MHD<3, 3> mesh(6, 1, amr::LayoutMode::patch, 2);
    mesh.initialize([](auto const &x) { return mhd::alfvenWave3D(x); },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<3>);
    mesh.regrid(split<decltype(mesh)>());
    evolve<9>(mesh, amr::TimeStepping::subcycle, out);
}

}    // namespace

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    std::string_view const mode = argv[1], backend = argv[2];
    bool const gpu = backend == "gpu";
    if (!gpu && backend != "cpu") return 2;
#ifdef OCTOII_CUDA
    astro_cuda::ScopedMode const scope(gpu ? astro_cuda::Mode::gpu : astro_cuda::Mode::cpu);
#else
    if (gpu) return 77;
#endif
    globalOptions.amr.parallel = false;
    globalOptions.amr.ratio = 2;
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(argv[3], std::ios::binary);
    if (!gpu && mode == "fixed") {
        fixed(out);
    } else if (mode == "mhd") {
        magnetic(out);
    } else {
        for (auto const stepping : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
            if (mode == "rk2") gas<amr::Hydro>(stepping, out);
            else if (mode == "rk3") gas<amr::Hydro3D>(stepping, out);
            else if (mode == "ader3") gas<amr::AderHydro3D>(stepping, out);
            else return 2;
        }
    }
    out.close();
#ifdef OCTOII_CUDA
    if (gpu) {
        auto const steps = mode == "mhd" ? astro_cuda::mhd::completedSteps()
                                         : astro_cuda::hydro::completedBatches();
        if (!peak || !steps) throw std::runtime_error("No CUDA advancement observed");
        auto const transfers = astro_cuda::transfers();
        std::printf("peak_cuda_bytes %zu uploaded %zu downloaded %zu\n",
            peak, transfers.bytesToDevice, transfers.bytesToHost);
    }
#endif
}
