// Read strict flag, target CFL and first-step CFL on stdin. No timestep retries.
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <type_traits>

#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "modal_sod.hpp"
#include "runge_kutta.hpp"

namespace {

namespace sx = std::experimental;
using V = sx::native_simd<double>;
using Gas = EulerStateHLLC<V, 2>;

struct Minima {
    V rho{std::numeric_limits<double>::max()};
    V p = rho;
    V tau = rho;
    V raw = rho;
    V energy = rho;
    size_t fallback = 0;

    void check(Gas const &u) {
        V const r = u.getDensity();
        V const t = u.getTau();
        if (!sx::all_of(sx::isfinite(r) && r > 0.0 && sx::isfinite(t) && t > 0.0)) {
            throw std::runtime_error("density_or_tau");
        }
        V const e = u.energyResidual(1.0 / r);
        V const pressure = Gas::kGammaMinusOne * u.recoverInternalEnergy(e);
        raw = sx::min(raw, Gas::kGammaMinusOne * e);
        energy = sx::min(energy, u.getEnergy());
        rho = sx::min(rho, r);
        p = sx::min(p, pressure);
        tau = sx::min(tau, t);
        fallback += sx::popcount(u.useTau(e));
        if (!sx::all_of(sx::isfinite(e) && sx::isfinite(pressure) && pressure > 0.0 &&
                u.getEnergy() > 0.0 && sx::isfinite(u.getEnergy()))) {
            throw std::runtime_error("energy_or_pressure");
        }
    }

    void print() const {
        std::cout << ',' << sx::hmin(rho) << ',' << sx::hmin(p) << ',' << sx::hmin(tau) << ','
                  << fallback << ',' << sx::hmin(raw) << ',' << sx::hmin(energy);
    }
};

struct Diagnostics {
    Minima mean, lobatto, bernstein;

    template <bool strict, typename Grid>
    void inspect(Grid const &grid) {
        constexpr size_t cells = Grid::kInteriorWidth * Grid::kInteriorWidth;
        static_assert(cells % V::size() == 0);
        for (size_t i = 0; i < cells; i += V::size()) {
            std::array<std::array<V, kNodeSize<2, 4, kSolverQuadrature>>, Gas::kFields> nodes;
            std::array<std::array<V, 16>, Gas::kFields> controls;
            Gas u;
            for (int f = 0; f < Gas::kFields; ++f) {
                auto const modes = cell_simd::load<V>(grid.state()[f], i);
                u[f] = modes[0];
                if constexpr (strict) {
                    controls[f] = dgLegendre2Bernstein<V, 2, 4>(modes);
                }
                DgKernels<V, 2, 4, kSolverQuadrature, Degree::total>::synthesize(modes, nodes[f]);
            }
            mean.check(u);
            auto inspectPoints = [&](auto const &points, Minima &minima) {
                for (size_t q = 0; q < points.front().size(); ++q) {
                    for (int f = 0; f < Gas::kFields; ++f) {
                        u[f] = points[f][q];
                    }
                    minima.check(u);
                }
            };
            inspectPoints(nodes, lobatto);
            if constexpr (strict) {
                inspectPoints(controls, bernstein);
                if (mean.fallback || lobatto.fallback || bernstein.fallback) {
                    throw std::runtime_error("entropy_recovery");
                }
            }
        }
    }
};

template <typename Limiter, int W = 64>
void trial(double target, double first) {
    using Grid =
        HyperSubgrid<double, 2, W, 4, Rk10Stage4<double>, EulerStateHLLC, Degree::total, Limiter>;
    double peak = 0;
    Grid grid;
    Diagnostics minima;
    double t = 0;
    int steps = 0;
    int stage = 0;
    int firstBadStep = 0, firstBadStage = 0;
    try {
        tilted_sod::initialize(grid);
        minima.inspect<!std::is_void_v<Limiter>>(grid);
        while (t < tilted_sod::finalTime) {
            stage = 1;
            double const dt = tilted_sod::step(
                grid, t, steps == 0 ? first : target,
                [&] {
                    minima.inspect<!std::is_void_v<Limiter>>(grid);
                    if (!firstBadStep &&
                        (sx::hmin(minima.lobatto.raw) <= 0 || sx::hmin(minima.mean.raw) <= 0)) {
                        firstBadStep = steps + 1;
                        firstBadStage = stage;
                    }
                    ++stage;
                },
                &peak);
            if (!(t + dt > t) || steps >= 1000) {
                throw std::runtime_error("stalled");
            }
            t += dt;
            ++steps;
            stage = 0;
        }
        std::cout << "pass";
    } catch (std::runtime_error const &e) {
        std::string_view const message = e.what();
        if (message.starts_with("Hydro requires positive cell averages")) {
            std::cout << "cell_average";
        } else if (message == "energy_or_pressure" || message == "density_or_tau" ||
            message == "mean_pressure" || message == "entropy_recovery" || message == "stalled") {
            std::cout << message;
        } else {
            throw;
        }
    }
    std::cout << ',' << target << ',' << first << ',' << steps << ',' << t << ',' << stage;
    minima.mean.print();
    minima.lobatto.print();
    std::cout << ',' << firstBadStep << ',' << firstBadStage << ',' << peak;
    if constexpr (!std::is_void_v<Limiter>) {
        minima.bernstein.print();
    } else {
        std::cout << ",,,,,,";
    }
    std::cout << std::endl;
}

template <int... Widths>
void boundedTrial(int width, double target, double first) {
    if (!((width == Widths && (trial<tilted_sod::PressureLimiter, Widths>(target, first), true)) ||
            ...)) {
        throw std::invalid_argument("Unsupported bounded modal width");
    }
}

int run(hpx::program_options::variables_map &options) {
    int const width = options["modal-width"].as<int>();
    std::cout
        << std::setprecision(17)
        << "strict,status,cfl,first_cfl,steps,time,failed_stage,mean_rho,mean_p,mean_tau,mean_"
           "fallback,mean_raw_p,mean_E,"
           "lgl_rho,lgl_p,lgl_tau,lgl_fallback,lgl_raw_p,lgl_E,first_raw_failure_step,first_"
           "raw_failure_stage,peak_cfl,bernstein_rho,bernstein_p,bernstein_tau,bernstein_fallback,"
           "bernstein_raw_p,bernstein_E\n";
    int strict;
    double target, first;
    while (std::cin >> strict >> target >> first) {
        if (!(target > 0 && first > 0 && std::isfinite(target) && std::isfinite(first))) {
            throw std::invalid_argument("Expected positive finite CFLs");
        }
        std::cout << strict << ',';
        if (strict == 1) {
            boundedTrial<64, 96, 112, 120, 124, 128, 132, 136, 140, 144, 148, 152, 156, 160>(
                width, target, first);
        } else if (strict == 0 && width == 64) {
            trial<void>(target, first);
        } else {
            throw std::invalid_argument("Expected 0 (native at width 64) or 1 (pressure bound)");
        }
    }
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char **argv) {
    namespace po = hpx::program_options;
    po::options_description args("Modal positivity check");
    args.add_options()("modal-width", po::value<int>()->default_value(64),
        "Mesh width for pressure-bounded trials");
    hpx::init_params params;
    params.desc_cmdline = args;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=2097152"};
    return hpx::init(run, argc, argv, params);
}
