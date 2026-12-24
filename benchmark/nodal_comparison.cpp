// Compare production modal hydro and collocated subcell limiting at t = 0.06.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "modal_sod.hpp"
#include "nodal_simd.hpp"
#include "nodal_sod.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"
#include "sod_shock_tube.hpp"

namespace {

using State = EulerState<double, 2>;
using Polynomial = std::array<State, 16>;    // tensor Legendre coefficients, y fastest
using tilted_sod::finalTime;
using tilted_sod::high;
using tilted_sod::low;
using tilted_sod::mean;
constexpr int width = 64;
static_assert(problems::kHydro.width == width && problems::kHydro.order == 3);
struct Errors {
    long double density = 0;
    long double pressure = 0;
    double minDensity = std::numeric_limits<double>::max();
    double minPressure = std::numeric_limits<double>::max();
    size_t fallback = 0;

    template <int K, Quadrature rule>
    void add(Polynomial const &poly, int phase, double h) {
        using Points = DgNodal<double, 1, K, rule>;
        static SodSolver const exact(1, 0, 1, 0.125, 0, 0.1, State::kGamma);
        static constexpr auto basis = [] {
            std::array<std::array<double, 4>, K> values{};
            for (int i = 0; i < K; ++i) {
                for (int j = 0; j < 4; ++j) {
                    values[i][j] = dg_detail::legendre(j, Points::nodes[i]);
                }
            }
            return values;
        }();
        for (int i = 0; i < K; ++i) {
            std::array<State, 4> row{};
            for (int a = 0; a < 4; ++a) {
                for (int b = 0; b < 4; ++b) {
                    row[b] += basis[i][a] * poly[4 * a + b];
                }
            }
            for (int j = 0; j < K; ++j) {
                State u;
                for (int b = 0; b < 4; ++b) {
                    u += basis[j][b] * row[b];
                }
                double x = h * (phase + 0.5 * (Points::nodes[i] + Points::nodes[j]));
                x -= std::floor(x);
                auto const [rho, v, p] =
                    exact((std::min(x, 1 - x) - 0.25) / std::sqrt(2.0), finalTime);
                if (!(u.getDensity() > 0 && u.getPressure() > 0)) {
                    throw std::runtime_error("Nonpositive diagnostic sample");
                }
                double const w = 0.25 * h * h * Points::weights[i] * Points::weights[j];
                density += w * std::abs(u.getDensity() - rho);
                pressure += w * std::abs(u.getPressure() - p);
                minDensity = std::min(minDensity, u.getDensity());
                minPressure = std::min(minPressure, u.getPressure());
                fallback += u.useTau(u.energyResidual(1 / u.getDensity()));
            }
        }
    }
};

struct Case {
    std::string_view name;
    int cells;
    int dofs;
    int stages;

    void run(auto advance, auto coefficients) const {
        for (int k = 0; k < cells * cells; ++k) {
            auto const delta =
                coefficients(k).front() - mean((k / cells + k % cells + 1) % cells, cells);
            for (double const x : delta) {
                if (!(std::abs(x) < 1.e-12)) {
                    throw std::runtime_error("Initial cell mean mismatch");
                }
            }
        }
        double time = 0;
        int steps = 0;
        auto const start = std::chrono::steady_clock::now();
        while (time < finalTime) {
            time += advance(time);
            ++steps;
        }
        double const seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        double const h = 1.0 / cells;
        std::array<long double, 4> drift{};    // two momenta, density and total energy
        Errors lobatto, gauss;
        for (int k = 0; k < cells * cells; ++k) {
            int const phase = (k / cells + k % cells + 1) % cells;
            auto const poly = coefficients(k);
            auto const delta = poly[0] - mean(phase, cells);
            for (size_t f = 0; f < drift.size(); ++f) {
                drift[f] += delta[f] * h * h;
            }
            lobatto.add<4, Quadrature::gaussLobatto>(poly, phase, h);
            gauss.add<12, Quadrature::gaussLegendre>(poly, phase, h);
        }
        long double change = 0;
        for (auto const d : drift) {
            change = std::max(change, std::abs(d));
        }
        std::cout << std::setprecision(12) << name << ',' << cells << ',' << dofs << ',' << steps
                  << ',' << steps * stages << ',' << seconds << ',' << change;
        for (auto const &error : {lobatto, gauss}) {
            std::cout << ',' << error.density << ',' << error.pressure << ',' << error.minDensity
                      << ',' << error.minPressure << ',' << error.fallback;
        }
        std::cout << std::endl;
    }
};

template <int W, int N, typename RK = typename RungeKutta<double, N>::type,
    template <typename, int> typename Flux = EulerStateHLLC, typename PressureLimiter = void>
void runModal(std::string_view name, double cfl = 0, double firstCfl = 0) {
    HyperSubgrid<double, 2, W, N, RK, Flux, Degree::total, PressureLimiter> grid;
    tilted_sod::initialize(grid);
    Case{name, W, kModeSize<2, N>, RK::stageCount()}.run(
        [&](double t) {
            if (cfl == 0) {
                return grid.advanceHydro(t, finalTime);
            }
            return tilted_sod::step(grid, t, t == 0 ? firstCfl : cfl, [] {});
        },
        [&](int k) {
            Polynomial poly{};
            int m = 0;
            for (int total = 0; total < N; ++total) {
                for (int a = 0; a <= total; ++a, ++m) {
                    for (int f = 0; f < State::kFields; ++f) {
                        poly[4 * a + total - a][f] = grid.state()[f][m][k];
                    }
                }
            }
            return poly;
        });
}

template <int W = 64>
void strictModal(std::string_view name, double cfl, double firstCfl = 0) {
    runModal<W, 4, Rk10Stage4<double>, EulerStateHLLC, tilted_sod::PressureLimiter>(
        name, cfl, firstCfl > 0 ? firstCfl : cfl);
}

template <int W, int N, typename RK = typename RungeKutta<double, N>::type,
    template <typename, int> typename Flux = EulerStateHLLC>
void modal(std::string_view name) {
    runModal<W, N, RK, Flux>(name);
}

template <int N>
void runNodal(std::string_view name, auto &grid, double cfl, double firstCfl, int stages = 3) {
    using DG = DgNodal<double, 2, N, Quadrature::gaussLobatto>;
    grid.initialize([](auto const &, size_t i) {
        return high + nodal::lowFraction<2, N>(i, width) * (low - high);
    });
    Case{name, width, N * N, stages}.run(
        [&](double t) {
            return grid.advance(finalTime - t, t == 0 && firstCfl > 0 ? firstCfl : cfl);
        },
        [&](int k) {
            Polynomial poly{};
            for (int f = 0; f < State::kFields; ++f) {
                typename DG::Volume values;
                for (int i = 0; i < N * N; ++i) {
                    int const row = (k / width) * N + i / N, col = (k % width) * N + i % N;
                    values[i] = grid.state()[row * width * N + col][f];
                }
                auto const modes = DG::toLegendre(values);
                for (int i = 0; i < N * N; ++i) {
                    poly[(i / N) * 4 + i % N][f] = modes[i];
                }
            }
            return poly;
        });
}

template <int N>
void collocated(
    std::string_view name, nodal::Method method, double cfl = 0.8, double firstCfl = 0) {
    nodal::Hydro<2, N> grid(width, method);
    runNodal<N>(name, grid, cfl, firstCfl);
}

template <RiemannSolver flux, nodal::Integrator rk>
void vectorized(std::string_view name) {
    nodal::SimdHydro<2, 4> grid(width, flux, rk);
    // The initial discontinuity fails the predictor at 6/7 for both RK10 fluxes.
    double const firstCfl = rk == nodal::Integrator::ssprk104 ? 1.0 / 14 : 1.0 / 7;
    runNodal<4>(name, grid, 1.0 / 7, firstCfl, grid.stageCount());
}

// The benchmark specifies full-step CFLs. SimdHydro takes the forward Euler CFL.
void nodalRk10(std::string_view name, double cfl, double firstCfl) {
    nodal::SimdHydro<2, 4> grid(width, RiemannSolver::hllc, nodal::Integrator::ssprk104);
    constexpr double ssp = Rk10Stage4<double>::cfl();
    runNodal<4>(name, grid, cfl / ssp, firstCfl / ssp, grid.stageCount());
}

int run(hpx::program_options::variables_map &options) {
    using Method = nodal::Method;
    using RK = nodal::Integrator;
    using Runner = void (*)(std::string_view);
    struct Entry {
        std::string_view name;
        Runner execute;
        int matchWidth = 0;
    };
    std::array const cases{Entry{"modal_p2", modal<64, 3>}, Entry{"modal_p3", modal<64, 4>},
        Entry{"modal_p3_llf_rk3", modal<64, 4, Rk3Stage3<double>, EulerStateLLF>},
        Entry{"nodal_q2_sensor", [](std::string_view n) { collocated<3>(n, Method::sensor); }},
        Entry{"nodal_q3_limited", [](std::string_view n) { collocated<4>(n, Method::limited); }},
        Entry{"nodal_q3_sensor", [](std::string_view n) { collocated<4>(n, Method::sensor); }},
        Entry{"modal_p2_104", modal<104, 3>}, Entry{"modal_p3_80", modal<80, 4>},
        Entry{"modal_p2_136", modal<136, 3>}, Entry{"modal_p3_128", modal<128, 4>},
        Entry{"modal_p2_120", modal<120, 3>}, Entry{"modal_p3_120", modal<120, 4>},
        Entry{"fct_010", [](std::string_view n) { collocated<4>(n, Method::fct, 0.10); }},
        Entry{"fct_1_7", [](std::string_view n) { collocated<4>(n, Method::fct, 1.0 / 7); }},
        Entry{"fct_016", [](std::string_view n) { collocated<4>(n, Method::fct, 0.16); }},
        Entry{"fct_014_019", [](std::string_view n) { collocated<4>(n, Method::fct, 0.19, 0.14); }},
        Entry{"modal_p3_96", modal<96, 4>},
        Entry{"fct_0160616", [](std::string_view n) { collocated<4>(n, Method::fct, 0.160616); }},
        Entry{
            "fct_014_0196", [](std::string_view n) { collocated<4>(n, Method::fct, 0.196, 0.14); }},
        Entry{"fct_simd_1_7", vectorized<RiemannSolver::llf, RK::ssprk3>},
        Entry{"fct_simd_hllc_rk3", vectorized<RiemannSolver::hllc, RK::ssprk3>},
        Entry{"fct_simd_llf_rk10", vectorized<RiemannSolver::llf, RK::ssprk104>},
        Entry{"fct_simd_hllc_rk10", vectorized<RiemannSolver::hllc, RK::ssprk104>},
        Entry{"fct_simd_llf_ader", vectorized<RiemannSolver::llf, RK::ader>},
        Entry{"fct_simd_hllc_ader", vectorized<RiemannSolver::hllc, RK::ader>},
        Entry{"rk10_fixed", [](std::string_view n) { nodalRk10(n, 0.8269128, 0.8269128); }},
        Entry{"rk10_unity", [](std::string_view n) { nodalRk10(n, 1.0, 3.0 / 7); }},
        Entry{"rk10_120", [](std::string_view n) { nodalRk10(n, 1.20, 3.0 / 7); }},
        Entry{"rk10_130", [](std::string_view n) { nodalRk10(n, 1.30, 3.0 / 7); }},
        Entry{"rk10_boundary", [](std::string_view n) { nodalRk10(n, 1.400917, 3.0 / 7); }},
        Entry{"rk10_high", [](std::string_view n) { nodalRk10(n, 1.5182, 0.553); }},
        Entry{"rk10_modal_120", [](std::string_view n) { runModal<64, 4>(n, 1.20, 3.0 / 7); }},
        Entry{"rk10_modal_130", [](std::string_view n) { runModal<64, 4>(n, 1.30, 3.0 / 7); }},
        Entry{"rk10_modal_high", [](std::string_view n) { runModal<64, 4>(n, 1.5182, 0.553); }},
        Entry{"mc_native_260", [](std::string_view n) { runModal<64, 4>(n, 2.6, 2.6); }},
        Entry{"mc_native_edge", [](std::string_view n) { runModal<64, 4>(n, 3.258017, 3.258017); }},
        Entry{"mc_native_fixed", [](std::string_view n) { runModal<64, 4>(n, 6.15728, 6.15728); }},
        Entry{"mc_guard_control", [](std::string_view n) { strictModal(n, 0.8269128); }},
        Entry{"mc_guard_120", [](std::string_view n) { strictModal(n, 1.2, 3.0 / 7); }},
        Entry{"mc_guard_high", [](std::string_view n) { strictModal(n, 1.5182, 0.553); }},
        Entry{"mc_guard_260", [](std::string_view n) { strictModal(n, 2.6); }, 64},
        Entry{"mc_guard_320", [](std::string_view n) { strictModal(n, 3.2); }},
        Entry{"mc_guard_fixed", [](std::string_view n) { strictModal(n, 6.143711); }},
        Entry{"mc_guard_start", [](std::string_view n) { strictModal(n, 8.3241, 3.0 / 7); }},
        Entry{"mc_guard_peak", [](std::string_view n) { strictModal(n, 32, 4.75986); }},
        Entry{"equal_96", [](std::string_view n) { strictModal<96>(n, 2.6); }, 96},
        Entry{"equal_112", [](std::string_view n) { strictModal<112>(n, 2.6); }, 112},
        Entry{"equal_120", [](std::string_view n) { strictModal<120>(n, 2.6); }, 120},
        Entry{"equal_124", [](std::string_view n) { strictModal<124>(n, 2.6); }, 124},
        Entry{"equal_128", [](std::string_view n) { strictModal<128>(n, 2.6); }, 128},
        Entry{"equal_132", [](std::string_view n) { strictModal<132>(n, 2.6); }, 132},
        Entry{"equal_136", [](std::string_view n) { strictModal<136>(n, 2.6); }, 136},
        Entry{"equal_140", [](std::string_view n) { strictModal<140>(n, 2.6); }, 140},
        Entry{"equal_144", [](std::string_view n) { strictModal<144>(n, 2.6); }, 144},
        Entry{"equal_148", [](std::string_view n) { strictModal<148>(n, 2.6); }, 148},
        Entry{"equal_152", [](std::string_view n) { strictModal<152>(n, 2.6); }, 152},
        Entry{"equal_156", [](std::string_view n) { strictModal<156>(n, 2.6); }, 156},
        Entry{"equal_160", [](std::string_view n) { strictModal<160>(n, 2.6); }, 160}};
    int const repeats = options["repeats"].as<int>();
    auto const selected = options["case"].as<std::string>();
    int const matchWidth = options["modal-width"].as<int>();
    if (selected == "equal_accuracy" || selected == "modal_cfl" || selected == "rk10_cfl" ||
        selected == "simd" || selected == "hllc" || selected == "ader" ||
        selected.starts_with("fct_simd_")) {
        std::cerr << "Native double lanes = " << std::experimental::native_simd<double>::size()
                  << '\n';
    }
    std::cout << "method,cells,dofs_per_field_per_cell,steps,stages,seconds,max_drift,"
                 "lgl_rho_L1,lgl_p_L1,lgl_min_rho,lgl_min_p,lgl_fallback,"
                 "gauss_rho_L1,gauss_p_L1,gauss_min_rho,gauss_min_p,gauss_fallback\n";
    std::array<Entry, cases.size()> active{};
    size_t count = 0;
    for (auto const &entry : cases) {
        auto const name = entry.name;
        bool const refined = name == "modal_p2_136" || name == "modal_p3_128";
        bool const intermediate = name == "modal_p2_120" || name == "modal_p3_120";
        bool const boundary =
            name == "modal_p3_96" || name == "fct_0160616" || name == "fct_014_0196";
        bool const fct = name.starts_with("fct_") && !boundary;
        bool const control = name == "modal_p2" || name == "modal_p3" ||
            name == "modal_p3_llf_rk3" || name == "nodal_q3_sensor";
        bool const matched = name == "modal_p2" || name == "modal_p3" ||
            name == "modal_p3_llf_rk3" || name == "modal_p3_96" || name == "fct_1_7" ||
            name == "fct_simd_1_7";
        bool const simd = name.starts_with("fct_simd_");
        bool const comparison = simd || (matched && name.starts_with("modal_"));
        // Keep the experimental timestep schedules out of the normal suites.
        if (selected == "equal_accuracy") {
            if (name == "rk10_120" ||
                (entry.matchWidth && (!matchWidth || entry.matchWidth == matchWidth))) {
                active[count++] = entry;
            }
            continue;
        }
        if (name.starts_with("equal_")) {
            if (selected == name) {
                active[count++] = entry;
            }
            continue;
        }
        if (name.starts_with("mc_") || selected == "modal_cfl") {
            if (selected == name ||
                (selected == "modal_cfl" &&
                    (name.starts_with("mc_") || name == "modal_p3" || name == "rk10_fixed" ||
                        name == "rk10_120" || name == "rk10_high" || name == "rk10_modal_120"))) {
                active[count++] = entry;
            }
            continue;
        }
        if (name.starts_with("rk10_")) {
            if (selected == "rk10_cfl" || selected == name) {
                active[count++] = entry;
            }
            continue;
        }
        bool const rkControl =
            name == "modal_p2" || name == "modal_p3" || name == "fct_simd_hllc_rk10";
        if ((selected == "rk10_cfl" && rkControl) || (selected == "ader" && comparison) ||
            (selected == "hllc" && comparison && !name.ends_with("_ader")) ||
            (selected == "simd" && matched) || selected == "all" || selected == name ||
            (selected == "refined" && refined) ||
            (selected == "base" && !refined && !intermediate && !fct && !boundary) ||
            (selected == "boundary" && (boundary || name == "fct_1_7")) ||
            (selected == "flux" && (control || fct) && !simd) ||
            (selected == "budget" && (intermediate || name == "nodal_q3_sensor"))) {
            active[count++] = entry;
        }
    }
    if (matchWidth && (selected != "equal_accuracy" || count != 2)) {
        throw std::invalid_argument("Select equal_accuracy and a supported modal width");
    }
    if (!count || repeats < 1) {
        throw std::invalid_argument("Unknown case or nonpositive repeat count");
    }
    // A stride coprime to the case count cycles through every position.
    size_t const stride = (count == 12 || count == 16) ? 5 : (count == 8 || count == 10 ? 3 : 1);
    for (int pass = 0; pass < repeats; ++pass) {
        for (size_t i = 0; i < count; ++i) {
            auto const &entry = active[(i + stride * pass) % count];
            entry.execute(entry.name);
        }
    }
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char **argv) {
    namespace po = hpx::program_options;
    po::options_description args("Tilted Sod comparison");
    args.add_options()("case", po::value<std::string>()->default_value("all"),
        "Method, base, refined, budget, flux, boundary, simd, hllc, ader, rk10_cfl, modal_cfl, "
        "equal_accuracy or "
        "all")("repeats", po::value<int>()->default_value(1), "Interleaved passes")("modal-width",
        po::value<int>()->default_value(0),
        "Restrict equal_accuracy to one modal width (0 runs all widths)");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=2097152"};
    params.desc_cmdline = args;
    return hpx::init(run, argc, argv, params);
}
