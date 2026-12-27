// Periodic Sod at a common end time. Pin the process externally, for example
// APEX_DISABLE=1 taskset -c 17 ./amr_benchmark --hpx:use-process-mask --repeats=5
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <numeric>
#include <stdexcept>
#include <string>
#include <valarray>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "options.hpp"
#include "util.hpp"

namespace {

using Reference = std::valarray<double>;
using Clock = std::chrono::steady_clock;

struct Sample {
    size_t cells = 0, peak = 0, steps = 0, fineSteps = 0, updates = 0, changes = 0;
    double seconds = 0, massChange = 0, energyChange = 0, densityL1 = 0;
};

Sample measure(double finalTime, Reference const& reference, auto const& visit, auto const& step) {
    struct Integrals {
        size_t cells = 0;
        long double mass = 0, energy = 0, error = 0;
    };
    auto const integrate = [&](bool compare) {
        Integrals sum;
        visit([&](int width, Box<2, int> const& box, auto const& state) {
            double const area = 1.0 / (width * width);
            sum.cells += box.volume();
            forEach(box, [&](auto const& x) {
                int const i = box.flatten(x);
                double const rho = state.getDensity()[0][i];
                sum.mass += area * rho;
                sum.energy += area * state.getEnergy()[0][i];
                if (compare) {
                    // Compare cell means on each leaf's support in the 128² reference.
                    int const j = (128 * x[0] + x[1]) * (128 / width);
                    double const mean = width == 128 ? reference[j] :
                                                       0.25 *
                            (reference[j] + reference[j + 1] + reference[j + 128] +
                                reference[j + 129]);
                    sum.error += area * std::abs(rho - mean);
                }
            });
        });
        return sum;
    };

    Sample result;
    auto const before = integrate(false);
    result.cells = result.peak = before.cells;
    auto const start = Clock::now();
    for (double t = 0; t < finalTime; ++result.steps) {
        t += step(t, result);
        result.peak = std::max(result.peak, result.cells);
    }
    result.seconds = std::chrono::duration<double>(Clock::now() - start).count();
    auto const after = integrate(reference.size() != 0);
    result.massChange = after.mass - before.mass;
    result.energyChange = after.energy - before.energy;
    result.densityL1 = after.error;
    return result;
}

template <int width>
Sample uniform(double finalTime, Reference& reference) {
    HyperSubgrid<double, 2, width, amr::Hydro::order, amr::Hydro::RK, EulerStateHLLC> grid;
    grid.initialize(initSodShockTube<double, 2>);
    grid.applyLimiter();
    auto const sample = measure(
        finalTime, reference,
        [&](auto const& inspect) { inspect(width, Box<2, int>(width), grid.state()); },
        [&](double time, Sample& sample) {
            sample.updates += sample.cells;
            return grid.advanceHydro(time, finalTime);
        });
    if constexpr (width == 128) {
        if (!reference.size()) {
            reference = grid.state().getDensity()[0];
        }
    }
    return sample;
}

// Keep only the synchronized density means from the warm-up, even when
// different tag decisions produce different final patches.
struct DensityPatch {
    amr::PatchBox<2> region;
    Reference means;
};

double difference(auto const& mesh, std::vector<DensityPatch> const& reference) {
    // Integrate |rho_sub - rho_sync| with each mean constant on its own cell.
    // Each pair of boxes intersects at the finer of their two resolutions.
    long double sum = 0;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& a = mesh.region(p);
        auto const& rho = mesh.state(p).getDensity()[0];
        for (auto const& [b, other] : reference) {
            int const level = std::max(a.level, b.level);
            auto const cover = [level](auto patch) {
                while (patch.level < level) {
                    patch.box = amr::refine(patch.box);
                    ++patch.level;
                }
                return patch.box;
            };
            int const width = mesh.baseWidth() << level;
            double const area = 1.0 / (width * width);
            forEach(intersection(cover(a), cover(b)), [&](auto x) {
                auto const index = [&](auto const& patch) {
                    int const shift = level - patch.level;
                    return patch.box.flatten({x[0] >> shift, x[1] >> shift});
                };
                sum += area * std::abs(rho[index(a)] - other[index(b)]);
            });
        }
    }
    return sum;
}

struct Case {
    int width, levels;
    bool fixed;
};

template <typename Mesh = amr::Hydro>
Sample patches(double finalTime, Reference const& uniform128, Case test, amr::TimeStepping method,
    std::vector<DensityPatch>* synchronized = nullptr) {
    Mesh mesh(test.width, test.levels);
    if (!test.levels) {
        mesh.reset({{0, {{0, 0}, {32, 64}}}, {0, {{32, 0}, {64, 24}}}, {0, {{32, 24}, {64, 64}}}});
    }
    mesh.initialize(initSodShockTube<double, 2>);
    if (synchronized) {
        // The timing comparison starts with identical, fully initialized meshes.
        for (int level = 0; level < test.levels; ++level) {
            if (!mesh.adapt(0.08)) {
                break;
            }
        }
    }
    auto const visit = [&](auto const& inspect) {
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& region = mesh.region(p);
            inspect(test.width << region.level, region.box, mesh.state(p));
        }
    };
    auto sample = measure(finalTime, uniform128, visit, [&](double time, Sample& s) {
        // Regrid every four finest-level steps. The original uniform comparison
        // also charges AMR for the initial adaptation at step zero.
        if (!test.fixed && (!synchronized || s.steps) && s.fineSteps % 4 == 0 && mesh.adapt(0.08)) {
            ++s.changes;
            s.cells = mesh.cells();
        }
        double const dt = mesh.advance(time, finalTime, method);
        s.fineSteps += mesh.lastFineSteps();
        s.updates += mesh.lastCellUpdates();
        return dt;
    });
    if (synchronized) {
        if (synchronized->empty()) {
            for (size_t p = 0; p < mesh.size(); ++p) {
                synchronized->push_back({mesh.region(p), mesh.state(p).getDensity()[0]});
            }
        } else {
            sample.densityL1 = difference(mesh, *synchronized);
        }
    }
    return sample;
}

template <size_t N>
void benchmark(int repeats, double finalTime, std::array<char const*, N> names,
    auto const& measureMethod, Case const* comparison = nullptr) {
    std::array<std::vector<Sample>, N> samples;
    // Warm each method once. Rotate the starting method on each measured pass.
    for (int pass = 0; pass <= repeats; ++pass) {
        for (size_t j = 0; j < N; ++j) {
            auto const i = (pass + j) % N;
            auto const sample = measureMethod(i);
            if (pass) {
                samples[i].push_back(sample);
            }
        }
    }
    for (size_t i = 0; i < N; ++i) {
        auto& runs = samples[i];
        std::ranges::sort(runs, {}, &Sample::seconds);
        auto const& s = runs[repeats / 2];
        double const median = std::midpoint(s.seconds, runs[(repeats - 1) / 2].seconds);
        if (comparison) {
            std::printf("%s,%d,%d,%zu,", comparison->fixed ? "fixed" : "adaptive",
                comparison->width, comparison->levels, s.fineSteps);
        }
        std::printf("%s,%.17g,%d,%zu,%zu,%zu,%zu,%zu,%.9g,%.5f,%.10g,%.10g,%.10g\n", names[i],
            finalTime, repeats, s.steps, s.cells, s.peak, s.updates, s.changes, median,
            1e9 * median / s.updates, s.massChange, s.energyChange, s.densityL1);
    }
}

void runBenchmarks(hpx::program_options::variables_map const& options) {
    globalOptions.hydro.reconstruction = options["reconstruction"].as<std::string>();
    globalOptions.hydro.checkReconstruction();
    int const repeats = options["repeats"].as<int>();
    double const finalTime = options["final-time"].as<double>();
    if (repeats <= 0 || !(finalTime > 0 && std::isfinite(finalTime))) {
        throw std::invalid_argument("Expected positive repeats and a finite positive final time");
    }
    constexpr auto columns = "method,final_time,repeats,steps,final_cells,peak_cells,cell_updates,"
                             "layout_changes,median_s,ns_per_cell_update,mass_change,energy_change";
    using enum amr::TimeStepping;
    auto const& integrator = options["integrator"].as<std::string>();
    if (integrator != "rk" && integrator != "ader") {
        throw std::invalid_argument("Expected --integrator=rk or --integrator=ader");
    }
    if (options.count("compare-subcycling")) {
        auto compare = &patches<amr::Hydro>;
        if (integrator == "ader") {
            compare = &patches<amr::AderHydro>;
        }
        int const width = options.count("gridLength") ? options["gridLength"].as<int>() : 64;
        int const depth = options.count("amr-levels") ? options["amr-levels"].as<int>() : 0;
        if (options.count("amr-levels") && depth != 1 && depth != 2) {
            throw std::invalid_argument("Choose --amr-levels=1 or 2, or omit to compare both");
        }
        std::printf("layout,base_width,levels,fine_steps,%s,density_l1_vs_synchronized\n", columns);
        for (int levels : {1, 2}) {
            if (depth && depth != levels) {
                continue;
            }
            Case const test{width, levels, options.count("fixed-layout") != 0};
            std::vector<DensityPatch> reference;
            benchmark(
                repeats, finalTime, std::array{"synchronized", "subcycle"},
                [&](size_t i) {
                    return compare(
                        finalTime, {}, test, i == 0 ? synchronized : subcycle, &reference);
                },
                &test);
        }
    } else {
        if (integrator == "ader" || options.count("fixed-layout") || options.count("gridLength") ||
            options.count("amr-levels")) {
            throw std::invalid_argument("AMR benchmark options require --compare-subcycling");
        }
        std::printf("%s,density_l1_vs_uniform128\n", columns);
        Reference reference;
        benchmark(repeats, finalTime, std::array{"uniform128", "uniform64", "patch64", "amr64_128"},
            [&](size_t i) {
                return i == 0 ? uniform<128>(finalTime, reference) :
                    i == 1    ? uniform<64>(finalTime, reference) :
                                patches(finalTime, reference, {64, i == 3, i == 2}, synchronized);
            });
    }
}

int run(hpx::program_options::variables_map& options) {
    try {
        enableFPE();
        runBenchmarks(options);
    } catch (std::exception const& e) {
        std::fprintf(stderr, "amr_benchmark: %s\n", e.what());
        hpx::local::finalize();
        return 1;
    }
    return hpx::local::finalize();
}

}    // namespace

int main(int argc, char* argv[]) {
    using namespace hpx::program_options;
    options_description options("Periodic Sod AMR benchmark");
    options.add_options()(
        "repeats", value<int>()->default_value(5), "Measured passes after one warm-up")(
        "final-time", value<double>()->default_value(0.012), "Common physical end time")(
        "compare-subcycling", "Compare synchronized and 2:1 subcycled AMR at matched depths")(
        "reconstruction", value<std::string>()->default_value("modal"), "modal or weno")(
        "integrator", value<std::string>()->default_value("rk"),
        "rk or ader (ader requires --compare-subcycling)")(
        "fixed-layout", "Freeze the initial refinement in the subcycling comparison")("gridLength",
        value<int>(), "Base width in the subcycling comparison (default 64)")("amr-levels",
        value<int>(), "Refinement depth in the subcycling comparison (default both 1 and 2)");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
