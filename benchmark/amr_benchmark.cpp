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
#include <valarray>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "util.hpp"

namespace {

using Reference = std::valarray<double>;
using Clock = std::chrono::steady_clock;

struct Sample {
    size_t cells = 0, peak = 0, steps = 0, updates = 0, changes = 0;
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
        result.updates += result.cells;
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
        [&](double time, Sample&) { return grid.advanceHydro(time, finalTime); });
    if constexpr (width == 128) {
        if (!reference.size()) {
            reference = grid.state().getDensity()[0];
        }
    }
    return sample;
}

Sample patches(double finalTime, Reference const& reference, bool adaptive) {
    amr::Hydro mesh(64, adaptive ? 1 : 0);
    if (!adaptive) {
        mesh.reset({{0, {{0, 0}, {32, 64}}}, {0, {{32, 0}, {64, 24}}}, {0, {{32, 24}, {64, 64}}}});
    }
    mesh.initialize(initSodShockTube<double, 2>);
    auto const visit = [&](auto const& inspect) {
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto const& region = mesh.region(p);
            inspect(64 << region.level, region.box, mesh.state(p));
        }
    };
    return measure(finalTime, reference, visit, [&](double time, Sample& sample) {
        // Charge the initial adaptation and all subsequent layout changes to AMR.
        if (adaptive && sample.steps % 4 == 0 && mesh.adapt(0.08)) {
            ++sample.changes;
            sample.cells = mesh.cells();
        }
        return mesh.advance(time, finalTime);
    });
}

void benchmark(int repeats, double finalTime) {
    if (repeats <= 0 || !(finalTime > 0 && std::isfinite(finalTime))) {
        throw std::invalid_argument("Expected positive repeats and a finite positive final time");
    }
    constexpr std::array names{"uniform128", "uniform64", "patch64", "amr64_128"};
    std::array<std::vector<Sample>, names.size()> samples;
    Reference reference;
    // Warm each method once, saving only the final 128² density means. Rotate
    // the starting method on each timed pass to distribute ordering effects.
    for (int pass = 0; pass <= repeats; ++pass) {
        for (size_t j = 0; j < names.size(); ++j) {
            auto const i = (pass + j) % names.size();
            auto const sample = i == 0 ? uniform<128>(finalTime, reference) :
                i == 1                 ? uniform<64>(finalTime, reference) :
                                         patches(finalTime, reference, i == 3);
            if (pass) {
                samples[i].push_back(sample);
            }
        }
    }
    std::puts("method,final_time,repeats,steps,final_cells,peak_cells,cell_updates,layout_changes,"
              "median_s,ns_per_cell_update,mass_change,energy_change,density_l1_vs_uniform128");
    for (size_t i = 0; i < names.size(); ++i) {
        auto& runs = samples[i];
        std::ranges::sort(runs, {}, &Sample::seconds);
        auto const& s = runs[repeats / 2];
        double const median = std::midpoint(s.seconds, runs[(repeats - 1) / 2].seconds);
        std::printf("%s,%.17g,%d,%zu,%zu,%zu,%zu,%zu,%.9g,%.5f,%.10g,%.10g,%.10g\n", names[i],
            finalTime, repeats, s.steps, s.cells, s.peak, s.updates, s.changes, median,
            1e9 * median / s.updates, s.massChange, s.energyChange, s.densityL1);
    }
}

int run(hpx::program_options::variables_map& options) {
    try {
        enableFPE();
        benchmark(options["repeats"].as<int>(), options["final-time"].as<double>());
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
        "final-time", value<double>()->default_value(0.012), "Common physical end time");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
