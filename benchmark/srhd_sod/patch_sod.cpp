// Periodic SRHD Sod on adaptive patches. Write each active x polynomial once.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "dg/dg_tables.hpp"
#include "srhd_problems.hpp"
#include "srhd_state.hpp"
#include "util.hpp"

namespace {

#ifdef USE_HLLC
using Mesh = amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC>;
constexpr char label[] = "hllc";
#else
using Mesh = amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLL>;
constexpr char label[] = "hll";
#endif

double writeProfile(Mesh const& mesh, int width) {
    static_assert(Mesh::order == 3);
    struct Column {
        std::array<double, 9> modes{};
        int span = 0;
        int height = 0;
    };
    std::vector<Column> columns(width);
    double transverse = 0;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const& [level, box] = mesh.region(p);
        auto const& state = mesh.state(p);
        int const span = 1 << (mesh.maxLevel() - level);
        forEach(box, [&](auto const& x) {
            auto& col = columns[span * x[0]];
            if (col.span && col.span != span) {
                throw std::runtime_error("Refinement varies across the tube");
            }
            col.span = span;
            auto const i = box.flatten(x);
            int index = 0;
            for (int f = 0; f < 4; ++f) {
                for (int m = 0; m < kModeSize<2, Mesh::order>; ++m) {
                    bool const keep = f != 1 && dg_detail::gradedPowers<2, Mesh::order>[m][1] == 0;
                    double const value = state[f][m][i];
                    if (keep && col.height == 0) {
                        col.modes[index] = value;
                    }
                    double const diff = std::abs(value - (keep ? col.modes[index++] : 0));
                    if (!(diff < 1e-11)) {
                        throw std::runtime_error("Nonplanar SRHD Sod profile");
                    }
                    transverse = std::max(transverse, diff);
                }
            }
            col.height += span;
        });
    }
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(std::string(label) + "_" + std::to_string(width) + ".csv");
    out << "i,span,S0,S1,S2,D0,D1,D2,e0,e1,e2\n" << std::setprecision(17);
    for (int i = 0; i < width; i += columns[i].span) {
        auto const& col = columns[i];
        if (col.height != width) {
            throw std::runtime_error("Incomplete AMR column");
        }
        out << i << ',' << col.span;
        for (double const value : col.modes) {
            out << ',' << value;
        }
        out << '\n';
    }
    out.close();
    return transverse;
}

void runTube(int width) {
    using Clock = std::chrono::steady_clock;
    using Seconds = std::chrono::duration<double>;
    auto const start = Clock::now();
    // The four-cell default plus its buffer would cover the full 32² base at t=0.
    int const base = width / 2;
    Mesh mesh(base, 1, amr::LayoutMode::patch, 2);
    mesh.initialize(problems::srhdSod);
    auto const initial = mesh.totals();
    auto const& options = getOptions().amr;
    if (!mesh.adapt(options.threshold)) {
        throw std::runtime_error("Missing initial refinement");
    }
    constexpr double end = 0.125;
    int steps = 0, changes = 0, mixed = 0;
    size_t updates = 0;
    double time = 0;
    auto const beginAdvance = Clock::now();
    while (time < end) {
        auto const cells = mesh.cells();
        mixed += cells > size_t(base * base) && cells < size_t(width * width);
        double const dt = mesh.advance(time, end);
        time = Mesh::Grid::stepEndTime(time, dt, end);
        updates += mesh.lastCellUpdates();
        ++steps;
        if (steps % options.regridInterval == 0) {
            changes += mesh.adapt(options.threshold);
        }
    }
    auto const endAdvance = Clock::now();
    auto const final = mesh.totals();
    double drift = 0;
    for (int f = 0; f < 4; ++f) {
        drift = std::max(drift, std::abs(initial[f] - final[f]));
    }
    double const transverse = writeProfile(mesh, width);
    if (!(drift < 1e-10 && time == end && mixed > 0 && changes > 0 &&
            Mesh::State::adiabaticIndex() == 5. / 3)) {
        throw std::runtime_error("Failed conservation, time, refinement or gamma check");
    }
    double const wall = Seconds(Clock::now() - start).count();
    double const advance = Seconds(endAdvance - beginAdvance).count();
    std::printf("%s N=%d base=%d steps=%d changes=%d mixed_steps=%d patches=%zu cells=%zu "
                "updates=%zu drift=%.3e transverse=%.3e wall_s=%.9f advance_s=%.9f\n",
        label, width, base, steps, changes, mixed, mesh.size(), mesh.cells(), updates, drift,
        transverse, wall, advance);
    std::fflush(stdout);
}

}    // namespace

int hpx_main(int, char**) {
    enableFPE();
    for (int width : {64, 128, 256}) {
        runTube(width);
    }
    return hpx::local::finalize();
}

int main(int argc, char** argv) {
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
