// Periodic Kelvin–Helmholtz from volume_hydro.hpp, evolved on the octree DG mesh.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>

#include "amr_hydro.hpp"
#include "amr_regrid.hpp"
#include "amr_slice.hpp"
#include "literature_hydro.hpp"

int main(int argc, char **argv) try {
    if (argc != 6)
        throw std::invalid_argument("Usage: kh_amr WIDTH LEVELS THRESHOLD END SAMPLES");
    int const width = std::stoi(argv[1]), levels = std::stoi(argv[2]), samples = std::stoi(argv[5]);
    double const threshold = std::stod(argv[3]), end = std::stod(argv[4]);
    if (samples < 2 || !(threshold > 0 && std::isfinite(threshold)) || !(end > 0 && std::isfinite(end)))
        throw std::invalid_argument("Use positive threshold and end time and at least two samples");
    auto &opt = globalOptions.amr;
    opt.parallel = false;
    opt.layout = "octree";
    opt.blockSize = 2;
    opt.levels = levels;
    opt.threshold = threshold;
    opt.ratio = 2;
    using Mesh = amr::Hydro3D;
    Mesh grid(width, levels, amr::LayoutMode::octree, opt.blockSize);
    auto const initial = [](std::array<double, 3> const &x) {
        return problems::kelvinHelmholtzProfile({x[0], x[1]}, [&](double rho, double vx, double vy, double p) {
            return problems::literature_hydro::gas<Mesh::State>(
                rho, vx, vy * std::cos(2 * std::numbers::pi * x[2]), p);
        });
    };
    grid.initialize(initial);
    int changes = 0;
    // Project the analytic initial condition directly at the selected leaf widths.
    while (changes < levels && grid.adapt(threshold)) {
        ++changes;
        grid.initialize(initial);
    }
    amr::RegridSchedule regrid(opt, grid);
    int const n = width * amr::refinementPower(levels);
    movie::Slice slice(n);
    auto const start = grid.totals();
    std::ofstream log;
    log.exceptions(std::ios::failbit | std::ios::badbit);
    log.open("kh_amr.csv");
    log << "frame,step,time,n,patches,cells,changes,mass,energy,dm,de";
    for (int l = 0; l <= levels; ++l)
        log << ",level" << l;
    log << '\n' << std::setprecision(17);
    std::size_t step = 0;
    double time = 0;
    for (int frame = 0; frame < samples; ++frame) {
        double const target = frame == samples - 1 ? end : end * frame / (samples - 1);
        while (time < target) {
            double const dt = grid.advance(time, target);
            double const next = Mesh::Grid::stepEndTime(time, dt, target);
            if (!(time < next && next <= target))
                throw std::runtime_error("Invalid synchronized step");
            time = next;
            ++step;
            if (regrid.due(step) && grid.adapt(threshold)) {
                ++changes;
                regrid = {opt, grid, step};
            }
        }
        auto const total = grid.totals();
        for (std::size_t f = 0; f < total.size(); ++f)
            if (!(std::abs(total[f] - start[f]) <= 1.e-10 * std::max(1., std::abs(start[f]))))
                throw std::runtime_error("Periodic AMR conservation check failed");
        auto const counts = slice.write(grid, .5125, time, "kh_amr." + std::to_string(frame) + ".xy.bin",
            [](auto const &u, std::size_t c) {
                double const rho = u[3][0][c];
                if (!(rho > 0))
                    throw std::runtime_error("Nonpositive leaf density");
                return std::array<double, 2>{rho, u[1][0][c] / rho};
            });
        log << frame << ',' << step << ',' << time << ',' << n << ',' << grid.size() << ','
            << grid.cells() << ',' << changes << ',' << total[3] << ',' << total[4] << ','
            << total[3] - start[3] << ',' << total[4] - start[4];
        for (auto count : counts)
            log << ',' << count;
        log << '\n' << std::flush;
    }
    log.close();
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
