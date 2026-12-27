// Record mean velocity, resolution and one row of diagnostics per Gresho frame.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#include "amr_hydro.hpp"
#include "amr_regrid.hpp"
#include "amr_slice.hpp"
#include "hydro_problems.hpp"

int main(int argc, char **argv) try {
    if (argc != 6)
        throw std::invalid_argument("Usage: gresho_amr BASE LEVELS THRESHOLD END SAMPLES");
    int const width = std::stoi(argv[1]), levels = std::stoi(argv[2]), samples = std::stoi(argv[5]);
    double const threshold = std::stod(argv[3]), end = std::stod(argv[4]);
    if (width < 8 || width > 128 || width % 2 || levels < 1 || levels > 3 ||
        samples < 2 || !(threshold > 0 && std::isfinite(threshold)) || !(end > 0 && std::isfinite(end)))
        throw std::invalid_argument("Invalid Gresho grid, indicator or time sampling");
    auto &opt = globalOptions.amr;
    opt.parallel = false;
    opt.layout = "octree";
    opt.blockSize = 2;
    opt.threshold = threshold;
    opt.levels = levels;
    opt.ratio = 2;
    using Mesh = amr::Hydro;
    Mesh grid(width, levels, amr::LayoutMode::octree, opt.blockSize);
    grid.initialize(problems::gresho);
    int changes = 0;
    while (changes < levels && grid.adapt(threshold))
        ++changes;
    auto const initial = grid.totals();
    amr::RegridSchedule regrid(opt, grid);
    int const n = width * amr::refinementPower(levels);
    movie::Slice slice(n);
    std::ofstream log;
    log.exceptions(std::ios::failbit | std::ios::badbit);
    log.open("gresho_amr.csv");
    log << "frame,step,time,n,patches,cells,changes,mass,energy,dm,de";
    for (int l = 0; l <= levels; ++l)
        log << ",level" << l;
    log << '\n' << std::setprecision(17);
    double time = 0;
    std::size_t step = 0;
    for (int frame = 0; frame < samples; ++frame) {
        double const target = frame == samples - 1 ? end : end * frame / (samples - 1);
        while (time < target) {
            double const dt = grid.advance(time, target);
            double const next = Mesh::Grid::stepEndTime(time, dt, target);
            if (!(time < next && next <= target))
                throw std::runtime_error("Invalid synchronized step");
            time = next;
            if (regrid.due(++step) && grid.adapt(threshold)) {
                ++changes;
                regrid = {opt, grid, step};
            }
        }
        auto const total = grid.totals();
        for (std::size_t f = 0; f < total.size(); ++f)
            if (!(std::abs(total[f] - initial[f]) <= 1.e-10 * std::max(1., std::abs(initial[f]))))
                throw std::runtime_error("Gresho periodic conservation check failed");
        auto const counts = slice.write(grid, 0., time, "gresho_amr." + std::to_string(frame) + ".xy.bin",
            [](auto const &u, std::size_t c) {
                double const rho = u[2][0][c];
                if (!(rho > 0 && std::isfinite(rho)))
                    throw std::runtime_error("Nonphysical leaf density");
                return std::array<double, 2>{u[0][0][c] / rho, u[1][0][c] / rho};
            });
        log << frame << ',' << step << ',' << time << ',' << n << ',' << grid.size() << ','
            << grid.cells() << ',' << changes << ',' << total[2] << ',' << total[3] << ','
            << total[2] - initial[2] << ',' << total[3] - initial[3];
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
