// Planar periodic DG2 counterparts of the gallery's uniform 3D MHD cases.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <optional>
#include <stdexcept>
#include <string>

#include "amr_mhd.hpp"
#include "amr_regrid.hpp"
#include "amr_slice.hpp"
#include "mhd_measurements.hpp"
#include "mhd_problems.hpp"

namespace tests = mhd::literature;
using Mesh = amr::MHD<2, 2>;

int main(int argc, char **argv) try {
    bool const hll = argc == 8 && std::string(argv[7]) == "hll";
    if (argc != 7 && !hll)
        throw std::invalid_argument("Usage: mhd_amr CASE WIDTH LEVELS THRESHOLD END SAMPLES [hll]");
    std::string const name = argv[1];
    if (name != "mhd_blast" && name != "mhd_rotor" && name != "current_sheet" && name != "orszag_tang")
        throw std::invalid_argument("Expected mhd_blast, mhd_rotor, current_sheet or orszag_tang");
    std::optional<tests::Case> problem;
    if (name != "orszag_tang")
        problem = tests::identify(name);
    int const width = std::stoi(argv[2]), levels = std::stoi(argv[3]), samples = std::stoi(argv[6]);
    double const threshold = std::stod(argv[4]), end = std::stod(argv[5]);
    if (width < 4 || (problem == tests::Case::sheet && width % 4))
        throw std::invalid_argument("MHD requires width >= 4 and a multiple of 4 for sheets");
    if (samples < 2 || !(threshold > 0 && std::isfinite(threshold)) || !(end > 0 && std::isfinite(end)))
        throw std::invalid_argument("Use positive threshold and end time and at least two samples");
    globalOptions.hydro.gamma = problem == tests::Case::rotor ? 1.4 : 5. / 3;
    globalOptions.hydro.mhdSolver = hll ? RiemannSolver::hll : RiemannSolver::hlld;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    auto &opt = globalOptions.amr;
    opt.parallel = false;
    opt.layout = "octree";
    opt.blockSize = 2;
    opt.levels = levels;
    opt.threshold = threshold;
    opt.ratio = 2;
    Mesh grid(width, levels, amr::LayoutMode::octree, opt.blockSize);
    if (problem) {
        grid.initialize([&](auto const &x) { return tests::initial(*problem, x); },
            [&](auto const &x) { return tests::potential(*problem, x); }, tests::background(*problem), true);
    } else {
        grid.initialize(mhd::orszagTang, mhd::orszagTangPotential, {}, true);
    }
    double time = 0, regridError = 0;
    int changes = 0;
    tests::RegridState before, after;
    auto const adapt = [&]() {
        if (!levels)
            return false;
        tests::RegridState old;
        auto const sample = [&]() { old = tests::RegridState::sample(grid); };
        // The published current-sheet tags stay on the original sheet locations.
        bool const changed = problem ? tests::refine(grid, *problem, time, threshold, sample) :
                                       grid.adapt(threshold, sample);
        if (changed) {
            auto const now = tests::RegridState::sample(grid);
            before.record(old);
            after.record(now);
            regridError = std::max(regridError, std::abs(old.energy - now.energy));
            ++changes;
        }
        return changed;
    };
    for (int l = 0; l < levels && adapt(); ++l) {}
    amr::RegridSchedule regrid(opt, grid);
    int const n = width * amr::refinementPower(levels);
    movie::Slice slice(n);
    auto const start = grid.totals();
    std::string const prefix = name + "_amr";
    std::ofstream log;
    log.exceptions(std::ios::failbit | std::ios::badbit);
    log.open(prefix + ".csv");
    log << "frame,step,time,n,patches,cells,changes,mass,energy,dm,de";
    for (int l = 0; l <= levels; ++l)
        log << ",level" << l;
    log << ",min_p,divB_modal_max,Bn_jump_max,regrid_energy_error_max,by_unit,flux\n" << std::setprecision(17);
    std::size_t step = 0;
    double startMagnetic = 0;
    auto const report = [&]() {
        if (problem) {
            auto const measurement = tests::measure(grid, *problem, time);
            if (time == 0)
                startMagnetic = measurement.magnetic;
            tests::report(*problem, time, measurement, startMagnetic);
        }
    };
    report();
    for (int frame = 0; frame < samples; ++frame) {
        double const target = frame == samples - 1 ? end : end * frame / (samples - 1);
        while (time < target) {
            bool const sheet = problem == tests::Case::sheet && time < 10;
            double const stop = sheet ? std::min(target, std::floor(time) + 1.) : target;
            // All four selected benchmarks have unit length.
            double const remaining = stop - time;
            double const dt = problem ? grid.advance(0, remaining) : grid.advance(time, stop);
            double const next = dt == remaining ? stop : time + dt;
            if (!(time < next && next <= stop))
                throw std::runtime_error("Invalid MHD synchronization time");
            time = next;
            ++step;
            if (regrid.due(step) && adapt())
                regrid = {opt, grid, step};
            if (sheet && time == std::floor(time) && time < end)
                report();
        }
        auto const total = grid.totals();
        for (int f = 0; f < Mesh::State::kPsi; ++f)
            if (!(std::abs(total[f] - start[f]) <= 1.e-10 * std::max(1., std::abs(start[f]))))
                throw std::runtime_error("MHD conservation failed for " + Mesh::State::getFieldNames()[f]);
        auto const diag = tests::RegridState::sample(grid);
        if (!(diag.minPressure > 0 && std::isfinite(diag.divergence) && std::isfinite(diag.normal)))
            throw std::runtime_error("Invalid pressure or magnetic diagnostic");
        auto const path = prefix + "." + std::to_string(frame) + ".xy.bin";
        auto const counts = slice.write(grid, 0., time, path, [](auto const &fields, std::size_t c) {
            Mesh::State u;
            for (int f = 0; f < Mesh::State::fieldCount(); ++f)
                u[f] = fields[f][0][c];
            if (!(u.getDensity() > 0 && u.getPressure() > 0))
                throw std::runtime_error("Nonphysical MHD cell mean");
            return std::array<double, 3>{
                u.getPressure(), u[6] / tests::fieldUnit, u[5] / tests::fieldUnit};
        });
        log << frame << ',' << step << ',' << time << ',' << n << ',' << grid.size() << ','
            << grid.cells() << ',' << changes << ',' << total[3] << ',' << total[4] << ','
            << total[3] - start[3] << ',' << total[4] - start[4];
        for (auto count : counts)
            log << ',' << count;
        log << ',' << diag.minPressure << ',' << diag.divergence << ',' << diag.normal << ','
            << regridError << ',' << tests::fieldUnit << ',' << (hll ? "HLL" : "HLLD") << '\n' << std::flush;
    }
    log.close();
    report();
    if (changes)
        std::printf("regrid_before_divB=%.10g regrid_after_divB=%.10g "
                    "regrid_before_Bn_jump=%.10g regrid_after_Bn_jump=%.10g "
                    "regrid_before_min_p=%.10g regrid_after_min_p=%.10g "
                    "regrid_energy_error_max=%.10g\n", before.divergence, after.divergence,
            before.normal, after.normal, before.minPressure, after.minPressure, regridError);
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
