// Native three-dimensional solver leaves, sampled at synchronized output times.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_mhd.hpp"
#include "amr_slice.hpp"
#include "hydro_problems.hpp"
#include "mhd_problems.hpp"

namespace {
using Gas = amr::Hydro3D;
using Wave = amr::MHD<3, 3>;

// A circular wave has constant density and total energy. Move a high-resolution
// band with the exact positive transverse crest, using the native CT remap.
bool refine(Wave &grid, double time) {
    int const n = grid.baseWidth();
    std::vector<std::vector<amr::PointD<3>>> tags(1);
    for (int i = 0; i < n; i += 2)
        for (int j = 0; j < n; j += 2)
            for (int k = 0; k < n; k += 2) {
                double const cycles = double(i + j + k + 3) / n - std::numbers::sqrt3 * time;
                if (std::abs(std::remainder(cycles - .25, 1.)) < .15)
                    tags[0].push_back({i, j, k});
            }
    return grid.regrid(amr::makeLayout<3>(n, std::move(tags), amr::LayoutMode::octree, 2));
}

template <class Mesh>
void run(int n, int frames, double end, int levels) {
    constexpr bool wave = std::is_same_v<Mesh, Wave>;
    auto &opt = globalOptions.amr;
    opt.parallel = false;
    opt.layout = "octree";
    opt.blockSize = 2;
    opt.levels = levels;
    opt.ratio = 2;
    opt.threshold = .24;
    Mesh grid(n, levels, amr::LayoutMode::octree, 2);
    int const width = n * amr::refinementPower(levels);
    if constexpr (wave) {
        grid.initialize([](auto const &x) { return mhd::alfvenWave3D(x); }, [](auto const &x) { return mhd::alfvenPotential(x); },
            mhd::alfvenBackground<3>);
        refine(grid, 0);
    } else {
        for (int level = 0; level <= levels; ++level) {
            int const resolution = n * amr::refinementPower(level);
            grid.initialize([=](auto const &x) { return problems::sedov3D(x, resolution); });
            if (level < levels && !grid.adapt(opt.threshold))
                throw std::runtime_error("Initial deposit was not refined");
        }
    }
    movie::Slice slice(width);
    auto const start = grid.totals();
    double t = 0;
    int step = 0, changes = 0;
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open("log.csv");
    out << "time,step,width,leaves,changes,mass,energy,divB,jump,coarse,fine\n" << std::setprecision(17);
    for (int f = 0; f <= frames; ++f) {
        double const target = end * f / frames;
        while (t < target) {
            double const dt = grid.advance(t, target);
            if (!(dt > 0 && dt <= target - t + 1.e-14))
                throw std::runtime_error("Invalid synchronized timestep");
            t = t + dt >= target - 1.e-15 ? target : t + dt;
            if (++step % 4 == 0) {
                if constexpr (wave) changes += refine(grid, t);
                else changes += grid.adapt(opt.threshold);
            }
        }
        auto const total = grid.totals();
        if (std::abs(total[3] - start[3]) > 1.e-9 || std::abs(total[4] - start[4]) > 1.e-8)
            throw std::runtime_error("Conservation failure");
        double div = 0, jump = 0;
        if constexpr (wave) {
            div = grid.maxMagneticDivergence();
            jump = grid.maxNormalJump();
        }
        auto const counts = slice.write(grid, .5, t, std::to_string(f) + ".bin",
            [](auto const &u, std::size_t c) {
                if constexpr (wave)
                    return std::array{u[7][0][c], u[6][0][c], u[5][0][c]};
                else
                    return std::array{u[3][0][c], u[4][0][c]};
            });
        out << t << ',' << step << ',' << width << ',' << grid.cells() << ',' << changes << ','
            << total[3] << ',' << total[4] << ',' << div << ',' << jump << ',' << counts.front() << ','
            << counts.back() << '\n' << std::flush;
    }
}
}

int main(int argc, char **argv) try {
    if (argc != 6) throw std::invalid_argument("case base levels intervals end");
    std::string const name = argv[1];
    int const n = std::stoi(argv[2]), levels = std::stoi(argv[3]), frames = std::stoi(argv[4]);
    double const end = std::stod(argv[5]);
    if (n < 8 || n % 4 || levels < 1 || levels > 2 || frames < 1 || !(end > 0 && end <= 1))
        throw std::invalid_argument("Invalid dimensions or time");
    if (name == "alfven" && levels == 1) {
        globalOptions.hydro.gamma = 5. / 3;
        globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
        globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
        run<Wave>(n, frames, end, levels);
    } else if (name == "sedov") {
        run<Gas>(n, frames, end, levels);
    } else throw std::invalid_argument("Expected sedov or alfven (one level)");
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
