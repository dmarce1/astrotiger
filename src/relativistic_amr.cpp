#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "amr_console.hpp"
#include "fo_ccz4_wave.hpp"
#include "relativistic_star_amr.hpp"

namespace {

namespace dist = amr::distributed;
namespace po = hpx::program_options;
using namespace amr::relativistic;

struct Run {
    Mesh mesh;
    double end, cfl, perturb;
    int interval;
};

template <class Model>
void report(Grid<3, Model> &grid, Run const &run, double t, int steps) {
    // Only two small diagnostic packets per worker per run.
    enum { mass, floor, ham, mom, divB, density, lapse, centers, theta, bytes, packets, field, cleaning, count };
    std::array<double, count> a{};
    double const mid = run.mesh.length * 0.5;
    grid.inspect([&](auto x, auto const &u, double w, int level, auto const &du, double div) {
        auto const &g = u.geometry;
        double const h = run.mesh.length / (run.mesh.width << level);
        bool const center = std::all_of(x.begin(), x.end(), [&](double z) { return std::abs(z - mid) < 0.75 * h; });
        if (center) {
            a[lapse] += std::exp(g[fo_ccz4::logAlpha]);
            ++a[centers];
        }
        fo_ccz4::Constraints c;
        if constexpr (std::is_same_v<Model, Vacuum>) {
            c = fo_ccz4::constraints(g, du);
        } else {
            typename Model::Point const gas(g, u.fluid, tov::gamma);
            a[mass] += w * u.fluid[valencia::mass];
            c = constraints(g, du, gas);
            if (center) a[density] += gas.primitive.rho;
            if constexpr (std::is_same_v<Model, grmhd::Coupled>) {
                a[cleaning] += w * gas.primitive.cleaning * gas.primitive.cleaning;
                div /= gas.volume;
                a[divB] += w * div * div;
                for (int d = 0; d < 3; ++d)
                    a[field] += w * gas.lowerMagnetic[d] * gas.primitive.magnetic[d];
            }
        }
        a[ham] += w * c.hamiltonian * c.hamiltonian;
        for (double v : c.momentum) a[mom] += w * v * v;
        a[theta] += w * g[fo_ccz4::theta] * g[fo_ccz4::theta];
    });
    a[bytes] = grid.bytes();
    a[packets] = grid.packets();
    a[floor] = grid.floorMass();
    if (dist::sites() > 1) {
        auto const in = dist::gatherRows({a.begin(), a.end()});
        if (dist::rank()) return;
        for (std::size_t r = 1; r < in.size(); ++r)
            for (int i = 0; i < count; ++i) a[i] += in[r].at(i);
    }
    double const v = run.mesh.length * run.mesh.length * run.mesh.length;
    double const n = std::max(a[centers], 1.);
    std::printf("step=%d t=%.12g cells=%zu changes=%zu mass=%.16g floor_mass=%.9g "
                "rho_center=%.12g lapse_center=%.12g H_l2=%.9g M_l2=%.9g theta_l2=%.9g "
                "divB_l2=%.9g B_rms=%.9g cleaning_l2=%.9g halo_bytes=%.0f packets=%.0f\n",
        steps, t, grid.cells(), grid.changes(), a[mass], a[floor], a[density] / n, a[lapse] / n,
        std::sqrt(a[ham] / v), std::sqrt(a[mom] / v), std::sqrt(a[theta] / v),
        std::sqrt(a[divB] / v), std::sqrt(a[field] / v), std::sqrt(a[cleaning] / v), a[bytes], a[packets]);
}

template <class Model>
void evolve(Grid<3, Model> &grid, Run const &run, auto const &tag) {
    report(grid, run, 0, 0);
    double t = 0;
    int steps = 0;
    while (t < run.end) {
        double const dt = std::min(grid.timestep(run.cfl), run.end - t);
        if (!(t + dt > t)) throw std::runtime_error("AMR time step underflow");
        grid.step(dt);
        t += dt;
        ++steps;
        if (run.interval && steps % run.interval == 0 && t < run.end) grid.regrid(tag);
    }
    report(grid, run, t, steps);
}

template <class Model>
void stellar(Run const &run, std::optional<double> omega = {}) {
    Star<Model> const star(run.mesh.length, omega);
    Grid<3, Model> grid(run.mesh, star.parameters());
    auto const tag = [&](auto const &x, auto const &u, int level) {
        // Keep the central octants refined even when all coarse centers
        // in a large box initially miss the entire star.
        double const h = run.mesh.length / (run.mesh.width << level);
        if (std::all_of(x.begin(), x.end(), [&](double z) {
            return std::abs(z - run.mesh.length * 0.5) < 0.75 * h;
        })) return run.mesh.levels;
        // Hysteresis in densitized baryon density above the atmosphere.
        double const d = u.fluid[valencia::mass];
        if (d > 1.e-7) return run.mesh.levels;
        return d < 5.e-8 ? 0 : level;
    };
    grid.initialize([&](auto x) { return star.sample(x, true, run.perturb); }, tag,
        [&](auto x) { return star.sample(x, false); });
    std::array<double, 4> peak{};
    grid.visit([&](auto, auto const &u, double, int) {
        peak[0] = std::max(peak[0], u.fluid[valencia::mass]);
        if constexpr (std::is_same_v<Model, grmhd::Coupled>)
            for (int d = 0; d < 3; ++d)
                peak[1] = std::max(peak[1], std::abs(u.fluid[grmhd::magnetic + d]));
    });
    peak = dist::maximum(peak);
    if (peak[0] < 1.e-7 || (std::is_same_v<Model, grmhd::Coupled> && !peak[1]))
        throw std::invalid_argument("AMR star or magnetic seed unresolved, increase width or levels");
    evolve(grid, run, tag);
}

int run(po::variables_map &vm) {
    int result = 0;
    try {
        std::string const name = vm["problem"].as<std::string>();
        bool const wave = name == "gauge_wave";
        Run const r{{vm["width"].as<int>(), vm["levels"].as<int>(), vm["block"].as<int>(),
                        vm.count("length") ? vm["length"].as<double>() : wave ? 1. : 40., !wave},
            vm["end"].as<double>(), vm["cfl"].as<double>(), vm["perturb"].as<double>(),
            vm["regrid"].as<int>()};
        if (r.interval < 0 || !(r.cfl > 0 && r.cfl <= 1 && r.end > 0 && std::isfinite(r.end)) ||
            !(std::abs(r.perturb) < 1) || (wave && (r.mesh.length != 1 || r.perturb != 0)) ||
            (name != "grhd_rotating_star" && vm.count("omega")))
            throw std::invalid_argument("Unsupported AMR parameters");
        if (wave) {
            Grid<3, Vacuum> grid(r.mesh);
            auto const tag = [&](auto const &, auto const &u, int l) {
                double const a = u.geometry[fo_ccz4::logAlpha];
                return a > 0.002 ? r.mesh.levels : a < 0.0015 ? 0 : l;
            };
            grid.initialize([](auto x) { return Vacuum::State{fo_ccz4::gaugeWave(x, 0, 0.01), {}}; }, tag);
            evolve(grid, r, tag);
        } else if (name == "grhd_rotating_star") {
            stellar<valencia::Coupled>(r, vm.count("omega") ? vm["omega"].as<double>() : 0.01509);
        } else if (name == "grhd_tov") stellar<valencia::Coupled>(r);
        else if (name == "grmhd_tov") stellar<grmhd::Coupled>(r);
        else throw std::invalid_argument("Unsupported relativistic AMR problem");
    } catch (std::exception const &e) {
        std::fprintf(stderr, "Relativistic AMR failed: %s\n", e.what());
        result = 1;
    }
    auto const status = dist::maximum({double(result), 0., 0., 0.});
    if (!dist::rank()) hpx::finalize();
    return int(status[0]);
}

} // namespace

int main(int argc, char **argv) {
    po::options_description options("Synchronized relativistic AMR");
    options.add_options()
        ("problem", po::value<std::string>()->default_value("gauge_wave"),
            "gauge_wave, grhd_tov, grhd_rotating_star or grmhd_tov")
        ("width", po::value<int>()->default_value(8), "base cells per axis")
        ("block", po::value<int>()->default_value(2), "even cells per block axis")
        ("levels", po::value<int>()->default_value(1), "additional dyadic levels")
        ("length", po::value<double>(), "box length, defaults to 1 for waves and 40 for stars")
        ("end", po::value<double>()->default_value(0.1), "end time")
        ("cfl", po::value<double>()->default_value(0.5), "multidimensional CFL")
        ("regrid", po::value<int>()->default_value(2), "steps between regrids, 0 freezes the initial mesh")
        ("omega", po::value<double>(), "uniform stellar angular velocity")
        ("perturb", po::value<double>()->default_value(0), "fractional initial stellar pressure offset");
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
