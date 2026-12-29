// Exercise the production Q3 AMR driver, not a separate stepping loop.
// Each invocation has one HPX lifetime. Writers run to the same final time
// as the readers so that the split never shortens a CFL step.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <stdexcept>
#include <string>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "nodal_amr_io.hpp"
#include "nodal_evolve.hpp"
#include "nodal_run.hpp"
#include "options.hpp"
#include "util.hpp"

namespace {

namespace fs = std::filesystem;
namespace dg = nodal::adaptive;
using dg::Subcells;
constexpr int width = 28, split = 2;

void require(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(what);
}

void configure(bool ader, bool subcycle) {
    globalOptions.hydro.reconstruction = "nodal";
    globalOptions.hydro.integrator = ader ? "ader" : "rk";
    globalOptions.grid.cellsPerAxis = width;
    globalOptions.grid.order = 4;
    auto &a = globalOptions.amr;
    a.layout = "octree";
    a.blockSize = 2;
    a.levels = 1;
    a.ratio = 2;
    a.regridInterval = 1;
    a.subcycle = subcycle;
    a.batchCycles = 1;
    a.distributed = amr::distributed::sites() > 1;
    problems::checkNodalHydro(globalOptions, "sod");
    enableFPE();
}

std::string file(fs::path const &folder, int cycle) {
    return (folder / ("X." + std::to_string(cycle) + ".chk.h5")).string();
}

bool sameLayout(dg::Mesh const &a, dg::Mesh const &b) {
    return std::equal(a.layout.begin(), a.layout.end(), b.layout.begin(), b.layout.end(),
        [](auto const &p, auto const &q) { return p.level == q.level && p.box == q.box; });
}

struct Audit {
    std::array<long double, 5> maxError{};
    double rho = 1, pressure = 1, tau = 1;
    std::size_t values = 0;

    // Independent of Grid::integral. Integrate the periodic Sod slabs,
    // including the advected tracer, in extended precision at every save.
    void measure(dg::Mesh const &mesh) {
        constexpr int weight[] = {1, 5, 5, 1};
        std::array<long double, 5> sum{};
        long double area = 0;
        bool coarse = false, fine = false;
        for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
            int const level = mesh.layout[p].level;
            coarse |= level == 0;
            fine |= level == 1;
            int const n = width << level;
            for (auto c = mesh.offset[p]; c < mesh.offset[p + 1]; ++c) {
                area += 1.L / (n * n);
                for (int k = 0; k < 16; ++k) {
                    auto const &u = mesh.state[c][k];
                    long double const w = weight[k / 4] * weight[k % 4] / (144.L * n * n);
                    for (int j = 0; j < 5; ++j) sum[j] += w * u[j];
                    double const heat = u[3] - 0.5 * (u[0] * u[0] + u[1] * u[1]) / u[2];
                    require(u[2] > 0 && heat > 0 && u[4] > 0, "Nonpositive saved node");
                    rho = std::min(rho, u[2]);
                    pressure = std::min(pressure, (2. / 3) * heat);
                    tau = std::min(tau, u[4]);
                    values += 5;
                }
            }
        }
        require(coarse && fine && std::abs(area - 1) < 1.e-13L, "Expected a mixed 2:1 mesh");
        long double const tracer = (std::pow(1.5L, 0.6L) + std::pow(0.15L, 0.6L)) / 2;
        std::array<long double, 5> const exact{0, 0, 0.5625L, 0.825L, tracer};
        for (int j = 0; j < 5; ++j) {
            auto const error = std::abs(sum[j] - exact[j]);
            require(error < 1.e-12L, "Conserved Sod integral changed");
            maxError[j] = std::max(maxError[j], error);
        }
    }
};

void verify(problems::Run const &run, Subcells policy, fs::path const &dir, fs::path const &serial) {
    auto const read = [&](std::string const &path, checkpoint::Step &step, Subcells selected) {
        problems::Run input{"sod", run.finalTime, width, 4, false, 0, path, 1};
        input.integrator = run.integrator;
        return dg::restore(input, step, selected);
    };
    int cycle = run.restart.empty() ? 0 : split;
    checkpoint::Step current{};
    if (cycle) {
        bool rejected = false;
        try {
            auto const wrong = policy == Subcells::llf ? Subcells::hllc : Subcells::llf;
            read(run.restart, current, wrong);
        } catch (std::runtime_error const &error) {
            rejected = std::string(error.what()).find("subcell_policy") != std::string::npos;
        }
        require(rejected, "Accepted incompatible restart method");
        read(run.restart, current, policy);
        require(current.cycle == split && current.time < run.finalTime, "Invalid restart point");
    }
    Audit audit;
    while (current.time < run.finalTime) {
        double const previous = current.time;
        auto const mesh = read(file(dir, ++cycle), current, policy);
        require(current.cycle == cycle && current.time > previous, "Invalid checkpoint sequence");
        audit.measure(mesh);
        if (dir == serial) continue;
        checkpoint::Step reference{};
        auto const other = read(file(serial, cycle), reference, policy);
        require(reference.cycle == cycle && reference.time == current.time &&
                mesh.regridOffset == other.regridOffset && sameLayout(mesh, other) &&
                mesh.state.size() == other.state.size() &&
                !std::memcmp(mesh.state.data(), other.state.data(), mesh.state.size() * sizeof(dg::Cell)),
            "Clock, layout or nodal field differs from serial");
    }
    require(cycle > split && current.time == run.finalTime, "No continuation");
    auto const &e = audit.maxError;
    std::printf("audit cycles=%d values=%zu px=%.5Le py=%.5Le mass_err=%.5Le energy_err=%.5Le "
                "tau_err=%.5Le rho=%.17g pressure=%.17g tau=%.17g compared=%d\n",
        cycle, audit.values, e[0], e[1], e[2], e[3], e[4], audit.rho, audit.pressure, audit.tau,
        int(dir != serial));
}

}    // namespace

HPX_PLAIN_ACTION(configure, nodal_cold_configure_action);

int main(int argc, char **argv) {
    namespace po = hpx::program_options;
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    po::options_description options("Production Q3 cold restart");
    options.add_options()("folder", po::value<std::string>(), "common scratch directory")(
        "resume", po::bool_switch(), "restart from the other locality count")(
        "sites", po::value<int>(), "required locality count");
    params.desc_cmdline = options;
    return hpx::init(
        [](po::variables_map &vm) {
            int status = 0;
            try {
                fs::path const root = vm["folder"].as<std::string>();
                int const sites = vm["sites"].as<int>();
                bool const resume = vm["resume"].as<bool>();
                auto const peers = hpx::find_remote_localities();
                require((sites == 1 || sites == 2) && int(peers.size()) + 1 == sites &&
                        int(amr::distributed::sites()) == sites, "Wrong HPX locality count");
                for (bool ader : {false, true}) {
                    bool const subcycle = true;
                    configure(ader, subcycle);
                    for (auto const &peer : peers)
                        hpx::async<nodal_cold_configure_action>(peer, ader, subcycle).get();
                    for (auto policy : {Subcells::llf, Subcells::hllc, Subcells::boundedLlf,
                             Subcells::boundedHllc}) {
                        auto const name = globalOptions.hydro.integrator + "_" + std::to_string(int(policy));
                        auto const parent = root / name;
                        auto const dir = parent / ((resume ? "cold" : "full") + std::to_string(sites));
                        require(fs::create_directories(dir), "Output directory already exists");
                        auto const restart = resume ? file(parent / ("full" + std::to_string(3 - sites)), split)
                                                    : std::string{};
                        problems::Run run{"sod", ader ? 0.006 : 0.025, width, 4, true, 0, restart, 1};
                        run.integrator = globalOptions.hydro.integrator;
                        std::printf("case=%s\n", name.c_str());
                        auto const base = (dir / "X").string();
                        if (policy == Subcells::llf)
                            problems::runNodalHydro(run, base);
                        else
                            problems::nodal_driver::runAdaptive(run, base, policy);
                        verify(run, policy, dir, parent / "full1");
                        std::fflush(stdout);
                    }
                }
            } catch (std::exception const &error) {
                std::fprintf(stderr, "Production Q3 restart failed: %s\n", error.what());
                status = 1;
            }
            hpx::finalize();
            return status;
        },
        argc, argv, params);
}
