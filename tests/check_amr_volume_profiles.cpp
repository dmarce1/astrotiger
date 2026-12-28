// Independent point values and full-coefficient serial vs resident octree checks.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#include <hpx/hpx_init.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_gas.hpp"
#include "amr_io.hpp"
#include "amr_workers.hpp"
#include "hydro_initial.hpp"

namespace volume_check {
namespace d = amr::distributed;
using Mesh = amr::Hydro3D;
using Resident = problems::ResidentMesh<Mesh>;
constexpr auto mode = amr::LayoutMode::octree;
constexpr int tile = 2, width = 12;
constexpr double dt = 1.e-5;
static_assert(Mesh::order == 3);

void check(bool success, char const *why) {
    if (!success) throw std::runtime_error(why);
}

void configure(std::string name, int n, double threshold) {
    globalOptions = {};
    auto &o = globalOptions;
    o.run.problem = name;
    o.grid.cellsPerAxis = n;
    o.grid.order = 3;
    o.amr.distributed = true;
    o.amr.layout = "octree";
    o.amr.levels = 1;
    o.amr.blockSize = tile;
    o.amr.threshold = threshold;
    bool const air = name.starts_with("advected") || name.starts_with("isentropic");
    if (air) o.hydro.gamma = 1.4;
    o.amr.regridInterval = air || name.starts_with("acoustic") ? 4 : 1;
}

std::size_t accepted(d::MeshToken key) {
    auto const &mesh = problems::gasMesh<Mesh>(key);
    check(mesh.lastCellUpdates() == mesh.cells(), "owner did not finish the step");
    return problems::gasOwnedUpdates(mesh);
}

struct Probe {
    using State = Mesh::State;
    static constexpr int dimensions = 3;
    static constexpr bool isSrhd = false, isHelmholtz = false;
    std::array<double, 3> x;
    State sample{};
    int baseWidth() const { return width; }
    void initialize(auto profile) { sample = profile(x); }
    void initializeSpecies(auto &&...) { throw std::logic_error("unexpected species"); }

    void test(std::string_view name, double rho, double u, double v, double w, double p) {
        problems::initializePatchGas(*this, name);
        std::array const expected{rho * u, rho * v, rho * w, rho,
            1.5 * p + 0.5 * rho * (u * u + v * v + w * w), std::pow(1.5 * p, 0.6)};
        for (std::size_t f = 0; f < expected.size(); ++f)
            check(std::abs(sample[f] - expected[f]) < 3.e-14, "wrong analytic point value");
    }
};

void acoustic(std::string const &prefix, double end);
void transport(std::string const &prefix, bool sustained);
void vortexReference(std::string const &prefix, bool coarse);

void profiles() {
    // McNally shear at the crest, on the interface and inside either layer.
    for (double y : {0.125, 0.25, 0.625}) {
        double const sign = y < 0.25 ? 1 : -1;
        double const u = y == 0.25 ? 0 : sign * 0.5 * (1 - std::exp(-5.));
        for (int k = 0; k < 3; ++k)
            Probe{{0.125, y, 0.25 * k}}.test("kelvin_helmholtz_3d", 1.5 - u, u, 0.01 * (1 - k), 0, 2.5);
    }
    // Construct the transverse polar velocity, then rotate it back to the cube.
    for (auto x : {std::array{0.5, 0.5, 0.5}, {0.52, 0.56, 0.55}, {0.72, 0.56, 0.35},
             {0.85, 0.43, 0.45}, {0.97, 0.55, 0.95}, {0.08, 0.94, 0.04}}) {
        double const a = std::remainder(x[0] + x[2], 1.);
        double const b = std::numbers::sqrt2 * (x[1] - 0.5);
        double const r = std::hypot(a, b);
        double const speed = std::max(0., 1 - 5 * std::abs(r - 0.2));
        double const u = r ? -speed * b / (r * std::numbers::sqrt2) : 0.;
        double const v = r ? speed * a / r : 0.;
        double const t = std::min(r, 0.4);
        double const p = 5 + 12.5 * t * t + (t > 0.2 ? 4 * (1 - 5 * t + std::log(5 * t)) : 0.);
        Probe{x}.test("gresho_3d", 1, u, v, u, p);
    }
    Probe probe{};
    try {
        problems::initializePatchGas(probe, "unknown_3d");
    } catch (std::invalid_argument const &) {
        return;
    }
    throw std::runtime_error("unknown problem silently accepted");
}
}    // namespace volume_check

HPX_PLAIN_ACTION(volume_check::configure, configureVolumeCheck);
HPX_PLAIN_ACTION(volume_check::accepted, acceptedVolumeUpdates);

namespace volume_check {
void setup(std::string name, int n, double threshold) {
    auto const &targets = d::workerTargets();
    configure(name, n, threshold);
    for (std::size_t i = 1; i < targets.size(); ++i)
        hpx::async<configureVolumeCheck>(targets[i], name, n, threshold).get();
}

void sameFields(auto const &serial, auto const &gas) {
    check(serial.size() == gas.size() && serial.cells() == gas.cells(), "leaf counts");
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const &[level, box] = gas.region(p);
        check(serial.region(p).level == level && serial.region(p).box == box, "leaf geometry");
        auto const &a = gas.state(p);
        auto const &b = serial.state(p);
        for (std::size_t f = 0; f < b.size(); ++f) {
            for (std::size_t m = 0; m < b[f].size(); ++m) {
                check(a[f][m].size() == b[f][m].size(), "mode length");
                for (std::size_t i = 0; i < b[f][m].size(); ++i) {
                    auto const value = a[f][m][i];
                    check(std::isfinite(value) && std::bit_cast<std::uint64_t>(value) ==
                        std::bit_cast<std::uint64_t>(b[f][m][i]), "unequal gas coefficients");
                }
            }
        }
    }
}

void compare(Mesh const &serial, Resident const &gas) {
    sameFields(serial, gas);
}

void compare(amr::AirHydro<3> const &serial, problems::ResidentMesh<amr::AirHydro<3>> const &gas) {
    sameFields(serial, gas);
}

void alias(std::string canonical, std::string spelling) {
    constexpr int n = 4;
    setup(spelling, n, 0.1);
    Mesh serial(n, 1, mode, tile);
    problems::initializePatchGas(serial, canonical);
    Resident gas(n, 1, mode, tile, {});
    gas.create();
    gas.initialize(0.);
    compare(serial, gas);
    std::printf("ALIAS sites=%zu %s == %s\n", d::sites(), spelling.c_str(), canonical.c_str());
}

void run(std::string name, double threshold, double end, std::string const &prefix) {
    setup(name, width, threshold);
    Mesh serial(width, 1, mode, tile);
    problems::initializePatchGas(serial, name);
    auto const before = serial.totals();
    auto const &targets = d::workerTargets();
    auto const file = prefix + name + ".h5";
    auto const &read = std::as_const(serial);
    std::array<double, 2> jumps{};
    serial.visitNeighbors([&](amr::Cell a, amr::Cell b) {
        for (int i = 0; i < 2; ++i) {
            double const x = read.state(a.patch)[3 + i][0][a.index];
            double const y = read.state(b.patch)[3 + i][0][b.index];
            jumps[i] = std::max(jumps[i], std::abs(x - y) / std::max(x, y));
        }
    });
    bool const shear = name == "kelvin_helmholtz_3d";
    check(shear ? jumps[0] > threshold && jumps[1] < threshold :
                  jumps[0] < 1.e-13 && jumps[1] > threshold, "tag drivers");
    double error = 0, time = 0, minRho = 10, minPressure = 10, motion = 0;
    int cycle = 0, changes = 0;
    std::size_t bytes = 0, packets = 0, remote = 0, total = 0;
    auto const verify = [&](Resident const &gas) {
        compare(serial, gas);
        for (std::size_t p = 0; p < read.size(); ++p) {
            auto const &q = read.state(p);
            for (std::size_t i = 0; i < q[3][0].size(); ++i) {
                double const rho = q[3][0][i];
                check(rho > 0 && q[5][0][i] > 0, "nonpositive density or entropy");
                double momentum2 = 0;
                for (int f = 0; f < 3; ++f) momentum2 += q[f][0][i] * q[f][0][i];
                double const pressure = (q[4][0][i] - 0.5 * momentum2 / rho) * (2. / 3);
                check(pressure > 0, "nonpositive pressure");
                minRho = std::min(minRho, rho);
                minPressure = std::min(minPressure, pressure);
            }
        }
        auto const after = gas.totals();
        for (std::size_t i = 0; i < before.size(); ++i) {
            double const delta = std::abs(after[i] - before[i]);
            check(delta < 1.e-10, "nonconservative remap or evolution");
            error = std::max(error, delta);
        }
    };
    auto const adapt = [&](Resident &gas, double limit) {
        bool const changed = serial.adapt(limit);
        check(changed == gas.adapt(limit), "different regrid decisions");
        changes += changed;
        verify(gas);
    };
    auto const advance = [&](Resident &gas) {
        auto const limit = cycle ? end : dt;
        auto const state = gas.advance(time, limit, 1, 0., 0., false);
        // Before advancing the reference, require motion on the last owner.
        if (!cycle) {
            auto const &layout = problems::gasMesh<Mesh>(gas.key());
            for (std::size_t p = 0; p < gas.size(); ++p) {
                if (layout.owner(p) + 1 != targets.size()) continue;
                auto const &a = gas.state(p);
                auto const &b = read.state(p);
                for (int f = 0; f < 3; ++f)
                    for (std::size_t i = 0; i < b[f][0].size(); ++i)
                        motion = std::max(motion, std::abs(a[f][0][i] - b[f][0][i]));
            }
            check(motion > 1.e-12, "no transport on last owner");
        }
        auto const step = serial.advance(time, limit);
        double const next = Mesh::Grid::stepEndTime(time, step, limit);
        check(next > time && state.time == next && state.cycles == 1 && state.updates == gas.cells(),
            "step mismatch or stalled clock");
        auto const local = accepted(gas.key());
        auto const other = targets.size() == 1 ? 0 :
            hpx::async<acceptedVolumeUpdates>(targets.back(), gas.key()).get();
        check(local > 0 && local + other == state.updates, "wrong owner updates");
        check(targets.size() == 1 ? !state.bytes && !state.packets :
            other && state.bytes && state.packets, "missing owner work or halo traffic");
        if (!cycle) check(next == dt, "first checkpoint time");
        total += state.updates;
        remote += other;
        bytes += state.bytes;
        packets += state.packets;
        ++cycle;
        time = next;
        adapt(gas, threshold);
        if (cycle % 20 == 0)
            std::printf("STEP %s cycle=%d time=%.8g cells=%zu changes=%d\n", name.c_str(),
                cycle, time, gas.cells(), changes);
    };
    {
        Resident gas(width, 1, mode, tile, {});
        gas.create();
        gas.initialize(0.);
        verify(gas);
        adapt(gas, threshold);
        auto const cells = gas.cells();
        constexpr std::size_t base = width * width * width;
        std::printf("TAGS %s rho=%.8g energy=%.8g cells=%zu\n", name.c_str(), jumps[0], jumps[1], cells);
        check(cells > base && cells < 8 * base, "expected mixed levels");
        advance(gas);
        if (targets.size() == 1) amr::writeCheckpoint(gas, file, cycle, time);
        bool rejected = false;
        try {
            (void)amr::readCheckpoint(gas, file, end);
        } catch (std::logic_error const &) {
            rejected = true;
        }
        check(rejected, "accepted restart onto live owners");
        verify(gas);
    }
    // At two localities load the one-locality checkpoint over a new partition.
    Resident resumed(width, 1, mode, tile, {});
    auto const saved = amr::readCheckpoint(resumed, file, end, std::nullopt, 0);
    check(saved.time == time && saved.cycle == cycle, "restart clock");
    verify(resumed);
    while (time < end) advance(resumed);
    check(cycle >= 3 && time == end, "short evolution");
    int const natural = changes;
    // Stress the transfer in both directions after the fixed-threshold run.
    adapt(resumed, 2.);
    check(resumed.cells() == width * width * width, "failed to coarsen");
    adapt(resumed, threshold);
    check(changes >= natural + 2, "failed to refine again");
    std::printf("RANGE %s minRho=%.8g minP=%.8g ownerMomentumChange=%.8g naturalChanges=%d\n",
        name.c_str(), minRho, minPressure, motion, natural);
    std::printf("PASS %s sites=%zu time=%.8g cycles=%d changes=%d error=%.3g "
        "updates=%zu remote=%zu haloBytes=%zu packets=%zu\n", name.c_str(), targets.size(),
        time, cycle, changes, error, total, remote, bytes, packets);
}
}    // namespace volume_check

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    hpx::program_options::options_description options("AMR 3D hydro checks");
    options.add_options()("sites", hpx::program_options::value<int>()->required(), "Required localities")
        ("end", hpx::program_options::value<double>()->default_value(0.005), "Final time")
        ("prefix", hpx::program_options::value<std::string>()->required(), "Checkpoint prefix");
    options.add_options()("acoustic", "Check diagonal acoustic profiles and phase");
    options.add_options()("transport", "Check cube and tilted vortex transport")
        ("sustain", "Extend the two-owner cube interval")
        ("vortex-reference", "Measure the tilted vortex density error")
        ("coarse", "Reproduce the coarse full-period accuracy test");
    params.desc_cmdline = options;
    return hpx::init([](hpx::program_options::variables_map &vm) {
        int rc = 0;
        try {
            namespace v = volume_check;
            v::check(vm["sites"].as<int>() == int(v::d::workerTargets().size()), "locality count");
            v::profiles();
            v::alias("sod_3d", "sod-3d");
            v::alias("sedov_3d", "blast-3d");
            v::alias("kelvin_helmholtz_3d", "kelvin-helmholtz-3d");
            v::alias("gresho_3d", "gresho-3d");
            auto const end = vm["end"].as<double>();
            v::check(std::isfinite(end) && end > v::dt, "invalid end time");
            auto const prefix = vm["prefix"].as<std::string>();
            if (vm.count("vortex-reference")) {
                v::vortexReference(prefix, vm.count("coarse"));
            } else if (vm.count("transport")) {
                v::transport(prefix, vm.count("sustain"));
            } else if (vm.count("acoustic")) {
                v::acoustic(prefix, end);
            } else {
                v::run("kelvin_helmholtz_3d", 0.2, end, prefix);
                v::run("gresho_3d", 0.06, end, prefix);
            }
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Volume profile failure: %s\n", e.what());
            rc = 1;
        }
        hpx::finalize();
        return rc;
    }, argc, argv, params);
}
