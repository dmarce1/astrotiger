// CPU profile, transfer and changed-locality checks for the planar air model.
// Configure with benchmark/amr_planar_profiles/pilot.cmake.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <hpx/hpx_init.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_gas.hpp"
#include "amr_io.hpp"
#include "amr_workers.hpp"
#include "dg/dg_transforms.hpp"
#include "hydro_initial.hpp"
#include "literature_hydro.hpp"

namespace planar {
namespace d = amr::distributed;
namespace ref = problems::literature_hydro;
using Mesh = amr::AirHydro<2>;
using Resident = problems::ResidentMesh<Mesh>;
using Profile = amr::Advection;
using State = Mesh::State;
static_assert(std::is_same_v<State, ref::Air> && Mesh::order == 3);
constexpr int n = 16, tile = 2, interval = 4;
constexpr auto mode = amr::LayoutMode::octree;

void check(bool ok, char const *why) {
    if (!ok) throw std::runtime_error(why);
}

void configure(std::string name, double threshold, bool subcycle) {
    globalOptions = {};
    auto &o = globalOptions;
    o.run.problem = name;
    o.grid.cellsPerAxis = n;
    o.grid.order = 3;
    o.hydro.gamma = 1.4;
    o.amr.distributed = true;
    o.amr.layout = "octree";
    o.amr.levels = 1;
    o.amr.blockSize = tile;
    o.amr.threshold = threshold;
    o.amr.regridInterval = interval;
    o.amr.subcycle = subcycle;
}

std::size_t work(d::MeshToken key) {
    return problems::gasOwnedUpdates(problems::gasMesh<Mesh>(key));
}
}    // namespace planar

HPX_PLAIN_ACTION(planar::configure, configurePlanar);
HPX_PLAIN_ACTION(planar::work, planarUpdates);

namespace planar {

struct Range {
    double minRho = 10, minP = 10, minResidualP = 10, drift = 0;
    double minNodeRho = 10, minNodeP = 10, minNodeResidualP = 10;
    std::size_t fallback = 0;
};

void compare(Mesh const &serial, Resident const &gas, Range &range) {
    check(serial.size() == gas.size() && serial.cells() == gas.cells(), "leaf counts");
    for (std::size_t p = 0; p < serial.size(); ++p) {
        auto const &[level, box] = serial.region(p);
        check(gas.region(p).level == level && gas.region(p).box == box, "leaf geometry");
        auto const &a = serial.state(p);
        auto const &b = gas.state(p);
        for (std::size_t f = 0; f < a.size(); ++f) {
            for (std::size_t m = 0; m < a[f].size(); ++m) {
                check(a[f][m].size() == b[f][m].size(), "mode length");
                for (std::size_t i = 0; i < a[f][m].size(); ++i) {
                    check(std::isfinite(a[f][m][i]) && std::bit_cast<std::uint64_t>(a[f][m][i]) ==
                        std::bit_cast<std::uint64_t>(b[f][m][i]), "serial/owner coefficients");
                }
            }
        }
        for (std::size_t i = 0; i < a[0][0].size(); ++i) {
            State u;
            for (std::size_t f = 0; f < u.size(); ++f) u[f] = a[f][0][i];
            double const rho = u.getDensity();
            check(rho > 0 && u.getTau() > 0, "nonpositive density or entropy");
            double const residual = u.getEnergy() - 0.5 * (u[0] * u[0] + u[1] * u[1]) / rho;
            double const pressure = u.getPressure();
            check(pressure > 0 && residual > 0, "nonpositive pressure or energy residual");
            range.minRho = std::min(range.minRho, rho);
            range.minP = std::min(range.minP, pressure);
            range.minResidualP = std::min(range.minResidualP, 0.4 * residual);
            range.fallback += u.useTau(residual);

            constexpr int count = kNodeSize<2, 3, kSolverQuadrature>;
            std::array<std::array<double, count>, State::kFields> nodes;
            for (std::size_t f = 0; f < u.size(); ++f)
                nodes[f] = dgSynthesize<double, 2, 3, kSolverQuadrature>(cell_simd::load<double>(a[f], i));
            for (int q = 0; q < count; ++q) {
                for (std::size_t f = 0; f < u.size(); ++f) u[f] = nodes[f][q];
                double const p = u.getPressure();
                double const residualP = 0.4 * u.energyResidual(1. / u.getDensity());
                check(u.sanityCheck() && p > 0 && residualP > 0, "nonpositive nodal state");
                range.minNodeRho = std::min(range.minNodeRho, u.getDensity());
                range.minNodeP = std::min(range.minNodeP, p);
                range.minNodeResidualP = std::min(range.minNodeResidualP, residualP);
            }
        }
    }
}

void measure(Mesh const &mesh, std::string const &name, double time) {
    bool const vortex = name == "isentropic_vortex";
    // FV reference uses exact periodic square overlap or a 4x4 cell integral.
    double rhoError = 0, velocityError = 0, pressureError = 0, projectionError = 0;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        int const width = n * amr::refinementPower(level);
        ref::Domain const domain(name, width);
        auto const &field = mesh.state(p);
        forEach(box, [&](auto const &i) {
            auto const j = box.flatten(i);
            auto const exact = ref::profile<State>(domain, i[0], i[1], time);
            State q;
            for (std::size_t f = 0; f < q.size(); ++f) {
                q[f] = field[f][0][j];
                projectionError = std::max(projectionError, std::abs(q[f] - exact[f]) /
                    std::max(1., std::abs(exact[f])));
            }
            double const weight = 1. / (width * width);
            rhoError += weight * std::abs(q.getDensity() - exact.getDensity());
            for (int axis = 0; axis < 2; ++axis)
                velocityError += weight * std::abs(q[axis] / q.getDensity() - exact[axis] / exact.getDensity());
            pressureError += weight * std::abs(q.getPressure() - exact.getPressure());
        });
    }
    std::printf("PROFILE %s t=%.9g rhoL1=%.8g velocityL1=%.8g pL1=%.8g maxField=%.8g\n",
        name.c_str(), time, rhoError, velocityError, pressureError, projectionError);
    std::fflush(stdout);
    if (time == 0) {
        check(projectionError < (vortex ? 2.e-5 : 1.e-12), "initial projection");
    } else {
        check(rhoError < (vortex ? 0.02 : 0.3), "advected density");
        check(velocityError < 0.05 && pressureError < 0.05, "advected velocity or pressure");
    }
}

void run(std::string const &name, Profile profile, std::string const &prefix, bool resume, bool subcycle) {
    bool const vortex = profile == Profile::vortex;
    double const threshold = vortex ? 0.04 : 0.08;
    // One x crossing. The fast square also shifts by -31.4/142.3 in y.
    double const end = vortex ? 10. : (profile == Profile::fast ? 1. / 142.3 : 1.);
    auto const &targets = d::workerTargets();
    configure(name, threshold, subcycle);
    for (std::size_t k = 1; k < targets.size(); ++k)
        hpx::async<configurePlanar>(targets[k], name, threshold, subcycle).get();

    amr::ProfileClock clock{0, 0., profile};
    double const length = clock.boxLength();
    check(length == (vortex ? 10 : 1), "wrong physical box");
    Mesh serial(n, 1, mode, tile);
    problems::initializePatchGas(serial, name);
    measure(serial, name, 0);
    auto const initial = serial.totals();
    if (!vortex) check(std::abs(initial[2] - 1.75) < 1.e-13, "wrong square mass");
    int cycle = 0, changes = 0;
    Range range;
    std::size_t updates = 0, remote = 0, bytes = 0, packets = 0, transfers = 0, buffers = 0;
    auto const verify = [&](Resident const &gas) {
        compare(serial, gas, range);
        auto const totals = gas.totals();
        for (std::size_t f = 0; f < initial.size(); ++f) {
            double const delta = std::abs(totals[f] - initial[f]) * length * length;
            double const relative = delta / std::max(1., std::abs(initial[f]) * length * length);
            check(relative < 1.e-10, "nonconservative advance or remap");
            range.drift = std::max(range.drift, relative);
        }
    };
    auto const adapt = [&](Resident &gas, double limit) {
        bool const changed = serial.adapt(limit);
        check(changed == gas.adapt(limit), "regrid disagreement");
        changes += changed;
        if (changed) verify(gas);
    };
    auto const advance = [&](Resident &gas) {
        double const stop = end / length;
        auto const result = gas.advance(clock.tau, stop, 1, 0., 0., false);
        auto const dt = serial.advance(clock.tau, stop, subcycle ?
            amr::TimeStepping::subcycle : amr::TimeStepping::synchronized);
        double const next = Mesh::Grid::stepEndTime(clock.tau, dt, stop);
        check(next > clock.tau && result.time == next && result.cycles == 1, "step time");
        check(result.updates == serial.lastCellUpdates(), "cell updates");
        std::size_t accepted = work(gas.key());
        check(accepted > 0, "idle local owner");
        for (std::size_t k = 1; k < targets.size(); ++k) {
            auto const other = hpx::async<planarUpdates>(targets[k], gas.key()).get();
            check(other > 0, "idle remote owner");
            accepted += other;
            remote += other;
        }
        check(accepted == result.updates, "owner work mismatch");
        check(targets.size() > 1 ? result.bytes && result.packets :
            !result.bytes && !result.packets, "halo traffic");
        updates += accepted;
        bytes += result.bytes;
        packets += result.packets;
        transfers += result.transferBytes;
        buffers += result.transferPackets;
        clock.tau = next;
        ++cycle;
        verify(gas);
        if (cycle % interval == 0) adapt(gas, threshold);
    };

    std::string const file = prefix + name + (subcycle ? "_sub" : "") + ".h5";
    {
        Resident gas(n, 1, mode, tile, {});
        gas.create();
        gas.initialize(0.);
        verify(gas);
        adapt(gas, threshold);
        std::printf("MESH %s sites=%zu cells=%zu mass=%.15g subcycle=%d\n",
            name.c_str(), targets.size(), gas.cells(), length * length * initial[2], int(subcycle));
        std::fflush(stdout);
        check(gas.cells() > n * n && gas.cells() < 4 * n * n, "expected mixed levels");
        // Split between scheduled regrids. Keep serial uninterrupted throughout.
        for (int k = 0; k < interval + 1; ++k) advance(gas);
        if (!resume)
            amr::writeCheckpoint(gas, file, cycle, length * clock.tau, std::nullopt, 0, clock);
    }
    {
        Resident empty(n, 1, mode, tile, {});
        amr::ProfileClock wrong{0, -1, profile == Profile::fast ? Profile::slow : Profile::fast};
        bool rejected = false;
        int offset = -1;
        try {
            amr::readCheckpoint(empty, file, end, std::nullopt, 0, &offset, &wrong);
        } catch (std::runtime_error const &) {
            rejected = true;
        }
        check(rejected && !empty.size() && offset == -1 && wrong.tau == -1, "wrong profile accepted or published");
    }
    Resident restored(n, 1, mode, tile, {});
    amr::ProfileClock loaded{0, -1, profile};
    // Fixed regrid intervals have no checkpoint phase.
    auto const saved = amr::readCheckpoint(restored, file, end, std::nullopt, 0, nullptr, &loaded);
    check(saved.time == length * clock.tau && loaded.tau == clock.tau && saved.cycle == cycle, "wrong restored clock");
    verify(restored);
    while (clock.tau < end / length) advance(restored);
    check(cycle > interval + 1 && changes > 1 && clock.tau == end / length, "short or static trajectory");
    measure(serial, name, end);
    int const natural = changes;
    adapt(restored, 2.);
    check(restored.cells() == n * n, "coarsening");
    adapt(restored, threshold);
    check(changes == natural + 2, "refinement");
    std::printf("PASS %s sites=%zu resume=%d subcycle=%d t=%.8g cycles=%d natural=%d drift=%.4g "
        "minRho=%.8g minP=%.8g minResidualP=%.8g tauSamples=%zu updates=%zu remote=%zu "
        "nodeRho=%.8g nodeP=%.8g nodeResidualP=%.8g haloBytes=%zu haloBuffers=%zu controlBytes=%zu controlBuffers=%zu\n",
        name.c_str(), targets.size(), int(resume), int(subcycle), end, cycle, natural, range.drift,
        range.minRho, range.minP, range.minResidualP, range.fallback, updates, remote,
        range.minNodeRho, range.minNodeP, range.minNodeResidualP, bytes, packets, transfers, buffers);
    std::fflush(stdout);
}
}    // namespace planar

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    namespace po = hpx::program_options;
    po::options_description options("AMR planar air checks");
    options.add_options()("sites", po::value<int>()->required(), "Required localities")
        ("prefix", po::value<std::string>()->required(), "Checkpoint prefix")
        ("resume", "Read checkpoints from another run");
    params.desc_cmdline = options;
    return hpx::init([](po::variables_map &vm) {
        int rc = 0;
        try {
            using planar::Profile;
            planar::check(vm["sites"].as<int>() == int(planar::d::workerTargets().size()), "locality count");
            auto const prefix = vm["prefix"].as<std::string>();
            bool const resume = vm.count("resume");
            for (bool const subcycle : {false, true}) {
                planar::run("advected_square", Profile::fast, prefix, resume, subcycle);
                planar::run("advected_square_slow", Profile::slow, prefix, resume, subcycle);
                planar::run("isentropic_vortex", Profile::vortex, prefix, resume, subcycle);
            }
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Planar profile failure: %s\n", e.what());
            rc = 1;
        }
        hpx::finalize();
        return rc;
    }, argc, argv, params);
}
