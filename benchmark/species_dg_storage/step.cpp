// Reduced 3D He/CO contact. Build this translation unit unchanged against
// both libraries, including the reference from before the storage change.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "physical_constants.hpp"
#include "amr_gravity.hpp"
#include "amr_hydro.hpp"
#include "helmholtz_state.hpp"
#include "nuclear.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"

namespace {

using Mesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;
static_assert(Mesh::order == 3 && nuclear::count == 13);

void configure() {
    globalOptions = {};
    auto &h = globalOptions.hydro;
    h.eos = "helmholtz";
    h.densityUnit = 1.e7;
    h.velocityUnit = 2.e8;
    auto &b = globalOptions.burn;
    b.hydro = true;
    b.timeUnit = 1.e-4;
    b.fuel = "{{0.98,He-4},{0.02,C-12}}";
    nuclear::prepareHydro(globalOptions);
    std::string names;
    for (int i = h.species; i-- > 0;) {
        if (!names.empty())
            names += ',';
        names += h.composition[i][0].particle.symbol();
    }
    h.composition = chemistry::Composition::parse(names);
    nuclear::prepareHydro(globalOptions);
}

// The fixture never regrids. Count retained vector capacities and reconstruct
// the transient synchronization snapshot and released mass-flux arrays.
void reportStorage(Mesh &mesh, bool reacting) {
    std::size_t doubles = 0, internal = 0, faces = 0, mixed = 0;
    auto const count = [&](species::Field const &field) {
        doubles += field.density.capacity() + field.higher.capacity();
    };
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &b = static_cast<species::Block const &>(mesh.speciesField(p));
        count(b);
        count(b.previous);
        count(b.trial);
        for (auto const &k : b.increments)
            count(k);
        doubles += b.transfers.capacity() + 5 * b.cells;
        if (reacting)
            doubles += b.density.size() + b.higher.size();
        for (int d = 0; d < 3; ++d)
            internal += b.cells - b.cells / mesh.region(p).box.span(d);
    }
    mesh.visitNeighbors([&](auto a, auto b) {
        ++faces;
        mixed += mesh.region(a.patch).level != mesh.region(b.patch).level;
    });
    doubles += (faces - internal) * 14 + mixed * 13 * kModeSize<2, Mesh::order, Degree::total>;
    auto const transport = doubles * sizeof(double);
    // Single worker. During the second half-source, pressure and rates
    // coexist in the sensor, then only rates and one burn buffer coexist.
    constexpr auto burn = (nuclear::count + 2) * kNodeSize<3, 3, kSolverQuadrature> + nuclear::count;
    auto const guard = reacting ? (mesh.cells() + std::max(mesh.cells(), burn)) * sizeof(double) : 0;
    std::cout << " cells=" << mesh.cells() << " interfaces=" << faces - internal
              << " mixed=" << mixed << " transport_bytes=" << transport
              << " guard_bytes=" << guard << " B/cell=" << double(transport + guard) / mesh.cells();
}

auto masses(Mesh const &mesh) {
    std::array<long double, nuclear::count> mass{};
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const partial = mesh.species(p);
        auto const n = mesh.region(p).box.volume();
        double const h = 1. / (mesh.baseWidth() << mesh.region(p).level);
        for (std::size_t s = 0; s < mass.size(); ++s)
            for (int i = 0; i < n; ++i)
                mass[s] += partial[s * n + i] * h * h * h;
    }
    return mass;
}

void step(std::ostream *snapshot, bool reacting, bool timeStep) {
    auto const &b = globalOptions.burn;
    auto const &h = globalOptions.hydro;
    auto const co = nuclear::fuel(chemistry::Composition::parse("{{0.5,C-12},{0.5,O-16}}"));
    Mesh mesh(4, 1);
    mesh.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    auto const plasma = h.composition.plasma(b.initial, 0);
    auto const gas = helmholtz::Eos{}.evaluate({1.e9, h.densityUnit, plasma.abar, plasma.zbar});
    double const e = gas.total.energy.value / (h.velocityUnit * h.velocityUnit);
    mesh.initialize([&](auto const &) {
        return Mesh::State{{0.125, -0.0625, 0.03125, 1., e + 21. / 2048}};
    });
    mesh.initializeSpecies(h.species, [&](auto const &x, std::span<double> partial) {
        double const shell = x[0] < 0.5 ? 0.9 + 0.1 * x[1] : 0.02 * x[2];
        for (std::size_t j = 0; j < co.size(); ++j)
            partial[b.slot[j]] = shell * b.initial[b.slot[j]] + (1 - shell) * co[j];
    });
    globalOptions.burn.hydro = reacting;
    if (reacting)
        mesh.enableDetonation();
    amr::PeriodicGravity gravity(mesh, 1., (0.1 * PhysicalConstants::gravitationalConstant<double>()), std::span<dark_matter::Particle>{},
        gravity::Method::multigrid, true);
    auto const start = mesh.totals();
    auto const before = masses(mesh);
    constexpr double dt = 1.e-5;
    using Clock = std::chrono::steady_clock;
    auto const cpu = std::clock();
    auto const begin = Clock::now();
    auto const result = gravity.advanceBatch(0., dt, 1, amr::TimeStepping::subcycle);
    auto const elapsed = Clock::now() - begin;
    auto const ticks = std::clock() - cpu;
    globalOptions.burn.hydro = true;
    auto const end = mesh.totals();
    auto const after = masses(mesh);
    if (!reacting)
        for (std::size_t s = 0; s < after.size(); ++s)
            if (std::abs(after[s] - before[s]) > 2.e-13)
                throw std::runtime_error("Nonconservative passive transport");
    double const balance = (end.back() - start.back()) +
        (result.finalPotential - result.initialPotential) - result.sourceHeat;
    if (result.time != dt || result.fineSteps != 2 || (reacting && !(result.sourceHeat > 0)) ||
        std::abs(end[3] - start[3]) > 2.e-12 || std::abs(balance) > 2.e-11)
        throw std::runtime_error("Wrong step count, heat, mass or energy");
    auto const save = [&](double v) {
        if (snapshot) {
            if (!std::isfinite(v))
                throw std::runtime_error("Nonfinite snapshot entry");
            snapshot->write(reinterpret_cast<char const *>(&v), sizeof(v));
        }
    };
    save(result.time);
    save(result.sourceHeat);
    save(result.finalPotential);
    double maximum = 0, minimum = 0;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &field = mesh.speciesField(p);
        auto const &rho = mesh.state(p).getDensity();
        for (auto const &variable : mesh.state(p))
            for (auto const &mode : variable)
                for (double v : mode)
                    save(v);
        for (std::size_t i = 0; i < field.cells; ++i) {
            std::array<double, 10> sum{};
            for (int s = 0; s < h.species; ++s) {
                auto const q = field.load<double, 10>(s, i);
                if (!(q[0] >= 0))
                    throw std::runtime_error("Negative species mean");
                auto const nodes = dgSynthesize<double, 3, 3, kSolverQuadrature>(q);
                minimum = std::min(minimum, std::ranges::min(nodes));
                for (int m = 0; m < 10; ++m) {
                    sum[m] += q[m];
                    save(q[m]);
                }
            }
            for (int m = 0; m < 10; ++m)
                maximum = std::max(maximum, std::abs(rho[m][i] - sum[m]));
        }
    }
    if (maximum > 2.e-12 || minimum < -2.e-12)
        throw std::runtime_error("Species closure or nodal positivity failure");
    std::cout << std::setprecision(16) << (reacting ? "reacting" : "transport");
    reportStorage(mesh, reacting);
    std::cout << " heat=" << result.sourceHeat << " balance=" << balance << " closure=" << maximum
              << " minimum=" << minimum;
    if (timeStep)
        std::cout << " seconds=" << std::chrono::duration<double>(elapsed).count()
                  << " cpu=" << double(ticks) / CLOCKS_PER_SEC;
    std::cout << std::endl;
}

}    // namespace

int main(int argc, char **argv) {
    if (argc != 2)
        throw std::invalid_argument("Specify a snapshot path or --time");
    bool const timing = std::string_view(argv[1]) == "--time";
    std::ofstream file;
    if (!timing) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(argv[1], std::ios::binary);
    }
    char mask[] = "--hpx:use-process-mask";
    char *args[] = {argv[0], mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    return hpx::init([&](int, char **) {
        configure();
        if (timing)
            step(nullptr, false, false);
        for (bool reacting : {false, true})
            step(timing ? nullptr : &file, reacting, timing);
        return hpx::local::finalize();
    }, 2, args, params);
}
