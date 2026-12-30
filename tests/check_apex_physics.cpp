// Exercise the same projection, transport, particle and file paths as the drivers.
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>
#include <valarray>
#include <vector>

#include <unistd.h>

#include "amr_coupled_io.hpp"
#include "amr_moment_diffusion.hpp"
#include "amr_moment_owners.hpp"
#include "amr_radiation_hydro.hpp"
#include "checkpoint.hpp"
#include "dark_matter_io.hpp"
#include "silo_output.hpp"

namespace {

struct Scratch {
    std::filesystem::path path = std::filesystem::temp_directory_path() /
        ("octoII_apex_" + std::to_string(getpid()));

    Scratch() {
        if (!std::filesystem::create_directory(path))
            throw std::runtime_error("APEX test directory already exists");
    }

    ~Scratch() {
        std::error_code ec;
        std::filesystem::remove_all(path, ec);
    }
};

std::uint64_t hashValues(std::uint64_t hash, auto const &values) {
    for (double value : values)
        hash = (hash ^ std::bit_cast<std::uint64_t>(value)) * 1099511628211ULL;
    return hash;
}

bool checkUniformGrid(std::string const &prefix) {
    using Fields = std::array<std::array<std::valarray<double>, 1>, 1>;
    Fields grid;
    grid[0][0] = {1., 2., 3., 4.};
    visualization::writeSilo<2, 2>(prefix, 0, 0., .5, grid, {"rho"});
    auto const path = prefix + ".h5";
    checkpoint::transfer<true, 2, 2, 1, kSolverQuadrature, Degree::total>(path, .5, grid, {"rho"});
    Fields loaded;
    loaded[0][0].resize(4);
    checkpoint::transfer<false, 2, 2, 1, kSolverQuadrature, Degree::total>(path, .5, loaded, {"rho"});
    return (loaded[0][0] == grid[0][0]).min() && std::filesystem::file_size(prefix + ".0.silo");
}

}    // namespace

int checkApexPhysics() {
    Scratch const scratch;
    if (!checkUniformGrid((scratch.path / "grid").string())) return 1;
    auto const prefix = (scratch.path / "gas").string();
    using Gas = amr::Hydro3D;
    Gas gas(4, 0), restored(4, 0);
    gas.initialize([](auto const &) {
        return Gas::State({0, 0, 0, 1., .01, Gas::State::entropyTracer(.01)});
    });
    amr::M1Mesh light(4, 0);
    light.initialize([](amr::PointD<3> x) {
        return RadiationState<double>({0., 0., 0., 1.e-4 * (1. + .1 * x[0])});
    });
    amr::RadiationHydro coupled(gas, light, amr::coupledMu(Gas::State::kGamma),
        amr::coupledOpacity, 2.);
    constexpr double end = 1.e-5;
    double const dt = coupled.advance(0., end);
    amr::writeCheckpoint(gas, prefix + ".h5", 1, dt);
    auto const step = amr::readCheckpoint(restored, prefix + ".h5", 2 * end);
    amr::output(gas, prefix, 1, dt);
    if (dt != end || step.cycle != 1 || step.time != dt || restored.size() != gas.size() ||
        !std::filesystem::file_size(prefix + ".1.silo")) return 1;

    std::uint64_t hash = 14695981039346656037ULL;
    for (std::size_t p = 0; p < gas.size(); ++p)
        for (std::size_t f = 0; f < gas.state(p).size(); ++f)
            for (std::size_t m = 0; m < gas.state(p)[f].size(); ++m) {
                auto const &mode = gas.state(p)[f][m];
                if (!(mode == restored.state(p)[f][m]).min()) return 1;
                hash = hashValues(hash, mode);
            }
    for (std::size_t p = 0; p < light.size(); ++p)
        for (auto const &u : light.state(p))
            hash = hashValues(hash, u);

    using Line = amr::moments::PulseLine;
    Line line({{0, {0, 4}}, {0, {4, 8}}}, Line::Placement::serial, 8);
    line.initialize([](double x) { return Line::State({0., 1. + .1 * x}); });
    line.step(end);
    auto const record = [&](auto const &modes) {
        for (auto const &coefficients : modes) hash = hashValues(hash, coefficients);
    };
    line.visit([&](int, int, double, auto const &modes) { record(modes); });
    auto cube = amr::moments::DiffusionCube::start(8, -1, true);
    cube.step(end);
    cube.visit([&](int, auto const &, auto const &modes) { record(modes); });

    std::vector<dark_matter::Particle> bodies{
        {{.2, .3, .4}, {.01, 0., 0.}, .3},
        {{.8, .6, .5}, {0., .02, 0.}, .5},
        {{.5, .25, .7}, {0., 0., .03}, .2}};
    dark_matter::Parameters const config{8, 2, 1., 1., {}};
    auto expansion = config.scale.at(0.);
    dark_matter::Evolution evolution(bodies, config.width, config.length, config.constant);
    double const interval = evolution.advance(config.scale, expansion, end);
    auto const path = (scratch.path / "particles.h5").string();
    dark_matter::writeCheckpoint(path, config, {1, interval, expansion}, bodies);
    std::vector<dark_matter::Particle> copy;
    auto const snapshot = dark_matter::readCheckpoint(path, config, 2 * end, copy);
    if (interval != end || snapshot.cycle != 1 || snapshot.time != end ||
        snapshot.expansion.a != expansion.a || copy != bodies) return 1;
    for (auto const &body : copy) {
        hash = hashValues(hash, body.position);
        hash = hashValues(hash, body.momentum);
    }
    std::printf("apex_check fields=%llx cycles=%zu particle_energy=%a\n",
        static_cast<unsigned long long>(hash), coupled.lastRadiationCycles(), evolution.potentialEnergy());
    return 0;
}
