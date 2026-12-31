// BSk24 transfer in a varying volume element, including the stellar exterior.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <stdexcept>

#include "relativistic_amr.hpp"

namespace {

using namespace amr::relativistic;
namespace fo = fo_ccz4;
constexpr valencia::Eos eos{1.75, true};
constexpr double floorRho = 1.e-10;
constexpr auto fine = [](auto, auto const &, int) { return 1; };
constexpr auto coarse = [](auto, auto const &, int) { return 0; };

void require(bool ok, char const *why) {
    if (!ok) throw std::runtime_error(why);
}

valencia::Parameters parameters() {
    valencia::Parameters p;
    p.hybrid = true;
    p.gamma = eos.gamma;
    p.atmosphere = {floorRho, 1.e-18};
    return p;
}

valencia::State cold(double phi, double rho) {
    auto g = fo::minkowski();
    g[fo::logPhi] = phi;
    double const pressure = std::max(1.e-18, valencia::cold(rho).pressure);
    return {g, valencia::fromPrimitive(g, {rho, {}, pressure}, eos)};
}

auto integrals(auto const &grid) {
    valencia::Conserved sum{};
    grid.visit([&](auto, auto const &u, double dv, int) {
        require(valencia::admissible(u.geometry, u.fluid, eos), "invalid transferred fluid");
        for (std::size_t f = 0; f < sum.size(); ++f) sum[f] += dv * u.fluid[f];
    });
    return sum;
}

// Even static cold states can require extra energy after restriction.
// Arithmetic averaging of exp(-3 logPhi) is larger than evaluating it
// at the mean logPhi. The inferred proper density increases at fixed tau/D.
void coldDeficit() {
    auto u = cold(-0.1, 2.e-6);
    auto const v = cold(0., 2.e-6);
    for (std::size_t f = 0; f < u.size(); ++f) u[f] = (u[f] + v[f]) / 2;
    fo::project(u.geometry);
    require(!valencia::admissible(u.geometry, u.fluid, eos) &&
        valencia::admissible(u.geometry, u.fluid, eos, nullptr, true), "missing cold deficit");
}

template <int N>
void restriction() {
    Grid<2, valencia::Coupled, N> grid({4, 1, 2, 1., true, false}, parameters());
    grid.initialize([](auto x) { return cold(0.5 * std::min(0., x[0] - 0.5), 2.e-6); }, fine);
    auto const before = integrals(grid);
    require(grid.cells() == 64 && grid.regrid(coarse), "valid sibling group must coarsen");
    require(grid.cells() == 40 && grid.rejectedCoarsenings() > 0, "must retain the cold half");
    auto const after = integrals(grid);
    for (std::size_t f = 0; f < before.size(); ++f)
        require(std::abs(after[f] - before[f]) < 1.e-19, "matter changed during restriction");
    require(!grid.floorMass() && !grid.floorEnergy(), "cold transfer injected matter or heat");
    int visits = 0;
    require(grid.regrid([&](auto, auto const &, int) { ++visits; return 1; }), "restore fine mesh");
    if constexpr (N == 1) require(visits == 40, "tagger missed cell-average siblings");
    require(grid.cells() == 64 && grid.changes() == 2, "unexpected split count");
}

void atmosphere() {
    Grid<2, valencia::Coupled, 3> grid({4, 1, 2, 1., true, false}, parameters());
    grid.initialize([](auto x) { return cold(-0.2 * x[0], floorRho); }, fine);
    auto const before = integrals(grid);
    for (int pass = 0; pass < 2; ++pass) {
        require(pass ? grid.regrid(fine) : grid.regrid(coarse), "atmosphere mesh change");
        auto const after = integrals(grid);
        require(std::abs(after[valencia::mass] - before[valencia::mass] - grid.floorMass()) < 1.e-22,
            "atmosphere baryon budget");
        require(std::abs(after[valencia::tau] - before[valencia::tau] - grid.floorEnergy()) < 1.e-24,
            "atmosphere energy budget");
        if (!pass) require(grid.floorMass() != 0 && grid.floorEnergy() != 0, "missing atmosphere correction");
    }
}

template <int N>
void openBoundary() {
    auto p = parameters();
    p.fixedMetric = true;
    Grid<2, valencia::Coupled, N> grid({4, 1, 2, 1., true, false, true}, p);
    grid.initialize([](auto x) {
        auto const g = fo::minkowski();
        return valencia::State{g, valencia::fromPrimitive(g,
            {1.e-5 * (1 + x[0]), {0.1, 0., 0.}, 1.e-6}, eos)};
    }, [](auto x, auto const &, int) { return int(x[0] > 0.5); });
    double const start = integrals(grid)[valencia::mass];
    grid.step(0.002);
    double const end = integrals(grid)[valencia::mass];
    require(grid.outwardMass() > 1.e-10 && std::abs(end - start + grid.outwardMass()) < 1.e-18,
        "open-boundary predictor flux");
    require(!grid.floorMass() && !grid.floorEnergy(), "unexpected floor on smooth flow");
    if constexpr (N == 3)
        require(grid.updates() == grid.cells() && !grid.limited() && !grid.retries(), "expected ADER-DG");
}

} // namespace

int main() try {
    coldDeficit();
    restriction<1>();
    restriction<3>();
    atmosphere();
    openBoundary<1>();
    openBoundary<3>();
    std::puts("BSk24 cold restriction, atmosphere, ADER-DG and boundary budgets passed");
} catch (std::exception const &e) {
    std::fprintf(stderr, "BSk24 AMR failed: %s\n", e.what());
    return 1;
}
