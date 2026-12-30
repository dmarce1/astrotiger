#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

#include "mcfld/core.hpp"
#include "step_checks.hpp"

namespace mcfld {

void advanceStep(
    Grid& grid, Radiation& radiation, Config const& config, Time dt, Diagnostics& diagnostics) {
    if (!(dt > Time{}) || !isfinite(dt)) {
        throw std::invalid_argument("coupled timestep must be finite and positive");
    }
    // Static prescribed material has neither advective flux nor pressure work.
    if (!config.hydro && std::all_of(grid.gas.begin(), grid.gas.end(), [](auto const& gas) {
            return gas.momentum == MomentumDensityVector{};
        })) {
        radiation.step(grid, dt, diagnostics);
        return;
    }
    Grid const savedGrid = grid;
    Radiation const savedRadiation = radiation;
    Diagnostics const savedDiagnostics = diagnostics;
    try {
        auto advanceHydro = [&]() {
            Time remaining = 0.5 * dt;
            size_t substeps = 0;
            while (remaining > Time{}) {
                Time duration = std::min(remaining, hydroTimeStep(grid, config));
                if (!(duration > Time{}) || remaining - duration == remaining ||
                    ++substeps > 100000) {
                    throw std::runtime_error(
                        "hydro half-step could not advance within its CFL limit");
                }
                for (int retry = 0;; ++retry) {
                    try {
                        // hydroTimeStep checked both fields on this unchanged grid.
                        step_detail::advanceHydro(grid, config, duration, diagnostics,
                            retry ? step_detail::Input::unchecked : step_detail::Input::checkedByCfl);
                        break;
                    } catch (std::runtime_error const&) {
                        if (retry >= 12 || duration * 0.5 == Time{}) {
                            throw;
                        }
                        duration *= 0.5;
                    }
                }
                // Packet lab energies remain fixed when the fluid frame changes.
                // Refresh the comoving diagnostic moments in streaming cells.
                radiation.updateCensus(grid);
                remaining = std::max(Time{}, remaining - duration);
            }
            return substeps;
        };
        advanceHydro();
        radiation.step(grid, dt, diagnostics);
        // Radiation can raise the sound speed. Reevaluate the hydro CFL here
        // rather than relying on the bound from the start of the full step.
        auto const substeps = advanceHydro();
        updateMaterialOpacity(grid, config);
        step_detail::validateEndpoint(grid, config, substeps && config.hydro ?
                step_detail::Endpoint::hydro : step_detail::Endpoint::external);
    } catch (...) {
        grid = savedGrid;
        radiation = savedRadiation;
        diagnostics = savedDiagnostics;
        throw;
    }
}

bool usesMaterialOpacity(Config const& config) {
    return config.materialOpacity.model == OpacityModel::kramers ||
        (config.materialOpacity.model == OpacityModel::problemDefault &&
            config.problem == "sphere");
}

void validateConfig(Config const& c) {
    validateMaterialOpacity(c.materialOpacity);
    if (c.amrLevels < 0 || c.amrLevels > 6 ||
        (c.amrLevels &&
            (c.nx != c.ny || c.nx != c.nz || c.nx > 128 ||
                size_t(c.nx) * c.ny * c.nz > c.maxCells || c.maxCells > 10000000 ||
                !(c.amrThreshold > 0 && std::isfinite(c.amrThreshold))))) {
        throw std::invalid_argument("MCFLD AMR needs cubic roots, 1-6 levels, a positive threshold "
                                    "and room for all roots in mcfld.maxCells (<= 10000000)");
    }
    if (c.subcycle && !c.amrLevels) {
        throw std::invalid_argument("MCFLD subcycling requires AMR");
    }
    if (c.p1Interface && (c.cuda || c.distribution || c.mode != RadiationMode::hybrid)) {
        throw std::invalid_argument("MCFLD P1 interface requires local CPU hybrid transport");
    }
    if (c.distribution && c.cuda && !c.amrLevels) {
        throw std::invalid_argument("Distributed uniform MCFLD requires CPU transport");
    }
    if (c.subcellInterface && c.cuda && !c.amrLevels) {
        throw std::invalid_argument("MCFLD cut-cell reconstruction requires CPU transport");
    }
#ifndef OCTOII_MCFLD_CUDA
    if (c.cuda) {
        throw std::invalid_argument("MCFLD CUDA requires a build with OCTOII_CUDA=ON");
    }
#endif
    auto positive = [](auto x) { return isfinite(x) && x > decltype(x){}; };
    if (c.nx < 1 || c.ny < 1 || c.nz < 1 || c.nx > 1024 || c.ny > 1024 || c.nz > 1024 ||
        static_cast<uint64_t>(c.nx) * c.ny * c.nz > 10000000) {
        throw std::invalid_argument(
            "grid must contain 1..1024 cells per axis and at most 10 million cells");
    }
    if (!positive(c.length) || !positive(c.cv) || !positive(c.lightSpeed) ||
        !positive(c.radiationConstant) || !isfinite(c.sphereLuminosity) ||
        c.sphereLuminosity < Power{} || !positive(c.gamma - 1.0) || !positive(c.cfl) ||
        c.cfl > 0.45 || !positive(c.linearTolerance) || c.linearTolerance > 1.0e-4 ||
        !positive(c.couplingTolerance) || c.couplingTolerance > 1.0e-3 ||
        c.linearTolerance >= c.couplingTolerance || !isfinite(c.diffusionThreshold) ||
        c.diffusionThreshold < 3.0) {
        throw std::invalid_argument(
            "invalid physical/solver parameter (require CFL <= .45, tau >= 3)");
    }
    if (!positive(c.sphereDensity) || !positive(c.sphereExteriorDensity) ||
        !positive(c.sphereTemperature)) {
        throw std::invalid_argument("sphere densities and temperature must be finite and positive");
    }
    if (!std::isfinite(c.subcellMinStreamingFraction) || c.subcellMinStreamingFraction < 0.0 ||
        c.subcellMinStreamingFraction > 1.0e-3) {
        throw std::invalid_argument("subcell-min-streaming-fraction must be in [0, 1e-3]");
    }
    if (!std::isfinite(c.interfaceTailFraction) || c.interfaceTailFraction < 0.0 ||
        c.interfaceTailFraction > 1.0) {
        throw std::invalid_argument("interface-tail-fraction must be finite and in [0, 1]");
    }
    if (c.packetsPerCell < 1 || c.packetsPerCell > 1000000 || c.maxPackets == 0 ||
        c.linearIterations < 1 || c.couplingIterations < 1) {
        throw std::invalid_argument("invalid packet or iteration count");
    }
    if (c.problem != "interface" && c.problem != "sphere" && c.problem != "equilibrium" &&
        c.problem != "diffusion" && c.problem != "streaming" && c.problem != "sod") {
        throw std::invalid_argument("unknown problem: " + c.problem);
    }
    auto const& v = c.initialVelocity;
    auto const speed = units::hypot(v[0], v[1], v[2]);
    if (!isfinite(speed) || speed >= c.lightSpeed) {
        throw std::invalid_argument("initial material velocity must be finite and below c");
    }
}

Grid::Grid(Config const& c, std::shared_ptr<LeafMesh const> topology)
  : Grid(c, std::move(topology), false) {}

Grid::Grid(Config const& c, std::shared_ptr<LeafMesh const> topology, bool flightOnly)
  : nx(c.nx)
  , ny(c.ny)
  , nz(c.nz)
  , mesh(std::move(topology))
  , boundary(c.boundary) {
    validateConfig(c);
    if (c.problem == "sphere") {
        lower = {-0.5 * c.length, -0.5 * c.length, -0.5 * c.length};
    }
    h = {c.length / static_cast<double>(nx), c.length / static_cast<double>(ny),
        c.length / static_cast<double>(nz)};
    for (Length spacing : h) {
        if (!isfinite(spacing) || spacing <= Length{}) {
            throw std::invalid_argument("grid spacing must be finite and positive");
        }
    }
    volume = h[0] * h[1] * h[2];
    if (!isfinite(volume) || volume <= Volume{}) {
        throw std::invalid_argument(
            "cell volume must be finite and positive; change the domain length");
    }
    if (c.amrLevels && !mesh) {
        mesh = LeafMesh::build(nx, boundary == Boundary::periodic, uniformlyRooted(nx), c.maxCells);
    }
    // A flight patch can also be a sparse subset of a uniform Cartesian grid.
    if (mesh && ((!c.amrLevels && !flightOnly) || mesh->leaves.size() > c.maxCells ||
        !mesh->compatible(nx, boundary == Boundary::periodic, c.amrLevels))) {
        throw std::invalid_argument("Incompatible MCFLD mesh");
    }
    size_t const count = mesh ? mesh->leaves.size() : static_cast<size_t>(nx) * ny * nz;
    gas.resize(count);
    if (c.subcellInterface)
        diffusionRegion.resize(count);
    if (!flightOnly) {
        radiation.resize(count);
        if (c.subcellInterface)
            radiationStreaming.resize(count);
        // No packet census before Radiation::initialize.
        radiationLab.assign(count, make<EnergyDensity>(-1.0));
    }
    kappaAbsorption.resize(count);
    kappaScattering.resize(count);
    diffusion.resize(count);
}

size_t Grid::index(int i, int j, int k) const {
    if (mesh)
        return mesh->locate({i, j, k}, 0);
    return (static_cast<size_t>(k) * ny + j) * nx + i;
}

std::array<int, 3> Grid::coordinates(size_t cell) const {
    if (mesh)
        return mesh->leaves[cell].index;
    return {static_cast<int>(cell % nx), static_cast<int>((cell / nx) % ny),
        static_cast<int>(cell / (static_cast<size_t>(nx) * ny))};
}

Position Grid::center(size_t cell) const {
    auto const ijk = coordinates(cell);
    auto const width = spacing(cell);
    return {lower[0] + (ijk[0] + 0.5) * width[0], lower[1] + (ijk[1] + 0.5) * width[1],
        lower[2] + (ijk[2] + 0.5) * width[2]};
}

bool Grid::wraps(size_t cell, int axis, int side) const {
    if (boundary != Boundary::periodic)
        return false;
    int const index = coordinates(cell)[axis];
    int const n = (axis == 0 ? nx : axis == 1 ? ny : nz) << level(cell);
    return side < 0 ? index == 0 : index == n - 1;
}

int Grid::across(size_t cell, int axis, int side, Position const& point) const {
    if (!mesh)
        return neighbor(cell, axis, side, boundary);
    auto const next = adjacent(cell, axis, side);
    if (next.size() == 1)
        return next.front();
    auto const middle = center(cell);
    int const a = (axis + 1) % 3, b = (axis + 2) % 3;
    return next[int(point[a] >= middle[a]) + 2 * int(point[b] >= middle[b])];
}

int Grid::neighbor(size_t cell, int axis, int side, Boundary boundary) const {
    if (mesh)
        throw std::logic_error("Use adjacent or across for MCFLD octree faces");
    std::array<int, 3> const dimensions{nx, ny, nz};
    std::array<size_t, 3> const strides{1, static_cast<size_t>(nx), static_cast<size_t>(nx) * ny};
    int const coordinate = axis == 0 ? static_cast<int>(cell % nx) :
        axis == 1                    ? static_cast<int>((cell / nx) % ny) :
                                       static_cast<int>(cell / strides[2]);
    int next = coordinate + side;
    if (next < 0 || next >= dimensions[axis]) {
        if (boundary != Boundary::periodic) {
            return -1;
        }
        next = (next + dimensions[axis]) % dimensions[axis];
    }
    return static_cast<int>(cell) + (next - coordinate) * static_cast<int>(strides[axis]);
}

void initializeProblem(Grid& grid, Config const& c) {
    for (int pass = 0;; ++pass) {
        for (size_t cell = 0; cell < grid.size(); ++cell) {
            auto const position = grid.center(cell);
            double const x = (position[0] - grid.lower[0]) / c.length;
            Density rho = make<Density>(0.001);
            Temperature temp = make<Temperature>(0.1);
            EnergyDensity energy{};
            MassOpacity absorption{}, scattering{};
            if (c.problem == "sod") {
                rho = make<Density>(x < 0.5 ? 1.0e-3 : 1.25e-4);
                Pressure const p = make<Pressure>(x < 0.5 ? 10.0 : 1.0);
                temp = p / ((c.gamma - 1.0) * rho * c.cv);
            } else if (c.problem == "equilibrium") {
                temp = make<Temperature>(1.0);
                energy = c.radiationConstant * pow<4>(temp);
                absorption = make<MassOpacity>(200.0);
                scattering = make<MassOpacity>(800.0);
            } else if (c.problem == "diffusion") {
                energy =
                    make<EnergyDensity>(1.0) * (1.0 + 0.1 * std::cos(2.0 * std::numbers::pi * x));
                scattering = make<MassOpacity>(1000.0);
            } else if (c.problem == "sphere") {
                // Radius L/4 makes the box side twice the sphere diameter.
                double const px = position[0] / c.length;
                double const py = position[1] / c.length;
                double const pz = position[2] / c.length;
                bool const inside = px * px + py * py + pz * pz <= 0.25 * 0.25;
                if (usesMaterialOpacity(c)) {
                    rho = inside ? c.sphereDensity : c.sphereExteriorDensity;
                    temp = c.sphereTemperature;
                } else {
                    // Explicit legacy numerical interface benchmark.
                    temp = make<Temperature>(0.01);
                    absorption = make<MassOpacity>(inside ? 20.0 : 0.0);
                    scattering = make<MassOpacity>(inside ? 1980.0 : 0.0);
                }
                // Radiation-free initial condition; material law applies on both sides.
                energy = EnergyDensity{};
            } else {
                double const dx = x - 0.25;
                double const dy = (position[1] - grid.lower[1]) / c.length - 0.5;
                double const dz = (position[2] - grid.lower[2]) / c.length - 0.5;
                energy = make<EnergyDensity>(
                    1.0e-3 + 10.0 * std::exp(-(dx * dx + dy * dy + dz * dz) / 0.01));
                if (c.problem == "interface") {
                    absorption = make<MassOpacity>(x < 0.5 ? 0.2 : 20.0);
                    scattering = make<MassOpacity>(x < 0.5 ? 0.0 : 1980.0);
                }
            }
            auto const& velocity = c.initialVelocity;
            EnergyDensity const kinetic = 0.5 * rho *
                (velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2]);
            grid.gas[cell] = {rho, {rho * velocity[0], rho * velocity[1], rho * velocity[2]},
                rho * c.cv * temp + kinetic, rho * c.cv * temp};
            grid.radiation[cell] = energy;
            grid.kappaAbsorption[cell] = absorption;
            grid.kappaScattering[cell] = scattering;
        }
        if (pass >= c.amrLevels)
            break;
        auto next = adaptMesh(grid, c, true);
        if (next == grid.mesh)
            break;
        grid = Grid(c, std::move(next));
    }
    updateMaterialOpacity(grid, c);
}

Energy totalEnergy(Grid const& grid) {
    Energy sum{};
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        EnergyDensity const energy = radiationEnergyAverage(grid, cell);
        sum += (grid.gas[cell].energy + energy) * grid.cellVolume(cell);
    }
    return sum;
}

void validateState(Grid const& grid, Config const& c) {
    step_detail::validateEndpoint(grid, c, step_detail::Endpoint::external);
}

void step_detail::validateEndpoint(Grid const& grid, Config const& c, Endpoint endpoint) {
#ifndef NDEBUG
    endpoint = Endpoint::external;
#endif
    // The last hydro stage checked every gas state before publishing it.
    // The census can still have changed, including both cut-cell fields.
    bool const gasChecked = endpoint == Endpoint::hydro;
    // A radiation recoil step tested the final velocity norm before
    // accepting the exchange. The census does not alter gas momentum.
    bool const momentumChecked = endpoint == Endpoint::radiation && c.hydro;
    bool const materialChecked = endpoint != Endpoint::external && usesMaterialOpacity(c);
    for (size_t cell = 0; cell < grid.size(); ++cell) {
        auto const& gas = grid.gas[cell];
        if (!gasChecked &&
            (!isfinite(gas.density) || !isfinite(gas.energy) || !isfinite(gas.thermalEnergy) ||
                gas.thermalEnergy < EnergyDensity{} ||
                (!momentumChecked && !std::all_of(gas.momentum.begin(), gas.momentum.end(),
                    [](auto value) { return isfinite(value); })))) {
            throw std::runtime_error("nonfinite gas state");
        }
        if (!grid.diffusionRegion.empty()) {
            double const fraction = grid.diffusionRegion[cell].fraction;
            if (
#ifndef NDEBUG
                !std::isfinite(fraction) ||
#endif
                !(fraction >= 0.0 && fraction <= 1.0) ||
                (fraction > 0.0) != (grid.diffusion[cell] != 0) ||
                !isfinite(grid.radiationStreaming[cell]) ||
                grid.radiationStreaming[cell] < EnergyDensity{} ||
                !isfinite(grid.radiationLab[cell]) || grid.radiationLab[cell] < EnergyDensity{}) {
                throw std::runtime_error("invalid cut-cell state in cell " + std::to_string(cell));
            }
        }
        if ((!gasChecked && (gas.density <= Density{} || gas.energy <= EnergyDensity{})) ||
            !isfinite(grid.radiation[cell]) || grid.radiation[cell] < EnergyDensity{}) {
            throw std::runtime_error("invalid state in cell " + std::to_string(cell));
        }
        // The material update already checked pressure, temperature and both
        // opacities. Prescribed opacity skips that update.
        if (materialChecked) continue;
        Pressure const p = pressure(gas, c.gamma);
        if (endpoint != Endpoint::radiation) {
            Temperature const temp = temperature(gas, c.cv);
            if (!isfinite(temp) || temp <= Temperature{})
                throw std::runtime_error("invalid state in cell " + std::to_string(cell));
        }
        if (!isfinite(p) || p <= Pressure{} ||
            !isfinite(grid.kappaAbsorption[cell]) || grid.kappaAbsorption[cell] < MassOpacity{} ||
            !isfinite(grid.kappaScattering[cell]) || grid.kappaScattering[cell] < MassOpacity{}) {
            throw std::runtime_error("invalid state in cell " + std::to_string(cell));
        }
    }
}

}    // namespace mcfld
