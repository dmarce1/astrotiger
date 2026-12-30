#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "mcfld/cut_cell.hpp"
#include "mcfld/material.hpp"
#include "mcfld/mesh.hpp"
#include "mcfld/physical_constants.hpp"

namespace mcfld {

enum class Boundary { periodic, reflecting, outflow };
enum class RadiationMode { hybrid, imc, diffusion };

class Distribution;
struct RadiationClock;
struct P1Currents;

struct Config {
    int nx = 16, ny = 8, nz = 8;
    Length length = make<Length>(100.0);
    double gamma = 5.0 / 3.0;
    SpecificHeat cv =
        physical_constants::boltzmann / ((gamma - 1.0) * physical_constants::atomicMass);
    Velocity lightSpeed = physical_constants::lightSpeed;
    RadiationConstant radiationConstant = physical_constants::radiation;
    MaterialOpacity materialOpacity{};
    Density sphereDensity = make<Density>(1e-7);
    Density sphereExteriorDensity = make<Density>(1e-13);
    Temperature sphereTemperature = make<Temperature>(1.0e6);
    Power sphereLuminosity =
        make<Power>(1e+7);    // Continuous central radiation power for the sphere problem.
    VelocityVector initialVelocity{};
    double cfl = 0.35;
    double diffusionThreshold = 3.0;
    double linearTolerance = 1.0e-11;
    int linearIterations = 1000;
    double couplingTolerance = 1.0e-8;
    int couplingIterations = 100;
    size_t packetsPerCell = 8;
    size_t maxPackets = 4194304;
    uint64_t seed = 42;
    Boundary boundary = Boundary::reflecting;
    RadiationMode mode = RadiationMode::hybrid;
    bool cuda = false;
    int amrLevels = 0;
    bool subcycle = false;
    std::shared_ptr<Distribution> distribution;
    double amrThreshold = 0.08;
    size_t maxCells = 524288;
    bool p1Interface = false;    // Convert whole packets and emit the combined P1 half current.
    bool subcellInterface = false;    // Reconstruct planar diffusion/MC regions inside cells.
    double subcellMinStreamingFraction =
        0.0;    // Explicit geometric regularization; zero retains exact cuts.
    double interfaceTailFraction = 1.0e-6;    // Below this history-relative weight, use analog
                                              // interface conversion; zero disables.
    bool hydro = false;    // Interface tests hold density and velocity fixed by default.
    std::string problem = "interface";
};

struct DiffusionRegion {
    double fraction = 0.0;
    bool cut = false;
    double regularizedStreamingFraction =
        0.0;                    // MC volume fraction conservatively promoted to diffusion.
    cut_cell::Plane plane{};    // Positive half-space is diffusion for a cut region.
    Position centroid{};
};

struct DiffusionFace {
    cut_cell::Polygon polygon;
    Area area{};
    Position centroid{};
    Vec3 normal{};     // Outward from the owner diffusion region.
    int other = -1;    // Owner for an embedded interface; -1 for physical exterior.
    bool coupled = false;
    int axis = -1, side = 0;      // axis=-1 identifies an embedded polygon.
    Length distance{};            // Positive centroid-to-face normal projection.
    double opticalDepth = 0.0;    // Owner half resistance, integrated from the P1 polynomial.
    double neighborOpticalDepth = 0.0;    // Reciprocal half resistance for a coupled face.
};
using DiffusionFaces = std::vector<std::vector<DiffusionFace>>;

struct Grid {
    int nx, ny, nz;
    Position lower{};    // Physical coordinates of the lower corner of the box.
    Position h;
    Volume volume;
    std::vector<Conserved> gas;
    // radiation is the comoving energy density. Streaming cells additionally
    // retain the lab packet census for the diffusion-order energy ledger.
    std::vector<EnergyDensity> radiation, radiationLab;
    // With subcell geometry, radiation is intrinsic E_D and these censuses
    // are per full Cartesian volume. Empty diffusionRegion retains legacy storage.
    std::vector<EnergyDensity> radiationStreaming;
    std::vector<DiffusionRegion> diffusionRegion;
    std::vector<MassOpacity> kappaAbsorption, kappaScattering;
    // Material-law extinction polynomials, frozen throughout each radiation attempt.
    std::vector<ExtinctionPolynomial> absorptionExtinction, scatteringExtinction;
    std::vector<unsigned char> diffusion;

    // h and volume always refer to the base lattice. Mesh topology is
    // immutable and shared across hydro stages and transport replays.
    std::shared_ptr<LeafMesh const> mesh;
    explicit Grid(Config const& config, std::shared_ptr<LeafMesh const> topology = {});
    int level(size_t cell) const {
        return mesh ? mesh->leaves[cell].level : 0;
    }
    Position spacing(size_t cell) const {
        int const depth = level(cell);
        if (!depth)
            return h;
        auto const width = h[0] / double(1u << depth);
        return {width, width, width};
    }
    Volume cellVolume(size_t cell) const {
        return mesh ? volume / double(1u << (3 * level(cell))) : volume;
    }
    std::span<int const> adjacent(size_t cell, int axis, int side) const {
        if (!mesh)
            throw std::logic_error("Use neighbor for uniform MCFLD grids");
        return mesh->adjacent(cell, axis, side);
    }
    int across(size_t cell, int axis, int side, Position const& point) const;
    bool wraps(size_t cell, int axis, int side) const;
    Boundary boundary;
    size_t size() const {
        return gas.size();
    }
    size_t index(int i, int j, int k) const;
    std::array<int, 3> coordinates(size_t cell) const;
    Position center(size_t cell) const;
    // -1 means physical boundary. Periodic neighbors wrap.
    int neighbor(size_t cell, int axis, int side, Boundary boundary) const;

private:
    friend struct TransportPatch;
    Grid(Config const& config, std::shared_ptr<LeafMesh const> topology, bool flightOnly);
};

struct Packet {
    // Fixed-grid position, lab direction, and lab photon-bundle energy.
    Position position{};
    Vec3 direction{};
    Energy energy{};
    size_t cell = 0;
    uint64_t randomState = 1;
    Time remaining{};    // time left in the current radiation step
};

struct Diagnostics {
    Energy escapedRadiation{};
    Energy escapedGas{};
    Energy injectedRadiation{};
    Energy externalWork{};    // Work received by the prescribed flow when hydro is off.
    size_t interfaceFallbackCells =
        0;    // IMC fallback decisions at interfaces or unsafe isotropization.
    size_t cutCellRegularizations =
        0;    // Cumulative retained geometry promotions, including initialization.
    size_t interfaceUnderflowTerminations =
        0;    // Subnormal reflected packet tails completed into diffusion.
    size_t interfaceAnalogTailEncounters =
        0;    // Whole-packet interface draws below the history-relative tail fraction.
    size_t interfaceAnalogTailConversions = 0;    // Accepted whole-packet interface tail draws.
    size_t censusRecoilCorrections =
        0;    // Conservative cold-gas corrections when creating a census.
    Energy mcToDiffusion{};
    Energy diffusionToMc{};
    size_t crossings = 0;
    int linearIterations = 0;
    double linearResidual = 0.0;
    int couplingIterations = 0;
    int radiationSubsteps = 0;
    size_t hydroLeafSteps = 0;
    size_t diffusionLeafSteps = 0;
    size_t migrations = 0;
    // Accepted PCG passes only. One ghost read per peer per matrix application.
    size_t diffusionGhostValues = 0, diffusionGhostReads = 0;
    int radiationRetries = 0;
    size_t stiffRadiationSteps = 0;    // Accepted L-stable retries of stiff centered relaxation.
};

// Use the auxiliary thermal reservoir when subtracting kinetic energy from
// total energy loses accuracy. A zero auxiliary is an uninitialized legacy state.
EnergyDensity internalEnergy(Conserved const& gas);
Pressure pressure(Conserved const& gas, double gamma);
Temperature temperature(Conserved const& gas, SpecificHeat cv);
Time hydroTimeStep(Grid const& grid, Config const& config);
// MUSCL primitive reconstruction, Rusanov flux, SSP RK2; rejects invalid states.
void hydroStep(Grid& grid, Config const& config, Time dt, Diagnostics& diagnostics);

void validateConfig(Config const& config);

class Radiation {
public:
    explicit Radiation(Config const& config)
      : config_(config) {
        validateConfig(config_);
    }
    void initialize(Grid& grid, Diagnostics* diagnostics = nullptr);
    void step(Grid& grid, Time dt, Diagnostics& diagnostics);
    // Call between completed timesteps. A failed transfer leaves both
    // fields and the packet census at their old resolution.
    bool regrid(Grid& grid, Diagnostics& diagnostics);
    std::vector<Packet> const& packets() const {
        return packets_;
    }
    // E in streaming cells is a census tally; E in diffusion cells is evolved.
    void updateCensus(Grid& grid) const;

private:
    friend struct Checkpoint;
    Config config_;
    std::vector<Packet> packets_;
    DiffusionFaces faces_;
    std::vector<double> sourceWeights_;    // Cell fractions of the central sphere luminosity.
    std::vector<VelocityVector>
        frameVelocity_;    // Frozen per replay; midpoint-iterated when gas evolves.
    uint64_t step_ = 0;
    void updateSource(Grid const& grid);
    void checkGrid(Grid const& grid) const;
    void checkBatch(std::vector<Packet> const& packets) const;
    void classify(Grid& grid, Diagnostics* diagnostics = nullptr,
        std::span<size_t const> kinetic = {});
    void classifySubcell(Grid& grid, Diagnostics* diagnostics, Grid const* oldMesh = nullptr,
        std::span<size_t const> kinetic = {});
    void populateRegion(std::vector<Packet>& destination, Grid const& grid, size_t cell,
        cut_cell::Polyhedron const& region, Energy energy, Time duration, bool volumeSource,
        uint64_t salt) const;
    void diffuseSubcell(Grid& grid, Time dt, std::vector<double> const& fleck,
        std::vector<EnergyDensity> const& emission,
        std::vector<EnergyDensity> const& incomingMoment, Diagnostics& diagnostics,
        double implicitness, RadiationClock clock, P1Currents* currents);
    void populateCell(std::vector<Packet>& destination, Grid const& grid, size_t cell,
        Energy energy, Time duration, bool volumeSource, uint64_t salt) const;
    void transport(Grid& grid, std::vector<Packet>& packets, Time dt,
        std::vector<double> const& fleck, std::vector<EnergyDensity>& incoming,
        std::vector<EnergyDensity>& incomingMoment, Diagnostics& diagnostics, P1Currents* currents);
    void diffuse(Grid& grid, Time dt, std::vector<double> const& fleck,
        std::vector<EnergyDensity> const& emission,
        std::vector<EnergyDensity> const& incomingMoment, Diagnostics& diagnostics,
        double implicitness, RadiationClock clock, P1Currents* currents);
    void attemptStep(Grid& grid, Time dt, Diagnostics& diagnostics, double implicitness,
        RadiationClock clock, std::span<size_t const> kinetic);
};

// Symmetric composition of SSP RK2 hydro and centered, coupled radiation.
void advanceStep(
    Grid& grid, Radiation& radiation, Config const& config, Time dt, Diagnostics& diagnostics);

double diffusionFraction(Grid const& grid, size_t cell);
EnergyDensity radiationEnergyAverage(Grid const& grid, size_t cell);
EnergyDensity comovingRadiationAverage(Grid const& grid, size_t cell);
Position cellLower(Grid const& grid, size_t cell);
cut_cell::Polyhedron diffusionPolyhedron(Grid const& grid, size_t cell);
cut_cell::Polyhedron streamingPolyhedron(Grid const& grid, size_t cell);
bool containsDiffusion(Grid const& grid, size_t cell, Position const& position);
Area sharedDiffusionArea(Grid const& grid, Config const& config, size_t cell, int axis, int side);
DiffusionFaces buildDiffusionFaces(Grid const& grid, Config const& config);
DiffusionRegion reconstructDiffusionRegion(Grid const& grid, Config const& config, size_t cell);

bool usesMaterialOpacity(Config const& config);
// Refresh cached mass opacities from the current conserved material state.
void updateMaterialOpacity(Grid& grid, Config const& config);
void initializeProblem(Grid& grid, Config const& config);
std::shared_ptr<LeafMesh const> adaptMesh(Grid const& grid, Config const& config, bool initial);
Energy totalEnergy(Grid const& grid);
void validateState(Grid const& grid, Config const& config);

}    // namespace mcfld
