#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <system_error>
#include <valarray>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <silo.h>
#include <unistd.h>

#include "amr_hydro.hpp"
#include "amr_io.hpp"
#include "amr_io_fixtures.hpp"
#include "amr_regrid.hpp"
#include "cosmology.hpp"
#include "hydro_problems.hpp"
#include "srhd_problems.hpp"

namespace {

// The right half has two leaf patches at twice the resolution.
amr::Hydro::Layout split() {
    return {{0, {{0, 0}, {8, 16}}}, {1, {{16, 0}, {32, 12}}}, {1, {{16, 12}, {32, 32}}}};
}

struct AmrIO : testing::Test {
    std::filesystem::path const directory = std::filesystem::path(testing::TempDir()) /
        ("octoII_amr_io_" + std::to_string(getpid()));
    std::string const base = (directory / "X").string();
    std::string const filename = base + ".7.chk.h5";
    amr::Hydro mesh{16, 1};

    void SetUp() override {
        ASSERT_TRUE(std::filesystem::create_directory(directory));
        mesh.reset(split());
        for (size_t p = 0; p < mesh.size(); ++p) {
            auto& fields = mesh.state(p);
            for (size_t f = 0; f < fields.size(); ++f) {
                for (size_t m = 0; m < fields[f].size(); ++m) {
                    auto& values = fields[f][m];
                    for (size_t i = 0; i < values.size(); ++i) {
                        values[i] =
                            (m ? 0.0 : 1.0) + 1.e-8 * (100000 * p + 10000 * f + 1000 * m + i);
                    }
                }
            }
        }
    }

    void TearDown() override {
        std::error_code ec;
        std::filesystem::remove_all(directory, ec);
    }
};

TEST_F(AmrIO, StreamsPatchTableAcrossBatchesAndRejectsBadTail) {
    constexpr int width = 66, block = 2;
    constexpr auto mode = amr::LayoutMode::octree;
    amr::Hydro source(width, 1, mode, block), restored(width, 1, mode, block);
    source.initialize([](auto const &x) { return problems::hydroState(1 + x[0], .25, 0., 1); });
    source.regrid(amr::makeLayout<2>(width, {{{2, 3}}}, mode, block));
    ASSERT_GT(source.size(), 1024u);
    amr::writeCheckpoint(source, filename, 7, .125);
    ASSERT_EQ(amr::readCheckpoint(restored, filename).cycle, 7);
    checkFields(source, restored);

    // Read the original five-column schema independently of the batched reader.
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        auto const table = file.openDataSet("patches");
        auto const space = table.getSpace();
        hsize_t const offset[]{source.size() - 1, 0}, slab[]{1, 5};
        space.selectHyperslab(H5S_SELECT_SET, slab, offset);
        H5::DataSpace const memory(2, slab);
        std::array<int, 5> row;
        table.read(row.data(), H5::PredType::NATIVE_INT, memory, space);
        auto const &last = source.region(source.size() - 1);
        std::array<int, 5> const expected{last.level, last.box.lowerBound(0), last.box.lowerBound(1),
            last.box.upperBound(0), last.box.upperBound(1)};
        ASSERT_EQ(row, expected);
        ++row[3];
        table.write(row.data(), H5::PredType::NATIVE_INT, memory, space);
    }
    EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
    checkFields(source, restored);
}

TEST_F(AmrIO, FailedStreamedRestartReleasesBothOwnersForRetry) {
    StagedGas gas(4, 1);
    using Particle = dark_matter::Particle;
    struct Particles : amr::ParticleStream {
        std::vector<Particle> rows;
        size_t loads = 0;
        size_t count() const override { return rows.size(); }
        void beginRead(size_t n) override { rows.resize(n); }
        void load(size_t first, std::span<Particle const> block) override {
            ASSERT_EQ(block.size(), 1u);
            rows.at(first) = block.front();
            ++loads;
        }
        void fetch(size_t, std::span<Particle>) override { FAIL(); }
        void cancelRead() noexcept override { rows.clear(); }
    } particles;

    amr::Hydro3D source(4, 1);
    source.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
    source.initialize(wave3D);
    std::vector<Particle> bodies{{{.25, .5, .5}, {}, .25}, {{.75, .5, .5}, {}, .75}};
    amr::GravityCheckpoint const saved{1., 1., &bodies};
    amr::GravityCheckpoint const load{.length = 1., .constant = 1., .stream = &particles};
    amr::writeCheckpoint(source, filename, 7, .125, saved);
    // Two particles occupy separate blocks. The first is already staged when the second fails.
    auto const setMass = [&](double mass) {
        bodies.back().mass = mass;
        H5::H5File(filename, H5F_ACC_RDWR).openDataSet("particles").write(
            bodies.data(), H5::PredType::NATIVE_DOUBLE);
    };
    setMass(-1.);
    EXPECT_THROW(amr::readCheckpoint(gas, filename, 1., load), std::invalid_argument);
    EXPECT_EQ(particles.loads, 1u);
    ASSERT_EQ(gas.size(), 0u);
    ASSERT_EQ(particles.count(), 0u);

    setMass(.75);
    ASSERT_EQ(amr::readCheckpoint(gas, filename, 1., load).cycle, 7);
    EXPECT_EQ(particles.loads, 3u);
    EXPECT_THROW(amr::readCheckpoint(gas, filename, 1., saved), std::logic_error);
    EXPECT_THROW(amr::readCheckpoint(source, filename, 1., load), std::logic_error);
    EXPECT_EQ(gas.size(), source.size());
    checkFields<amr::Hydro3D>(source, gas);
    EXPECT_EQ(particles.rows, bodies);
}

TEST_F(AmrIO, CheckpointProtectsRefinementRatioAndReadsLegacyDyadicMeshes) {
    struct Restore {
        int old = globalOptions.amr.ratio;
        ~Restore() { globalOptions.amr.ratio = old; }
    } restore;
    for (int r : {2, 3, 4}) {
        SCOPED_TRACE(r);
        globalOptions.amr.ratio = r;
        amr::Hydro grid(8, 1, amr::LayoutMode::octree, 2);
        grid.initialize([](auto const &) { return problems::hydroState(1, .25, 0., 1); });
        grid.regrid(amr::makeLayout(8, {{{2, 3}}}, amr::LayoutMode::octree, 2));
        amr::writeCheckpoint(grid, filename, 1, .125);
        amr::Hydro restored(8, 1, amr::LayoutMode::octree, 2);
        amr::readCheckpoint(restored, filename);
        checkFields(grid, restored);
        globalOptions.amr.ratio = r == 2 ? 3 : 2;
        EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
        if (r == 2) {
            H5::H5File(filename, H5F_ACC_RDWR).removeAttr("refinement_ratio");
            EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
            globalOptions.amr.ratio = 2;
            amr::readCheckpoint(restored, filename);
            checkFields(grid, restored);
        }
    }
}

TEST_F(AmrIO, ShadowTaggingIsPartOfRestartPolicy) {
    struct Restore {
        bool old = globalOptions.amr.shadow;
        ~Restore() { globalOptions.amr.shadow = old; }
    } restore;
    amr::Hydro restored(16, 1);
    globalOptions.amr.shadow = false;
    amr::writeCheckpoint(mesh, filename, 7, .125);
    EXPECT_FALSE(H5::H5File(filename, H5F_ACC_RDONLY).attrExists("amr_shadow"));
    globalOptions.amr.shadow = true;
    EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
    amr::writeCheckpoint(mesh, filename, 7, .125);
    EXPECT_EQ(amr::readCheckpoint(restored, filename).cycle, 7);
    checkFields(mesh, restored);
    globalOptions.amr.shadow = false;
    EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
}

TEST_F(AmrIO, RejectsShadowPatchSplitInsideAChildGroupBeforeReset) {
    struct Restore {
        Options::Amr old = globalOptions.amr;
        ~Restore() { globalOptions.amr = old; }
    } restore;
    globalOptions.amr.shadow = true;
    for (int r : {2, 3, 5}) {
        SCOPED_TRACE(r);
        globalOptions.amr.ratio = r;
        int const w = 4 * r;
        int const cut = r + 1;
        amr::Hydro malformed(w, 1, amr::LayoutMode::patch, 2 * r);
        malformed.reset({{0, {{0, 0}, {cut, w}}}, {0, {{cut, 0}, {w, w}}}});
        malformed.initialize([](auto const &) { return problems::hydroState(2., 0., 0., 1.); });
        amr::writeCheckpoint(malformed, filename, 7, .125);
        amr::Hydro live(w, 1, amr::LayoutMode::patch, 2 * r);
        live.initialize([](auto const &) { return problems::hydroState(1., 0., 0., 1.); });
        auto const before = live.totals();
        EXPECT_THROW(amr::readCheckpoint(live, filename, .25), std::runtime_error);
        EXPECT_EQ(live.size(), 1u);
        EXPECT_EQ(live.totals(), before);
    }
}

TEST_F(AmrIO, RestoresAutomaticRegridPhase) {
    struct Restore {
        Options::Amr old = globalOptions.amr;
        ~Restore() { globalOptions.amr = old; }
    } restore;
    auto &options = globalOptions.amr;
    options.subcycle = options.regridByFineStep = true;
    options.regridInterval = 4;
    amr::RegridSchedule const schedule(options, mesh, 5);
    ASSERT_EQ(schedule.offset(), 1);
    amr::writeCheckpoint(mesh, filename, 6, 0.125, std::nullopt, schedule.offset());
    amr::Hydro restored(16, 1);
    int offset = 0;
    auto const step = amr::readCheckpoint(
        restored, filename, std::nullopt, std::nullopt, std::nullopt, &offset);
    EXPECT_EQ(offset, 1);
    amr::RegridSchedule const resumed(options, restored, offset);
    EXPECT_EQ(resumed.until(step.cycle), 1);
}

TEST_F(AmrIO, FailedCheckpointsPreserveAutomaticRegridPhase) {
    struct Restore {
        Options::Amr old = globalOptions.amr;
        ~Restore() { globalOptions.amr = old; }
    } restore;
    auto &options = globalOptions.amr;
    options.subcycle = options.regridByFineStep = true;
    options.regridInterval = 4;
    amr::writeCheckpoint(mesh, filename, 6, .125, std::nullopt, 1);
    amr::Hydro restored(16, 1);
    int offset = 3;
    auto const read = [&](std::optional<double> end = std::nullopt) {
        return amr::readCheckpoint(restored, filename, end, std::nullopt, std::nullopt, &offset);
    };
    // The final time is validated after the phase has been read.
    EXPECT_THROW(read(.0625), std::invalid_argument);
    EXPECT_EQ(offset, 3);
    for (int const invalid : {-1, 4}) {
        EXPECT_THROW(amr::writeCheckpoint(mesh, filename, 6, .125, std::nullopt, invalid),
            std::runtime_error);
    }
    EXPECT_THROW(amr::writeCheckpoint(mesh, filename, 0, .125, std::nullopt, 1),
        std::runtime_error);
    ASSERT_EQ(read().cycle, 6);
    EXPECT_EQ(offset, 1);
    int const bad = -1;
    H5::H5File(filename, H5F_ACC_RDWR).openAttribute("regrid_offset").write(
        H5::PredType::NATIVE_INT, &bad);
    EXPECT_THROW(read(), std::runtime_error);
    EXPECT_EQ(offset, 1);
    EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
    amr::writeCheckpoint(mesh, filename, 6, .125);
    read();
    EXPECT_EQ(offset, 0);
}

TEST_F(AmrIO, RestoresPatchBoundsAndAllModalFields) {
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    EXPECT_FALSE(std::filesystem::exists(filename + ".tmp"));
    amr::Hydro restored(16, 1);
    auto const step = amr::readCheckpoint(restored, filename);
    EXPECT_EQ(step.cycle, 7);
    EXPECT_EQ(step.time, 0.125);
    checkFields(mesh, restored);
}

template <typename Mesh>
void checkRestart(Mesh& mesh, std::string const& filename) {
    for (auto const method : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        if constexpr (Mesh::dimensions == 3) {
            mesh.initialize(wave3D);
        } else if constexpr (Mesh::isSrhd) {
            mesh.initialize(problems::srhdSod);
        } else {
            mesh.initialize(initSodShockTube<double, 2>);
        }
        auto const previous = mesh.state(0).getDensity()[0];
        double const time = mesh.advance(0, 1, method);
        ASSERT_GT(time, 0.);
        if constexpr (Mesh::dimensions == 3) {
            EXPECT_GT(std::abs(mesh.state(0).getDensity()[0] - previous).max(), 1.e-8);
        }
        amr::writeCheckpoint(mesh, filename, 1, time);
        Mesh restored(mesh.baseWidth(), mesh.maxLevel(), mesh.layoutMode(), mesh.blockSize(),
            mesh.omega(), mesh.scale());
        auto const step = amr::readCheckpoint(restored, filename, 1.);
        ASSERT_EQ(step.time, time);
        ASSERT_EQ(step.cycle, 1);
        checkFields(mesh, restored);
        EXPECT_EQ(mesh.advance(time, 1, method), restored.advance(step.time, 1, method));
        EXPECT_EQ(restored.lastFineSteps(), method == amr::TimeStepping::subcycle ? 2 : 1);
        EXPECT_EQ(mesh.lastCellUpdates(), restored.lastCellUpdates());
        checkFields(mesh, restored);
    }
}

TEST_F(AmrIO, RestartRebuildsInterfacesAndMatchesTheNextStep) {
    checkRestart(mesh, filename);
}

TEST_F(AmrIO, RelativisticRestartMatchesTheNextStepAndRejectsEuler) {
    amr::HydroImpl<amr::Hydro::RK, 2, SRHDStateHLLC> srhd(16, 1);
    srhd.reset(split());
    checkRestart(srhd, filename);
    EXPECT_THROW(amr::readCheckpoint(mesh, filename), std::runtime_error);
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    EXPECT_THROW(amr::readCheckpoint(srhd, filename), std::runtime_error);
}

TEST_F(AmrIO, AderRestartMatchesTheNextStepForBothTimeSteppingModes) {
    amr::AderHydro aderMesh(16, 1);
    aderMesh.reset(split());
    checkRestart(aderMesh, filename);
}

template <typename Mesh>
void checkRestart3D(std::string const& filename) {
    Mesh patches(8, 1);
    patches.reset(split3D());
    checkRestart(patches, filename);

    constexpr auto mode = amr::LayoutMode::octree;
    Mesh tree(8, 1, mode, 4);
    tree.reset(amr::makeLayout<3>(8, {{{2, 5, 1}}}, mode, 4));
    ASSERT_EQ(tree.size(), 15u);
    checkRestart(tree, filename);
}

TEST_F(AmrIO, ThreeDimensionalPatchAndOctreeRestartsMatchRungeKutta) {
    checkRestart3D<amr::Hydro3D>(filename);
}

TEST_F(AmrIO, ThreeDimensionalPatchAndOctreeRestartsMatchAder) {
    checkRestart3D<amr::AderHydro3D>(filename);
}

TEST_F(AmrIO, RotatingRestartPreservesModesAndRequiresTheSameAngularVelocity) {
    using Omega = Options::Grid::Omega;
    constexpr auto mode = amr::LayoutMode::patch;
    amr::Hydro3D cube(8, 1, mode, 4, {0.1, -0.2, 0.3});
    cube.reset(split3D());
    checkRestart(cube, filename);
    // With a = 1 the two rotation clocks coincide, including for version 3.
    amr::Hydro3D same(8, 1, mode, 4, {0.1, -0.2, 0.3, RotationClock::supercomoving});
    EXPECT_EQ(amr::readCheckpoint(same, filename).cycle, 1);
    for (auto const& omega : {Omega{}, Omega{-0.1, -0.2, 0.3}, Omega{0.1, 0.2, 0.3},
             Omega{0.1, -0.2, -0.3}}) {
        amr::Hydro3D other(8, 1, mode, 4, omega);
        EXPECT_THROW(amr::readCheckpoint(other, filename), std::runtime_error);
        EXPECT_EQ(other.size(), 1u);
    }
    amr::Hydro3D fixed(8, 1);
    fixed.initialize(wave3D);
    amr::writeCheckpoint(fixed, filename, 1, 0.25);
    auto const before = cube.totals();
    EXPECT_THROW(amr::readCheckpoint(cube, filename), std::runtime_error);
    EXPECT_EQ(cube.totals(), before);
}

TEST_F(AmrIO, ExpandingRestartPreservesModesAndRequiresTheSameScaleHistory) {
    using Scale = cosmology::ScaleFactor;
    constexpr auto mode = amr::LayoutMode::patch;
    amr::Hydro3D linear(8, 1, mode, 4, {}, {.initial = 0.75, .rate = 0.25});
    linear.reset(split3D());
    checkRestart(linear, filename);
    {
        H5::H5File file(filename, H5F_ACC_RDONLY);
        int version = 0;
        file.openAttribute("octoII_amr_version").read(H5::PredType::NATIVE_INT, &version);
        EXPECT_EQ(version, 5);
    }
    auto const reject = [&]<typename Mesh>(Mesh const&, Scale const& scale) {
        Mesh other(8, 1, mode, 4, {}, scale);
        EXPECT_THROW(amr::readCheckpoint(other, filename), std::runtime_error);
        EXPECT_EQ(other.size(), 1u);
    };
    reject(linear, {});
    reject(linear, {.initial = 1, .rate = 0.25});
    reject(linear, {.initial = 0.75, .rate = 0.5});

    Scale model{.initial = 0.75, .hubbleConstant = 0.1};
    amr::AderHydro3D cosmological(8, 1, mode, 4, {}, model);
    cosmological.reset(split3D());
    checkRestart(cosmological, filename);
    reject(cosmological, linear.scale());
    reject(cosmological, {.initial = 0.75, .hubbleConstant = 0.2});
    reject(cosmological,
        {.initial = 0.75, .hubbleConstant = 0.1, .omegaMatter = 0.25, .omegaLambda = 0.75});
    reject(cosmological,
        {.initial = 0.75, .hubbleConstant = 0.1, .omegaRadiation = 0.01, .omegaCurvature = -0.01});
    model.contracting = true;
    reject(cosmological, model);

    amr::Hydro3D fixed(8, 1);
    fixed.initialize(wave3D);
    amr::writeCheckpoint(fixed, filename, 1, 0.25);
    auto const before = linear.totals();
    EXPECT_THROW(amr::readCheckpoint(linear, filename), std::runtime_error);
    EXPECT_EQ(linear.totals(), before);
}

TEST_F(AmrIO, RotatingExpansionRestartsExactlyAndRequiresTheSameClock) {
    using Omega = Options::Grid::Omega;
    constexpr auto mode = amr::LayoutMode::patch;
    constexpr cosmology::ScaleFactor scale{.initial = 0.75, .hubbleConstant = 0.1};
    for (auto const clock : {RotationClock::physical, RotationClock::supercomoving}) {
        SCOPED_TRACE(int(clock));
        Omega const omega{0.1, -0.2, 0.3, clock};
        auto const continuation = [&]<typename Mesh>() {
            Mesh cube(4, 1, mode, 4, omega, scale);
            cube.reset({{0, {{0, 0, 0}, {2, 4, 4}}}, {1, {{4, 0, 0}, {8, 8, 8}}}});
            checkRestart(cube, filename);
        };
        continuation.operator()<amr::Hydro3D>();
        continuation.operator()<amr::AderHydro3D>();
        {
            H5::H5File file(filename, H5F_ACC_RDONLY);
            int version = 0;
            file.openAttribute("octoII_amr_version").read(H5::PredType::NATIVE_INT, &version);
            EXPECT_EQ(version, 7);
        }
        auto const reject = [&](Omega spin, cosmology::ScaleFactor law) {
            amr::AderHydro3D other(4, 1, mode, 4, spin, law);
            EXPECT_THROW(amr::readCheckpoint(other, filename), std::runtime_error);
            EXPECT_EQ(other.size(), 1u);
        };
        auto other = omega;
        other.clock = clock == RotationClock::physical ? RotationClock::supercomoving :
                                                         RotationClock::physical;
        reject(other, scale);
        reject({0.1, -0.2, -0.3, clock}, scale);
        reject({}, scale);
        reject(omega, {});
        reject(omega, {.initial = 0.75, .hubbleConstant = 0.2});
    }
}

TEST_F(AmrIO, VersionDowngradeCannotDiscardFrameOrGravityMetadata) {
    using Mesh = amr::Hydro3D;
    using Omega = Options::Grid::Omega;
    using Scale = cosmology::ScaleFactor;
    constexpr auto mode = amr::LayoutMode::patch;
    constexpr Scale scale{.initial = .75};
    auto const reject = [&](Mesh& source, Mesh& destination, int version,
                            std::optional<amr::GravityCheckpoint> gravity = {}) {
        source.initialize(wave3D);
        amr::writeCheckpoint(source, filename, 7, .125, gravity);
        {
            H5::H5File file(filename, H5F_ACC_RDWR);
            file.openAttribute("octoII_amr_version").write(H5::PredType::NATIVE_INT, &version);
        }
        EXPECT_THROW(amr::readCheckpoint(destination, filename), std::runtime_error);
    };
    Mesh fixed(4, 0), expanding(4, 0, mode, 4, {}, scale);
    Mesh rotating(4, 0, mode, 4, Omega{0, 0, 1}, scale);
    reject(expanding, fixed, 2);
    reject(rotating, expanding, 5);
    reject(fixed, fixed, 2, amr::GravityCheckpoint{1., 1.});
}

TEST_F(AmrIO, FixedEulerRejectsOrphanedExpansionAndMagneticData) {
    amr::Hydro restored(16, 1);
    auto const size = restored.size();
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    for (auto name : {"scale_factor", "scale_derivative", "mhd_ct"}) {
        SCOPED_TRACE(name);
        {
            H5::H5File file(filename, H5F_ACC_RDWR);
            file.createAttribute(name, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR));
        }
        EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
        EXPECT_EQ(restored.size(), size);
        H5::H5File(filename, H5F_ACC_RDWR).removeAttr(name);
    }
    for (auto name : {"ct_background", "ct_potential"}) {
        SCOPED_TRACE(name);
        {
            H5::H5File file(filename, H5F_ACC_RDWR);
            file.createDataSet(name, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR));
        }
        EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
        EXPECT_EQ(restored.size(), size);
        H5::H5File(filename, H5F_ACC_RDWR).unlink(name);
    }
    EXPECT_EQ(amr::readCheckpoint(restored, filename).cycle, 7);
    checkFields(mesh, restored);
}

TEST_F(AmrIO, VersionOneRestoresOnlyTwoDimensionalPatchLayouts) {
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        int const version = 1;
        file.openAttribute("octoII_amr_version").write(H5::PredType::NATIVE_INT, &version);
    }
    amr::Hydro restored(16, 1);
    EXPECT_THROW(amr::readCheckpoint(restored, filename), std::runtime_error);
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        file.removeAttr("dimensions");
        file.removeAttr("layout_mode");
        file.removeAttr("block_size");
    }
    EXPECT_EQ(amr::readCheckpoint(restored, filename).cycle, 7);
    checkFields(mesh, restored);
    amr::Hydro tree(16, 1, amr::LayoutMode::octree);
    EXPECT_THROW(amr::readCheckpoint(tree, filename), std::runtime_error);
    amr::Hydro3D cube(16, 1);
    EXPECT_THROW(amr::readCheckpoint(cube, filename), std::runtime_error);
}

TEST_F(AmrIO, RejectsMismatchedDimensionsLayoutAndBlockSizeBeforeReset) {
    amr::Hydro3D tree(8, 1, amr::LayoutMode::octree, 4);
    tree.initialize(wave3D);
    amr::writeCheckpoint(tree, filename, 1, 0.125);
    amr::Hydro plane(8, 1, amr::LayoutMode::octree, 4);
    amr::Hydro3D patches(8, 1);
    auto const planeSize = plane.size();
    amr::Hydro3D otherBlocks(8, 1, amr::LayoutMode::octree, 8);
    EXPECT_THROW(amr::readCheckpoint(plane, filename), std::runtime_error);
    EXPECT_THROW(amr::readCheckpoint(patches, filename), std::runtime_error);
    EXPECT_THROW(amr::readCheckpoint(otherBlocks, filename), std::runtime_error);
    EXPECT_EQ(plane.size(), planeSize);
    EXPECT_EQ(patches.size(), 1u);
    EXPECT_EQ(otherBlocks.size(), 1u);
}

TEST_F(AmrIO, RejectsOversizedPatchBeforeReadingFieldData) {
    amr::Hydro3D cube(4, 9);
    cube.initialize(wave3D);
    amr::writeCheckpoint(cube, filename, 7, 0.125);
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        int const patch[] = {9, 0, 0, 0, 2048, 2048, 2048};
        file.openDataSet("patches").write(patch, H5::PredType::NATIVE_INT);
    }
    auto const before = cube.totals();
    EXPECT_THROW(amr::readCheckpoint(cube, filename), std::overflow_error);
    EXPECT_EQ(cube.totals(), before);
}

TEST_F(AmrIO, RejectsUnusableTimeAndCycleBeforeReset) {
    constexpr int last = std::numeric_limits<int>::max();
    amr::writeCheckpoint(mesh, filename, last, 0.125);
    amr::Hydro restored(16, 1);
    for (double end : {std::numeric_limits<double>::quiet_NaN(),
             std::numeric_limits<double>::infinity()}) {
        EXPECT_THROW(amr::readCheckpoint(restored, filename, end), std::invalid_argument);
    }
    EXPECT_THROW(amr::readCheckpoint(restored, filename, 0.1), std::invalid_argument);
    EXPECT_THROW(amr::readCheckpoint(restored, filename, 0.2), std::overflow_error);
    EXPECT_EQ(restored.size(), 1u);
    EXPECT_EQ(amr::readCheckpoint(restored, filename, 0.125).cycle, last);
}

TEST_F(AmrIO, RejectsChangedLimiterButAcceptsLegacyCheckpoint) {
    struct Restore {
        double old = globalOptions.hydro.fuShuThreshold;
        ~Restore() { globalOptions.hydro.fuShuThreshold = old; }
    } restore;
    globalOptions.hydro.fuShuThreshold = .15;
    amr::writeCheckpoint(mesh, filename, 7, .125);
    globalOptions.hydro.fuShuThreshold = 0;
    EXPECT_THROW(amr::readCheckpoint(mesh, filename), std::runtime_error);
    H5::H5File(filename, H5F_ACC_RDWR).removeAttr("fu_shu_threshold");
    EXPECT_EQ(amr::readCheckpoint(mesh, filename).cycle, 7);
}

TEST_F(AmrIO, FailedWritesKeepThePriorCheckpointAndUnownedFiles) {
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    EXPECT_THROW(amr::writeCheckpoint(mesh, filename, -1, 0.25), std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(filename + ".tmp"));
    std::ofstream(filename + ".tmp") << "occupied";
    EXPECT_THROW(amr::writeCheckpoint(mesh, filename, 8, 0.25), std::runtime_error);
    std::string marker;
    std::ifstream(filename + ".tmp") >> marker;
    EXPECT_EQ(marker, "occupied");
    EXPECT_EQ(amr::readCheckpoint(mesh, filename).cycle, 7);

    std::ofstream(base + ".7.silo.tmp") << "busy";
    EXPECT_THROW(amr::output(mesh, base, 7, 0.125), std::runtime_error);
    std::ifstream(base + ".7.silo.tmp") >> marker;
    EXPECT_EQ(marker, "busy");
    EXPECT_FALSE(std::filesystem::exists(base + ".visit"));
}

TEST_F(AmrIO, InvalidAveragesAndNonfiniteModesLeaveLiveStateUnchanged) {
    amr::Hydro3D saved(8, 1);
    saved.reset(split3D());
    saved.initialize(wave3D);
    amr::Hydro3D live(8, 1);
    live.initialize(wave3D);
    auto const original = live.state(0).getDensity()[0];
    auto const reject = [&](double& coefficient, double value) {
        double const prior = coefficient;
        coefficient = value;
        amr::writeCheckpoint(saved, filename, 1, 0.125);
        coefficient = prior;
        EXPECT_THROW(amr::readCheckpoint(live, filename), std::runtime_error);
        ASSERT_EQ(live.size(), 1u);
        EXPECT_TRUE((live.state(0).getDensity()[0] == original).min());
    };
    reject(saved.state(2).getTau()[0][0], 0.);
    reject(saved.state(2)[2][1][0], std::numeric_limits<double>::quiet_NaN());
}

TEST_F(AmrIO, RejectsInvalidFluxNodesBeforeResuming) {
    amr::Hydro3D saved(8, 1);
    saved.reset(split3D());
    saved.initialize(wave3D);
    saved.state(2)[amr::Hydro3D::dimensions][1][0] = 10.;
    amr::writeCheckpoint(saved, filename, 1, 0.125);
    amr::Hydro3D live(8, 1);
    live.initialize(wave3D);
    auto const original = live.totals();
    EXPECT_THROW(amr::readCheckpoint(live, filename, 0.25), std::runtime_error);
    EXPECT_EQ(live.size(), 1u);
    EXPECT_EQ(live.totals(), original);
    EXPECT_EQ(amr::readCheckpoint(live, filename, 0.125).cycle, 1);
}

TEST_F(AmrIO, RejectsMissingChunksBeforeReset) {
    amr::writeCheckpoint(mesh, filename, 7, .125);
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        auto space = file.openDataSet("s_x").getSpace();
        file.unlink("s_x");
        H5::DSetCreatPropList properties;
        hsize_t const chunk[] = {1, 16}, offset[] = {0, 0};
        properties.setChunk(2, chunk);
        auto const& type = H5::PredType::NATIVE_DOUBLE;
        auto const data = file.createDataSet("s_x", type, space, properties);
        space.selectHyperslab(H5S_SELECT_SET, chunk, offset);
        std::array<double, 16> const zeros{};
        data.write(zeros.data(), type, H5::DataSpace(2, chunk), space);
    }
    amr::Hydro live(16, 1);
    EXPECT_THROW(amr::readCheckpoint(live, filename), std::runtime_error);
    EXPECT_EQ(live.size(), 1u);
}

TEST_F(AmrIO, RejectsMissingMomentumPayloadBeforeReset) {
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        auto const space = file.openDataSet("s_x").getSpace();
        file.unlink("s_x");
        file.createDataSet("s_x", H5::PredType::NATIVE_DOUBLE, space);
    }
    amr::Hydro live(16, 1);
    EXPECT_THROW(amr::readCheckpoint(live, filename), std::runtime_error);
    EXPECT_EQ(live.size(), 1u);
}

TEST_F(AmrIO, RejectsIncompatibleConfigurationAndIncompleteFieldsBeforeReset) {
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    amr::Hydro wrongWidth(32, 1);
    EXPECT_THROW(amr::readCheckpoint(wrongWidth, filename), std::runtime_error);
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        file.unlink("tau");
        hsize_t const shape[] = {1, 1};
        file.createDataSet("tau", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, shape));
    }
    double const before = mesh.state(2).getDensity()[0][0];
    EXPECT_THROW(amr::readCheckpoint(mesh, filename), std::runtime_error);
    ASSERT_EQ(mesh.size(), 3u);
    EXPECT_EQ(mesh.state(2).getDensity()[0][0], before);
}

template <typename Mesh>
void checkSilo(Mesh const &mesh, std::string const &base, double time, double length = 1) {
    EXPECT_FALSE(std::filesystem::exists(base + ".7.silo.tmp"));
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBOpen((base + ".7.silo").c_str(), DB_HDF5, DB_READ), DBClose);
    ASSERT_TRUE(file);
    std::unique_ptr<DBmultimesh, decltype(&DBFreeMultimesh)> blocks(
        DBGetMultimesh(file.get(), "mesh"), DBFreeMultimesh);
    std::unique_ptr<DBmultivar, decltype(&DBFreeMultivar)> vars(
        DBGetMultivar(file.get(), Mesh::dimensions == 3 ? "s_z_1" : "rho_1"), DBFreeMultivar);
    ASSERT_TRUE(blocks);
    ASSERT_TRUE(vars);
    ASSERT_EQ(blocks->nblocks, int(mesh.size()));
    ASSERT_EQ(vars->nvars, blocks->nblocks);
    for (int p = 0; p < blocks->nblocks; ++p) {
        auto const& region = mesh.region(p);
        auto const& box = region.box;
        double const h = std::ldexp(1.0 / mesh.baseWidth(), -region.level);
        std::unique_ptr<DBquadmesh, decltype(&DBFreeQuadmesh)> block(
            DBGetQuadmesh(file.get(), blocks->meshnames[p]), DBFreeQuadmesh);
        ASSERT_TRUE(block);
        EXPECT_EQ(blocks->meshtypes[p], DB_QUAD_RECT);
        EXPECT_EQ(block->coordtype, DB_COLLINEAR);
        EXPECT_EQ(block->cycle, 7);
        EXPECT_EQ(block->dtime, time);
        EXPECT_EQ(block->major_order, DB_COLMAJOR);
        ASSERT_EQ(block->datatype, DB_DOUBLE);
        ASSERT_EQ(block->ndims, Mesh::dimensions);
        for (int d = 0; d < Mesh::dimensions; ++d) {
            ASSERT_EQ(block->dims[d], box.span(d) + 1);
            auto const* axis = static_cast<double const*>(block->coords[d]);
            for (int i = 0; i < block->dims[d]; ++i) {
                EXPECT_DOUBLE_EQ(axis[i], length * h * (box.lowerBound(d) + i));
            }
        }
        std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
            DBGetQuadvar(file.get(), vars->varnames[p]), DBFreeQuadvar);
        ASSERT_TRUE(var);
        ASSERT_EQ(var->ndims, Mesh::dimensions);
        for (int d = 0; d < Mesh::dimensions; ++d) {
            ASSERT_EQ(var->dims[d], box.span(d));
        }
        ASSERT_EQ(var->nels, box.volume());
        EXPECT_EQ(var->centering, DB_ZONECENT);
        EXPECT_EQ(var->major_order, DB_COLMAJOR);
        ASSERT_EQ(var->datatype, DB_DOUBLE);
        // VisIt indexes DB_COLMAJOR data with the last axis varying fastest.
        // Field two is rho in 2D and s_z in 3D.
        forEach(box, [&](auto const& point) {
            size_t index = 0;
            for (int d = 0; d < Mesh::dimensions; ++d) {
                index = index * var->dims[d] + (point[d] - box.lowerBound(d));
            }
            EXPECT_EQ(static_cast<double const*>(var->vals[0])[index],
                mesh.state(p)[2][1][box.flatten(point)]);
        });
    }
}

TEST_F(AmrIO, RejectsShortModeBuffersBeforePublishing) {
    amr::writeCheckpoint(mesh, filename, 7, .125);
    auto& values = mesh.state(1)[2][1];
    values.resize(values.size() - 1);
    EXPECT_THROW(amr::output(mesh, base, 8, .25), std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(base + ".8.silo"));
    EXPECT_FALSE(std::filesystem::exists(base + ".visit"));
    EXPECT_THROW(amr::writeCheckpoint(mesh, filename, 8, .25), std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(filename + ".tmp"));
    amr::Hydro restored(16, 1);
    EXPECT_EQ(amr::readCheckpoint(restored, filename).cycle, 7);
}

TEST_F(AmrIO, SiloUsesPhysicalPatchCoordinatesAndSharedVariableOrdering) {
    constexpr double time = 0.123456789012345;
    amr::output(mesh, base, 0, 0);
    amr::output(mesh, base, 8, 0.25);
    amr::output(mesh, base, 7, time, true);
    std::ifstream index(base + ".visit");
    std::string series;
    std::getline(index, series, '\0');
    EXPECT_EQ(series, "!NBLOCKS 1\nX.0.silo\nX.7.silo\n");

    checkSilo(mesh, base, time);
}

TEST_F(AmrIO, SiloPreservesThreeDimensionalCoordinatesAndVerticalMomentum) {
    amr::Hydro3D cube(8, 1);
    cube.reset(split3D());
    cube.initialize(wave3D);
    double const time = cube.advance(0., 1.);
    amr::output(cube, base, 7, time);
    checkSilo(cube, base, time);
}

TEST_F(AmrIO, SiloMatchesNonDyadicSeamExactlyInFixedAndRotatingFrames) {
    struct Restore {
        int old = globalOptions.amr.ratio;
        ~Restore() { globalOptions.amr.ratio = old; }
    } restore;
    globalOptions.amr.ratio = 5;
    constexpr double time = 0.125;
    for (double spin : {0., 1.}) {
        SCOPED_TRACE(spin);
        amr::Hydro3D cube(12, 1, amr::LayoutMode::patch, 4, {spin, 0., 0.});
        // Refine only a 2 x 2 x 2 corner. Multiplying by rounded reciprocals
        // gives different x coordinates for 10/12 and 50/60 at the same vertex.
        cube.reset({{0, {{0, 0, 0}, {10, 12, 12}}}, {1, {{50, 0, 0}, {60, 10, 10}}},
            {0, {{10, 2, 0}, {12, 12, 12}}}, {0, {{10, 0, 2}, {12, 2, 12}}}});
        cube.initialize(wave3D);
        auto const prefix = base + (spin ? "_rotating" : "_fixed");
        amr::output(cube, prefix, 7, time);
        std::unique_ptr<DBfile, decltype(&DBClose)> file(
            DBOpen((prefix + ".7.silo").c_str(), DB_HDF5, DB_READ), DBClose);
        ASSERT_TRUE(file);
        auto const expected = cube.frame(time).toInertialPosition({10. / 12, 0., 0.});
        for (int p : {0, 1}) {
            auto const path = "/patch" + std::to_string(p) + "/mesh";
            std::unique_ptr<DBquadmesh, decltype(&DBFreeQuadmesh)> block(
                DBGetQuadmesh(file.get(), path.c_str()), DBFreeQuadmesh);
            ASSERT_TRUE(block);
            ASSERT_EQ(block->datatype, DB_DOUBLE);
            ASSERT_EQ(block->coordtype, spin ? DB_NONCOLLINEAR : DB_COLLINEAR);
            auto const vertices = cube.region(p).box.pad({0, 1});
            auto const node = vertices.flatten({p ? 50 : 10, 0, 0});
            for (int d = 0; d < 3; ++d) {
                auto const *axis = static_cast<double const *>(block->coords[d]);
                auto const index = spin ? node : (p == 0 && d == 0 ? 10 : 0);
                EXPECT_EQ(axis[index], expected[d]);
            }
        }
    }
}

TEST_F(AmrIO, StationaryGasUsesParticleBoxOnFreshAndRestartedSnapshots) {
    amr::Hydro3D cube(8, 1);
    cube.reset(split3D());
    cube.initialize(wave3D);
    constexpr double length = 3.25;
    for (bool restart : {false, true}) {
        amr::output(cube, base, 7, 0.125, restart, length);
        checkSilo(cube, base, 0.125, length);
    }
    EXPECT_THROW(amr::output(cube, base, 8, 0.25, false, 0.), std::invalid_argument);
}

TEST_F(AmrIO, ExpandingSiloUsesPhysicalCoordinatesAndPeculiarConservedFields) {
    amr::Hydro3D cube(8, 1, amr::LayoutMode::patch, 4, {}, {.initial = 1.5, .rate = 1.});
    cube.reset(split3D());
    cube.initialize(wave3D);
    // Give even the constant entropy tracer a nonzero higher mode.
    cube.state(0).getTau()[1][0] = 0.001;
    auto const before = cube.totals();
    amr::output(cube, base, 7, 0.5);
    EXPECT_EQ(cube.totals(), before);
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBOpen((base + ".7.silo").c_str(), DB_HDF5, DB_READ), DBClose);
    ASSERT_TRUE(file);
    // At t=1/2 the scale is 2. Momentum, density, energy and tau carry
    // powers 4, 3, 5 and 3 respectively in the stored supercomoving modes.
    constexpr std::array factors{16., 16., 16., 8., 32., 8.};
    auto const names = amr::Hydro3D::State::getFieldNames();
    ASSERT_EQ(names.size(), factors.size());
    for (size_t p = 0; p < cube.size(); ++p) {
        auto const prefix = "/patch" + std::to_string(p) + "/";
        auto const& region = cube.region(p);
        double const h = 1. / (cube.baseWidth() << region.level);
        std::unique_ptr<DBquadmesh, decltype(&DBFreeQuadmesh)> block(
            DBGetQuadmesh(file.get(), (prefix + "mesh").c_str()), DBFreeQuadmesh);
        ASSERT_TRUE(block);
        ASSERT_EQ(block->coordtype, DB_COLLINEAR);
        ASSERT_EQ(block->datatype, DB_DOUBLE);
        ASSERT_EQ(block->ndims, 3);
        for (int d = 0; d < 3; ++d) {
            ASSERT_EQ(block->dims[d], region.box.span(d) + 1);
            auto const* axis = static_cast<double const*>(block->coords[d]);
            for (int i = 0; i < block->dims[d]; ++i) {
                EXPECT_EQ(axis[i], 2 * h * (region.box.lowerBound(d) + i) - 0.5);
            }
        }
        for (size_t f = 0; f < names.size(); ++f) {
            auto const& modes = cube.state(p)[f];
            for (size_t m = 0; m < modes.size(); ++m) {
                auto const path = prefix + names[f] + "_" + std::to_string(m);
                std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
                    DBGetQuadvar(file.get(), path.c_str()), DBFreeQuadvar);
                ASSERT_TRUE(var);
                ASSERT_EQ(var->datatype, DB_DOUBLE);
                ASSERT_EQ(var->nels, int(modes[m].size()));
                auto const* values = static_cast<double const*>(var->vals[0]);
                for (int i = 0; i < var->nels; ++i) {
                    EXPECT_EQ(values[i], modes[m][i] / factors[f]);
                }
            }
        }
    }
}

TEST_F(AmrIO, RotatedOutputValidatesAllMomentumComponentsBeforeMixing) {
    amr::Hydro3D cube(4, 0, amr::LayoutMode::patch, 4, {1, 2, 3});
    cube.initialize(wave3D);
    cube.state(0)[2][0].resize(0);
    EXPECT_THROW(amr::output(cube, base, 8, .25), std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(base + ".8.silo"));
}

// A positive third turn about (1,1,1) maps (x,y,z) to (z,x,y).
void checkThirdTurn(std::string const& base, amr::Hydro3D& cube, double time, double a) {
    cube.reset(split3D());
    cube.initialize(wave3D);
    auto const before = cube.totals();
    amr::output(cube, base, 7, time);
    EXPECT_EQ(cube.totals(), before);
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBOpen((base + ".7.silo").c_str(), DB_HDF5, DB_READ), DBClose);
    ASSERT_TRUE(file);
    std::unique_ptr<DBmultimesh, decltype(&DBFreeMultimesh)> blocks(
        DBGetMultimesh(file.get(), "mesh"), DBFreeMultimesh);
    ASSERT_TRUE(blocks);
    ASSERT_EQ(blocks->nblocks, int(cube.size()));
    auto const names = EulerStateHLLC<double, 3>::getFieldNames();
    for (int p = 0; p < blocks->nblocks; ++p) {
        auto const& region = cube.region(p);
        double const h = std::ldexp(1.0 / cube.baseWidth(), -region.level);
        std::unique_ptr<DBquadmesh, decltype(&DBFreeQuadmesh)> block(
            DBGetQuadmesh(file.get(), blocks->meshnames[p]), DBFreeQuadmesh);
        ASSERT_TRUE(block);
        EXPECT_EQ(blocks->meshtypes[p], DB_QUAD_CURV);
        ASSERT_EQ(block->coordtype, DB_NONCOLLINEAR);
        EXPECT_EQ(block->major_order, DB_COLMAJOR);
        auto const vertices = region.box.pad({0, 1});
        ASSERT_EQ(block->nnodes, vertices.volume());
        forEach(vertices, [&](auto const& point) {
            for (int d = 0; d < 3; ++d) {
                auto const* coord = static_cast<double const*>(block->coords[d]);
                double const q = point[(d + 2) % 3] * h;
                EXPECT_NEAR(coord[vertices.flatten(point)], 0.5 + a * (q - 0.5), a * 1.e-15);
            }
        });
        for (int f = 0; f < int(names.size()); ++f) {
            int const source = f < 3 ? (f + 2) % 3 : f;
            constexpr std::array powers{4, 4, 4, 3, 5, 3};
            double const factor = std::pow(a, powers[f]);
            for (int m : {0, 1}) {
                auto const path = "/patch" + std::to_string(p) + "/" + names[f] + "_" +
                    std::to_string(m);
                std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
                    DBGetQuadvar(file.get(), path.c_str()), DBFreeQuadvar);
                ASSERT_TRUE(var);
                auto const& expected = cube.state(p)[source][m];
                ASSERT_EQ(var->nels, int(expected.size()));
                for (int i = 0; i < var->nels; ++i) {
                    EXPECT_NEAR(static_cast<double const*>(var->vals[0])[i],
                        expected[i] / factor, 1.e-15);
                }
            }
        }
    }
}

TEST_F(AmrIO, SiloRotatesPatchVerticesAndInertialMomentumTogether) {
    double const time = 2 * std::numbers::pi / (3 * std::numbers::sqrt3);
    amr::Hydro3D cube(8, 1, amr::LayoutMode::patch, 4, {1, 1, 1});
    checkThirdTurn(base, cube, time, 1);
}

TEST_F(AmrIO, SiloCombinesExpansionAndRotationOnBothClocks) {
    // For a(t) = 1 + t, one physical time unit spans half a supercomoving unit.
    for (auto const clock : {RotationClock::physical, RotationClock::supercomoving}) {
        double const elapsed = clock == RotationClock::physical ? 1. : 0.5;
        double const w = 2 * std::numbers::pi / (3 * std::numbers::sqrt3 * elapsed);
        amr::Hydro3D cube(8, 1, amr::LayoutMode::patch, 4, {w, w, w, clock}, {.rate = 1.});
        checkThirdTurn(base + std::to_string(int(clock)), cube, 1, 2);
    }
}

}    // namespace
