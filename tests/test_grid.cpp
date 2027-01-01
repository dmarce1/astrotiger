// Check refinement coordinates, Silo snapshots and DG checkpoints.
#include <array>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <valarray>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <silo.h>
#include <fcntl.h>
#include <sys/file.h>
#include <sys/wait.h>
#include <unistd.h>

#include "face.hpp"
#include "hydro_boundary.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_state.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "runge_kutta.hpp"
#include "silo_output.hpp"

namespace {

template <int dimensions>
void checkFaceChildren() {
    for (auto face = Face<dimensions>::begin(); face != Face<dimensions>::end(); ++face) {
        for (auto child = Child<dimensions - 1>::begin(); child != Child<dimensions - 1>::end();
            ++child) {
            Child<dimensions> const volumeChild(child, face);
            EXPECT_TRUE(volumeChild.onFace(face));
            EXPECT_FALSE(volumeChild.onFace(face.flip()));
            EXPECT_TRUE(volumeChild.flip(face.dimension()).onFace(face.flip()));
            int tangential = 0;
            for (int d = 0; d < dimensions; ++d) {
                if (d != face.dimension()) {
                    EXPECT_EQ(volumeChild.direction(d), child.direction(tangential));
                    ++tangential;
                }
            }
        }
    }
}

TEST(Grid, FaceChildrenRetainTangentialCoordinates) {
    checkFaceChildren<1>();
    checkFaceChildren<2>();
    checkFaceChildren<3>();
}

struct GridFiles {
    std::filesystem::path const directory =
        std::filesystem::path(testing::TempDir()) / ("octoII_grid_" + std::to_string(getpid()));
    std::string const base = (directory / "X").string();
    GridFiles() {
        if (!std::filesystem::create_directory(directory)) {
            throw std::runtime_error("Cannot create " + directory.string());
        }
    }
    ~GridFiles() {
        std::error_code ec;
        std::filesystem::remove_all(directory, ec);
    }
};

TEST(Grid, NonfiniteClocksCannotStartAStep) {
    HyperSubgrid<double, 2, 2, 1, Rk2Stage2<double>, EulerStateHLLC, Degree::total,
        void, TransverseShocks<2>, HydroBoundary> grid;
    grid.initialize([](auto const&) { return problems::hydroState(1, 0, .1, 1); });
    int attempts = 0;
    auto const advance = [&](double) { ++attempts; };
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(),
             std::numeric_limits<double>::infinity()}) {
        EXPECT_THROW(grid.advanceHydro(0., invalid), std::invalid_argument);
        EXPECT_THROW(grid.advanceHydro(-invalid, 1.), std::invalid_argument);
        EXPECT_THROW(grid.advanceRadiation(0., invalid, advance), std::invalid_argument);
        EXPECT_THROW(grid.advanceRadiation(-invalid, .1, advance), std::invalid_argument);
    }
    constexpr double large = std::numeric_limits<double>::max();
    EXPECT_THROW(grid.advanceRadiation(large, large, advance), std::invalid_argument);
    EXPECT_EQ(attempts, 0);
    EXPECT_EQ(grid.domain.time, 0.);
    EXPECT_EQ(grid.domain.work, 0.);
}

TEST(Grid, PhysicalBoundaryTracksCheckpointTimeAndWork) {
    GridFiles files;
    auto const filename = files.base + ".chk.h5";
    HyperSubgrid<double, 2, 2, 1, Rk2Stage2<double>, EulerStateHLLC, Degree::total,
        void, TransverseShocks<2>, HydroBoundary> grid;
    grid.domain.gravity = -.5;
    auto const initial = [](auto const&) { return problems::hydroState(1, 0, .1, 1); };
    grid.initialize(initial);
    constexpr double start = .00013, end = .0004;
    grid.writeCheckpoint(filename, 1, start);
    grid.domain.work = 1;
    for (double endTime : {std::numeric_limits<double>::quiet_NaN(),
             std::numeric_limits<double>::infinity()}) {
        EXPECT_THROW(grid.readCheckpoint(filename, endTime), std::invalid_argument);
        EXPECT_EQ(grid.domain.work, 1);
    }
    EXPECT_THROW(grid.readCheckpoint(filename, 0), std::invalid_argument);
    EXPECT_EQ(grid.domain.work, 1);
    grid.readCheckpoint(filename, end);
    EXPECT_EQ(grid.domain.time, start);
    EXPECT_EQ(grid.domain.work, 0);
    // start + (end - start) rounds one ulp past end.
    EXPECT_EQ(grid.advanceHydro(start, end), end - start);
    EXPECT_EQ(grid.domain.time, end);
    EXPECT_NE(grid.domain.work, 0);
    grid.initialize(initial);
    EXPECT_EQ(grid.domain.time, 0);
    EXPECT_EQ(grid.domain.work, 0);
    EXPECT_EQ(grid.domain.gravity, -.5);
}

template <typename T, int dimensions, int order, Degree degree = Degree::total>
using Grid = HyperSubgrid<T, dimensions, 2, order, typename RungeKutta<T, order>::type,
    EulerStateHLLC, degree>;

template <typename T, int dimensions, int order, Degree degree = Degree::total>
void checkGridOutput() {
    constexpr int kType = std::is_same_v<T, float> ? DB_FLOAT : DB_DOUBLE;
    constexpr double kTime = 0.123456789012345;
    constexpr int kCells = ipow(2, dimensions);
    GridFiles files;
    Grid<T, dimensions, order, degree> grid(4);
    grid.initialize([](auto const& x) {
        EulerStateHLLC<T, dimensions> state(0.0);
        T value = 1;
        for (int d = 0; d < dimensions; ++d) {
            value *= 1 + (d + 1) * x[d];
            state.setMomentum(d, x[d]);
        }
        state.setDensity(value);
        state.setEnergy(value + 2);
        state.setTau(state.entropyTracer(state.energyResidual(T(1) / value)));
        return state;
    });
    grid.output(files.base, 7, kTime);
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBOpen((files.base + ".7.silo").c_str(), DB_HDF5, DB_READ), DBClose);
    ASSERT_TRUE(file);
    std::unique_ptr<DBquadmesh, decltype(&DBFreeQuadmesh)> mesh(
        DBGetQuadmesh(file.get(), "mesh"), DBFreeQuadmesh);
    ASSERT_TRUE(mesh);
    EXPECT_EQ(mesh->cycle, 7);
    EXPECT_EQ(mesh->dtime, kTime);
    EXPECT_EQ(mesh->coordtype, DB_COLLINEAR);
    EXPECT_EQ(mesh->major_order, DB_COLMAJOR);
    ASSERT_EQ(mesh->datatype, kType);
    ASSERT_EQ(mesh->ndims, dimensions);
    for (int d = 0; d < dimensions; ++d) {
        ASSERT_EQ(mesh->dims[d], 3);
        for (int i = 0; i < 3; ++i) {
            EXPECT_EQ(static_cast<T const*>(mesh->coords[d])[i], T(2 * i));
        }
    }
    auto const names = EulerStateHLLC<T, dimensions>::getFieldNames();
    auto const& fields = grid.state();
    for (size_t f = 0; f < fields.size(); ++f) {
        for (size_t m = 0; m < fields[f].size(); ++m) {
            auto const name = names[f] + "_" + std::to_string(m);
            SCOPED_TRACE(name);
            std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
                DBGetQuadvar(file.get(), name.c_str()), DBFreeQuadvar);
            ASSERT_TRUE(var);
            EXPECT_EQ(var->centering, DB_ZONECENT);
            EXPECT_EQ(var->major_order, DB_COLMAJOR);
            EXPECT_EQ(var->cycle, 7);
            EXPECT_EQ(var->dtime, kTime);
            ASSERT_EQ(var->datatype, kType);
            ASSERT_EQ(var->nels, kCells);
            for (int i = 0; i < kCells; ++i) {
                EXPECT_EQ(static_cast<T const*>(var->vals[0])[i], fields[f][m][i]);
            }
        }
    }

    auto const path = files.base + ".chk.h5";
    grid.writeCheckpoint(path, 7, kTime);
    {
        H5::H5File checkpoint(path, H5F_ACC_RDONLY);
        int quadrature;
        checkpoint.openAttribute("quadrature").read(H5::PredType::NATIVE_INT, &quadrature);
        EXPECT_EQ(quadrature, int(Quadrature::gaussLobatto));
        auto const rho = checkpoint.openDataSet("rho");
        auto const space = rho.getSpace();
        std::array<hsize_t, dimensions + 1> shape;
        ASSERT_EQ(space.getSimpleExtentNdims(), dimensions + 1);
        space.getSimpleExtentDims(shape.data());
        auto const& density = fields.getDensity();
        ASSERT_EQ(shape[0], density.size());
        for (int d = 1; d <= dimensions; ++d) {
            ASSERT_EQ(shape[d], 2u);
        }
        std::array<double, kCells * kModeSize<dimensions, order, degree>> raw;
        rho.read(raw.data(), H5::PredType::NATIVE_DOUBLE);
        for (size_t m = 0; m < density.size(); ++m) {
            for (int i = 0; i < kCells; ++i) {
                EXPECT_EQ(raw[m * kCells + i], density[m][i]);
            }
        }
    }
    Grid<T, dimensions, order, degree> restored(4);
    auto const step = restored.readCheckpoint(path);
    EXPECT_EQ(step.cycle, 7);
    EXPECT_EQ(step.time, kTime);
    for (size_t f = 0; f < fields.size(); ++f) {
        for (size_t m = 0; m < fields[f].size(); ++m) {
            EXPECT_TRUE((restored.state()[f][m] == fields[f][m]).min());
        }
    }
}

TEST(GridOutput, FloatNodesAndCellModesInTwoDimensions) {
    checkGridOutput<float, 2, 2>();
}

TEST(GridOutput, DoubleNodesAndCellModesInThreeDimensions) {
    checkGridOutput<double, 3, 2>();
}

TEST(GridOutput, AllCubicModesRoundTrip) {
    checkGridOutput<double, 3, 4>();
}

TEST(GridOutput, TensorModesRoundTrip) {
    checkGridOutput<double, 2, 3, Degree::tensor>();
}

TEST(GridOutput, RejectsInvalidSpeciesBeforeReconstructingFractions) {
    std::array<double, 1> const zero{};
    EXPECT_THROW(checkpoint::checkSpecies(zero, 1, zero, "legacy"), std::runtime_error);
    constexpr double big = std::numeric_limits<double>::max();
    std::array const rho{big};
    std::array const bad{big, big};
    std::array const modes{rho, rho};
    std::feclearexcept(FE_ALL_EXCEPT);
    EXPECT_THROW(checkpoint::checkSpecies(bad, 2, rho, "means"), std::runtime_error);
    EXPECT_THROW(checkpoint::speciesModes<true>(true, bad, bad, 2, modes, "slopes"),
        std::runtime_error);
    EXPECT_EQ(std::fetestexcept(FE_OVERFLOW | FE_INVALID | FE_DIVBYZERO), 0);
    EXPECT_NO_THROW(checkpoint::checkSpecies(std::array{big / 2, big / 2}, 2, rho, "means"));
}

TEST(GridOutput, ShiftedGridRestoresSpeciesBoundaryAndSiloCoordinates) {
    using Mesh = HyperSubgrid<double, 2, 2, 1, Rk2Stage2<double>, EulerStateHLLC, Degree::total,
        void, TransverseShocks<2>, HydroBoundary>;
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Mesh source, replay;
    auto const initial = [](auto const&) { return problems::hydroState(1, 0, 0, 1); };
    source.initialize(initial, {-1, 3});
    source.writeCheckpoint(path, 1, .125);
    replay.readCheckpoint(path, .25);
    replay.output(files.base, 1, .125);
    {
        std::unique_ptr<DBfile, decltype(&DBClose)> file(
            DBOpen((files.base + ".1.silo").c_str(), DB_HDF5, DB_READ), DBClose);
        ASSERT_TRUE(file);
        std::unique_ptr<DBquadmesh, decltype(&DBFreeQuadmesh)> mesh(
            DBGetQuadmesh(file.get(), "mesh"), DBFreeQuadmesh);
        ASSERT_TRUE(mesh);
        ASSERT_EQ(mesh->datatype, DB_DOUBLE);
        for (int i = 0; i <= 2; ++i) {
            EXPECT_EQ(static_cast<double const*>(mesh->coords[0])[i], .5 * (i - 1));
            EXPECT_EQ(static_cast<double const*>(mesh->coords[1])[i], .5 * (i + 3));
        }
    }
    auto const mixture = [](auto x, auto fractions) {
        fractions[x[0] < 0 && x[1] > 1 ? 0 : 1] = 1;
    };
    replay.initializeSpecies(2, mixture);
    EXPECT_EQ(replay.species()[0], 1.);
    EXPECT_EQ(replay.species()[2], 0.);
    source.initializeSpecies(2, mixture);
    source.domain.inflow = replay.domain.inflow = [](auto const& x, double) {
        return problems::hydroState(1., .1 * x[0], .1 * x[1], 1.);
    };
    ASSERT_EQ(source.advanceHydro(.125, .126), replay.advanceHydro(.125, .126));
    EXPECT_TRUE((source.state().getDensity()[0] == replay.state().getDensity()[0]).min());

    // A legacy checkpoint has no origin. Reusing a shifted grid must reset it.
    source.initialize(initial);
    source.writeCheckpoint(path, 2, .25);
    replay.readCheckpoint(path, .25, 0);
    replay.initializeSpecies(2, mixture);
    EXPECT_EQ(replay.species()[0], 0.);
}

TEST(GridOutput, MalformedOriginDoesNotMoveTheLiveGrid) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 1> grid;
    grid.initialize([](auto const&) { return problems::hydroState(1, 0, 0, 1); }, {-2, 0});
    grid.writeCheckpoint(path, 0, 0.);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        if (file.attrExists("cell_origin"))
            file.removeAttr("cell_origin");
        int const offset = 0;
        auto const& type = H5::PredType::NATIVE_INT;
        file.createAttribute("cell_origin", type, H5::DataSpace(H5S_SCALAR)).write(type, &offset);
    }
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    grid.initializeSpecies(2, [](auto x, auto f) { f[x[0] < 0 ? 0 : 1] = 1; });
    EXPECT_EQ(grid.species()[0], 1.);
}

TEST(GridOutput, FieldPrecisionIsIndependentOfCoordinatePrecision) {
    GridFiles files;
    using Fields = std::array<std::array<std::valarray<float>, 1>, 1>;
    Fields fields;
    fields[0][0] = {1.f, 2.f, 3.f, 4.f};
    visualization::writeSilo<2, 2>(files.base, 0, 0., .5, fields, {"rho"});
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBOpen((files.base + ".0.silo").c_str(), DB_HDF5, DB_READ), DBClose);
    ASSERT_TRUE(file);
    std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
        DBGetQuadvar(file.get(), "rho_0"), DBFreeQuadvar);
    ASSERT_TRUE(var);
    ASSERT_EQ(var->datatype, DB_FLOAT);
    ASSERT_EQ(var->nels, 4);
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(static_cast<float const*>(var->vals[0])[i], fields[0][0][i]);
    }

    auto const path = files.base + ".chk.h5";
    auto const transfer = [&]<bool writing>(Fields& values) {
        checkpoint::transfer<writing, 2, 2, 1, kSolverQuadrature, Degree::total>(
            path, .5, values, {"rho"});
    };
    transfer.operator()<true>(fields);
    auto restored = fields;
    restored[0][0] = 0.f;
    transfer.operator()<false>(restored);
    EXPECT_TRUE((restored[0][0] == fields[0][0]).min());

    fields[0][0].resize(3);
    EXPECT_THROW((visualization::writeSilo<2, 2>(files.base, 1, .1, .5, fields, {"rho"})),
        std::runtime_error);
    EXPECT_THROW(transfer.operator()<true>(fields), std::runtime_error);
    EXPECT_THROW(transfer.operator()<false>(fields), std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(files.base + ".1.silo"));
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    EXPECT_NO_THROW(transfer.operator()<false>(restored));
}

TEST(GridOutput, VisitRestartPreservesCompleteUnterminatedFrames) {
    GridFiles files;
    auto const path = files.base + ".visit";
    for (std::string const newline : {"\n", "\r\n"}) {
        std::string const prefix = "!NBLOCKS 1" + newline + "X.0.silo" + newline;
        std::ofstream(path) << prefix << "X.1.silo";
        visualization::recordFrame(path, "X.2.silo", 2, true);
        std::ifstream index(path);
        std::string series;
        std::getline(index, series, '\0');
        EXPECT_EQ(series, prefix + "X.1.silo\nX.2.silo\n");
    }
}

TEST(GridOutput, VisitRestartStopsAtTheFirstReplayedOrInvalidCycle) {
    GridFiles files;
    auto const path = files.base + ".visit";
    std::string const prefix = "!NBLOCKS 1\nX.0.silo\nX.2.silo\n";
    for (int cycle : {-1, 1, 2}) {
        std::ofstream(path) << prefix << "X." << cycle << ".silo\nX.3.silo\n";
        visualization::recordFrame(path, "X.4.silo", 4, true);
        std::ifstream index(path);
        std::string series;
        std::getline(index, series, '\0');
        EXPECT_EQ(series, prefix + "X.4.silo\n");
    }
}

TEST(GridOutput, VisitIndexIsRelativeAndDropsReplayedFrames) {
    GridFiles files;
    Grid<double, 2, 1> grid;
    grid.output(files.base, 0, 0);
    std::ofstream(files.base + ".visit", std::ios::app) << "X.1.si";
    grid.output(files.base, 1, 0.25, true);
    grid.output(files.base, 2, 0.5);
    grid.output(files.base, 1, 0.25, true);
    std::ifstream index(files.base + ".visit");
    std::string contents;
    std::getline(index, contents, '\0');
    EXPECT_EQ(contents, "!NBLOCKS 1\nX.0.silo\nX.1.silo\n");
    EXPECT_FALSE(std::filesystem::exists(files.base + ".1.h5"));
    EXPECT_FALSE(std::filesystem::exists(files.base + ".1.h5.xmf"));
    EXPECT_THROW(grid.readCheckpoint(files.base + ".1.silo"), std::runtime_error);
}

TEST(GridOutput, FailedFrameReplacementPreservesPreviousSnapshot) {
    GridFiles files;
    Grid<double, 2, 1> grid;
    grid.output(files.base, 1, .25);
    auto const contents = [](std::string const& path) {
        std::ifstream file(path, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    auto const path = files.base + ".1.silo";
    auto const frame = contents(path);
    auto const series = contents(files.base + ".visit");
    ASSERT_FALSE(frame.empty());
    // Missing names fail after the mesh and the first field have been written.
    EXPECT_THROW((visualization::writeSilo<2, 2>(files.base, 1, .5, 1., grid.state(), {"sx"})),
        std::out_of_range);
    EXPECT_TRUE(contents(path) == frame);
    EXPECT_EQ(contents(files.base + ".visit"), series);
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    std::ofstream(path + ".tmp") << "occupied";
    EXPECT_THROW(grid.output(files.base, 1, .5), std::runtime_error);
    EXPECT_EQ(contents(path + ".tmp"), "occupied");
    EXPECT_TRUE(contents(path) == frame);
}

TEST(GridOutput, RecoverInterruptedWriterWithoutStealingAnActiveOutput) {
    GridFiles files;
    using output_detail::PendingOutput;
    auto const path = files.base + ".csv", tmp = path + ".tmp";
    std::ofstream(path) << "prior";
    auto const child = ::fork();
    ASSERT_GE(child, 0);
    if (!child) {
        PendingOutput interrupted(tmp);
        std::ofstream out;
        interrupted.open(out);
        out << "partial" << std::flush;
        ::_exit(out ? 0 : 1); // deliberately skip destructors
    }
    int status;
    ASSERT_EQ(::waitpid(child, &status, 0), child);
    ASSERT_TRUE(WIFEXITED(status) && WEXITSTATUS(status) == 0);
    // The sidecar alone is insufficient if a reader still locks the data
    // or another process has replaced the interrupted file.
    int const fd = ::open(tmp.c_str(), O_RDWR);
    ASSERT_GE(fd, 0);
    EXPECT_EQ(::flock(fd, LOCK_EX | LOCK_NB), 0);
    EXPECT_THROW(PendingOutput(tmp).reserve(), std::ios_base::failure);
    EXPECT_EQ(::close(fd), 0);
    std::filesystem::rename(tmp, tmp + ".saved");
    std::ofstream(tmp) << "unrelated";
    EXPECT_THROW(PendingOutput(tmp).reserve(), std::ios_base::failure);
    std::string preserved;
    std::ifstream(tmp) >> preserved;
    EXPECT_EQ(preserved, "unrelated");
    std::filesystem::rename(tmp + ".saved", tmp);
    {
        PendingOutput active(tmp);
        std::ofstream out;
        active.open(out);
        out << "complete";
        out.close();
        // Even the gap between data close and rename belongs to this writer.
        EXPECT_THROW(PendingOutput(tmp).reserve(), std::ios_base::failure);
        std::string word;
        std::ifstream(path) >> word;
        EXPECT_EQ(word, "prior");
        active.publish(path);
    }
    EXPECT_FALSE(std::filesystem::exists(tmp));
    EXPECT_FALSE(std::filesystem::exists(tmp + ".lock"));
    std::string word;
    std::ifstream(path) >> word;
    EXPECT_EQ(word, "complete");
}

TEST(GridOutput, CheckpointWritesCleanUpOnlyTheirOwnTemporaryFile) {
    GridFiles files;
    Grid<double, 2, 1> grid;
    grid.initialize([](auto const&) { return EulerStateHLLC<double, 2>(1.); });
    auto const path = files.base + ".chk.h5";
    grid.writeCheckpoint(path, 1, .25);
    // The invalid cycle is detected after opening the temporary HDF5 file.
    EXPECT_THROW(grid.writeCheckpoint(path, -1, .5), std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    EXPECT_EQ(grid.readCheckpoint(path).cycle, 1);

    std::ofstream(path + ".tmp") << "occupied";
    EXPECT_THROW(grid.writeCheckpoint(path, 2, .5), std::runtime_error);
    std::string marker;
    std::ifstream(path + ".tmp") >> marker;
    EXPECT_EQ(marker, "occupied");
    EXPECT_EQ(grid.readCheckpoint(path).cycle, 1);
}

TEST(GridOutput, UniformEulerRestartChecksEquationOfStateAndDualEnergySwitches) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 2> grid;
    grid.initialize(initSodShockTube<double, 2>);
    grid.writeCheckpoint(path, 4, 0.125);
    auto &threshold = globalOptions.hydro.fuShuThreshold;
    double const original = threshold;
    threshold = original + .15;
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    threshold = original;
    H5::H5File(path, H5F_ACC_RDWR).removeAttr("fu_shu_threshold");
    EXPECT_EQ(grid.readCheckpoint(path).cycle, 4);
    auto& switches = globalOptions.hydro.dualEnergy;
    auto const saved = switches;
    switches.pressureSwitch = 0.01;
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    switches = saved;
    switches.updateSwitch = 0.2;
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    switches = saved;
    EXPECT_EQ(grid.readCheckpoint(path).cycle, 4);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        ASSERT_TRUE(file.attrExists("fluid_gamma"));
        double const gamma = 1.4;
        file.openAttribute("fluid_gamma").write(H5::PredType::NATIVE_DOUBLE, &gamma);
    }
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        int const version = 1;
        file.openAttribute("octoII_checkpoint_version").write(H5::PredType::NATIVE_INT, &version);
    }
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        for (auto name : {"fluid_gamma", "pressure_switch", "update_switch"}) {
            file.removeAttr(name);
        }
    }
    EXPECT_EQ(grid.readCheckpoint(path).cycle, 4);
}

TEST(GridOutput, ConstrainedTransportRechecksAllNodesAfterLimiting) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    constexpr int width = 8;
    using Mesh = HyperSubgrid<double, 2, width, 2, Rk2Stage2<double>, MHDState>;
    Mesh grid;
    grid.initialize([](auto const& x) {
        double const by = 0.5 + width * x[0] - std::floor(width * x[0]);
        return MHDState<double, 2>::fromPrimitive(1., {}, 1., {0., by, 0.});
    });
    grid.writeCheckpoint(path, 1, .125);
    auto const& by = grid.state()[6];
    auto const writeEnergy = [&](auto profile) {
        // By = 1 + xi/2 in every cell. Use its modes to form E = mean + slope * xi.
        std::array<double, width * width * kModeSize<2, 2, Degree::total>> energy{};
        for (size_t m = 0; m < by.size(); ++m) {
            for (size_t i = 0; i < by[m].size(); ++i) {
                auto const [mean, slope] = profile(i);
                energy[m * width * width + i] = m ? 2 * slope * by[m][i] : mean;
            }
        }
        H5::H5File file(path, H5F_ACC_RDWR);
        file.openDataSet("E").write(energy.data(), H5::PredType::NATIVE_DOUBLE);
    };

    // Repairing xi=-1 lowers E at xi=+1 below By^2/2. The face field is fixed.
    writeEnergy([](size_t) { return std::array{.61, .55}; });
    auto const original = grid.state()[4][0];
    EXPECT_THROW(grid.readCheckpoint(path), Mesh::InvalidMean);
    EXPECT_TRUE((grid.state()[4][0] == original).min());

    // Only the odd lanes need limiting. Even lanes are healthy, although
    // their mean fluid energy would be too small for the field at xi=+1.
    writeEnergy([](size_t i) {
        return i % 2 ? std::array{1.3, -.1749999999} : std::array{.7, .5};
    });
    EXPECT_EQ(grid.readCheckpoint(path).cycle, 1);
    EXPECT_DOUBLE_EQ(grid.state()[4][0][0], .7);
    EXPECT_DOUBLE_EQ(grid.state()[4][0][1], 1.3);
}

TEST(GridOutput, InvalidHydroMeansDoNotReplaceTheLiveState) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 2> grid, invalid;
    grid.initialize(initSodShockTube<double, 2>);
    invalid.initialize([](auto const&) {
        EulerStateHLLC<double, 2> state(1.0);
        state.setTau(0);
        return state;
    });
    invalid.writeCheckpoint(path, 2, 0.25);
    auto const tau = grid.state().getTau()[0];
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    EXPECT_TRUE((grid.state().getTau()[0] == tau).min());
}

TEST(GridOutput, HydroRestartChecksFluxNodesBeforeReplacingTheLiveState) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 2> grid;
    grid.initialize([](auto const&) { return EulerStateHLLC<double, 2>(1.); });
    grid.writeCheckpoint(path, 2, .25);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto const rho = file.openDataSet("rho");
        std::array<double, 12> values{1., 1., 1., 1., 1.};
        rho.write(values.data(), H5::PredType::NATIVE_DOUBLE);
    }
    // The mean is positive but rho = 1 + xi vanishes on one face.
    auto const original = grid.state().getDensity()[1];
    EXPECT_THROW(grid.readCheckpoint(path, .5), std::runtime_error);
    EXPECT_TRUE((grid.state().getDensity()[1] == original).min());
}

TEST(GridOutput, RejectsMissingStaggeredMagneticPayload) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    HyperSubgrid<double, 2, 8, 2, Rk2Stage2<double>, MHDState> grid;
    grid.initialize([](auto const&) {
        return MHDState<double, 2>::fromPrimitive(1., {}, 1., {0., .5, 0.});
    });
    grid.writeCheckpoint(path, 1, .125);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto const space = file.openDataSet("ct_magnetic").getSpace();
        file.unlink("ct_magnetic");
        file.createDataSet("ct_magnetic", H5::PredType::NATIVE_DOUBLE, space);
    }
    auto const original = grid.state()[6][0];
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    EXPECT_TRUE((grid.state()[6][0] == original).min());
}

TEST(GridOutput, RejectsPartiallyAllocatedMomentumAndAcceptsCompleteChunks) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 1> grid;
    grid.initialize([](auto const&) { return problems::hydroState(1, .25, 0, 1); });
    grid.writeCheckpoint(path, 2, .25);
    auto const& type = H5::PredType::NATIVE_DOUBLE;
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto space = file.openDataSet("s_x").getSpace();
        file.unlink("s_x");
        H5::DSetCreatPropList properties;
        hsize_t const row[] = {1, 1, 2}, offset[] = {0, 0, 0};
        properties.setChunk(3, row);
        auto const data = file.createDataSet("s_x", type, space, properties);
        space.selectHyperslab(H5S_SELECT_SET, row, offset);
        std::array const values{.5, .5};
        data.write(values.data(), type, H5::DataSpace(3, row), space);
    }
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    EXPECT_EQ(grid.state()[0][0][0], .25);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        std::array const values{.5, .5, .25, .25};
        file.openDataSet("s_x").write(values.data(), type);
    }
    EXPECT_EQ(grid.readCheckpoint(path).cycle, 2);
    EXPECT_EQ(grid.state()[0][0][0], .5);
}

TEST(GridOutput, RejectsMissingMomentumPayloadBeforeReplacingState) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 1> grid;
    grid.initialize([](auto const&) { return problems::hydroState(1, .25, 0, 1); });
    grid.writeCheckpoint(path, 2, .25);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        auto const space = file.openDataSet("s_x").getSpace();
        file.unlink("s_x");
        file.createDataSet("s_x", H5::PredType::NATIVE_DOUBLE, space);
    }
    auto const momentum = grid.state()[0][0];
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    EXPECT_TRUE((grid.state()[0][0] == momentum).min());
}

TEST(GridOutput, CycleLimitAllowsFinalSnapshotButPreventsOverflow) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 1> grid;
    grid.initialize([](auto const&) { return EulerStateHLLC<double, 2>(1.); });
    constexpr int last = std::numeric_limits<int>::max();
    grid.writeCheckpoint(path, last, .25);
    EXPECT_EQ(grid.readCheckpoint(path, .25).cycle, last);
    EXPECT_THROW(grid.readCheckpoint(path, .5), std::overflow_error);
    EXPECT_THROW(grid.readCheckpoint(path, .125), std::invalid_argument);
    EXPECT_EQ(checkpoint::nextCycle(last - 1), last);
    EXPECT_THROW(checkpoint::nextCycle(last), std::overflow_error);
}

TEST(GridOutput, RejectsNonfiniteMomentumAndHigherModesBeforeReplacingState) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 2> grid;
    grid.initialize(initSodShockTube<double, 2>);
    auto const check = [&](char const* field, int index, double value) {
        grid.writeCheckpoint(path, 2, 0.25);
        {
            H5::H5File file(path, H5F_ACC_RDWR);
            auto const data = file.openDataSet(field);
            std::array<double, 12> values;
            data.read(values.data(), H5::PredType::NATIVE_DOUBLE);
            values[index] = value;
            data.write(values.data(), H5::PredType::NATIVE_DOUBLE);
        }
        auto const original = grid.state();
        EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
        for (size_t f = 0; f < original.size(); ++f) {
            for (size_t m = 0; m < original[f].size(); ++m) {
                EXPECT_TRUE((grid.state()[f][m] == original[f][m]).min());
            }
        }
    };
    check("s_x", 0, std::numeric_limits<double>::quiet_NaN());
    check("eg", 11, std::numeric_limits<double>::infinity());
}

TEST(GridOutput, RejectsIncompatibleCheckpointsWithoutChangingState) {
    GridFiles files;
    auto const path = files.base + ".chk.h5";
    Grid<double, 2, 2> grid;
    grid.initialize(initSodShockTube<double, 2>);
    grid.writeCheckpoint(path, 2, 0.25);
    Grid<double, 2, 2> otherWidth(2);
    Grid<double, 2, 2, Degree::tensor> tensor;
    Grid<float, 2, 2> single;
    EXPECT_THROW(otherWidth.readCheckpoint(path), std::runtime_error);
    EXPECT_THROW(tensor.readCheckpoint(path), std::runtime_error);
    EXPECT_THROW(single.readCheckpoint(path), std::runtime_error);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        int const oldRule = int(Quadrature::gaussLegendre);
        file.openAttribute("quadrature").write(H5::PredType::NATIVE_INT, &oldRule);
    }
    EXPECT_THROW(grid.readCheckpoint(path), std::runtime_error);
    {
        H5::H5File file(path, H5F_ACC_RDWR);
        int const rule = int(Quadrature::gaussLobatto);
        file.openAttribute("quadrature").write(H5::PredType::NATIVE_INT, &rule);
        file.unlink("eg");
        hsize_t const shape[] = {3, 2, 3};
        file.createDataSet("eg", H5::PredType::NATIVE_DOUBLE, H5::DataSpace(3, shape));
    }
    Grid<double, 2, 2> empty;
    EXPECT_THROW(empty.readCheckpoint(path), std::runtime_error);
    EXPECT_EQ(empty.state().getDensity()[0].max(), 0);
}

}    // namespace
