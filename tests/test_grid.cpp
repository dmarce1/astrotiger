// Check refinement coordinates, Silo snapshots and DG checkpoints.
#include <array>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>
#include <silo.h>
#include <unistd.h>

#include "face.hpp"
#include "hydro_boundary.hpp"
#include "hydro_problems.hpp"
#include "hyper_subgrid.hpp"
#include "octogrid.hpp"
#include "runge_kutta.hpp"

using TestServer = OctogridServer<HyperSubgrid<double, 2, 2, 1, Rk1Stage1<double>, EulerStateHLLC>>;
using TestComponent = hpx::components::component<TestServer>;
using GetChildrenAction = TestServer::getFaceChildrenAction;
using SetNeighborsAction = TestServer::setAction;
using RefineAction = TestServer::refineAction;

HPX_REGISTER_COMPONENT_MODULE();
HPX_REGISTER_COMPONENT(TestComponent);
HPX_REGISTER_ACTION(GetChildrenAction, getChildrenAction);
HPX_REGISTER_ACTION(SetNeighborsAction, setNeighborsAction);
HPX_REGISTER_ACTION(RefineAction, refineAction);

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

TEST(Grid, RootIsOnBothBoundariesOfEveryAxis) {
    AmrLocationId<3> const root;
    EXPECT_EQ(root.level(), 0u);
    for (int d = 0; d < 3; ++d) {
        EXPECT_EQ(root[d], 0u);
        EXPECT_TRUE(root.isOuterBound(Face<3>(d, -1)));
        EXPECT_TRUE(root.isOuterBound(Face<3>(d, +1)));
    }
}

TEST(Grid, ChildrenAppendOneBitPerAxisAtEachLevel) {
    AmrLocationId<3> const root;
    for (int first = 0; first < 8; ++first) {
        auto const parent = root.getChild(Child<3>(first));
        EXPECT_EQ(parent.level(), 1u);
        for (int second = 0; second < 8; ++second) {
            auto const cell = parent.getChild(Child<3>(second));
            EXPECT_EQ(cell.level(), 2u);
            for (int d = 0; d < 3; ++d) {
                unsigned const expected = 2 * ((first >> d) & 1) + ((second >> d) & 1);
                EXPECT_EQ(cell[d], expected);
                EXPECT_EQ(cell.isOuterBound(Face<3>(d, -1)), expected == 0);
                EXPECT_EQ(cell.isOuterBound(Face<3>(d, +1)), expected == 3);
            }
        }
    }
}

TEST(Grid, RefinementPreservesTheRootBit) {
    auto const check = []<int D>() {
        constexpr int depth = 63 / D;
        for (int side : {-1, 1}) {
            AmrLocationId<D> cell;
            Child<D> const child(side < 0 ? 0 : Child<D>::count() - 1);
            for (int i = 0; i < depth; ++i) {
                cell = cell.getChild(child);
            }
            EXPECT_EQ(cell.level(), depth);
            for (int d = 0; d < D; ++d) {
                EXPECT_TRUE(cell.isOuterBound(Face<D>(d, side)));
                EXPECT_FALSE(cell.isOuterBound(Face<D>(d, -side)));
            }
            EXPECT_THROW(cell.getChild(child), std::overflow_error);
        }
    };
    check.operator()<1>();
    check.operator()<2>();
    check.operator()<3>();
}

TEST(Grid, PartialRefinementPreservesExistingChildren) {
    char name[] = "refinement";
    char mask[] = "--hpx:use-process-mask";
    char* argv[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    auto run = [](int, char**) {
        auto const check = [] {
            auto root = TestServer::createRoot();
            Face<2> const face(0, -1);
            root.refine().get();
            auto const children = root.getFaceChildren(face).get();
            // The neighboring leaf has no fine components to return.
            children[0].refine().get();
            auto const fine = children[0].getFaceChildren(face).get();
            ASSERT_TRUE(fine[0].valid());
            fine[0].refine().get();
            root.refine().get();
            auto const again = root.getFaceChildren(face).get();
            EXPECT_EQ(again[0].get_id(), children[0].get_id());
            auto const retained = again[0].getFaceChildren(face).get();
            EXPECT_EQ(retained[0].get_id(), fine[0].get_id());
            EXPECT_THROW(root.set({}, {}).get(), std::exception);

            // Replacing previously populated faces must clear their old classification.
            children[1].set({}, {}).get();
            children[1].refine().get();
        };
        EXPECT_NO_THROW(check());
        return hpx::local::finalize();
    };
    EXPECT_EQ(hpx::init(run, 2, argv, params), 0);
}

struct GridFiles {
    std::filesystem::path const directory =
        std::filesystem::path(testing::TempDir()) / ("astrotiger_grid_" + std::to_string(getpid()));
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
