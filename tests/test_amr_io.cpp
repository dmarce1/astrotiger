#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <system_error>
#include <valarray>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <silo.h>
#include <unistd.h>

#include "amr_hydro.hpp"
#include "amr_io.hpp"

namespace {

// The right half has two leaf patches at twice the resolution.
amr::Hydro::Layout split() {
    return {{0, {{0, 0}, {8, 16}}}, {1, {{16, 0}, {32, 12}}}, {1, {{16, 12}, {32, 32}}}};
}

struct AmrIO : testing::Test {
    std::filesystem::path const directory = std::filesystem::path(testing::TempDir()) /
        ("astrotiger_amr_io_" + std::to_string(getpid()));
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

TEST_F(AmrIO, RestoresPatchBoundsAndAllModalFields) {
    amr::writeCheckpoint(mesh, filename, 7, 0.125);
    EXPECT_FALSE(std::filesystem::exists(filename + ".tmp"));
    amr::Hydro restored(16, 1);
    auto const step = amr::readCheckpoint(restored, filename);
    EXPECT_EQ(step.cycle, 7);
    EXPECT_EQ(step.time, 0.125);
    ASSERT_EQ(restored.size(), mesh.size());
    for (size_t p = 0; p < restored.size(); ++p) {
        EXPECT_EQ(restored.region(p).level, mesh.region(p).level);
        EXPECT_EQ(restored.region(p).box, mesh.region(p).box);
        auto const& fields = mesh.state(p);
        for (size_t f = 0; f < fields.size(); ++f) {
            for (size_t m = 0; m < fields[f].size(); ++m) {
                auto const& values = restored.state(p)[f][m];
                ASSERT_EQ(values.size(), fields[f][m].size());
                EXPECT_TRUE((values == fields[f][m]).min());
            }
        }
    }
}

template <typename Mesh>
void checkRestart(Mesh& mesh, std::string const& filename) {
    for (auto method : {amr::TimeStepping::synchronized, amr::TimeStepping::subcycle}) {
        mesh.initialize(initSodShockTube<double, 2>);
        double const time = mesh.advance(0, 1, method);
        amr::writeCheckpoint(mesh, filename, 1, time);
        Mesh restored(mesh.baseWidth(), mesh.maxLevel());
        auto const step = amr::readCheckpoint(restored, filename);
        ASSERT_EQ(step.time, time);
        ASSERT_EQ(restored.size(), mesh.size());
        EXPECT_EQ(mesh.advance(time, 1, method), restored.advance(step.time, 1, method));
        EXPECT_EQ(restored.lastFineSteps(), method == amr::TimeStepping::subcycle ? 2 : 1);
        EXPECT_EQ(mesh.lastCellUpdates(), restored.lastCellUpdates());
        for (size_t p = 0; p < mesh.size(); ++p) {
            for (int f = 0; f < 5; ++f) {
                for (int m = 0; m < kModeSize<2, Mesh::order>; ++m) {
                    EXPECT_TRUE((mesh.state(p)[f][m] == restored.state(p)[f][m]).min());
                }
            }
        }
    }
}

TEST_F(AmrIO, RestartRebuildsInterfacesAndMatchesTheNextStep) {
    checkRestart(mesh, filename);
}

TEST_F(AmrIO, AderRestartMatchesTheNextStepForBothTimeSteppingModes) {
    amr::AderHydro aderMesh(16, 1);
    aderMesh.reset(split());
    checkRestart(aderMesh, filename);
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

TEST_F(AmrIO, SiloUsesPhysicalPatchCoordinatesAndSharedVariableOrdering) {
    constexpr double time = 0.123456789012345;
    amr::output(mesh, base, 0, 0);
    amr::output(mesh, base, 8, 0.25);
    amr::output(mesh, base, 7, time, true);
    std::ifstream index(base + ".visit");
    std::string series;
    std::getline(index, series, '\0');
    EXPECT_EQ(series, "!NBLOCKS 1\nX.0.silo\nX.7.silo\n");

    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBOpen((base + ".7.silo").c_str(), DB_HDF5, DB_READ), DBClose);
    ASSERT_TRUE(file);
    std::unique_ptr<DBmultimesh, decltype(&DBFreeMultimesh)> blocks(
        DBGetMultimesh(file.get(), "mesh"), DBFreeMultimesh);
    std::unique_ptr<DBmultivar, decltype(&DBFreeMultivar)> vars(
        DBGetMultivar(file.get(), "rho_1"), DBFreeMultivar);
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
        EXPECT_EQ(block->cycle, 7);
        EXPECT_EQ(block->dtime, time);
        EXPECT_EQ(block->major_order, DB_COLMAJOR);
        ASSERT_EQ(block->datatype, DB_DOUBLE);
        ASSERT_EQ(block->ndims, 2);
        for (int d = 0; d < 2; ++d) {
            ASSERT_EQ(block->dims[d], box.span(d) + 1);
            auto const* axis = static_cast<double const*>(block->coords[d]);
            EXPECT_EQ(axis[0], h * box.lowerBound(d));
            EXPECT_EQ(axis[box.span(d)], h * box.upperBound(d));
        }
        std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
            DBGetQuadvar(file.get(), vars->varnames[p]), DBFreeQuadvar);
        ASSERT_TRUE(var);
        ASSERT_EQ(var->nels, box.volume());
        EXPECT_EQ(var->centering, DB_ZONECENT);
        EXPECT_EQ(var->major_order, DB_COLMAJOR);
        ASSERT_EQ(var->datatype, DB_DOUBLE);
        for (int i = 0; i < var->nels; ++i) {
            EXPECT_EQ(
                static_cast<double const*>(var->vals[0])[i], mesh.state(p).getDensity()[1][i]);
        }
    }
}

}    // namespace
