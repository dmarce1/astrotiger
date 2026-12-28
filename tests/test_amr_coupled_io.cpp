#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <span>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <unistd.h>

#include "amr_coupled_io.hpp"
#include "amr_hydro.hpp"
#include "amr_io_fixtures.hpp"
#include "options.hpp"
#include "radiation_state.hpp"

namespace {

struct CoupledIO : testing::Test {
    std::filesystem::path const directory = std::filesystem::path(testing::TempDir()) /
        ("octoII_coupled_io_" + std::to_string(getpid()));
    std::string const filename = (directory / "radiation_hydro_3d.7.chk.h5").string();
    Options::Amr const saved = globalOptions.amr;
    double const ratio = globalOptions.radiation.clightRsla;

    void SetUp() override { ASSERT_TRUE(std::filesystem::create_directory(directory)); }

    void TearDown() override {
        globalOptions.amr = saved;
        globalOptions.radiation.clightRsla = ratio;
        std::error_code ec;
        std::filesystem::remove_all(directory, ec);
    }
};

// Mirror the owner stream without requiring an HPX runtime in the HDF5 tests.
struct StagedLight {
    using Layout = amr::Hydro3D::Layout;
    static constexpr size_t maxCells = 4096, fields = 4;
    Layout patches;
    std::vector<std::vector<double>> rows;
    size_t slabs = 0;
    bool ready = false;

    int baseWidth() const { return 16; }
    int maxLevel() const { return 1; }
    int blockSize() const { return 4; }
    auto layoutMode() const { return amr::LayoutMode::patch; }
    size_t size() const { return patches.size(); }
    auto const &region(size_t p) const { return patches.at(p); }
    void beginLightRead(Layout const &layout) {
        patches = layout;
        rows.resize(size());
    }
    void acceptLight(size_t p, size_t first, std::span<double const> values) {
        auto &out = rows.at(p);
        ASSERT_EQ(out.size(), fields * first);
        ASSERT_EQ(values.size() % fields, 0u);
        ASSERT_LE(values.size(), fields * maxCells);
        for (size_t i = 0; i < values.size(); i += fields) {
            RadiationState<double> cell;
            std::copy_n(values.begin() + i, fields, cell.begin());
            if (!std::isfinite(cell[3]) || !cell.sanityCheck())
                throw std::runtime_error("Invalid M1 checkpoint moments");
        }
        out.insert(out.end(), values.begin(), values.end());
        ++slabs;
    }
    void finishLightRead() {
        for (size_t p = 0; p < size(); ++p)
            ASSERT_EQ(rows[p].size(), fields * region(p).box.volume());
        ready = true;
    }
    void cancelLightRead() noexcept {
        patches.clear();
        rows.clear();
        ready = false;
    }
    void fetchLight(size_t p, size_t first, std::span<double> values) const {
        ASSERT_TRUE(ready);
        ASSERT_LE(values.size(), fields * maxCells);
        ASSERT_LE(fields * first + values.size(), rows.at(p).size());
        std::copy_n(rows[p].begin() + fields * first, values.size(), values.begin());
    }
};

struct CoupledSource {
    amr::Hydro3D gas{8, 1};
    StagedLight light;
    amr::CoupledStep step{7, 19, 1, 2, .125, 0, {.125, -.25, .5, 1., 3.}, false};

    CoupledSource() {
        gas.reset(split3D());
        gas.initialize(wave3D);
        // The last patch has 6144 cells, requiring a short second slab.
        light.beginLightRead({{0, {{0, 0, 0}, {13, 16, 16}}}, {1, {{26, 0, 0}, {32, 32, 32}}}});
        for (size_t p = 0; p < light.size(); ++p) {
            auto &v = light.rows[p];
            auto const n = size_t(light.region(p).box.volume());
            v.reserve(4 * n);
            for (size_t i = 0; i < n; ++i)
                v.insert(v.end(), {.125, -.25, .5, 1. + double(p) + double(i) * 0x1p-14});
        }
        light.finishLightRead();
    }
};

TEST_F(CoupledIO, RejectsWrongLightSpeedAndGasOnlyFiles) {
    CoupledSource source;
    StagedGas gas(8, 1);
    StagedLight light;
    auto const read = [&] { return amr::readCoupledCheckpoint(gas, light, filename, 1.); };
    amr::writeCheckpoint(source.gas, filename, 7, .125);
    EXPECT_THROW(read(), std::runtime_error);
    amr::writeCoupledCheckpoint(source.gas, source.light, filename, source.step);
    EXPECT_THROW(amr::readCheckpoint(gas, filename), std::runtime_error);
    globalOptions.radiation.clightRsla *= 2;
    EXPECT_THROW(read(), std::runtime_error);
    globalOptions.radiation.clightRsla = ratio;
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        auto const version = file.openAttribute("octoII_amr_version");
        int value = 0;
        version.read(H5::PredType::NATIVE_INT, &value);
        ASSERT_EQ(value, 9);
        value = 2;
        version.write(H5::PredType::NATIVE_INT, &value);
    }
    EXPECT_THROW(read(), std::runtime_error);
    EXPECT_THROW(amr::readCheckpoint(gas, filename), std::runtime_error);
    EXPECT_EQ(gas.size(), 0u);
    EXPECT_EQ(light.size(), 0u);
}

TEST_F(CoupledIO, RollsBackLastLightSlabAndRetriesBothMeshes) {
    CoupledSource source;
    amr::writeCoupledCheckpoint(source.gas, source.light, filename, source.step);
    StagedGas gas(8, 1);
    StagedLight light;
    auto const setLastEnergy = [&](double energy) {
        H5::H5File file(filename, H5F_ACC_RDWR);
        auto const data = file.openDataSet("radiation_moments");
        auto const space = data.getSpace();
        ASSERT_EQ(space.getSimpleExtentNdims(), 2);
        hsize_t shape[2];
        space.getSimpleExtentDims(shape);
        ASSERT_EQ(shape[0], 13u * 16 * 16 + 6 * 32 * 32);
        ASSERT_EQ(shape[1], 4u);
        hsize_t const start[]{shape[0] - 1, 0}, count[]{1, 4};
        space.selectHyperslab(H5S_SELECT_SET, count, start);
        H5::DataSpace const memory(2, count);
        std::array<double, 4> row;
        data.read(row.data(), H5::PredType::NATIVE_DOUBLE, memory, space);
        if (energy < 0) {
            ASSERT_TRUE(std::equal(row.begin(), row.end(), source.light.rows.back().end() - 4));
        }
        row[3] = energy;
        data.write(row.data(), H5::PredType::NATIVE_DOUBLE, memory, space);
    };
    setLastEnergy(-1.);
    EXPECT_THROW(amr::readCoupledCheckpoint(gas, light, filename, 1.), std::runtime_error);
    EXPECT_EQ(gas.discarded, source.gas.size());
    EXPECT_GE(light.slabs, 2u);
    ASSERT_EQ(gas.size(), 0u);
    ASSERT_EQ(light.size(), 0u);
    EXPECT_FALSE(light.ready);

    setLastEnergy(source.light.rows.back().back());
    auto const step = amr::readCoupledCheckpoint(gas, light, filename, 1.);
    EXPECT_EQ(step.steps, source.step.steps);
    EXPECT_EQ(step.cycles, source.step.cycles);
    EXPECT_EQ(step.gasChanges, source.step.gasChanges);
    EXPECT_EQ(step.lightChanges, source.step.lightChanges);
    EXPECT_EQ(step.time, source.step.time);
    EXPECT_EQ(step.offset, source.step.offset);
    EXPECT_EQ(step.initial, source.step.initial);
    EXPECT_EQ(step.pendingRegrid, source.step.pendingRegrid);
    StagedLight emptyLight;
    StagedGas emptyGas(8, 1);
    EXPECT_THROW(amr::readCoupledCheckpoint(gas, emptyLight, filename, 1.), std::logic_error);
    EXPECT_THROW(amr::readCoupledCheckpoint(emptyGas, light, filename, 1.), std::logic_error);
    EXPECT_EQ(gas.size(), source.gas.size());
    checkFields<amr::Hydro3D>(source.gas, gas);
    ASSERT_TRUE(light.ready);
    ASSERT_EQ(light.size(), source.light.size());
    for (size_t p = 0; p < light.size(); ++p) {
        EXPECT_EQ(light.region(p).level, source.light.region(p).level);
        EXPECT_EQ(light.region(p).box, source.light.region(p).box);
    }
    EXPECT_EQ(light.rows, source.light.rows);
}

TEST_F(CoupledIO, RejectsInvalidLightLayoutAndPreservesLastPublishedFile) {
    CoupledSource source;
    amr::writeCoupledCheckpoint(source.gas, source.light, filename, source.step);
    auto invalid = source.step;
    invalid.lightChanges = invalid.steps + 1;
    EXPECT_THROW(amr::writeCoupledCheckpoint(source.gas, source.light, filename, invalid),
        std::runtime_error);
    EXPECT_FALSE(std::filesystem::exists(filename + ".tmp"));
    StagedGas gas(8, 1);
    StagedLight light;
    EXPECT_EQ(amr::readCoupledCheckpoint(gas, light, filename, 1.).lightChanges,
        source.step.lightChanges);
    gas.cancelGasRead();
    light.cancelLightRead();
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        auto const patches = file.openDataSet("radiation_patches");
        auto const space = patches.getSpace();
        hsize_t const start[]{1, 1}, count[]{1, 1};
        space.selectHyperslab(H5S_SELECT_SET, count, start);
        int const overlap = 24;
        patches.write(&overlap, H5::PredType::NATIVE_INT, H5::DataSpace(2, count), space);
    }
    EXPECT_THROW(amr::readCoupledCheckpoint(gas, light, filename, 1.), std::exception);
    EXPECT_EQ(gas.size(), 0u);
    EXPECT_EQ(light.size(), 0u);
}

TEST_F(CoupledIO, PreservesDueRegridAndRejectsInconsistentPhase) {
    auto &options = globalOptions.amr;
    options.subcycle = options.regridByFineStep = true;
    options.regridInterval = 4;
    CoupledSource source;
    source.step.offset = 1;
    source.step.pendingRegrid = true;
    amr::writeCoupledCheckpoint(source.gas, source.light, filename, source.step);
    StagedGas gas(8, 1);
    StagedLight light;
    auto const step = amr::readCoupledCheckpoint(gas, light, filename, 1.);
    EXPECT_EQ(step.offset, 1);
    EXPECT_TRUE(step.pendingRegrid);
    gas.cancelGasRead();
    light.cancelLightRead();
    {
        H5::H5File file(filename, H5F_ACC_RDWR);
        int const misaligned = 0;
        file.openAttribute("regrid_offset").write(H5::PredType::NATIVE_INT, &misaligned);
    }
    EXPECT_THROW(amr::readCoupledCheckpoint(gas, light, filename, 1.), std::runtime_error);
    EXPECT_EQ(gas.size(), 0u);
    EXPECT_EQ(light.size(), 0u);
    EXPECT_FALSE(light.ready);
}

}    // namespace
