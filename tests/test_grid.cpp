// Check refinement coordinates and serialized HDF5 mesh data.
#include <array>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <valarray>
#include <vector>

#include <H5Cpp.h>
#include <gtest/gtest.h>
#include <unistd.h>

#include "face.hpp"
#include "hdf5.hpp"
#include "octogrid.hpp"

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

template <typename T>
using SingleField = std::array<T, 1>;

struct GridFiles {
    std::string const name = (std::filesystem::path(testing::TempDir()) /
        ("astrotiger_grid_" + std::to_string(getpid()) + ".h5"))
                                 .string();
    ~GridFiles() {
        std::error_code ec;
        std::filesystem::remove(name, ec);
        std::filesystem::remove(name + ".xmf", ec);
    }
};

template <typename T, int dimensions, int order, int kModes>
void checkGridOutput() {
    constexpr int kN = 2;
    constexpr int kCells = ipow(kN, dimensions);
    constexpr T kH = T(0x1p-24);
    SingleField<std::array<std::valarray<T>, kModes>> data;
    for (int m = 0; m < kModes; ++m) {
        data[0][m].resize(kCells);
        for (int i = 0; i < kCells; ++i) {
            data[0][m][i] = T(100 * m + i);
        }
    }

    GridFiles const files;
    writeHdf5<T, dimensions, kN, order, SingleField>(files.name, kH, data, {"rho"});
    H5::H5File const output(files.name, H5F_ACC_RDONLY);
    auto const checkDataset = [&](std::string const& name, int width, auto expected) {
        SCOPED_TRACE(name);
        auto const dataset = output.openDataSet(name);
        auto const space = dataset.getSpace();
        ASSERT_EQ(space.getSimpleExtentNdims(), dimensions);
        std::array<hsize_t, dimensions> dims;
        space.getSimpleExtentDims(dims.data());
        for (auto const extent : dims) {
            ASSERT_EQ(extent, width);
        }
        EXPECT_EQ(dataset.getTypeClass(), H5T_FLOAT);
        EXPECT_EQ(dataset.getDataType().getSize(), sizeof(T));
        std::vector<double> values(ipow(width, dimensions));
        dataset.read(values.data(), H5::PredType::NATIVE_DOUBLE);
        for (int i = 0; i < int(values.size()); ++i) {
            EXPECT_EQ(values[i], expected(i)) << "offset " << i;
        }
    };
    for (int d = 0; d < dimensions; ++d) {
        checkDataset(std::string(1, 'x' + d), kN + 1,
            [=](int i) { return ((i / ipow(kN + 1, d)) % (kN + 1)) * kH; });
    }
    for (int m = 0; m < kModes; ++m) {
        checkDataset("rho_" + std::to_string(m), kN, [=](int i) {
            int source = 0;
            for (int d = 0; d < dimensions; ++d) {
                source = kN * source + i % kN;
                i /= kN;
            }
            return 100 * m + source;
        });
    }

    std::ifstream metadata(files.name + ".xmf");
    std::string line;
    int rows = 0;
    int attributes = 0;
    while (std::getline(metadata, line)) {
        if (line.find(":/rho_") != std::string::npos) {
            EXPECT_EQ(line.substr(line.find_first_not_of(" \t")),
                files.name + ":/rho_" + std::to_string(attributes));
            ++attributes;
        }
        if (line.find("Format=\"XML\"") != std::string::npos) {
            std::istringstream values(line.substr(line.find('>') + 1));
            for (int d = 0; d < dimensions; ++d) {
                T value;
                ASSERT_TRUE(values >> value);
                EXPECT_EQ(value, rows == 0 ? T(0) : kH);
            }
            ++rows;
        }
    }
    EXPECT_EQ(rows, 2);
    EXPECT_EQ(attributes, kModes);
}

TEST(GridOutput, FloatNodesAndCellModesInTwoDimensions) {
    checkGridOutput<float, 2, 2, 3>();
}

TEST(GridOutput, DoubleNodesAndCellModesInThreeDimensions) {
    checkGridOutput<double, 3, 2, 4>();
}

TEST(GridOutput, AllCubicModesHaveMatchingDatasetAndMetadataIndices) {
    checkGridOutput<double, 3, 4, 20>();
}

}    // namespace
