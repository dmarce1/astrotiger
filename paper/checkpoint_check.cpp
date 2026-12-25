// Compare checkpoint arrays one row at a time, then print the leaf boxes.
#include <array>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <H5Cpp.h>

void compare(H5::H5File const &a, H5::H5File const &b) {
    for (auto const name : {"patches", "rho", "eg", "tau", "s_x", "s_y", "s_z"}) {
        auto const lhs = a.openDataSet(name), rhs = b.openDataSet(name);
        auto const type = lhs.getDataType();
        auto space = lhs.getSpace();
        if (space.getSimpleExtentNdims() != 2 || type != rhs.getDataType() ||
            H5Sextent_equal(space.getId(), rhs.getSpace().getId()) <= 0) {
            throw std::runtime_error("Checkpoint shapes or types differ");
        }
        hsize_t shape[2];
        space.getSimpleExtentDims(shape);
        hsize_t const count[] = {1, shape[1]};
        H5::DataSpace const row(2, count);
        std::vector<unsigned char> x(shape[1] * type.getSize()), y(x.size());
        for (hsize_t i = 0; i < shape[0]; ++i) {
            hsize_t const offset[] = {i, 0};
            space.selectHyperslab(H5S_SELECT_SET, count, offset);
            lhs.read(x.data(), type, row, space);
            rhs.read(y.data(), type, row, space);
            if (x != y) {
                throw std::runtime_error(name);
            }
        }
    }
}

int main(int argc, char const *argv[]) {
    if (argc < 2 || argc > 3) {
        throw std::invalid_argument("Expected one or two 3D patch checkpoints");
    }
    H5::H5File const a(argv[1], H5F_ACC_RDONLY);
    if (argc == 3) {
        compare(a, H5::H5File(argv[2], H5F_ACC_RDONLY));
    }
    auto const boxes = a.openDataSet("patches");
    if (boxes.getSpace().getSimpleExtentNdims() != 2) {
        throw std::runtime_error("Expected a patch table");
    }
    hsize_t shape[2];
    boxes.getSpace().getSimpleExtentDims(shape);
    if (shape[1] != 7) {
        throw std::runtime_error("Expected seven columns for 3D");
    }
    std::vector<std::array<int, 7>> rows(shape[0]);
    boxes.read(rows.data(), H5::PredType::NATIVE_INT);
    for (auto const &r : rows) {
        std::cout << r[0];
        for (int j = 1; j < 7; ++j) {
            std::cout << ',' << r[j];
        }
        std::cout << '\n';
    }
}
