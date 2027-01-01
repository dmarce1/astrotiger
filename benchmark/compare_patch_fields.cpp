// Compare all AMR checkpoint datasets and scalar attributes, ignoring container layout.
// Build with h5c++ -std=c++17 -O2 compare_patch_fields.cpp -o compare_patch_fields
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>

namespace {

// The rejection test keeps the mixed-level layout and both heavy particles.
// A uniform cold gas at rest has a positive pressure but too little thermal
// energy to pay for gravitational work on the first step.
void coldGas(H5::H5File &file) {
    auto const &type = H5::PredType::NATIVE_DOUBLE;
    double gamma;
    auto const attr = file.openAttribute("gamma");
    if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR)
        throw std::runtime_error("Expected scalar gas gamma");
    attr.read(type, &gamma);
    if (!std::isfinite(gamma) || gamma <= 1.) throw std::runtime_error("Invalid gas gamma");
    auto field = [&](char const *name, double mean) {
        auto data = file.openDataSet(name);
        auto space = data.getSpace();
        hsize_t dims[2];
        if (data.getDataType() != type || space.getSimpleExtentNdims() != 2 ||
            space.getSimpleExtentDims(dims) != 2 || !dims[0] || !dims[1])
            throw std::runtime_error("Expected a modal gas checkpoint");
        std::vector<double> row(dims[1], mean);
        hsize_t const slab[] = {1, dims[1]};
        H5::DataSpace const memory(1, slab + 1);
        for (hsize_t m = 0; m < dims[0]; ++m) {
            if (m == 1) std::fill(row.begin(), row.end(), 0.);
            hsize_t const offset[] = {m, 0};
            space.selectHyperslab(H5S_SELECT_SET, slab, offset);
            data.write(row.data(), type, memory, space);
        }
    };
    for (auto name : {"s_x", "s_y", "s_z"}) field(name, 0.);
    field("rho", 1.);
    constexpr double energy = 0x1p-40;
    field("eg", energy);
    field("tau", std::pow(energy, 1. / gamma));
}

void seedParticleMigration(char const *source, char const *destination, bool cold) {
    // Never modify the original checkpoint or overwrite another fixture.
    std::filesystem::copy_file(source, destination);
    H5::H5File file(destination, H5F_ACC_RDWR);
    auto data = file.openDataSet("particles");
    hsize_t const shape[] = {2, 7};
    H5::DataSpace const expected(2, shape);
    auto const &type = H5::PredType::NATIVE_DOUBLE;
    if (H5Sextent_equal(data.getSpace().getId(), expected.getId()) <= 0 ||
        data.getDataType() != type) {
        throw std::runtime_error("Expected a checkpoint with two particles");
    }
    // On the three-block root grid, use the middle x and y blocks. At
    // these coordinates the two z faces straddle both the raw Morton cut
    // and the domain-scaled level cut. Preserve both checkpoint masses.
    double saved[2][7];
    data.read(saved, type);
    double const particles[2][7] = {
        {0.4375, 0.4375, 0.99, 0., 0., 8500., saved[0][6]},
        {0.5625, 0.5625, 0.01, 0., 0., -8500., saved[1][6]}};
    data.write(particles, type);
    data.close();
    if (cold) coldGas(file);
    file.close();
}

// Keep the evolved modes and layout, but make a separate fixture with a
// threshold above every jump. The reader still checks exact option agreement.
void seedGasCoarsening(char const *source, char const *destination) {
    std::filesystem::copy_file(source, destination);
    H5::H5File file(destination, H5F_ACC_RDWR);
    auto attr = file.openAttribute("amr_threshold");
    if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR ||
        attr.getDataType().getClass() != H5T_FLOAT)
        throw std::runtime_error("Invalid AMR threshold");
    double const threshold = 100;
    attr.write(H5::PredType::NATIVE_DOUBLE, &threshold);
}

hsize_t compare(H5::H5File const &a, H5::H5File const &b, std::string const &name,
    bool fftRoundoff) {
    auto const left = a.openDataSet(name), right = b.openDataSet(name);
    auto const type = left.getDataType();
    auto space = left.getSpace();
    int const rank = space.getSimpleExtentNdims();
    if ((rank < 1 || rank > 3) || type != right.getDataType() ||
        H5Sextent_equal(space.getId(), right.getSpace().getId()) <= 0 ||
        (type.getClass() != H5T_INTEGER && type.getClass() != H5T_FLOAT)) {
        throw std::runtime_error("Differing or unsupported shape or type for " + name);
    }
    // Pad vectors and matrices to the rank of species_modes. Compare one
    // plane at a time and keep each read within the same 1 MiB budget.
    hsize_t shape[] = {1, 1, 1};
    int const first = 3 - rank;
    space.getSimpleExtentDims(shape + first);
    if (!shape[0] || !shape[1] || !shape[2]) {
        throw std::runtime_error("Empty dataset " + name);
    }
    auto const width = type.getSize();
    hsize_t const limit = std::max<hsize_t>(1, 1048576 / width);
    hsize_t const cols = std::min(shape[2], limit);
    hsize_t const rows = std::min(shape[1], limit / cols);
    std::vector<unsigned char> x(rows * cols * width), y(x.size());
    for (hsize_t plane = 0; plane < shape[0]; ++plane) {
        for (hsize_t i = 0; i < shape[1]; i += rows) {
            for (hsize_t j = 0; j < shape[2]; j += cols) {
                hsize_t const count[] = {1, std::min(rows, shape[1] - i),
                    std::min(cols, shape[2] - j)};
                hsize_t const offset[] = {plane, i, j};
                space.selectHyperslab(H5S_SELECT_SET, count + first, offset + first);
                H5::DataSpace const slab(rank, count + first);
                // Use the on-disk type directly so signed zeros and all mantissa bits count.
                left.read(x.data(), type, slab, space);
                right.read(y.data(), type, slab, space);
                auto const end = x.begin() + count[1] * count[2] * width;
                auto mismatch = x.begin();
                if (fftRoundoff && type == H5::PredType::NATIVE_DOUBLE) {
                    // FFT decompositions sum in different orders. Keep
                    // attributes, integer data and particle masses exact.
                    while (mismatch != end) {
                        size_t const byte = mismatch - x.begin();
                        double lhs, rhs;
                        std::memcpy(&lhs, x.data() + byte, sizeof(lhs));
                        std::memcpy(&rhs, y.data() + byte, sizeof(rhs));
                        bool const mass = name == "particles" && j + byte / width % count[2] == 6;
                        if (!std::isfinite(lhs) || !std::isfinite(rhs) ||
                            (mass ? lhs != rhs : std::abs(lhs - rhs) >
                                2.e-13 + 2.e-12 * std::max(std::abs(lhs), std::abs(rhs))))
                            break;
                        mismatch += width;
                    }
                } else {
                    mismatch = std::mismatch(x.begin(), end, y.begin()).first;
                }
                if (mismatch != end) {
                    size_t const element = (mismatch - x.begin()) / width;
                    throw std::runtime_error("Mismatch in " + name +
                        " at plane " + std::to_string(plane) + ", row " +
                        std::to_string(i + element / count[2]) + ", column " +
                        std::to_string(j + element % count[2]));
                }
            }
        }
    }
    return shape[0] * shape[1] * shape[2] * width;
}

void report(H5::H5File const &a, H5::H5File const &b, bool fftRoundoff) {
    if (a.getNumAttrs() != b.getNumAttrs()) {
        throw std::runtime_error("Differing number of attributes");
    }
    for (int i = 0; i < a.getNumAttrs(); ++i) {
        auto const left = a.openAttribute(unsigned(i));
        auto const name = left.getName();
        auto const right = b.openAttribute(name);
        auto const type = left.getDataType();
        if (left.getSpace().getSimpleExtentType() != H5S_SCALAR ||
            right.getSpace().getSimpleExtentType() != H5S_SCALAR ||
            type != right.getDataType() ||
            (type.getClass() != H5T_INTEGER && type.getClass() != H5T_FLOAT)) {
            throw std::runtime_error("Unexpected scalar attribute type for " + name);
        }
        std::vector<unsigned char> x(type.getSize()), y(x.size());
        left.read(type, x.data());
        right.read(type, y.data());
        if (x != y) {
            throw std::runtime_error("Attribute mismatch for " + name);
        }
    }
    auto const datasets = a.getNumObjs();
    if (datasets < 2 || datasets != b.getNumObjs()) {
        throw std::runtime_error("Missing or differing number of datasets");
    }
    hsize_t bytes = 0;
    for (hsize_t i = 0; i < datasets; ++i) {
        bytes += compare(a, b, a.getObjnameByIdx(i), fftRoundoff);
    }
    auto const boxes = a.openDataSet("patches");
    auto space = boxes.getSpace();
    hsize_t shape[2];
    if (space.getSimpleExtentNdims() != 2 || space.getSimpleExtentDims(shape) != 2 ||
        (shape[1] != 5 && shape[1] != 7)) {
        throw std::runtime_error("Expected 2D or 3D AMR patch table");
    }
    hsize_t const count[] = {shape[0], 1}, offset[] = {0, 0};
    space.selectHyperslab(H5S_SELECT_SET, count, offset);
    std::vector<int> column(shape[0]);
    boxes.read(column.data(), H5::PredType::NATIVE_INT, H5::DataSpace(1, count), space);
    std::set<int> const levels(column.begin(), column.end());
    std::cout << shape[0] << ',';
    for (int level : levels) {
        if (level != *levels.begin()) {
            std::cout << '+';
        }
        std::cout << level;
    }
    std::cout << ',' << datasets << ',' << bytes << '\n';
}

}    // namespace

int main(int argc, char const *argv[]) {
    H5::Exception::dontPrint();
    try {
        bool const cold = argc == 4 && std::string(argv[1]) == "--seed-cold-migration";
        if (cold || (argc == 4 && std::string(argv[1]) == "--seed-particle-migration")) {
            seedParticleMigration(argv[2], argv[3], cold);
            return 0;
        }
        if (argc == 4 && std::string(argv[1]) == "--seed-gas-coarsening") {
            seedGasCoarsening(argv[2], argv[3]);
            return 0;
        }
        bool const fftRoundoff = argc == 4 && std::string(argv[1]) == "--fft-roundoff";
        if (argc != 3 && !fftRoundoff) {
            std::cerr << "Usage: compare_patch_fields [--fft-roundoff] SERIAL.chk.h5 OTHER.chk.h5\n"
                         "       compare_patch_fields --seed-gas-coarsening INPUT.chk.h5 NEW.chk.h5\n"
                         "       compare_patch_fields --seed-particle-migration INPUT.chk.h5 NEW.chk.h5\n"
                         "       compare_patch_fields --seed-cold-migration INPUT.chk.h5 NEW.chk.h5\n";
            return 2;
        }
        report(H5::H5File(argv[argc - 2], H5F_ACC_RDONLY),
            H5::H5File(argv[argc - 1], H5F_ACC_RDONLY), fftRoundoff);
        return 0;
    } catch (H5::Exception const &e) {
        std::cerr << e.getDetailMsg() << '\n';
    } catch (std::exception const &e) {
        std::cerr << e.what() << '\n';
    }
    return 1;
}
