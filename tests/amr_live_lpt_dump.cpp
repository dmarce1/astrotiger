// Small typed dump for the live 4^3 v15 regression on hosts without h5py.
// Match the native types in checkpoint.hpp and dark_matter_dataset.hpp.
// H5Tequal checks the complete primitive type, including byte order.
// https://support.hdfgroup.org/documentation/hdf5/latest/group___h5_t.html
#include <array>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>

namespace {
void require(bool valid) {
    if (!valid) {
        throw std::runtime_error("Invalid live 2LPT checkpoint");
    }
}

char code(H5::DataType const &type) {
    if (type == H5::PredType::NATIVE_INT) return 'i';
    if (type == H5::PredType::NATIVE_HSIZE) return 'Q';
    if (type == H5::PredType::NATIVE_DOUBLE) return 'd';
    if (type == H5::PredType::NATIVE_UCHAR) return 'B';
    throw std::runtime_error("Unsupported checkpoint type");
}

class Dump {
    // This test uses at most 512 cells, 512 bodies and eleven species.
    std::size_t remaining = 8 * 1024 * 1024;
    std::vector<char> buffer;

public:
    void record(std::string const &name, bool scalar, auto const &object, auto read) {
        require(!name.empty() && name.size() <= 128 &&
                name.find_first_not_of("0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ_") ==
                    std::string::npos);
        auto const type = object.getDataType();
        auto const kind = code(type);
        auto const space = object.getSpace();
        require(space.getSimpleExtentType() == (scalar ? H5S_SCALAR : H5S_SIMPLE));
        int const rank = space.getSimpleExtentNdims();
        require(scalar ? rank == 0 : (rank > 0 && rank <= 3));
        std::array<hsize_t, 3> shape{};
        if (rank) require(space.getSimpleExtentDims(shape.data()) == rank);
        std::size_t size = type.getSize();
        require(size && size <= remaining);
        for (int i = 0; i < rank; ++i) {
            require(shape[i] && shape[i] <= 512 && shape[i] <= remaining / size);
            size *= shape[i];
        }
        require(object.getStorageSize() == size);
        remaining -= size;
        buffer.resize(size);
        read(buffer.data(), type);
        std::cout << name << ' ' << kind << ' ' << size;
        for (int i = 0; i < rank; ++i) std::cout << ' ' << shape[i];
        std::cout << '\n';
        std::cout.write(buffer.data(), size);
        require(std::cout.good());
    }
};
} // namespace

int main(int argc, char **argv) {
    static_assert(sizeof(int) == 4 && sizeof(hsize_t) == 8 && sizeof(double) == 8);
    H5::Exception::dontPrint();
    try {
        require(argc == 2);
        H5::H5File const input(argv[1], H5F_ACC_RDONLY);
        auto const file = input.openGroup("/");
        int const attributes = file.getNumAttrs();
        auto const datasets = file.getNumObjs();
        require(attributes > 0 && attributes <= 256 && datasets > 0 && datasets <= 32);
        std::cout << "LPT1 " << attributes << ' ' << datasets << '\n';
        Dump out;
        for (int i = 0; i < attributes; ++i) {
            auto const a = file.openAttribute(static_cast<unsigned>(i));
            out.record(a.getName(), true, a, [&](void *p, auto const &type) { a.read(type, p); });
        }
        for (hsize_t i = 0; i < datasets; ++i) {
            auto const name = file.getObjnameByIdx(i);
            H5L_info_t info{};
            require(H5Lget_info(file.getId(), name.c_str(), &info, H5P_DEFAULT) >= 0 &&
                    info.type == H5L_TYPE_HARD && file.getObjTypeByIdx(i) == H5G_DATASET);
            auto const d = file.openDataSet(name);
            auto const properties = d.getCreatePlist();
            require(properties.getLayout() == H5D_CONTIGUOUS && properties.getExternalCount() == 0);
            out.record(name, false, d, [&](void *p, auto const &type) { d.read(p, type); });
        }
        std::cout.flush();
        require(std::cout.good());
    } catch (...) {
        std::cerr << "Could not read live 2LPT checkpoint\n";
        return 1;
    }
}
