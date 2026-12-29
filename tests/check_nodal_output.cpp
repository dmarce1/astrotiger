// Independent reconstruction of the driver's Sod snapshots from its native checkpoint.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>
#include <silo.h>

namespace {

constexpr int width = 12;
constexpr int fields = 5;
constexpr int size = width * width * 16 * fields;
using Values = std::vector<double>;

Values read(std::string const &filename) {
    H5::H5File file(filename, H5F_ACC_RDONLY);
    auto const data = file.openDataSet("sod");
    hsize_t const shape[]{width, 4, 4, fields, width};
    if (H5Sextent_equal(data.getSpace().getId(), H5::DataSpace(5, shape).getId()) <= 0)
        throw std::runtime_error("Wrong nodal dataset shape");
    double time;
    auto const attr = file.openAttribute("time");
    if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR)
        throw std::runtime_error("Expected scalar checkpoint time");
    attr.read(H5::PredType::NATIVE_DOUBLE, &time);
    if (time != 0.06) throw std::runtime_error("Wrong final time");
    Values values(size);
    data.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    return values;
}

void checkSilo(std::string const &path, Values const *state) {
    std::unique_ptr<DBfile, decltype(&DBClose)> file(DBOpen(path.c_str(), DB_HDF5, DB_READ), DBClose);
    if (!file) throw std::runtime_error("Cannot read " + path);
    constexpr std::array names{"s_x_0", "s_y_0", "rho_0", "eg_0", "tau_0"};
    constexpr std::array weight{1., 5., 5., 1.};
    for (int f = 0; f < fields; ++f) {
        std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
            DBGetQuadvar(file.get(), names[f]), DBFreeQuadvar);
        if (!var || var->ndims != 2 || var->dims[0] != width || var->dims[1] != width ||
            var->datatype != DB_DOUBLE || var->centering != DB_ZONECENT ||
            var->major_order != DB_COLMAJOR)
            throw std::runtime_error("Wrong Silo field layout in " + path);
        auto const *values = static_cast<double const *>(var->vals[0]);
        for (int x = 0; x < width; ++x) {
            bool const high = x < width / 4 || x >= 3 * width / 4;
            double const energy = high ? 1.5 : 0.15;
            std::array const initial{0., 0., high ? 1. : 0.125, energy, std::pow(energy, 0.6)};
            for (int y = 0; y < width; ++y) {
                double expected = initial[f];
                if (state) {
                    expected = 0;
                    for (int q = 0; q < 16; ++q) {
                        int const i = ((x * 16 + q) * fields + f) * width + y;
                        expected += weight[q / 4] * weight[q % 4] * (*state)[i] / 144.;
                    }
                }
                if (!(std::abs(values[x * width + y] - expected) < 1.e-12))
                    throw std::runtime_error("Wrong mean for " + std::string(names[f]) + " in " + path);
            }
        }
    }
}

}    // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 3) throw std::invalid_argument("Expected final cycle and restart directory");
        auto const base = "X." + std::string(argv[1]);
        auto const filename = base + ".chk.h5";
        auto const direct = read(filename);
        auto const resumed = read((std::filesystem::path(argv[2]) / filename).string());
        if (std::memcmp(direct.data(), resumed.data(), size * sizeof(double)))
            throw std::runtime_error("Restart changed a nodal value");
        checkSilo("X.0.silo", nullptr);
        checkSilo(base + ".silo", &direct);
        // The driver enables floating-point traps. Reject malformed momentum
        // cleanly before it can overflow the kinetic energy calculation.
        std::filesystem::copy_file(filename, "invalid.h5");
        H5::H5File file("invalid.h5", H5F_ACC_RDWR);
        auto const gas = file.openDataSet("sod");
        auto space = gas.getSpace();
        hsize_t const origin[5]{}, count[]{1, 1, 1, 1, 1};
        space.selectHyperslab(H5S_SELECT_SET, count, origin);
        double const invalid = 1.e200;
        gas.write(&invalid, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR), space);
    } catch (H5::Exception const &error) {
        std::fprintf(stderr, "%s\n", error.getDetailMsg().c_str());
        return 1;
    } catch (std::exception const &error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
}
