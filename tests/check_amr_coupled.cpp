// Inspect each single-owner v9 endpoint independently before comparing the
// complete files with compare_patch_fields. Only the small N=6 pilot is used.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <H5Cpp.h>

namespace {

void require(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(std::string("Invalid coupled checkpoint ") + what);
}

using File = H5::H5File;
using Totals = std::array<long double, 5>;

double scalar(File const &file, char const *key) {
    auto attribute = file.openAttribute(key);
    require(attribute.getSpace().getSimpleExtentType() == H5S_SCALAR, key);
    double value;
    attribute.read(H5::PredType::NATIVE_DOUBLE, &value);
    require(std::isfinite(value), key);
    return value;
}

H5::DataSet matrix(File const &file, char const *name, H5::PredType const &type,
    hsize_t rows, hsize_t columns) {
    auto data = file.openDataSet(name);
    hsize_t const shape[]{rows, columns};
    H5::DataSpace const expected(2, shape);
    require(data.getDataType() == type &&
        H5Sextent_equal(data.getSpace().getId(), expected.getId()) > 0, name);
    return data;
}

// The two tables are unrelated. Cover the common 12^3 lattice exactly once
// per mesh, and keep only one level per eight-cell block for field integrals.
constexpr int width = 12, volume = width * width * width;
struct Layout {
    std::array<unsigned char, volume> scale{};
    std::vector<unsigned char> voxelsPerCell;

    Layout(File const &file, bool light) {
        auto const n = scalar(file, light ? "radiation_patch_count" : "patch_count");
        require(n >= 1 && n <= volume / 8 && n == std::floor(n), "patch count");
        std::vector<std::array<int, 7>> rows(static_cast<size_t>(n));
        auto const &type = H5::PredType::NATIVE_INT;
        matrix(file, light ? "radiation_patches" : "patches", type, rows.size(), 7)
            .read(rows.data(), type);
        for (auto const &row : rows) {
            require(row[0] == 0 || row[0] == 1, "level");
            int const h = 2 - row[0];
            for (int d = 1; d <= 3; ++d) {
                require(row[d] >= 0 && row[d] <= width / h - 2 && row[d] % 2 == 0 &&
                    row[d + 3] == row[d] + 2, "octree bounds");
            }
            voxelsPerCell.push_back(h * h * h);
            for (int x = h * row[1]; x < h * row[4]; ++x)
                for (int y = h * row[2]; y < h * row[5]; ++y)
                    for (int z = h * row[3]; z < h * row[6]; ++z) {
                        auto &entry = scale[(x * width + y) * width + z];
                        require(!entry, "overlapping patches");
                        entry = h;
                    }
        }
        require(std::find(scale.begin(), scale.end(), 0) == scale.end(), "uncovered region");
    }

    size_t cells() const { return 8 * voxelsPerCell.size(); }
    long double weight(size_t i) const { return voxelsPerCell[i / 8] / double(volume); }
};

void checkFields(File const &file, Layout const &gas, Layout const &light) {
    Totals totals{};
    auto const &type = H5::PredType::NATIVE_DOUBLE;
    char const *names[]{"s_x", "s_y", "s_z", "rho", "eg", "tau"};
    // Ten total-degree modes for each order-three gas field. Read one plane
    // at a time. Only the means enter the conserved quantities.
    std::vector<double> plane(gas.cells());
    for (int f = 0; f < 6; ++f) {
        auto data = matrix(file, names[f], type, 10, gas.cells());
        auto space = data.getSpace();
        hsize_t const slab[]{1, gas.cells()};
        H5::DataSpace const memory(2, slab);
        for (hsize_t m = 0; m < 10; ++m) {
            hsize_t const offset[]{m, 0};
            space.selectHyperslab(H5S_SELECT_SET, slab, offset);
            data.read(plane.data(), type, memory, space);
            for (size_t i = 0; i < plane.size(); ++i) {
                double const x = plane[i];
                require(std::isfinite(x) && (m || f < 3 || x > 0), names[f]);
                if (!m && f < 5) totals[f] += gas.weight(i) * x;
            }
        }
    }
    double const c = scalar(file, "speed_of_light");
    require(c > 0 && scalar(file, "clight_rsla") == 1, "light speed");
    std::vector<std::array<double, 4>> moments(light.cells());
    matrix(file, "radiation_moments", type, light.cells(), 4).read(moments.data(), type);
    for (size_t i = 0; i < moments.size(); ++i) {
        auto const &u = moments[i];
        require(std::isfinite(u[3]) && u[3] > 0 &&
            std::hypot(u[0], u[1], u[2]) <= u[3] * (1 + 1.e-14), "radiation moments");
        for (int d = 0; d < 3; ++d) totals[d] += light.weight(i) * u[d] / c;
        totals[4] += light.weight(i) * u[3];
    }
    char const *keys[]{"initial_px", "initial_py", "initial_pz", "initial_mass", "initial_energy"};
    double const energy = scalar(file, "initial_energy"), mass = scalar(file, "initial_mass");
    for (int f = 0; f < 5; ++f)
        require(std::abs(totals[f] - scalar(file, keys[f])) <= 1.e-10 * (f == 3 ? mass : energy),
            keys[f]);
}

void inspect(File const &file) {
    require(scalar(file, "octoII_amr_version") == 9 && scalar(file, "base_width") == 6 &&
        scalar(file, "radiation_width") == 6 && scalar(file, "order") == 3 &&
        scalar(file, "refinement_ratio") == 2 && scalar(file, "regrid_interval") == 1,
        "schema or mesh");
    Layout const gas(file, false), light(file, true);
    checkFields(file, gas, light);
    int fineGas = 0, fineLight = 0;
    for (int i = 0; i < volume; ++i) {
        fineGas += gas.scale[i] < light.scale[i];
        fineLight += gas.scale[i] > light.scale[i];
    }
    std::cout << "hydro_cells=" << gas.cells() << " radiation_cells=" << light.cells()
              << " gas_finer=" << fineGas << " light_finer=" << fineLight;
    for (auto key : {"cycle", "time", "radiation_cycles", "hydro_regrids", "radiation_regrids",
             "pending_regrid", "max_level", "radiation_max_level", "ader", "subcycle",
             "amr_threshold", "radiation_threshold"})
        std::cout << ' ' << key << '=' << scalar(file, key);
    std::cout << '\n';
}

}    // namespace

int main(int argc, char **argv) {
    H5::Exception::dontPrint();
    std::cout << std::setprecision(17);
    try {
        if (argc < 2) throw std::invalid_argument("Expected one or more coupled checkpoints");
        for (int i = 1; i < argc; ++i) inspect(File(argv[i], H5F_ACC_RDONLY));
        return 0;
    } catch (H5::Exception const &e) {
        std::cerr << e.getDetailMsg() << '\n';
    } catch (std::exception const &e) {
        std::cerr << e.what() << '\n';
    }
    return 1;
}
