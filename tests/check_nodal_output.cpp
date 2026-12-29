// Independent reconstruction of the driver's Sod snapshots from its native checkpoint.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <H5Cpp.h>
#include <silo.h>

namespace {

constexpr int width = 12;
constexpr int fields = 5;
constexpr int size = width * width * 16 * fields;
constexpr std::array names{"s_x_0", "s_y_0", "rho_0", "eg_0", "tau_0"};
constexpr std::array weight{1., 5., 5., 1.};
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

// Verify the driver output independently of the solver's mesh and quadrature routines.
using Patch = std::array<int, 5>;

auto attribute(H5::H5File const &file, char const *key, auto sample) {
    auto const &type = std::is_same_v<decltype(sample), int> ?
        H5::PredType::NATIVE_INT : H5::PredType::NATIVE_DOUBLE;
    auto const attr = file.openAttribute(key);
    if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR || attr.getDataType() != type)
        throw std::runtime_error("Invalid AMR attribute " + std::string(key));
    attr.read(type, &sample);
    return sample;
}

auto dataset(H5::H5File const &file, char const *key, H5::PredType const &type, auto const &shape) {
    auto data = file.openDataSet(key);
    H5::DataSpace const expected(static_cast<int>(std::size(shape)), shape);
    if (data.getDataType() != type || H5Sextent_equal(data.getSpace().getId(), expected.getId()) <= 0)
        throw std::runtime_error("Wrong AMR dataset type or shape for " + std::string(key));
    return data;
}

hsize_t coverage(std::vector<Patch> const &boxes, std::vector<int> const &widths) {
    hsize_t total = 0;
    int const finest = widths.back();
    std::vector<bool> covered(std::size_t(finest) * finest);
    bool mixed = false;
    for (auto const &[level, x, y, endX, endY] : boxes) {
        if (level < 0 || std::size_t(level) >= widths.size() || x < 0 || y < 0 || x >= endX ||
            y >= endY || endX > widths[level] || endY > widths[level])
            throw std::runtime_error("Invalid AMR patch bounds");
        mixed |= level != boxes.front()[0];
        total += hsize_t(endX - x) * (endY - y);
        int const scale = finest / widths[level];
        for (int i = x * scale; i < endX * scale; ++i)
            for (int j = y * scale; j < endY * scale; ++j) {
                auto const k = std::size_t(i) * finest + j;
                if (covered[k]) throw std::runtime_error("Overlapping AMR patches");
                covered[k] = true;
            }
    }
    if (!mixed || std::find(covered.begin(), covered.end(), false) != covered.end())
        throw std::runtime_error("Expected a complete mesh with coarse and fine cells");
    return total;
}

void checkAmr(int cycle, std::filesystem::path const &restart, double time) {
    auto const base = "X." + std::to_string(cycle);
    auto const path = base + ".chk.h5";
    H5::H5File direct(path, H5F_ACC_RDONLY), resumed((restart / path).string(), H5F_ACC_RDONLY);
    auto const scalar = [&](char const *key, auto sample) {
        auto const value = attribute(direct, key, sample);
        if (value != attribute(resumed, key, sample))
            throw std::runtime_error("AMR restart changed " + std::string(key));
        return value;
    };
    int const n = scalar("base_width", 0), levels = scalar("max_level", 0), ratio = scalar("ratio", 0);
    int const count = scalar("patch_count", 0), mode = scalar("layout_mode", 0);
    int const subcycle = scalar("subcycle", 0), fine = scalar("regrid_by_fine_step", 0);
    int const interval = scalar("regrid_interval", 0), phase = scalar("regrid_offset", 0);
    if (scalar("octoII_nodal_amr_version", 0) != 2 || scalar("order", 0) != 4 ||
        subcycle < 0 || subcycle > 1 || fine < 0 || fine > subcycle || interval < 0 ||
        phase < 0 || phase > cycle ||
        scalar("cycle", 0) != cycle || scalar("time", 0.) != time ||
        std::abs(scalar("fluid_gamma", 0.) - 5. / 3) > 1.e-15 ||
        scalar("pressure_switch", 0.) < 0 || scalar("block_size", 0) < 2 || mode < 0 || mode > 1 ||
        count < 2 || n < 4 || n % 4 || levels < 1 || ratio < 2)
        throw std::runtime_error("Invalid nodal AMR metadata");
    std::vector<int> widths{n};
    for (int level = 0; level < levels; ++level) {
        if (widths.back() > 32768 / ratio) throw std::runtime_error("Invalid AMR resolution");
        widths.push_back(widths.back() * ratio);
    }
    auto const layout = [&](H5::H5File const &file) {
        hsize_t const shape[]{hsize_t(count), 5};
        auto const data = dataset(file, "patches", H5::PredType::NATIVE_INT, shape);
        std::vector<Patch> boxes(count);
        data.read(boxes.data(), H5::PredType::NATIVE_INT);
        return boxes;
    };
    auto const boxes = layout(direct);
    if (boxes != layout(resumed)) throw std::runtime_error("Restart changed the patch table");

    hsize_t const shape[]{coverage(boxes, widths), 4, 4, fields};
    // Verify the effective cadence independently of the production schedule.
    auto const [first, last] = std::minmax_element(boxes.begin(), boxes.end());
    int const factor = widths[(*last)[0]] / widths[(*first)[0]];
    int const period = fine ? std::max(1, interval / factor) : 1;
    if (phase >= period) throw std::runtime_error("Invalid nodal AMR regrid offset");
    auto const &real = H5::PredType::NATIVE_DOUBLE;
    auto const a = dataset(direct, "sod", real, shape), b = dataset(resumed, "sod", real, shape);
    std::unique_ptr<DBfile, decltype(&DBClose)> silo(
        DBOpen((base + ".silo").c_str(), DB_HDF5, DB_READ), DBClose);
    if (!silo) throw std::runtime_error("Missing AMR Silo snapshot");
    std::unique_ptr<DBmultimesh, decltype(&DBFreeMultimesh)> blocks(
        DBGetMultimesh(silo.get(), "mesh"), DBFreeMultimesh);
    if (!blocks || blocks->nblocks != count) throw std::runtime_error("Wrong AMR multimesh");
    std::vector<std::unique_ptr<DBmultivar, decltype(&DBFreeMultivar)>> variables;
    for (auto name : names) {
        variables.emplace_back(DBGetMultivar(silo.get(), name), DBFreeMultivar);
        if (!variables.back() || variables.back()->nvars != count)
            throw std::runtime_error("Wrong AMR multivar " + std::string(name));
    }

    // Read just one patch from each file and compare every bit, including shared traces.
    Values values, again;
    hsize_t offset = 0;
    std::array<long double, fields> totals{};
    for (int p = 0; p < count; ++p) {
        auto const &[level, x, y, endX, endY] = boxes[p];
        int const nx = endX - x, ny = endY - y, cells = nx * ny;
        auto const load = [&](H5::DataSet const &data, Values &buffer) {
            hsize_t const origin[]{offset, 0, 0, 0}, extent[]{hsize_t(cells), 4, 4, fields};
            auto space = data.getSpace();
            space.selectHyperslab(H5S_SELECT_SET, extent, origin);
            buffer.resize(std::size_t(cells) * 16 * fields);
            data.read(buffer.data(), real, H5::DataSpace(4, extent), space);
        };
        load(a, values);
        load(b, again);
        offset += cells;
        if (std::memcmp(values.data(), again.data(), values.size() * sizeof(double)))
            throw std::runtime_error("AMR restart changed a node");
        for (double value : values)
            if (!std::isfinite(value)) throw std::runtime_error("Nonfinite AMR state");
        for (std::size_t i = 0; i < values.size(); i += fields) {
            auto const *u = values.data() + i;
            if (!(u[2] > 0 && u[4] > 0 && u[3] > 0.5 * (u[0] * u[0] + u[1] * u[1]) / u[2]))
                throw std::runtime_error("Nonpositive AMR state");
        }

        std::unique_ptr<DBquadmesh, decltype(&DBFreeQuadmesh)> mesh(
            DBGetQuadmesh(silo.get(), blocks->meshnames[p]), DBFreeQuadmesh);
        if (!mesh || mesh->ndims != 2 || mesh->datatype != DB_DOUBLE || mesh->coordtype != DB_COLLINEAR ||
            mesh->major_order != DB_COLMAJOR || mesh->cycle != cycle || mesh->dtime != time ||
            mesh->dims[0] != nx + 1 || mesh->dims[1] != ny + 1)
            throw std::runtime_error("Wrong Silo patch geometry");
        for (int d = 0; d < 2; ++d) {
            auto const *axis = static_cast<double const *>(mesh->coords[d]);
            for (int i = 0; i < mesh->dims[d]; ++i)
                if (axis[i] != double((d ? y : x) + i) / widths[level])
                    throw std::runtime_error("Incorrect Silo patch position");
        }
        for (int f = 0; f < fields; ++f) {
            std::unique_ptr<DBquadvar, decltype(&DBFreeQuadvar)> var(
                DBGetQuadvar(silo.get(), variables[f]->varnames[p]), DBFreeQuadvar);
            if (!var || var->ndims != 2 || var->dims[0] != nx || var->dims[1] != ny ||
                var->datatype != DB_DOUBLE || var->centering != DB_ZONECENT ||
                var->major_order != DB_COLMAJOR)
                throw std::runtime_error("Wrong Silo AMR field layout");
            auto const *zones = static_cast<double const *>(var->vals[0]);
            for (int i = 0; i < cells; ++i) {
                double expected = 0;
                for (int q = 0; q < 16; ++q)
                    expected += weight[q / 4] * weight[q % 4] *
                        values[(std::size_t(i) * 16 + q) * fields + f] / 144.;
                if (!(std::abs(zones[i] - expected) < 1.e-12))
                    throw std::runtime_error("Wrong Silo AMR mean for " + std::string(names[f]));
                totals[f] += expected / (widths[level] * widths[level]);
            }
        }
    }
    double const tau = .5 * (std::pow(1.5, .6) + std::pow(.15, .6));
    std::array const initial{0., 0., .5625, .825, tau};
    for (int f = 0; f < fields; ++f)
        if (!(std::abs(totals[f] - initial[f]) < 1.e-10))
            throw std::runtime_error("Incorrect AMR integral for " + std::string(names[f]));
}

}    // namespace

int main(int argc, char **argv) {
    try {
        if (argc == 5 && std::string_view(argv[1]) == "amr") {
            checkAmr(std::stoi(argv[2]), argv[3], std::stod(argv[4]));
            return 0;
        }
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
