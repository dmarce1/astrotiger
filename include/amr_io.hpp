// Leaf patches cover the domain exactly once. Ghost cells, exchange plans and RK
// stages are reconstructed in memory.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <iterator>
#include <memory>
#include <stdexcept>
#include <string>
#include <valarray>
#include <vector>

#include <H5Cpp.h>
#include <silo.h>

#include "amr_layout.hpp"
#include "checkpoint.hpp"
#include "euler_state.hpp"
#include "options.hpp"
#include "silo_output.hpp"

namespace amr {

template <typename Hierarchy>
void output(
    Hierarchy const& mesh, std::string const& base, int cycle, double time, bool restart = false) {
    auto const filename = base + "." + std::to_string(cycle) + ".silo";
    std::unique_ptr<DBfile, decltype(&DBClose)> file(
        DBCreate(filename.c_str(), DB_CLOBBER, DB_LOCAL, "AstroTiger AMR", DB_HDF5), DBClose);
    std::unique_ptr<DBoptlist, decltype(&DBFreeOptlist)> options(DBMakeOptlist(4), DBFreeOptlist);
    if (!file || !options) {
        throw std::runtime_error("Cannot initialize Silo output " + filename);
    }
    auto const check = [&](int status) {
        if (status < 0) {
            throw std::runtime_error("Cannot write AMR snapshot " + filename);
        }
    };
    int ordering = DB_COLMAJOR;
    check(DBAddOption(options.get(), DBOPT_MAJORORDER, &ordering));
    check(DBAddOption(options.get(), DBOPT_CYCLE, &cycle));
    check(DBAddOption(options.get(), DBOPT_DTIME, &time));

    auto const directory = [](size_t p) { return "/patch" + std::to_string(p); };
    auto const names = EulerStateHLLC<double, 2>::getFieldNames();
    constexpr int modes = kModeSize<2, Hierarchy::order>;
    auto const variables = [&](auto&& write) {
        for (size_t f = 0; f < names.size(); ++f) {
            for (int m = 0; m < modes; ++m) {
                write(names[f] + "_" + std::to_string(m), f, m);
            }
        }
    };
    std::array<std::vector<double>, 2> axis;
    for (size_t p = 0; p < mesh.size(); ++p) {
        auto const path = directory(p);
        check(DBMkDir(file.get(), path.c_str()));
        check(DBSetDir(file.get(), path.c_str()));
        auto const& region = mesh.region(p);
        double const h = std::ldexp(1.0 / mesh.baseWidth(), -region.level);
        std::array<int, 2> cells;
        std::array<int, 2> nodes;
        std::array<void const*, 2> coordinates;
        for (int d = 0; d < 2; ++d) {
            cells[d] = int(region.box.span(d));
            nodes[d] = cells[d] + 1;
            axis[d].resize(nodes[d]);
            for (int i = 0; i < nodes[d]; ++i) {
                axis[d][i] = (region.box.lowerBound(d) + i) * h;
            }
            coordinates[d] = axis[d].data();
        }
        check(DBPutQuadmesh(file.get(), "mesh", nullptr, coordinates.data(), nodes.data(), 2,
            DB_DOUBLE, DB_COLLINEAR, options.get()));
        variables([&](std::string const& name, size_t f, int m) {
            check(DBPutQuadvar1(file.get(), name.c_str(), "mesh", std::begin(mesh.state(p)[f][m]),
                cells.data(), 2, nullptr, 0, DB_DOUBLE, DB_ZONECENT, options.get()));
        });
        check(DBSetDir(file.get(), "/"));
    }
    // Publish the same ordered patch list for the root mesh and every variable.
    std::vector<std::string> paths(mesh.size());
    std::vector<char const*> refs(mesh.size());
    std::vector<int> types(mesh.size());
    auto const publish = [&](std::string const& name, int type, auto put) {
        for (size_t p = 0; p < mesh.size(); ++p) {
            paths[p] = directory(p) + "/" + name;
            refs[p] = paths[p].c_str();
            types[p] = type;
        }
        check(put(
            file.get(), name.c_str(), int(mesh.size()), refs.data(), types.data(), options.get()));
    };
    publish("mesh", DB_QUAD_RECT, DBPutMultimesh);
    char meshName[] = "mesh";
    check(DBAddOption(options.get(), DBOPT_MMESH_NAME, meshName));
    variables(
        [&](std::string const& name, size_t, int) { publish(name, DB_QUADVAR, DBPutMultivar); });
    check(DBClose(file.release()));
    visualization::recordFrame(
        base + ".visit", std::filesystem::path(filename).filename(), cycle, restart);
}

namespace detail {

    template <bool writing, typename Hierarchy>
    checkpoint::Step checkpointTransfer(
        Hierarchy& mesh, std::string const& path, checkpoint::Step step) {
        using State = EulerStateHLLC<double, 2>;
        try {
            H5::H5File file(path, writing ? H5F_ACC_TRUNC : H5F_ACC_RDONLY);
            auto const attribute = [&]<typename T>(char const* name, T value) {
                auto const& type = checkpoint::dataType<T>();
                if constexpr (writing) {
                    file.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
                } else {
                    auto const attr = file.openAttribute(name);
                    if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR ||
                        attr.getDataType() != type) {
                        throw std::runtime_error("Invalid AMR attribute " + std::string(name));
                    }
                    attr.read(type, &value);
                }
                return value;
            };
            auto const require = [&](char const* name, auto value) {
                if (attribute(name, value) != value) {
                    throw std::runtime_error("Incompatible " + std::string(name) + " in " + path);
                }
            };
            if constexpr (!writing) {
                if (!file.attrExists("astrotiger_amr_version")) {
                    throw std::runtime_error("Expected an AstroTiger AMR checkpoint in " + path);
                }
            }
            require("astrotiger_amr_version", 1);
            require("base_width", mesh.baseWidth());
            require("max_level", mesh.maxLevel());
            require("order", Hierarchy::order);
            require("quadrature", int(Quadrature::gaussLobatto));
            require("degree", int(Degree::total));
            require("gamma", State::kGamma);
            require("pressure_switch", getOptions().hydro.dualEnergy.pressureSwitch);
            require("update_switch", getOptions().hydro.dualEnergy.updateSwitch);
            require("amr_threshold", getOptions().amr.threshold);
            require("regrid_interval", getOptions().amr.regridInterval);
            step.cycle = attribute("cycle", step.cycle);
            step.time = attribute("time", step.time);
            int const count = attribute("patch_count", int(mesh.size()));
            double const width = std::ldexp(double(mesh.baseWidth()), mesh.maxLevel());
            if (step.cycle < 0 || !std::isfinite(step.time) || step.time < 0 || count <= 0 ||
                count > width * width) {
                throw std::runtime_error("Invalid AMR checkpoint metadata in " + path);
            }
            auto const dataset = [&](std::string const& name, H5::PredType const& type,
                                     H5::DataSpace const& space) {
                if constexpr (writing) {
                    return file.createDataSet(name, type, space);
                } else {
                    auto data = file.openDataSet(name);
                    if (H5Sextent_equal(data.getSpace().getId(), space.getId()) <= 0 ||
                        data.getDataType() != type) {
                        throw std::runtime_error("Incompatible dataset " + name + " in " + path);
                    }
                    return data;
                }
            };
            // Table columns are level, lower x/y, exclusive upper x/y in level indices.
            std::vector<PatchBox<2>> layout;
            {
                hsize_t const shape[] = {hsize_t(count), 5};
                auto const& type = checkpoint::dataType<int>();
                auto const table = dataset("patches", type, H5::DataSpace(2, shape));
                std::vector<std::array<int, 5>> rows(count);
                if constexpr (writing) {
                    for (int p = 0; p < count; ++p) {
                        auto const& r = mesh.region(p);
                        rows[p] = {r.level, int(r.box.lowerBound(0)), int(r.box.lowerBound(1)),
                            int(r.box.upperBound(0)), int(r.box.upperBound(1))};
                    }
                    table.write(rows.data(), type);
                } else {
                    table.read(rows.data(), type);
                    layout.reserve(count);
                    for (auto const& [level, x, y, endX, endY] : rows) {
                        layout.push_back({level, {{x, y}, {endX, endY}}});
                    }
                    validateLayout(layout, mesh.baseWidth(), mesh.maxLevel());
                }
            }
            // Concatenate the row-major patches in table order along the cell axis.
            // Each hyperslab is one contiguous mode, with no staging array.
            hsize_t total = 0;
            for (int p = 0; p < count; ++p) {
                auto const& box = writing ? mesh.region(p).box : layout[p].box;
                total += hsize_t(box.span(0)) * box.span(1);
            }
            constexpr int modes = kModeSize<2, Hierarchy::order>;
            hsize_t const shape[] = {modes, total};
            H5::DataSpace const space(2, shape);
            auto const& type = checkpoint::dataType<double>();
            {
                std::vector<H5::DataSet> data;
                data.reserve(State::fieldCount());
                for (auto const& name : State::getFieldNames()) {
                    data.push_back(dataset(name, type, space));
                }
                if constexpr (!writing) {
                    mesh.reset(layout);
                }
                hsize_t offset[] = {0, 0};
                for (int p = 0; p < count; ++p) {
                    auto& fields = mesh.state(p);
                    hsize_t const slab[] = {1, fields[0][0].size()};
                    H5::DataSpace const memory(1, slab + 1);
                    for (int m = 0; m < modes; ++m) {
                        offset[0] = m;
                        space.selectHyperslab(H5S_SELECT_SET, slab, offset);
                        for (size_t f = 0; f < data.size(); ++f) {
                            auto* values = std::begin(fields[f][m]);
                            if constexpr (writing) {
                                data[f].write(values, type, memory, space);
                            } else {
                                data[f].read(values, type, memory, space);
                            }
                        }
                    }
                    offset[1] += slab[1];
                }
            }
            file.close();
        } catch (H5::Exception const& error) {
            throw std::runtime_error("AMR checkpoint " + path + " " + error.getDetailMsg());
        }
        return step;
    }

}    // namespace detail

template <typename Hierarchy>
void writeCheckpoint(Hierarchy const& mesh, std::string const& filename, int cycle, double time) {
    auto const path = filename + ".tmp";
    detail::checkpointTransfer<true>(mesh, path, {cycle, time});
    std::filesystem::rename(path, filename);
}

template <typename Hierarchy>
checkpoint::Step readCheckpoint(Hierarchy& mesh, std::string const& filename) {
    return detail::checkpointTransfer<false>(mesh, filename, {});
}

}    // namespace amr
