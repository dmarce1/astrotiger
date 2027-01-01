// The Silo hierarchy exposes one mean per cell. HDF5 retains every Q3 trace.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <ranges>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include <H5Cpp.h>

#include "amr_io.hpp"
#include "amr_regrid.hpp"
#include "nodal_amr.hpp"
#include "nodal_amr_policy.hpp"
#include "nodal_io.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace nodal::adaptive {
namespace io {

struct Geometry {
    int width;
    Layout const &boxes;

    int baseWidth() const { return width; }
    int maxLevel() const { return getOptions().amr.levels; }
    amr::LayoutMode layoutMode() const {
        return getOptions().amr.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    }
    std::size_t size() const { return boxes.size(); }
    auto const &region(std::size_t p) const { return boxes[p]; }
};

// Present only mode zero to the shared multiblock writer. Reuse the same
// field-major scratch space as each patch is consumed by Silo.
struct Means : Geometry {
    using State = Gas;
    static constexpr int dimensions = 2, order = 1;
    Mesh const &mesh;
    std::unique_ptr<double[]> scratch;

    auto state(std::size_t p) const {
        std::size_t const first = mesh.offset[p], count = mesh.offset[p + 1] - first;
        std::array<std::array<std::ranges::subrange<double *>, 1>, Gas::kFields> fields;
        for (int f = 0; f < Gas::kFields; ++f) {
            auto *values = scratch.get() + f * count;
            fields[f][0] = {values, values + count};
        }
        for (std::size_t i = 0; i < count; ++i) {
            auto const u = mean(mesh.state[first + i]);
            for (int f = 0; f < Gas::kFields; ++f)
                fields[f][0][i] = u[f];
        }
        return fields;
    }
};

template <bool writing>
inline auto transfer(problems::Run const &run, std::string const &filename, checkpoint::Step &step,
    Mesh const *source, Subcells policy) {
    output_detail::PendingOutput pending(writing ? filename + ".tmp" : filename);
    try {
        H5::H5File file(pending.prepare(writing), writing ? H5F_ACC_EXCL : H5F_ACC_RDONLY);
        pending.claim(writing);
        auto const attribute = [&]<typename T>(char const *name, T value) {
            auto const &type = checkpoint::dataType<T>();
            if constexpr (writing) {
                file.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
            } else {
                auto const attr = file.openAttribute(name);
                if (attr.getSpace().getSimpleExtentType() != H5S_SCALAR || attr.getDataType() != type)
                    throw std::runtime_error("Invalid nodal AMR checkpoint attribute " + std::string(name));
                attr.read(type, &value);
            }
            return value;
        };
        auto const require = [&](char const *name, auto expected) {
            if (attribute(name, expected) != expected)
                throw std::runtime_error("Incompatible nodal AMR checkpoint " + std::string(name));
        };
        auto const dataset = [&](std::string const &name, H5::PredType const &type,
                                 H5::DataSpace const &space) {
            if constexpr (writing) {
                return file.createDataSet(name, type, space);
            } else {
                auto data = file.openDataSet(name);
                checkpoint::requireDataset(data, space, type, name, filename);
                return data;
            }
        };

        Layout incoming;
        Geometry const geometry{run.width, writing ? source->layout : incoming};
        auto const &options = getOptions();
        auto const &a = options.amr;
        // Keep default files readable by v2 readers. Older readers must
        // reject any file that would silently change the subcell method.
        int const version = attribute("octoII_nodal_amr_version", policy == Subcells::llf ? 2 : 3);
        if (version < 1 || version > 3)
            throw std::runtime_error("Incompatible nodal AMR checkpoint version");
        if (version == 3) {
            require("subcell_policy", int(policy));
            require("ader", int(run.integrator == "ader"));
        } else if (policy != Subcells::llf || file.attrExists("subcell_policy")) {
            throw std::runtime_error("Incompatible nodal AMR checkpoint subcell_policy");
        }
        if (version == 1) {
            // Legacy runs synchronized every level and had zero phase. A
            // changed version tag must not silently bypass v2 checks.
            if (a.subcycle || a.regridByFineStep)
                throw std::runtime_error("Legacy nodal AMR checkpoint requires synchronized stepping");
            if (file.attrExists("subcycle") || file.attrExists("regrid_by_fine_step") ||
                file.attrExists("regrid_interval") || file.attrExists("regrid_offset"))
                throw std::runtime_error("Unexpected nodal AMR checkpoint schedule");
        } else {
            require("subcycle", int(a.subcycle));
            require("regrid_by_fine_step", int(a.regridByFineStep));
            require("regrid_interval", a.regridInterval);
        }
        require("order", order);
        require("fluid_gamma", Gas::kGamma);
        require("pressure_switch", options.hydro.dualEnergy.pressureSwitch);
        require("base_width", run.width);
        require("max_level", options.amr.levels);
        require("ratio", options.amr.ratio);
        require("layout_mode", int(geometry.layoutMode()));
        require("block_size", options.amr.blockSize);
        if (geometry.size() > std::numeric_limits<int>::max())
            throw std::overflow_error("Too many nodal AMR patches");
        int const count = attribute("patch_count", int(geometry.size()));
        int const span = geometry.layoutMode() == amr::LayoutMode::octree ? options.amr.blockSize : 1;
        if (span <= 0 || run.width % span || !amr::fitsHierarchy<2>(run.width, options.amr.levels))
            throw std::invalid_argument("Invalid nodal AMR checkpoint geometry");
        hsize_t const width = hsize_t(run.width) * amr::refinementPower(options.amr.levels) / span;
        checkpoint::Step const saved{attribute("cycle", writing ? step.cycle : 0),
            attribute("time", writing ? step.time : 0.)};
        if (count <= 0 || hsize_t(count) > width * width || saved.cycle <= 0 ||
            !std::isfinite(saved.time) || saved.time <= 0)
            throw std::runtime_error("Invalid nodal AMR checkpoint metadata");
        if constexpr (!writing) checkpoint::willAdvance(saved, run.finalTime);
        int const phase = version == 1 ? 0 : attribute("regrid_offset", writing ? source->regridOffset : 0);
        auto const checkPhase = [&](Mesh const &mesh) {
            // The occupied level span determines how many complete
            // synchronization cycles fit into the fine-step budget.
            int const levels = a.subcycle ? mesh.last - mesh.first : 0;
            if (phase < 0 || phase > saved.cycle ||
                amr::RegridSchedule(a, levels, phase).offset() != phase)
                throw std::runtime_error("Invalid nodal AMR checkpoint regrid_offset");
        };
        auto const cells = amr::detail::transferPatchTable<writing, 2>(
            geometry, incoming, count, span, "patches", filename, dataset);

        // Cells are contiguous in patch-table order, then x-node, y-node, field.
        // The canonical problem name also prevents cross-problem restarts.
        static_assert(std::is_trivially_copyable_v<Cell> && std::is_standard_layout_v<Cell>);
        static_assert(sizeof(Cell) == order * order * Gas::kFields * sizeof(double));
        hsize_t const shape[]{cells, order, order, Gas::kFields};
        auto const &type = checkpoint::dataType<double>();
        auto data = dataset(std::string(run.name), type, H5::DataSpace(4, shape));
        if constexpr (writing) {
            checkPhase(*source);
            if (source->state.size() != cells)
                throw std::logic_error("Nodal AMR checkpoint layout and state disagree");
            data.write(source->state.data(), type);
            data.close();
            file.close();
            pending.publish(filename);
        } else {
            Mesh mesh(run.width, std::move(incoming));
            checkPhase(mesh);
            mesh.regridOffset = phase;
            if (mesh.state.size() != cells)
                throw std::logic_error("Nodal AMR checkpoint layout and state disagree");
            data.read(mesh.state.data(), type);
            data.close();
            file.close();
            for (auto const &cell : mesh.state) {
                for (auto const &u : cell) {
                    for (double value : u)
                        if (!std::isfinite(value))
                            throw std::runtime_error("Nonfinite nodal AMR checkpoint state");
                    EulerIO::checkNode(u);
                    if (bounded(policy) && !meetsSodBounds(u))
                        throw std::runtime_error("Sod bound violation in nodal AMR checkpoint");
                }
            }
            step = saved;
            return mesh;
        }
    } catch (H5::Exception const &error) {
        throw std::runtime_error("Nodal AMR checkpoint " + filename + ": " + error.getDetailMsg());
    }
}

}    // namespace io

inline void output(Mesh const &mesh, problems::Run const &run, std::string const &base,
    checkpoint::Step step, bool restart) {
    std::size_t largest = 0;
    for (auto const &patch : mesh.layout)
        largest = std::max(largest, std::size_t(patch.box.volume()));
    io::Means const view{{run.width, mesh.layout}, mesh,
        std::make_unique_for_overwrite<double[]>(Gas::kFields * largest)};
    amr::output(view, base, step.cycle, step.time, restart);
}

inline void write(Mesh const &mesh, problems::Run const &run, std::string const &filename,
    checkpoint::Step step, Subcells policy = Subcells::llf) {
    io::transfer<true>(run, filename, step, &mesh, policy);
}

inline Mesh restore(problems::Run const &run, checkpoint::Step &step, Subcells policy = Subcells::llf) {
    return io::transfer<false>(run, run.restart, step, nullptr, policy);
}

}    // namespace nodal::adaptive
