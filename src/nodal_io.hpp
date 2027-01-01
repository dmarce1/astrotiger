// Single-owner Q3 output. Keep both traces of every Lobatto interface on restart.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <ranges>
#include <span>
#include <stdexcept>
#include <string>

#include <H5Cpp.h>

#include "checkpoint.hpp"
#include "nodal_run.hpp"
#include "nodal_simd.hpp"
#include "silo_output.hpp"

namespace nodal {

struct EulerIO {
    static constexpr int order = problems::kNodalOrder;
    using Grid = SimdHydro<2, order, DensityBounds::cubic>;
    using Gas = Grid::State;
    static constexpr int fields = Gas::kFields;

    // The driver traps overflow. Bound the reciprocal and each kinetic term
    // before checking the raw pressure in the same precision as the solver.
    static void checkNode(Gas const &u) {
        double const rho = u.getDensity();
        double const energy = u.getEnergy();
        double const scaledDensity = std::min(1., rho);
        if (!u.sanityCheck() || !std::isnormal(rho) ||
            energy > scaledDensity * (std::numeric_limits<double>::max() / 4))
            throw std::runtime_error("Invalid nodal checkpoint state");
        double const bound = std::sqrt(rho) * std::sqrt(energy);
        if (0.5 * std::max(std::abs(u[0]), std::abs(u[1])) > bound)
            throw std::runtime_error("Invalid nodal checkpoint state");
        Grid::check(u);
        // Only the active dual-energy branch evaluates tau^gamma. Bound
        // gamma*p and gamma*p/rho before the first CFL vote. Leave room
        // for rounding of pow, the reciprocal and the products.
        static_assert(Gas::kGamma <= 2 && Gas::kGamma * Gas::kGammaMinusOne >= 1);
        constexpr double margin = 1 - 8 * std::numeric_limits<double>::epsilon();
        constexpr double limit = std::numeric_limits<double>::max() * margin /
            (Gas::kGamma * Gas::kGammaMinusOne);
        double const tau = u.getTau();
        // For m = scaledDensity in (0,1], m sqrt(limit) <= sqrt(m limit).
        // Below this lower threshold even tau squared fits the budget.
        if (tau > scaledDensity * std::sqrt(limit) && u.useTau(u.energyResidual(1 / rho))) {
            // The half power cannot overflow, even for a malformed tracer.
            if (std::pow(tau, 0.5 * Gas::kGamma) > std::sqrt(scaledDensity * limit))
                throw std::runtime_error("Invalid nodal checkpoint tracer pressure");
        }
    }

    // Reuse the idle stage buffer for the five Silo zone averages and coordinates.
    // The last element index is contiguous for every node and field.
    static void output(Grid &grid, std::string const &base, checkpoint::Step step, bool restart) {
        std::size_t const n = grid.cells_;
        std::size_t const cells = n * n;
        auto *scratch = std::begin(grid.stage_);
        std::array<std::array<std::ranges::subrange<double *>, 1>, fields> means;
        for (int f = 0; f < fields; ++f) {
            auto *p = scratch + f * cells;
            means[f][0] = {p, p + cells};
        }
        auto const *source = std::begin(grid.state_);
        for (std::size_t row = 0; row < n; ++row) {
            for (int q = 0; q < order * order; ++q) {
                double const weight = 0.25 * Grid::DG::weights[q / order] * Grid::DG::weights[q % order];
                for (int f = 0; f < fields; ++f) {
                    auto *dst = scratch + f * cells + row * n;
                    for (std::size_t i = 0; i < n; ++i)
                        dst[i] = (q ? dst[i] : 0.) + weight * source[i];
                    source += n;
                }
            }
        }
        visualization::writeSiloGrid<2>(std::span(scratch + fields * cells, n + 1), base,
            step.cycle, step.time, 1. / n, means, Gas::getFieldNames(), restart);
    }

    template <bool writing>
    static checkpoint::Step transfer(Grid &grid, problems::Run const &run,
        std::string const &filename, checkpoint::Step step = {}) {
        output_detail::PendingOutput pending(writing ? filename + ".tmp" : filename);
        try {
            H5::H5File file(pending.prepare(writing), writing ? H5F_ACC_EXCL : H5F_ACC_RDONLY);
            pending.claim(writing);
            auto const attribute = [&]<typename T>(char const *name, T value) {
                auto const &type = checkpoint::dataType<T>();
                if constexpr (writing) {
                    file.createAttribute(name, type, H5::DataSpace(H5S_SCALAR)).write(type, &value);
                } else {
                    auto const a = file.openAttribute(name);
                    if (a.getSpace().getSimpleExtentType() != H5S_SCALAR || a.getDataType() != type)
                        throw std::runtime_error("Invalid nodal checkpoint attribute " + std::string(name));
                    a.read(type, &value);
                }
                return value;
            };
            auto const require = [&](char const *name, auto expected) {
                if (attribute(name, expected) != expected)
                    throw std::runtime_error("Incompatible nodal checkpoint " + std::string(name));
            };
            require("octoII_nodal_version", 1);
            require("order", order);
            require("fluid_gamma", Gas::kGamma);
            require("pressure_switch", getOptions().hydro.dualEnergy.pressureSwitch);
            step.cycle = attribute("cycle", step.cycle);
            step.time = attribute("time", step.time);
            if (step.cycle <= 0 || !(step.time > 0 && std::isfinite(step.time)))
                throw std::runtime_error("Invalid nodal checkpoint cycle or time");
            // The shape is independent of the machine's SIMD width. The dataset
            // name prevents a restart under another initial condition.
            hsize_t const n = grid.cells_;
            hsize_t const shape[]{n, order, order, fields, n};
            H5::DataSpace const space(5, shape);
            auto const &type = checkpoint::dataType<double>();
            std::string const name(run.name);
            if constexpr (writing) {
                file.createDataSet(name, type, space).write(std::begin(grid.state_), type);
            } else {
                checkpoint::willAdvance(step, run.finalTime);
                auto const data = file.openDataSet(name);
                checkpoint::requireDataset(data, space, type, name, filename);
                data.read(std::begin(grid.stage_), type);
                for (double const value : grid.stage_)
                    if (!std::isfinite(value))
                        throw std::runtime_error("Nonfinite nodal checkpoint state");
                for (std::size_t i = 0; i < grid.stage_.size(); i += n * fields)
                    for (std::size_t j = 0; j < n; ++j)
                        checkNode(grid.read<double>(grid.stage_, i + j));
            }
            file.close();
        } catch (H5::Exception const &error) {
            throw std::runtime_error("Nodal checkpoint " + filename + ": " + error.getDetailMsg());
        }
        if constexpr (writing)
            pending.publish(filename);
        else
            grid.state_.swap(grid.stage_);
        return step;
    }
};

}    // namespace nodal
