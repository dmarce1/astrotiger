#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <vector>

#include "distribution.hpp"
#include "mcfld/reconstruction.hpp"

namespace mcfld {
namespace hydro_detail {

    using HydroFlux = decltype(Conserved{} * Velocity{});

    struct Flux {
        HydroFlux gas{};
        EnergyFlux radiation{};
        EnergyFlux entropy{};
        Velocity velocity{};
    };

    struct LeafFlux {
        Flux flux;
        bool shock = false;
    };

    // Boundary ghosts need no additional primitive. The five high bits of
    // the second index carry the face geometry and diffusion mask.
    struct Face {
        std::uint32_t cell, other, flags;

        int axis() const {
            return flags & 3;
        }
        int side() const {
            return flags & 4 ? 1 : -1;
        }
        bool wall() const {
            return flags & 8;
        }
        bool radiation() const {
            return flags & 16;
        }

        std::uint64_t encode() const {
            return cell | (std::uint64_t(other) << 32) | (std::uint64_t(flags) << 59);
        }

        static Face decode(std::uint64_t code) {
            return {std::uint32_t(code), std::uint32_t(code >> 32) & 0x07ffffffu,
                std::uint32_t(code >> 59)};
        }
    };

    inline Face descriptor(Grid const& grid, Config const& config, std::size_t cell, int axis,
        int side, int neighbor) {
        bool const wall = neighbor < 0 && config.boundary == Boundary::reflecting;
        // Transport owns the current on open and streaming interfaces.
        bool const radiation =
            grid.diffusion[cell] && (neighbor < 0 ? wall : grid.diffusion[neighbor]);
        return {std::uint32_t(cell), std::uint32_t(neighbor < 0 ? cell : neighbor),
            unsigned(axis) | (unsigned(side > 0) << 2) | (unsigned(wall) << 3) |
                (unsigned(radiation) << 4)};
    }

    bool synchronizeEntropy(
        Conserved& gas, EnergyDensity& entropy, double gamma, bool shockHeating);

    LeafFlux solveLeafFace(Face face, HydroPrimitive const& interior,
        HydroPrimitive const& exterior, double gamma, bool evolveGas);

    inline void applyAperture(Grid const& grid, Config const& config, Face face,
        HydroPrimitive const& local, HydroPrimitive const& remote, Area area, LeafFlux& result) {
        auto const i = face.cell;
        int const axis = face.axis(), side = face.side();
        // Gas crosses the entire subface. Pressure and advection
        // from diffusion act only on its common aperture. Use the
        // resident states to avoid sending extra HPX face data.
        if (face.radiation() && !grid.diffusionRegion.empty() &&
            (grid.diffusionRegion[i].cut || grid.diffusionRegion[face.other].cut)) {
            bool const finer = grid.level(face.other) > grid.level(i);
            Area const shared = finer ?
                sharedDiffusionArea(grid, config, face.other, axis, -side) :
                sharedDiffusionArea(grid, config, i, axis, side);
            double const fraction = std::clamp(double(shared / area), 0., 1.);
            if (config.hydro && fraction < 1.) {
                Face bare = face;
                bare.flags &= ~16u;
                auto const material =
                    solveLeafFace(bare, local, remote, config.gamma, true).flux;
                auto& flux = result.flux;
                flux.gas = material.gas + fraction * (flux.gas - material.gas);
                flux.entropy = material.entropy + fraction * (flux.entropy - material.entropy);
            }
            result.flux.radiation *= fraction;
        }
    }

    struct Reply {
        std::vector<double> values;
        std::vector<unsigned char> shocks;

        void serialize(auto& ar, unsigned) {
            ar & values & shocks;
        }
    };

    struct Owner {
        std::vector<std::uint64_t> faces;
        Reply reply;
        std::size_t cursor = 0, shock = 0;

        LeafFlux next(Face face, HydroPrimitive const& interior, HydroPrimitive const& exterior,
            bool evolveGas) {
            LeafFlux result;
            auto& f = result.flux;
            if (evolveGas) {
                f.gas.density = make<decltype(f.gas.density)>(reply.values.at(cursor++));
                for (auto& momentum : f.gas.momentum) {
                    momentum = make<Pressure>(reply.values.at(cursor++));
                }
                f.gas.energy = make<EnergyFlux>(reply.values.at(cursor++));
                f.entropy = make<EnergyFlux>(reply.values.at(cursor++));
                result.shock = reply.shocks.at(shock++) != 0;
            }
            if (face.radiation()) {
                f.radiation = make<EnergyFlux>(reply.values.at(cursor++));
            }
            // Both normal velocities are already resident on the consumer.
            if (!face.wall()) {
                f.velocity = .5 * (interior.velocity[face.axis()] + exterior.velocity[face.axis()]);
            }
            return result;
        }
    };

}    // namespace hydro_detail

struct HydroBatch {
    std::size_t cells;
    double gamma;
    bool evolveGas;
    std::function<HydroPrimitive(std::size_t)> state;
    std::vector<hydro_detail::Owner> owners;
    std::size_t local = 0;
};

namespace hydro_detail {

    // Walk the identical face order for packing and application so the
    // conservative increments never depend on the order of HPX completions.
    // The serial path has a single traversal and no face or batch storage.
    template <class Visit, class State, class Apply>
    void stage(Grid const& grid, Config const& config, std::vector<HydroPrimitive> const& states,
        Visit const& visit, State const& state, Apply const& apply) {
        auto use = [&](HydroBatch* batch, unsigned const* owner) {
            visit([&](std::size_t i, int axis, int side, int j, Area area) {
                Face const face = descriptor(grid, config, i, axis, side, j);
                auto const& remote = state(face.other);
                auto result = batch && owner[i] != batch->local ?
                    batch->owners.at(owner[i]).next(face, states[i], remote, config.hydro) :
                    solveLeafFace(face, states[i], remote, config.gamma, config.hydro);
                applyAperture(grid, config, face, states[i], remote, area, result);
                apply(i, axis, side, j, area, result, remote);
            });
        };
        if (!config.distribution) {
            use(nullptr, nullptr);
            return;
        }
        auto const& map = config.distribution->ownership(grid);
        if (map.size() != grid.size() || grid.size() > (1u << 27)) {
            throw std::logic_error("Invalid MCFLD gas ownership map");
        }
        HydroBatch batch{grid.size(), config.gamma, config.hydro, state,
            std::vector<Owner>(config.distribution->sites())};
        visit([&](std::size_t i, int axis, int side, int j, Area) {
            auto const face = descriptor(grid, config, i, axis, side, j);
            if (config.hydro || face.radiation()) {
                batch.owners.at(map[i]).faces.push_back(face.encode());
            }
        });
        config.distribution->hydro(batch);
        use(&batch, map.data());
        for (auto const& owner : batch.owners) {
            if (owner.cursor != owner.reply.values.size() ||
                owner.shock != owner.reply.shocks.size()) {
                throw std::runtime_error("Excess distributed MCFLD gas flux data");
            }
        }
    }

}    // namespace hydro_detail
}    // namespace mcfld
