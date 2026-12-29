#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include "mcfld/core.hpp"
#include "mcfld/radiation_frame.hpp"

namespace mcfld {
namespace {
    Leaf child(Leaf parent, int octant) {
        for (int d = 0; d < 3; ++d) {
            parent.index[d] = 2 * parent.index[d] + ((octant >> d) & 1);
        }
        ++parent.level;
        return parent;
    }

    Leaf parentOf(Leaf leaf) {
        for (int& x : leaf.index)
            x /= 2;
        --leaf.level;
        return leaf;
    }

    std::array<size_t, 8> children(LeafMesh const& mesh, Leaf const& parent) {
        std::array<size_t, 8> result;
        for (int n = 0; n < 8; ++n) {
            auto const c = child(parent, n);
            result[n] = mesh.locate(c.index, c.level);
        }
        return result;
    }

    // Whole-cell AMR may only restrict like representations. For cut
    // cells classifySubcell projects each old region independently.
    void restrictFamily(Grid const& old, Grid& next, size_t target) {
        auto const family = children(*old.mesh, next.mesh->leaves[target]);
        auto& state = next.gas[target];
        for (auto i : family) {
            state = state + old.gas[i] * .125;
            next.radiation[target] += old.radiation[i] * .125;
        }
        auto const mean = radiation_frame::velocity(state);
        state.thermalEnergy = {};
        for (auto i : family) {
            auto const& g = old.gas[i];
            double const weight = .125 * g.density / state.density;
            next.kappaAbsorption[target] += weight * old.kappaAbsorption[i];
            next.kappaScattering[target] += weight * old.kappaScattering[i];
            // Unresolved kinetic energy becomes heat. Computing the variance
            // avoids subtracting two large energies in cold moving material.
            auto const v = radiation_frame::velocity(g);
            auto u = internalEnergy(g);
            for (int d = 0; d < 3; ++d)
                u += .5 * g.density * (v[d] - mean[d]) * (v[d] - mean[d]);
            state.thermalEnergy += .125 * u;
        }
    }
}    // namespace

std::shared_ptr<LeafMesh const> adaptMesh(Grid const& grid, Config const& config, bool initial) {
    if (!grid.mesh)
        return {};
    auto const& leaves = grid.mesh->leaves;
    // Scale jumps by the global peaks so packet noise in the dark tail
    // cannot trigger refinement of the entire exterior.
    auto field = [&](size_t i) {
        // Before initialization there is no sampled streaming census.
        return initial ? grid.radiation[i] : comovingRadiationAverage(grid, i);
    };
    double rho = 0, energy = 0;
    for (size_t i = 0; i < grid.size(); ++i) {
        rho = std::max(rho, grid.gas[i].density.value());
        energy = std::max(energy, field(i).value());
    }
    enum Tag : unsigned char { keep, refine, eligible, collapse, remove };
    std::vector<Tag> tag(grid.size());
    size_t count = grid.size();
    for (size_t i = 0; i < grid.size(); ++i) {
        double jump = 0;
        for (int d = 0; d < 3; ++d) {
            for (int side : {-1, 1}) {
                for (int j : grid.adjacent(i, d, side)) {
                    if (j < 0)
                        continue;
                    if (rho > 0)
                        jump = std::max(jump,
                            std::abs((grid.gas[i].density - grid.gas[j].density).value()) / rho);
                    if (energy > 0)
                        jump = std::max(jump,
                            std::abs((field(i) - field(j)).value()) / energy);
                }
            }
        }
        if (jump > config.amrThreshold && grid.level(i) < config.amrLevels) {
            tag[i] = refine;
            count += 7;
        } else if (!initial && grid.level(i) > 0 && jump < config.amrThreshold * .25) {
            tag[i] = eligible;
        }
    }
    for (size_t i = 0; i < grid.size(); ++i) {
        if (tag[i] != eligible)
            continue;
        auto const& x = leaves[i].index;
        if ((x[0] | x[1] | x[2]) & 1)
            continue;
        auto const group = children(*grid.mesh, parentOf(leaves[i]));
        if (std::all_of(group.begin(), group.end(), [&](size_t id) {
                return grid.level(id) == grid.level(i) && tag[id] == eligible &&
                    (config.subcellInterface || grid.diffusion[id] == grid.diffusion[i]);
            })) {
            for (auto id : group)
                tag[id] = remove;
            tag[i] = collapse;
            count -= 7;
        }
    }
    if (count > config.maxCells)
        throw std::length_error("MCFLD refinement exceeds mcfld.maxCells");
    if (std::none_of(tag.begin(), tag.end(), [](Tag t) { return t == refine || t == collapse; }))
        return grid.mesh;
    std::vector<Leaf> target;
    target.reserve(count);
    for (size_t i = 0; i < grid.size(); ++i) {
        if (tag[i] == refine) {
            for (int n = 0; n < 8; ++n)
                target.push_back(child(leaves[i], n));
        } else if (tag[i] != remove) {
            target.push_back(tag[i] == collapse ? parentOf(leaves[i]) : leaves[i]);
        }
    }
    auto result = LeafMesh::build(
        grid.nx, grid.boundary == Boundary::periodic, std::move(target), config.maxCells);
    // Balancing can undo a coarsening request. Preserve the original order,
    // random streams and storage in that case.
    if (result->leaves.size() == leaves.size() &&
        std::all_of(leaves.begin(), leaves.end(), [&](Leaf const& leaf) {
            return result->leaves[result->locate(leaf.index, leaf.level)] == leaf;
        }))
        return grid.mesh;
    return result;
}

bool Radiation::regrid(Grid& grid, Diagnostics& diagnostics) {
    checkGrid(grid);
    if (!grid.mesh)
        return false;
    if (frameVelocity_.size() != grid.size())
        throw std::logic_error("Initialize MCFLD before regridding");
    auto topology = adaptMesh(grid, config_, false);
    if (topology == grid.mesh)
        return false;
    Grid next(config_, std::move(topology));
    for (size_t i = 0; i < next.size(); ++i) {
        auto const& leaf = next.mesh->leaves[i];
        auto const src = grid.mesh->locate(leaf.index, leaf.level);
        next.diffusion[i] = grid.diffusion[src];
        if (grid.level(src) > leaf.level) {
            restrictFamily(grid, next, i);
        } else {
            next.gas[i] = grid.gas[src];
            next.radiation[i] = grid.radiation[src];
            next.kappaAbsorption[i] = grid.kappaAbsorption[src];
            next.kappaScattering[i] = grid.kappaScattering[src];
        }
    }

    Radiation trial(config_);
    trial.step_ = step_;
    trial.packets_ = packets_;
    for (auto& packet : trial.packets_) {
        // Each old leaf is either copied, restricted or split once. Comparing
        // with its center avoids rounding a boundary photon into a neighbor.
        auto const& old = grid.mesh->leaves[packet.cell];
        auto const center = grid.center(packet.cell);
        int octant = 0;
        for (int d = 0; d < 3; ++d)
            octant |= int(packet.position[d] >= center[d]) << d;
        auto const key = old.level < config_.amrLevels ? child(old, octant) : old;
        packet.cell = next.mesh->locate(key.index, key.level);
    }
    trial.frameVelocity_.resize(next.size());
    for (size_t i = 0; i < next.size(); ++i)
        trial.frameVelocity_[i] = radiation_frame::velocity(next.gas[i]);
    trial.updateSource(next);
    trial.updateCensus(next);
    updateMaterialOpacity(next, config_);
    auto accounting = diagnostics;
    if (config_.subcellInterface) {
        trial.classifySubcell(next, &accounting, &grid);
        trial.faces_.clear();
    } else {
        trial.classify(next, &accounting);
    }
    validateState(next, config_);
    grid = std::move(next);
    *this = std::move(trial);
    diagnostics = accounting;
    return true;
}
}    // namespace mcfld
