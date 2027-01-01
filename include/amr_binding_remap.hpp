// Gas binding energy across a change of the synchronized leaf hierarchy.
#pragma once

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_gravity_work.hpp"
#include "amr_parallel.hpp"
#include "amr_particles.hpp"

namespace amr::gravity_work {

inline auto particleCell(auto const &mesh, double length, dark_matter::Vector const &x) {
    // Re-rounding x at a coarser width can put the cell across the
    // selected leaf's face. Coarsen the exact index used by leafAt.
    auto cell = distributed::particleFinestCell(mesh, length, x);
    size_t const p = mesh.leafAt(cell);
    auto const &[level, box] = mesh.region(p);
    if (level < mesh.maxLevel()) {
        int const stride = refinementPower(mesh.maxLevel() - level);
        for (int &i : cell) i /= stride;
    }
    return std::pair{p, size_t(box.flatten(cell))};
}

// Binding changes under remapping and differences between compatible
// potential work and the kinetic-energy kicks are numerical corrections.
// A particle's host cell can change without a local injection of heat.
// Minimize sum(m * du^2) at fixed total correction on each leaf patch.
// Cells in a patch have equal volume, so du = sum(work) / sum(rho).
// Only the correction is shared. Keep the existing conservative transfer
// if even that debit exhausts the nodal reserve in a cold cell.
template <typename Mesh>
void shareCorrection(Mesh const &mesh, std::vector<std::vector<double>> &work) {
    if constexpr (requires { Mesh::hasTracer; mesh.scale(); Mesh::reacting(); }) {
        if (!Mesh::hasTracer || !Mesh::reacting() || !mesh.scale().enabled()) return;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &rho = mesh.state(p)[3][0];
            auto &delta = work[p];
            long double mass = 0., change = 0.;
            for (std::size_t i = 0; i < delta.size(); ++i) {
                mass += rho[i];
                change += delta[i];
            }
            double const du = double(change / mass);
            for (std::size_t i = 0; i < delta.size(); ++i)
                delta[i] = du * rho[i];
        }
    }
}

class BindingRemap {
    using Field = std::vector<std::vector<double>>;
    std::vector<PatchBox<3>> layout_;
    Field binding_, potential_;
    double background_;

    double sample(ExchangePlanD<3> const &old, int level, PointD<3> x, double rho) const {
        auto const [p, i] = old.locate(layout_, level, x);
        int const source = layout_[p].level;
        if (source < level) {
            // As for species fractions, prolong the specific quantity at
            // the actual child density contrast, including the parent's DG slopes.
            return 0.5 * rho * potential_[p][i];
        }
        if (source == level) {
            return binding_[p][i];
        }
        // Children can belong to different patches and may themselves be
        // refined. Average binding densities, never potentials, on restriction.
        long double sum = 0;
        int const children = refinementPower(3);
        for (int c = 0; c < children; ++c) {
            sum += sample(old, level + 1, childPoint(x, c), rho);
        }
        return double(sum / children);
    }

public:
    template <typename Mesh>
    BindingRemap(Mesh const &mesh, Field const &phi, bool isolated = false)
      : layout_(mesh.layout()), binding_(mesh.size()), potential_(mesh.size()) {
        // The constant Fourier mode has no binding. With a mean-zero
        // potential it integrates to zero, but resolving a particle well
        // inside a uniform gas cell must not heat one half and cool the other.
        long double mass = 0;
        // An isolated field binds the entire density, including its mean.
        for (size_t p = 0; !isolated && p < mesh.size(); ++p) {
            auto const &rho = mesh.state(p).getDensity()[0];
            long double const n = mesh.baseWidth() * amr::refinementPower(mesh.region(p).level);
            mass += std::accumulate(std::begin(rho), std::end(rho), 0.L) / (n * n * n);
        }
        background_ = double(mass);
        forPatches(mesh.size(), [&](std::size_t p) {
            auto const &rho = mesh.state(p).getDensity()[0];
            auto &values = binding_[p];
            values.reserve(rho.size());
            for (std::size_t i = 0; i < rho.size(); ++i) {
                values.push_back(0.5 * (rho[i] - background_) * phi[p][i]);
            }
            if (layout_[p].level < mesh.maxLevel()) {
                potential_[p] = phi[p];
            }
        });
    }

    template <typename Mesh>
    void apply(Mesh &mesh, double length, std::span<dark_matter::Particle const> bodies,
        std::span<double const> before, std::span<double const> after,
        Field const &phi, Field &work, double scale = 1.) const {
        work.resize(mesh.size());
        // Only build the old spatial index if adaptation actually occurred.
        // No face lists, ghost cells or solution modes are needed.
        ExchangePlanD<3> old;
        old.index = validateLayout(layout_, mesh.baseWidth(), mesh.maxLevel());
        forPatches(mesh.size(), [&](std::size_t p) {
            auto const &[level, box] = mesh.region(p);
            auto const &rho = mesh.state(p).getDensity()[0];
            work[p].resize(rho.size());
            forEach(box, [&](auto const &x) {
                auto const i = box.flatten(x);
                work[p][i] = scale * (sample(old, level, x, rho[i] - background_) -
                    0.5 * (rho[i] - background_) * phi[p][i]);
            });
        });
        auto const add = [&](dark_matter::Vector const &x, double delta) {
            auto const [p, i] = particleCell(mesh, length, x);
            double const h = length / (mesh.baseWidth() * amr::refinementPower(mesh.region(p).level));
            work[p][i] += scale * delta / (h * h * h);
        };
        for (size_t j = 0; j < bodies.size(); ++j) {
            add(bodies[j].position, before[j] - after[j]);
        }
        if (!bodies.empty()) shareCorrection(mesh, work);
        gravity_work::apply(mesh, work);
    }
};

}    // namespace amr::gravity_work
