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
    BindingRemap(Mesh const &mesh, Field const &phi)
      : layout_(mesh.layout()), binding_(mesh.size()), potential_(mesh.size()) {
        // The constant Fourier mode has no binding. With a mean-zero
        // potential it integrates to zero, but resolving a particle well
        // inside a uniform gas cell must not heat one half and cool the other.
        long double mass = 0;
        for (size_t p = 0; p < mesh.size(); ++p) {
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
        Field const &phi, Field &work) const {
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
                work[p][i] = sample(old, level, x, rho[i] - background_) -
                    0.5 * (rho[i] - background_) * phi[p][i];
            });
        });
        auto const add = [&](dark_matter::Vector const &x, double delta) {
            auto const [p, i] = particleCell(mesh, length, x);
            double const h = length / (mesh.baseWidth() * amr::refinementPower(mesh.region(p).level));
            work[p][i] += delta / (h * h * h);
        };
        if (distributed::resident && bodies.empty()) {
            distributed::resident->visitBinding(add);
        } else {
            for (size_t j = 0; j < bodies.size(); ++j) {
                add(bodies[j].position, before[j] - after[j]);
            }
        }
        gravity_work::apply(mesh, work);
    }
};

}    // namespace amr::gravity_work
