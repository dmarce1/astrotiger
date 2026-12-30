// Local periodic AMR, including the composition field installed by
// white_dwarf::initialize. Work on synchronized, disjoint leaves only.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_exchange.hpp"
#include "detonation.hpp"
#include "helmholtz_state.hpp"
#include "options.hpp"

namespace detonation {

using Rates = std::vector<std::vector<double>>;

namespace detail {

template <typename Mesh>
auto coordinate(Mesh const &mesh, amr::Cell cell) {
    auto const &box = mesh.region(cell.patch).box;
    amr::PointD<Mesh::dimensions> x;
    auto const stride = box.strides();
    for (int d = 0; d < Mesh::dimensions; ++d)
        x[d] = box.lowerBound(d) + int(cell.index / stride[d] % box.span(d));
    return x;
}

// Each EOS recovery sees the cell's own species in hydro transport order.
// Cache pressure once across all subfaces, including mixed-level contacts.
template <typename Mesh>
void inspect(Mesh const &mesh, auto const &cell, auto const &face) {
    static_assert(Mesh::isHelmholtz);
    constexpr int D = Mesh::dimensions;
    auto const &h = getOptions().hydro;
    if (mesh.partitioned() || mesh.baseWidth() < 2 || !getOptions().burn.hydro ||
        h.species <= 0 || mesh.speciesCount() != h.species)
        throw std::invalid_argument("Detonation controls require local reacting Helmholtz AMR");
    std::vector<std::vector<double>> pressure(mesh.size());
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &u = mesh.state(p);
        auto const partial = mesh.species(p);
        int const count = mesh.region(p).box.volume();
        pressure[p].resize(count);
        for (int i = 0; i < count; ++i) {
            double const rho = u[D][0][i];
            double energy = u[D + 1][0][i];
            for (int d = 0; d < D; ++d)
                energy -= 0.5 * u[d][0][i] * (u[d][0][i] / rho);
            auto const gas = stellar_eos::fromEnergy(rho, energy / rho,
                h.composition.plasma(partial, i));
            if (!(gas.sound > 0 && gas.pressure > 0))
                throw typename Mesh::Grid::InvalidMean("Detonation sensor failed EOS inversion");
            pressure[p][i] = gas.pressure;
            cell(amr::Cell{int(p), i}, gas, rho, partial, count);
        }
    }
    mesh.visitNeighborFaces([&](amr::Cell a, amr::Cell b, int axis) {
        double const pl = pressure[a.patch][a.index], pr = pressure[b.patch][b.index];
        bool blocked = false;
        if (3 * std::abs(pr - pl) > std::min(pl, pr)) {
            auto const speed = [&](amr::Cell c) {
                auto const &u = mesh.state(c.patch);
                return u[axis][0][c.index] / u[D][0][c.index];
            };
            blocked = shock(pl, pr, speed(a), speed(b));
        }
        face(a, b, blocked);
    });
}

}    // namespace detail

// Inverse sound crossing times in code units. Zero is the shock veto.
// Rebuild on the complete pre-source state before either Strang half.
template <typename Mesh>
Rates crossingRates(Mesh const &mesh) {
    Rates rates(mesh.size());
    for (std::size_t p = 0; p < mesh.size(); ++p)
        rates[p].resize(mesh.region(p).box.volume());
    detail::inspect(mesh,
        [&](amr::Cell c, auto const &gas, double, auto, int) {
            rates[c.patch][c.index] = gas.sound * mesh.baseWidth() *
                amr::refinementPower(mesh.region(c.patch).level);
        },
        [&](amr::Cell a, amr::Cell b, bool blocked) {
            if (blocked)
                rates[a.patch][a.index] = rates[b.patch][b.index] = 0;
        });
    return rates;
}

// Keep the density/energy jump and half-threshold retention rule of
// HydroImpl::taggedLayout. Add fuel-aware heating and shock tags, including
// weakly compressible induction regions with nearly constant pressure.
template <typename Mesh>
auto taggedLayout(Mesh const &mesh, double threshold, Policy const &policy = {}) ->
    typename Mesh::Layout {
    policy.validate();
    if (!(threshold > 0 && std::isfinite(threshold)))
        throw std::invalid_argument("Invalid AMR jump threshold");
    if (!mesh.maxLevel())
        return {};
    constexpr int D = Mesh::dimensions;
    auto const &mix = getOptions().hydro.composition;
    auto const slot = [&](chemistry::Nuclide id) {
        for (std::size_t s = 0; s < mix.size(); ++s)
            if (mix[s].size() == 1 && mix[s][0].particle.nuclide() == id)
                return s;
        throw std::invalid_argument("Missing WD isotope in reactive transport");
    };
    auto const he = slot({2, 4}), carbon = slot({6, 12});
    std::vector<std::vector<amr::PointD<D>>> tags(mesh.maxLevel());
    auto const tag = [&](amr::Cell c, bool refine) {
        int const level = mesh.region(c.patch).level;
        auto const x = detail::coordinate(mesh, c);
        if (level > 0)
            tags[level - 1].push_back(amr::parent(x));
        if (refine && level < mesh.maxLevel())
            tags[level].push_back(x);
    };
    detail::inspect(mesh,
        [&](amr::Cell c, auto const &gas, double rho, auto partial, int count) {
            if (policy.hot(gas.temperature, partial[he * count + c.index] / rho,
                    partial[carbon * count + c.index] / rho))
                tag(c, true);
        },
        [&](amr::Cell a, amr::Cell b, bool blocked) {
            auto const jump = [&](int field) {
                double const l = mesh.state(a.patch)[field][0][a.index];
                double const r = mesh.state(b.patch)[field][0][b.index];
                return std::abs(l - r) / std::max(l, r);
            };
            double const indicator = std::max(jump(D), jump(D + 1));
            if (blocked || indicator >= 0.5 * threshold) {
                tag(a, blocked || indicator >= threshold);
                tag(b, blocked || indicator >= threshold);
            }
        });
    auto next = amr::makeLayout<D>(mesh.baseWidth(), std::move(tags),
        mesh.layoutMode(), mesh.blockSize());
    if (std::ranges::equal(mesh.layout(), next,
            [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
        return {};
    return next;
}

}    // namespace detonation
