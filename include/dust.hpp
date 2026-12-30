// Split pressureless dust transport and two-way Epstein drag on periodic Euler leaves.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_ratio.hpp"
#include "dust_drag.hpp"

namespace dust {

template <class Gas>
class Hydro {
    template <class> friend class Collisions;
    static_assert(Gas::dimensions == 3 && Gas::hasTracer);
    using Point = amr::PointD<3>;
    using Euler = typename Gas::State;
    using Fields = typename Gas::Fields;

    Gas& gas_;
    Mesh& mesh_;
    drag_detail::Rates rates_;
    int finest_;
    int firstFine_ = 0;

    // Drag uses cell means. A constant velocity translation preserves all
    // resolved velocity differences and thermal energy at every DG node.
    struct Cell {
        Fields& u;
        std::size_t i;
        double rho;
        Vector v;
        double internal;

        Cell(Fields& fields, std::size_t index)
          : u(fields)
          , i(index)
          , rho(u[3][0][i]) {
            Euler mean;
            for (int f = 0; f < 6; ++f)
                mean[f] = u[f][0][i];
            if (
#ifndef NDEBUG
                !std::isfinite(rho) || !std::isfinite(mean[4]) || !std::isfinite(mean[5]) ||
#endif
                !(rho > 0 && mean[5] > 0))
                throw std::domain_error("Invalid gas state for Epstein drag");
            for (int d = 0; d < 3; ++d)
                v[d] = mean[d] / rho;
            internal = mean.recoverInternalEnergy(mean.energyResidual(1 / rho));
            if (
#ifndef NDEBUG
                !std::isfinite(internal) || !std::isfinite(drag_detail::norm2(v)) ||
#endif
                !(internal > 0))
                throw std::domain_error("Invalid gas velocity or temperature for Epstein drag");
        }

        double speed() const {
            return std::sqrt(Euler::kGammaMinusOne * internal / rho);
        }

        void apply(Vector const& dv, double heat) const {
            if (heat == 0 && dv == Vector{})
                return;
            double const half = .5 * drag_detail::norm2(dv);
            for (std::size_t m = 0; m < u[3].size(); ++m) {
                double const density = u[3][m][i];
                double work = half * density;
                for (int d = 0; d < 3; ++d) {
                    auto& momentum = u[d][m][i];
                    work = std::fma(dv[d], momentum, work);
                    momentum = std::fma(dv[d], density, momentum);
                }
                u[4][m][i] += work + (m == 0 ? heat : 0.);
            }
            // Shift the mean tracer for a constant heat deposit. Retain
            // resolved fluctuations and the cold dual-energy fallback.
            if (heat > 0)
                u[5][0][i] +=
                    Euler::entropyTracer(internal + heat) - Euler::entropyTracer(internal);
        }
    };

    void coarseGas(Cell const& g, Point x, int n, auto const& solve) {
        double const vol = 1. / (double(n) * n * n);
        for (int& j : x) j *= n;
        std::vector<std::size_t> scratch;
        auto const visit = [&](auto const& fn) {
            for (int a = 0; a < n; ++a)
                for (int j = 0; j < n; ++j) {
                    auto i = mesh_.index({x[0] + a, x[1] + j, x[2]});
                    for (int c = 0; c < n; ++c, ++i) {
                        auto const bins = mesh_.cell(i);
                        auto const get = [&](auto k) -> State const & { return bins[k]; };
                        for (auto k : rates_.order(get, scratch))
                            if (bins[k].rho)
                                fn(bins[k], k, vol, bins[k].momentum);
                    }
                }
        };
        solve(g, n == 1, visit);
    }

    // Descend into actual gas leaves, with coordinates on the finest
    // possible lattice. Never materialize that lattice or an overlap list.
    void leaves(Point x, int span, int root, auto const& fn) {
        auto const p = gas_.leafAt(x);
        auto const& patch = gas_.region(p);
        int const h = amr::refinementPower(gas_.maxLevel() - patch.level);
        if (h == span) {
            for (int& j : x)
                j /= h;
            double const ratio = double(h) / root;
            fn(Cell(gas_.state(p), patch.box.flatten(x)), ratio * ratio * ratio);
            return;
        }
        if (h > span || span % amr::refinementRatio())
            throw std::logic_error("Inconsistent gas and dust leaves");
        int const child = span / amr::refinementRatio();
        for (int a = 0; a < span; a += child)
            for (int b = 0; b < span; b += child)
                for (int c = 0; c < span; c += child)
                    leaves({x[0] + a, x[1] + b, x[2] + c}, child, root, fn);
    }

    void coarseDust(Point x, auto const& solve) {
        auto const bins = mesh_.cell(mesh_.index(x));
        int const root = finest_ / mesh_.width();
        int const h = finest_ / firstFine_;
        auto const visit = [&](auto const& fn) {
            auto const sample = [&](Cell const& g, double volume) {
                fn(g, volume, [&](Vector const& dv, double heat) { g.apply(dv, heat); });
            };
            for (int a = 0; a < root; a += h)
                for (int b = 0; b < root; b += h)
                    for (int c = 0; c < root; c += h)
                        leaves({x[0] * root + a, x[1] * root + b, x[2] * root + c}, h, root, sample);
        };
        solve(bins, visit);
    }

public:
    Hydro(Gas& gas, Mesh& mesh, Grain grain)
      : Hydro(gas, mesh, std::span<Grain const>(&grain, 1)) {}

    Hydro(Gas& gas, Mesh& mesh, std::span<Grain const> grains)
      : gas_(gas)
      , mesh_(mesh)
      , rates_(grains)
      , finest_(gas.baseWidth() * amr::refinementPower(gas.maxLevel())) {
        rates_.prepare(mesh.bins(), 0);
        if (gas.partitioned() || gas.omega().rotating() || gas.scale().enabled() || gas.reacting())
            throw std::invalid_argument("Dust requires local stationary ideal gas hydro");
        for (int l = 0; l <= gas.maxLevel(); ++l) {
            int const n = gas.baseWidth() * amr::refinementPower(l);
            if (n % mesh.width() && mesh.width() % n)
                throw std::invalid_argument("Gas and dust cell boundaries must be nested");
            if (!firstFine_ && n > mesh.width())
                firstFine_ = n;
        }
    }

private:
    // A coarse cell and all of its fine neighbors are owned by the patch
    // containing its lower corner, even when the layout changes between steps.
    void groups(auto const& gasCell, auto const& dustCell) {
        amr::forPatches(gas_.size(), [&](std::size_t p) {
            auto const& [level, box] = gas_.region(p);
            int const n = gas_.baseWidth() * amr::refinementPower(level);
            if (n <= mesh_.width()) {
                auto& fields = gas_.state(p);
                forEach(box, [&](Point x) {
                    coarseGas(Cell(fields, box.flatten(x)), x, mesh_.width() / n, gasCell);
                });
            } else {
                int const factor = n / mesh_.width();
                forEach(box, [&](Point x) {
                    if (!(x[0] % factor || x[1] % factor || x[2] % factor))
                        coarseDust({x[0] / factor, x[1] / factor, x[2] / factor}, dustCell);
                });
            }
        });
    }

    void drag() {
        groups([&](Cell const& g, bool same, auto const& visit) {
            drag_detail::gasCell(g, rates_, same, visit,
                [&](Vector const& dv, double heat) { g.apply(dv, heat); });
        }, [&](std::span<State> bins, auto const& visit) {
            drag_detail::dustCell(rates_, [&](std::size_t k) -> State const& { return bins[k]; },
                [&](std::size_t k, Vector const& next) { bins[k].momentum = next; }, visit);
        });
    }

public:
    void exchange(double dt) {
        rates_.prepare(mesh_.bins(), dt);
        if (dt == 0)
            return;
        for (auto const& u : mesh_.cells_) validate(u);
        drag();
    }

    // A driver (e.g. Euler plus M1) must advance this same gas exactly once.
    double advanceWith(auto& driver, double time, double finalTime,
        amr::TimeStepping method = amr::TimeStepping::synchronized) {
        if (!(std::isfinite(time) && std::isfinite(finalTime) && finalTime > time))
            throw std::invalid_argument("Expected an increasing dust interval");
        if (mesh_.bins() != rates_.size())
            throw std::invalid_argument("Dust bin count changed");
        double const limit = mesh_.timeStep();
        double end = std::min(finalTime, time + limit);
        // Rounding the sum upward must not silently change the number of
        // transport steps (and hence the numerical diffusion).
        if (end - time > limit)
            end = std::nextafter(end, time);
        if (!(end > time))
            throw std::runtime_error("Dust transport time step underflow");
        double const dt = driver.advance(time, end, method);
        if (!(dt > 0 && std::isfinite(dt) && dt <= limit && dt <= end - time && time + dt > time))
            throw std::runtime_error("Invalid accepted dust hydro interval");
        // timeStep validated the old state, transport validates the new one.
        mesh_.transportChecked(dt);
        rates_.prepare(mesh_.bins(), dt);
        drag();
        return dt;
    }

    double advance(
        double time, double finalTime, amr::TimeStepping method = amr::TimeStepping::synchronized) {
        return advanceWith(gas_, time, finalTime, method);
    }
};

}    // namespace dust
