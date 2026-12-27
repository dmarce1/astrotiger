// Split pressureless dust transport and two-way Epstein drag on periodic Euler leaves.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "amr_hydro.hpp"
#include "amr_ratio.hpp"
#include "dust_drag.hpp"

namespace dust {

template <class Gas>
class Hydro {
    static_assert(Gas::dimensions == 3 && Gas::hasTracer);
    using Point = amr::PointD<3>;
    using Euler = typename Gas::State;
    using Fields = typename Gas::Fields;

    Gas& gas_;
    Mesh& mesh_;
    Grain grain_;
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
            if (!(rho > 0 && std::isfinite(rho) && std::isfinite(mean[4]) && mean[5] > 0 &&
                    std::isfinite(mean[5])))
                throw std::domain_error("Invalid gas state for Epstein drag");
            for (int d = 0; d < 3; ++d)
                v[d] = mean[d] / rho;
            internal = mean.recoverInternalEnergy(mean.energyResidual(1 / rho));
            if (!(internal > 0 && std::isfinite(internal) && std::isfinite(drag_detail::norm2(v))))
                throw std::domain_error("Invalid gas velocity or temperature for Epstein drag");
        }

        double fraction(double coefficient, double otherDensity) const {
            double const speed = std::sqrt(Euler::kGammaMinusOne * internal / rho);
            return drag_detail::fraction(coefficient * otherDensity * speed);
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

    static void kick(State& u, Vector const& dv, double scale = 1.) {
        double const mass = scale * u.rho;
        for (int d = 0; d < 3; ++d)
            u.momentum[d] = std::fma(mass, dv[d], u.momentum[d]);
    }

    // The fine-cell fraction is constant across a block sharing one gas cell.
    void coarseGas(Cell const& g, Point x, int n, double coefficient) {
        using namespace drag_detail;
        double const b = g.fraction(coefficient, g.rho);
        // For coincident cells compute one reduced impulse. Subtracting the
        // gas increment from the slip can lose the entire dust impulse when
        // the dust is much heavier than the gas.
        if (n == 1) {
            auto& u = mesh_[mesh_.index(x)];
            if (!u.rho)
                return;
            double const weight = b * u.rho;
            double const total = g.rho + weight;
            double const gasFraction = weight / total;
            double const dustFraction = b * (g.rho / total);
            auto slip = difference(velocity(u), g.v);
            double const heat =
                .5 * g.rho * gasFraction * (2 - gasFraction - dustFraction) * norm2(slip);
            kick(u, slip, -dustFraction);
            for (double& value : slip)
                value *= gasFraction;
            g.apply(slip, heat);
            return;
        }
        double const vol = 1. / (double(n) * n * n);
        for (int& j : x)
            j *= n;
        auto const visit = [&](auto const& fn) {
            for (int a = 0; a < n; ++a)
                for (int j = 0; j < n; ++j) {
                    auto i = mesh_.index({x[0] + a, x[1] + j, x[2]});
                    for (int c = 0; c < n; ++c, ++i)
                        if (mesh_[i].rho)
                            fn(mesh_[i]);
                }
        };
        Group group{g.v};
        visit([&](State const& u) { group.add(vol * u.rho, b, velocity(u)); });
        if (!group.weight)
            return;
        Vector const dv = group.solve(g.rho);
        double heat = .5 * g.rho * norm2(dv);
        visit([&](State& u) {
            Vector const slip = group.slip(velocity(u));
            heat += vol * dissipation(u.rho, b, slip);
            kick(u, slip, b);
        });
        g.apply(dv, heat);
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

    void coarseDust(Point x, double coefficient) {
        using namespace drag_detail;
        auto& u = mesh_[mesh_.index(x)];
        if (!u.rho)
            return;
        int const root = finest_ / mesh_.width();
        int const h = finest_ / firstFine_;
        auto const visit = [&](auto const& fn) {
            for (int a = 0; a < root; a += h)
                for (int b = 0; b < root; b += h)
                    for (int c = 0; c < root; c += h)
                        leaves({x[0] * root + a, x[1] * root + b, x[2] * root + c}, h, root, fn);
        };
        Group group{velocity(u)};
        visit([&](Cell const& g, double vol) {
            group.add(vol * g.rho, g.fraction(coefficient, u.rho), g.v);
        });
        if (!group.weight)
            return;
        Vector const dv = group.solve(u.rho);
        // Apportion the coarse kinetic term by eliminated gas mass.
        double const share = (.5 * u.rho * norm2(dv)) / group.weight;
        visit([&](Cell const& g, double) {
            double const b = g.fraction(coefficient, u.rho);
            Vector slip = group.slip(g.v);
            double const heat = dissipation(g.rho, b, slip) + share * g.rho * b;
            for (double& value : slip)
                value *= b;
            g.apply(slip, heat);
        });
        kick(u, dv);
    }

public:
    Hydro(Gas& gas, Mesh& mesh, Grain grain)
      : gas_(gas)
      , mesh_(mesh)
      , grain_(grain)
      , finest_(gas.baseWidth() * amr::refinementPower(gas.maxLevel())) {
        grain_.coefficient(0);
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
    void drag(double coefficient) {
        amr::forPatches(gas_.size(), [&](std::size_t p) {
            auto const& [level, box] = gas_.region(p);
            int const n = gas_.baseWidth() * amr::refinementPower(level);
            if (n <= mesh_.width()) {
                auto& fields = gas_.state(p);
                forEach(box, [&](Point x) {
                    coarseGas(Cell(fields, box.flatten(x)), x, mesh_.width() / n, coefficient);
                });
            } else {
                int const factor = n / mesh_.width();
                forEach(box, [&](Point x) {
                    if (!(x[0] % factor || x[1] % factor || x[2] % factor))
                        coarseDust({x[0] / factor, x[1] / factor, x[2] / factor}, coefficient);
                });
            }
        });
    }

public:
    void exchange(double dt) {
        double const coefficient = grain_.coefficient(dt);
        if (dt == 0)
            return;
        for (std::size_t i = 0; i < mesh_.size(); ++i)
            validate(mesh_[i]);
        drag(coefficient);
    }

    // A driver (e.g. Euler plus M1) must advance this same gas exactly once.
    double advanceWith(auto& driver, double time, double finalTime,
        amr::TimeStepping method = amr::TimeStepping::synchronized) {
        if (!(std::isfinite(time) && std::isfinite(finalTime) && finalTime > time))
            throw std::invalid_argument("Expected an increasing dust interval");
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
        drag(grain_.coefficient(dt));
        return dt;
    }

    double advance(
        double time, double finalTime, amr::TimeStepping method = amr::TimeStepping::synchronized) {
        return advanceWith(gas_, time, finalTime, method);
    }
};

}    // namespace dust
