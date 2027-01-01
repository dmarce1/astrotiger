// Conservative gas + prescribed potential energy on a synchronized mapped mesh.
#pragma once

#include <array>
#include <cassert>
#include <cmath>
#include <span>
#include <stdexcept>
#include <vector>

#include "coord/amr_modal.hpp"

namespace coord::gravity_reference {

// gravity(x) returns a time-independent potential and its negative physical
// gradient. The mass distribution being evolved does not generate this field.
template <int D, int N>
class Prescribed {
public:
    using Op = modal::Operator<D, N>;
    using State = typename Op::State;
    using Cell = typename Op::Cell;
    using Field = typename Op::Field;
    using Index = forest::Index;

private:
    struct Work {
        typename Cell::template Modes<std::array<double, 1>> relative;
        double anchor;
        double energy;
    };

public:
    struct Scratch {
        typename Op::Scratch gas;
        std::vector<Work> cells;
    };

    struct Step {
        typename Op::Step gas;
        double potentialOutflow;
    };

    // Reproject once at step entry so the scratch is also valid after a
    // layout change with the same number of leaves. No per-node field cache.
    template <class Audit = modal::NoAudit>
    static Step advance(Op const &op, Field &u, Scratch &scratch, double time,
        double maxDt, double cfl, auto const &boundary, auto const &gravity,
        Audit const &audit = {}) {
        scratch.cells.resize(op.size());
        for (Index i = 0; i < op.size(); ++i) {
            auto &cell = scratch.cells[i];
            auto const &root = op.root(i);
            auto const &leaf = op.leaf(i);
            cell.energy = 0;
            cell.anchor = gravity(position(root, forest::bounds(leaf), {})).potential;
            cell.relative = op.cell(i).project(root, leaf, [&](Point<D> const &x) {
                return std::array{gravity(x).potential - cell.anchor};
            });
        }
        double outflow = 0, rate = 0;
        Assembly<decltype(gravity)> const source{gravity, scratch.cells, rate};
        auto const step = op.advance(u, scratch.gas, time, maxDt, cfl, boundary, source,
            [&](int s, auto const &trial, auto const &rates, auto const &stage, auto const &rhs) {
                // A gas-mean limiter generally changes the rho*Phi integral.
                // Throw before the operator swaps the candidate into u.
                if (trial.minTheta < 1)
                    throw std::domain_error("Prescribed gravity requires an unlimited stage");
                if (s == 0) outflow = 0;
                outflow += trial.dt * Rk3Stage3<double>::b(s) * rate;
                audit(s, trial, rates, stage, rhs, rate);
            });
        return {step, outflow};
    }

    // All family checks use the same gauge. The energy slot of the returned
    // budget measures gas plus potential energy in that gauge.
    static auto regrid(Op &op, Field &u, std::span<adaptivity::Tag const> tags,
        auto const &build, auto const &gravity) {
        if (!op.size()) throw std::invalid_argument("Missing gravity mesh");
        double const anchor = gravity(position(op.root(0), forest::bounds(op.leaf(0)), {})).potential;
        return adaptivity::regrid<D>(op, u, tags, build,
            Transfer<decltype(gravity)>{{}, gravity, anchor});
    }

private:
    template <class Gravity>
    struct Assembly {
        Gravity gravity;
        std::span<Work> cells;
        double &outflow;

        void operator()(typename Op::Mortar const &m, FacePoint<D> const &p, State const &f) const {
            // The operator has already applied area, tile scale and quadrature.
            double const phi = gravity(p.x).potential;
            auto &a = cells[m.owner];
            auto &b = cells[m.peer];
            a.energy -= f.getEnergy() + (phi - a.anchor) * f.getDensity();
            b.energy += f.getEnergy() + (phi - b.anchor) * f.getDensity();
        }

        void boundary(Index i, FacePoint<D> const &p, State const &f) const {
            double const phi = gravity(p.x).potential;
            outflow += phi * f.getDensity();
            cells[i].energy -= f.getEnergy() + (phi - cells[i].anchor) * f.getDensity();
        }

        auto residual(Op const &op, Field const &u, Field &weak, double time,
            auto const &exterior) const {
            outflow = 0;
            auto const force = [&](Point<D> const &x, double, State const &v) {
                auto const g = gravity(x).acceleration;
                State result{};
                double work = 0;
                for (int a = 0; a < D; ++a) {
                    assert(std::isfinite(g[a]));
                    result[a] = v.getDensity() * g[a];
                    work += v[a] * g[a];
                }
                result.setEnergy(work);
                return result;
            };
            auto balance = op.residual(u, weak, time, exterior, force, *this);
            double correction = 0;
            for (Index i = 0; i < op.size(); ++i) {
                // c = M^-1 <basis, Phi - anchor>. Then c dot weak_rho
                // equals the potential-weighted physical density derivative.
                auto &cell = cells[i];
                double energy = cell.energy;
                cell.energy = 0;    // Ready for the next stage or retry.
                for (int k = 0; k < Cell::count; ++k)
                    energy -= cell.relative[k][0] * weak[i][k].getDensity();
                assert(std::isfinite(energy));
                auto &moment = weak[i][0];
                correction += energy - moment.getEnergy();
                moment.setEnergy(energy);
            }
            balance.source.setEnergy(balance.source.getEnergy() + correction);
            return balance;
        }
    };

    template <class Gravity>
    struct Transfer : adaptivity::ModalTransfer<D, N> {
        using Base = adaptivity::ModalTransfer<D, N>;
        using Data = typename Op::Modes;

        Gravity gravity;
        double anchor;

        double potential(Op const &op, Index i, Data const &u) const {
            auto const &root = op.root(i);
            auto const &leaf = op.leaf(i);
            auto const box = forest::bounds(leaf);
            double sum = 0;
            modal::detail::integrate<D>(modal::detail::rule<N>(root.kind(), leaf.level),
                [&](Point<D> const &s, double w) {
                    auto const g = evaluate(root, box, s);
                    auto const b = Cell::basis(s);
                    double rho = u[0].getDensity();
                    for (int k = 1; k < Cell::count; ++k) rho += b[k] * u[k].getDensity();
                    sum += (w * g.J) * rho * (gravity(g.x).potential - anchor);
                });
            return sum;
        }

        State integral(Op const &op, Index i, Data const &u) const {
            auto q = Base::integral(op, i, u);
            q.setEnergy(q.getEnergy() + potential(op, i, u));
            return q;
        }

        // Prolongation retains the parent polynomial. Restriction can lose
        // correlations between density and potential. Settle only this family.
        Data restrict(Op const &old, Index first, Field const &u, Op const &next, Index j) const {
            auto v = Base::restrict(old, first, u, next, j);
            double change = -potential(next, j, v);
            for (Index i = first; i < first + (1 << D); ++i)
                change += potential(old, i, u[i]);
            v[0].setEnergy(v[0].getEnergy() + change / next.cell(j).volume());
            return v;
        }

        double limit(Op const &op, Index i, Data &u) const {
            return Base::limit(op, i, u) == 1 ? 1 : -1;
        }
    };
};

}    // namespace coord::gravity_reference
