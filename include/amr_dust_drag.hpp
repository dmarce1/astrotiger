// Source-only Epstein exchange between independent Euler and pressureless
// finite-volume leaf meshes. The driver owns the clock and both transports.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_coupling_transfer.hpp"
#include "amr_hydro.hpp"
#include "amr_partition.hpp"
#include "dust_drag.hpp"

namespace dust {

class LeafMesh {
    int width_, levels_;
    std::vector<amr::PatchBox<3>> layout_;
    amr::LayoutIndex<3> index_;
    std::vector<std::size_t> owners_;
    std::vector<std::vector<State>> states_;

public:
    LeafMesh(int width, int levels, std::vector<amr::PatchBox<3>> layout)
      : width_(width), levels_(levels), layout_(std::move(layout)),
        index_(amr::validateLayout(layout_, width, levels)),
        owners_(amr::distributed::partition(layout_, levels, amr::distributed::sites(), false)),
        states_(layout_.size()) {
        for (std::size_t p = 0; p < size(); ++p)
            if (owns(p)) states_[p].resize(region(p).box.volume());
    }

    int baseWidth() const { return width_; }
    int maxLevel() const { return levels_; }
    std::size_t size() const { return layout_.size(); }
    auto const &spatialIndex() const { return index_; }
    amr::PatchBox<3> const &region(std::size_t p) const { return layout_[p]; }
    std::size_t owner(std::size_t p) const { return owners_[p]; }
    bool owns(std::size_t p) const { return owner(p) == amr::distributed::rank(); }
    std::span<State> state(std::size_t p) { return states_[p]; }
    std::span<State const> state(std::size_t p) const { return states_[p]; }
};

template <class Gas>
class OwnerDrag {
    static_assert(Gas::dimensions == 3 && Gas::hasTracer);
    friend class amr::distributed::CouplingLinks;
    using Tile = amr::distributed::CouplingTile;
    using Stamp = amr::distributed::MeshStamp;
    using Euler = typename Gas::State;
    using Row = std::span<double>;
    using Values = std::span<double const>;

    Gas &gas_;
    LeafMesh &dust_;
    Grain grain_;
    double dt_ = 0, coefficient_ = 0;

    // A constant velocity translation acts on all momentum and energy
    // modes. Only the mean gains heat. No density mode is ever replaced.
    struct Change {
        Vector dv{};
        double heat = 0, tracer = 0;
    };

    std::vector<std::vector<Change>> gasChange_;
    std::vector<std::vector<Vector>> momentum_;

    struct Mean {
        double rho, internal;
        Vector v;

        explicit Mean(Euler const &u) : rho(u[3]) {
            if (!(rho > 0 && std::isfinite(rho) && std::isfinite(u[4]) &&
                    u[5] > 0 && std::isfinite(u[5])))
                throw std::domain_error("Invalid gas mean for Epstein drag");
            for (int d = 0; d < 3; ++d) v[d] = u[d] / rho;
            internal = u.recoverInternalEnergy(u.energyResidual(1 / rho));
            if (!(internal > 0 && std::isfinite(internal) && std::isfinite(drag_detail::norm2(v))))
                throw std::domain_error("Invalid gas velocity or temperature for Epstein drag");
        }

        double fraction(double coefficient, double rhoOther) const {
            double const speed = std::sqrt(Euler::kGammaMinusOne * internal / rho);
            return drag_detail::fraction(coefficient * rhoOther * speed);
        }

        Change change(Vector const &dv, double heat) const {
            double const tracer = heat > 0 ?
                Euler::entropyTracer(internal + heat) - Euler::entropyTracer(internal) : 0.;
            return {dv, heat, tracer};
        }
    };

    static Vector kick(State const &u, Vector const &dv, double scale) {
        Vector result;
        double const mass = scale * u.rho;
        for (int d = 0; d < 3; ++d)
            result[d] = std::fma(mass, dv[d], u.momentum[d]);
        return result;
    }

    // One gas donor and a whole block of fine dust. Eliminate all fine
    // velocities before solving for the common gas recoil.
    Change coarseGas(Mean const &g, double volume, auto const &visit) {
        using namespace drag_detail;
        double const b = g.fraction(coefficient_, g.rho);
        Group group{g.v};
        visit([&](State const &u, Vector &next) {
            next = u.momentum;
            if (u.rho) group.add(volume * u.rho, b, velocity(u));
        });
        if (!group.weight) return {};
        Vector const dv = group.solve(g.rho);
        double heat = .5 * g.rho * norm2(dv);
        visit([&](State const &u, Vector &next) {
            if (!u.rho) return;
            Vector const slip = group.slip(velocity(u));
            heat += volume * dissipation(u.rho, b, slip);
            next = kick(u, slip, b);
        });
        return g.change(dv, heat);
    }

    // Match the serial reduced impulse when the two leaves coincide.
    // Subtracting the gas increment from the slip loses tiny dust recoils.
    Vector pair(State const &u, Mean const &g, Change &next) const {
        using namespace drag_detail;
        double const b = g.fraction(coefficient_, g.rho);
        double const weight = b * u.rho;
        double const total = g.rho + weight;
        double const gasFraction = weight / total;
        double const dustFraction = b * (g.rho / total);
        auto slip = difference(velocity(u), g.v);
        double const heat =
            .5 * g.rho * gasFraction * (2 - gasFraction - dustFraction) * norm2(slip);
        auto const result = kick(u, slip, -dustFraction);
        for (double &value : slip) value *= gasFraction;
        next = g.change(slip, heat);
        return result;
    }

    Vector coarseDust(State const &u, double volume, auto const &visit) {
        using namespace drag_detail;
        if (!u.rho) {
            visit([](Mean const &, Change &next) { next = {}; });
            return u.momentum;
        }
        if (volume == 1.) {
            Vector result;
            visit([&](Mean const &g, Change &next) { result = pair(u, g, next); });
            return result;
        }
        Group group{velocity(u)};
        visit([&](Mean const &g, Change &next) {
            next = {};
            group.add(volume * g.rho, g.fraction(coefficient_, u.rho), g.v);
        });
        if (!group.weight) return u.momentum;
        Vector const dv = group.solve(u.rho);
        double const share = (.5 * u.rho * norm2(dv)) / group.weight;
        visit([&](Mean const &g, Change &next) {
            double const b = g.fraction(coefficient_, u.rho);
            Vector slip = group.slip(g.v);
            double const heat = dissipation(g.rho, b, slip) + share * g.rho * b;
            for (double &value : slip) value *= b;
            next = g.change(slip, heat);
        });
        return kick(u, dv, 1.);
    }

    void prepare() {
        coefficient_ = grain_.coefficient(dt_);
        if (!gas_.partitioned() || gas_.omega().rotating() || gas_.scale().enabled() ||
            gas_.reacting())
            throw std::invalid_argument("Owner drag requires stationary partitioned Euler gas");
        for (std::size_t p = 0; p < gas_.size(); ++p)
            if (gas_.owns(p)) gasChange_[p].resize(gas_.region(p).box.volume());
        for (std::size_t p = 0; p < dust_.size(); ++p) {
            for (auto const &u : dust_.state(p)) dust::validate(u);
            momentum_[p].resize(dust_.state(p).size());
        }
    }

    // CouplingLinks::exchange<1> carries six gas means or four pressureless fields.
    // A group returns only the velocity, heat and tracer increments, or a
    // pressureless state. Neither the DG modes nor cell IDs leave the owner.
    void read(Tile const &tile, Row out) const {
        if (tile.depth) throw std::invalid_argument("Epstein group split across fine patches");
        auto const [p, i] = tile.coarse;
        if (tile.gasCoarse) {
            auto const &fields = gas_.state(p);
            for (int f = 0; f < 6; ++f) out[f] = fields[f][0][i];
        } else {
            auto const &u = dust_.state(p)[i];
            out[0] = u.rho;
            for (int d = 0; d < 3; ++d) out[1 + d] = u.momentum[d];
        }
    }

    void solve(Tile const &tile, Values in, Row out) {
        auto const p = tile.finePatch;
        auto const box = tile.leaves();
        if (tile.gasCoarse) {
            Euler mean;
            for (int f = 0; f < 6; ++f) mean[f] = in[f];
            auto const change = coarseGas(Mean(mean), 1. / box.volume(), [&](auto const &fn) {
                auto const &patch = dust_.region(p).box;
                forEach(box, [&](auto const &x) {
                    auto const i = patch.flatten(x);
                    fn(dust_.state(p)[i], momentum_[p][i]);
                });
            });
            for (int d = 0; d < 3; ++d) out[d] = change.dv[d];
            out[3] = change.heat;
            out[4] = change.tracer;
        } else {
            State const u{in[0], {in[1], in[2], in[3]}};
            double const h = 1. / amr::refinementPower(tile.levels);
            auto const next = coarseDust(u, h * h * h, [&](auto const &fn) {
                auto const &patch = gas_.region(p).box;
                auto const &fields = gas_.state(p);
                forEach(box, [&](auto const &x) {
                    auto const i = patch.flatten(x);
                    Euler mean;
                    for (int f = 0; f < 6; ++f) mean[f] = fields[f][0][i];
                    fn(Mean(mean), gasChange_[p][i]);
                });
            });
            out[0] = u.rho;
            for (int d = 0; d < 3; ++d) out[1 + d] = next[d];
        }
    }

    // Averaging independent partial solves would double-count a shared
    // coarse velocity. Only complete groups are supported in this pilot.
    static void restrictChild(bool, int, Values, Row) {
        throw std::logic_error("Cannot restrict separate Epstein impulses");
    }

    void store(Tile const &tile, Values in) {
        auto const [p, i] = tile.coarse;
        if (tile.gasCoarse) {
            gasChange_[p][i] = {{in[0], in[1], in[2]}, in[3], in[4]};
        } else {
            if (in[0] != dust_.state(p)[i].rho)
                throw std::runtime_error("Density changed during drag");
            momentum_[p][i] = {in[1], in[2], in[3]};
        }
    }

    // Validate the translated modes without a second DG mesh. Until the
    // joint owner vote, only five increments and three momenta per pair
    // of cells are staged. The final replay cannot allocate or throw.
    template <bool commit>
    void translate() const noexcept(commit) {
        for (std::size_t p = 0; p < gasChange_.size(); ++p) {
            if (gasChange_[p].empty()) continue;
            auto &u = gas_.state(p);
            for (std::size_t i = 0; i < gasChange_[p].size(); ++i) {
                auto const &[dv, heat, tracer] = gasChange_[p][i];
                if (!heat && dv == Vector{}) continue;
                if constexpr (!commit) {
                    if (!(heat >= 0 && std::isfinite(tracer + u[5][0][i])))
                        throw std::domain_error("Invalid Epstein heat");
                }
                double const half = .5 * drag_detail::norm2(dv);
                for (std::size_t m = 0; m < u[3].size(); ++m) {
                    double const density = u[3][m][i];
                    double work = half * density;
                    for (int d = 0; d < 3; ++d) {
                        auto &momentum = u[d][m][i];
                        work = std::fma(dv[d], momentum, work);
                        double const result = std::fma(dv[d], density, momentum);
                        if constexpr (commit) momentum = result;
                        else if (!std::isfinite(result))
                            throw std::domain_error("Invalid Epstein momentum");
                    }
                    double const energy = u[4][m][i] + (work + (m == 0 ? heat : 0.));
                    if constexpr (commit) u[4][m][i] = energy;
                    else if (!std::isfinite(energy))
                        throw std::domain_error("Invalid Epstein energy");
                }
                if constexpr (commit)
                    if (heat > 0) u[5][0][i] += tracer;
            }
        }
    }

    void validate() const {
        for (std::size_t p = 0; p < momentum_.size(); ++p)
            for (std::size_t i = 0; i < momentum_[p].size(); ++i)
                dust::validate({dust_.state(p)[i].rho, momentum_[p][i]});
        translate<false>();
    }

    void publish() noexcept {
        translate<true>();
        for (std::size_t p = 0; p < momentum_.size(); ++p)
            for (std::size_t i = 0; i < momentum_[p].size(); ++i)
                dust_.state(p)[i].momentum = momentum_[p][i];
    }

public:
    OwnerDrag(Gas &gas, LeafMesh &dust, Grain grain)
      : gas_(gas), dust_(dust), grain_(grain),
        gasChange_(gas.size()), momentum_(dust.size()) {}

    amr::distributed::CouplingTraffic exchange(amr::distributed::CouplingLinks const &links,
        amr::distributed::CouplingPlan const &plan, Stamp gas, Stamp dust, double dt) {
        // Every locality receives the same accepted interval. A zero
        // interval must not even round-trip momenta through velocity space.
        if (!dt) {
            grain_.coefficient(dt);
            return {};
        }
        dt_ = dt;
        return links.exchange<1>(plan, gas_, gas, dust_, dust, *this);
    }
};

}    // namespace dust
