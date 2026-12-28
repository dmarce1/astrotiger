// Source-only Epstein exchange between independent Euler and pressureless
// finite-volume leaf meshes. The driver owns the clock and both transports.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_coupling.hpp"
#include "amr_dust_links.hpp"
#include "amr_dust_mesh.hpp"
#include "amr_hydro.hpp"
#include "dust_drag.hpp"

namespace dust {

struct DragTraffic : Traffic {
    std::size_t gasFiner = 0, dustFiner = 0, splitGroups = 0;
};

template <class Gas>
class OwnerDrag {
    static_assert(Gas::dimensions == 3 && Gas::hasTracer);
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

        explicit Mean(Values in)
          : rho(in[0]), internal(in[4]), v{in[1], in[2], in[3]} {}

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
    Change coarseGas(Mean const &g, auto const &visit) {
        using namespace drag_detail;
        double const b = g.fraction(coefficient_, g.rho);
        Group group{g.v};
        visit([&](State const &u, Vector &next, double volume) {
            next = u.momentum;
            if (u.rho) group.add(volume * u.rho, b, velocity(u));
        });
        if (!group.weight) return {};
        Vector const dv = group.solve(g.rho);
        double heat = .5 * g.rho * norm2(dv);
        visit([&](State const &u, Vector &next, double volume) {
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

    Vector coarseDust(State const &u, bool same, auto const &visit) {
        using namespace drag_detail;
        if (!u.rho) {
            visit([](Mean const &, Change &next, double) { next = {}; });
            return u.momentum;
        }
        if (same) {
            Vector result;
            visit([&](Mean const &g, Change &next, double) { result = pair(u, g, next); });
            return result;
        }
        Group group{velocity(u)};
        visit([&](Mean const &g, Change &next, double volume) {
            next = {};
            group.add(volume * g.rho, g.fraction(coefficient_, u.rho), g.v);
        });
        if (!group.weight) return u.momentum;
        Vector const dv = group.solve(u.rho);
        double const share = (.5 * u.rho * norm2(dv)) / group.weight;
        visit([&](Mean const &g, Change &next, double) {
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

    Mean gasMean(int p, int i) const {
        Euler u;
        auto const &fields = gas_.state(p);
        for (int f = 0; f < 6; ++f) u[f] = fields[f][0][i];
        return Mean(u);
    }

    // Gas packets carry only rho, velocity and recovered internal energy.
    // Replies omit density (fixed) and the entropy increment (derived).
    void read(bool gas, int p, int i, Row out) const {
        if (gas) {
            auto const g = gasMean(p, i);
            out[0] = g.rho;
            for (int d = 0; d < 3; ++d) out[1 + d] = g.v[d];
            out[4] = g.internal;
        } else {
            auto const &u = dust_.state(p)[i];
            out[0] = u.rho;
            for (int d = 0; d < 3; ++d) out[1 + d] = u.momentum[d];
        }
    }

    void store(bool gas, int p, int i, Values in) {
        Vector const v{in[0], in[1], in[2]};
        if (gas) gasChange_[p][i] = gasMean(p, i).change(v, in[3]);
        else momentum_[p][i] = v;
    }

    // Only one fragmented donor is expanded at a time. Remote pointers
    // refer to stable spans within the two peer packets, never local fields.
    struct Leaf {
        std::uint64_t key;
        int patch, index;
        double const *input;
        double *output;
    };

    static std::uint64_t linear(amr::PointD<3> x, std::uint64_t width) {
        return (x[0] * width + x[1]) * width + x[2];
    }

    // dust::Hydro traverses uniform dust in x,y,z order. For fine gas it
    // visits the first finer lattice in that order, then descends child
    // cubes recursively. The overlap plan's Morton order is different.
    std::uint64_t order(Tile const &t, amr::PointD<3> x) const {
        int const p = t.finePatch;
        if (t.gasCoarse) {
            int const scale = amr::refinementPower(dust_.maxLevel() - dust_.region(p).level);
            for (int &j : x) j *= scale;
            return linear(x, dust_.baseWidth() * amr::refinementPower(dust_.maxLevel()));
        }
        int const r = amr::refinementRatio();
        int const level = gas_.region(p).level;
        int const width = gas_.baseWidth() * amr::refinementPower(level);
        int const first = std::max(gas_.baseWidth(),
            width / amr::refinementPower(t.depth + t.levels - 1));
        int stride = width / first;
        auto cell = x;
        for (int &j : cell) j /= stride;
        auto key = linear(cell, first);
        while (stride > 1) {
            stride /= r;
            for (int d = 0; d < 3; ++d) key = key * r + (x[d] / stride) % r;
        }
        auto const scale = amr::refinementPower(gas_.maxLevel() - level);
        return key * scale * scale * scale;
    }

    template <bool gas>
    void solveFine(Tile const &root, std::span<Leaf const> group, auto const &fn) {
        auto const sample = [&](int p, int i, double volume, double const *in, double *out) {
            if constexpr (gas) {
                auto const g = in ? Mean(Values(in, 5)) : gasMean(p, i);
                Change next;
                fn(g, next, volume);
                if (out) {
                    std::copy_n(next.dv.begin(), 3, out);
                    out[3] = next.heat;
                } else gasChange_[p][i] = next;
            } else {
                auto const u = in ? State{in[0], {in[1], in[2], in[3]}} : dust_.state(p)[i];
                Vector next{};
                fn(u, next, volume);
                if (out) std::copy_n(next.begin(), 3, out);
                else momentum_[p][i] = next;
            }
        };
        auto const volume = [&](int p) {
            int const ratio = gas ?
                gas_.baseWidth() * amr::refinementPower(gas_.region(p).level) /
                    (dust_.baseWidth() * amr::refinementPower(dust_.region(root.coarse.patch).level)) :
                dust_.baseWidth() * amr::refinementPower(dust_.region(p).level) /
                    (gas_.baseWidth() * amr::refinementPower(gas_.region(root.coarse.patch).level));
            double const h = 1. / ratio;
            return gas ? h * h * h : 1. / (double(ratio) * ratio * ratio);
        };
        if (group.empty()) {
            int const p = root.finePatch;
            auto const &patch = gas ? gas_.region(p).box : dust_.region(p).box;
            double const vol = volume(p);
            forEach(root.leaves(), [&](auto const &x) {
                sample(p, int(patch.flatten(x)), vol, nullptr, nullptr);
            });
        } else {
            for (auto const &leaf : group)
                sample(leaf.patch, leaf.index, volume(leaf.patch), leaf.input, leaf.output);
        }
    }

    void solve(Tile const &tile, Values in, Row out, std::span<Leaf const> group = {}) {
        if (tile.gasCoarse) {
            auto const change = coarseGas(Mean(in), [&](auto const &fn) {
                solveFine<false>(tile, group, fn);
            });
            std::copy_n(change.dv.begin(), 3, out.begin());
            out[3] = change.heat;
        } else {
            State const u{in[0], {in[1], in[2], in[3]}};
            auto const next = coarseDust(u, !tile.depth && !tile.levels, [&](auto const &fn) {
                solveFine<true>(tile, group, fn);
            });
            std::copy_n(next.begin(), 3, out.begin());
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

    DragTraffic exchange(Links const &links, amr::distributed::CouplingPlan const &plan,
        Stamp gas, Stamp dust, double dt) {
        Links::checkInterval(dt);
        if (!dt) return {};
        return exchangeChecked(links, plan, gas, dust, dt, [](DragTraffic const &) {});
    }

private:
    friend class CoupledStep;

    DragTraffic exchangeChecked(Links const &links, amr::distributed::CouplingPlan const &plan,
        Stamp gas, Stamp dust, double dt, auto const &check) {
        DragTraffic traffic;
        std::vector<Links::Peer> input(links.sites), output(links.sites);
        // Uncut groups solve on the fine patch. For split groups the flow
        // reverses: send individual fine means to a single coarse owner.
        // The two cases share one request and one reply per active peer.
        auto const visit = [&](auto const &fn) {
            plan.visit(gas_, gas, dust_, dust, [&](Tile const &t, std::size_t coarse,
                                                   std::size_t fine) {
                fn(t, t.depth ? fine : coarse, t.depth ? coarse : fine);
            });
        };
        auto const sentCells = [&](Tile const &t, auto const &fn) {
            if (!t.depth) {
                fn(t.gasCoarse, t.coarse.patch, t.coarse.index);
                return;
            }
            auto const p = t.finePatch;
            auto const &patch = t.gasCoarse ? dust_.region(p).box : gas_.region(p).box;
            forEach(t.leaves(), [&](auto const &x) {
                fn(!t.gasCoarse, p, int(patch.flatten(x)));
            });
        };
        Links::checked([&] {
            dt_ = dt;
            prepare();
            std::vector<std::size_t> sizes(links.sites);
            visit([&](Tile const &t, auto sender, auto solver) {
                if (sender == solver) return;
                if (sender == links.me) {
                    sentCells(t, [&](bool isGas, int p, int i) {
                        read(isGas, p, i, input[solver].append(isGas ? 5 : 4));
                        output[solver].expected += isGas ? 4 : 3;
                    });
                } else {
                    std::size_t const count = t.depth ? t.leaves().volume() : 1;
                    bool const isGas = t.depth ? !t.gasCoarse : t.gasCoarse;
                    input[sender].expected += count * (isGas ? 5 : 4);
                    sizes[sender] += count * (isGas ? 4 : 3);
                }
            });
            // Each staged fine result keeps its address until the shared
            // recoil is known. Reserve all outgoing replies up front.
            for (std::size_t p = 0; p < links.sites; ++p) output[p].data.reserve(sizes[p]);
        });

        Links::checked([&] {
            links.exchange(input, 0, traffic);
            std::array<double, 5> local;
            std::array<double, 4> answer;
            std::vector<Leaf> leaves;
            Tile root{};
            std::size_t firstOwner = 0;
            bool shared = false;
            auto const finish = [&] {
                if (leaves.empty()) return;
                std::sort(leaves.begin(), leaves.end(),
                    [](Leaf const &a, Leaf const &b) { return a.key < b.key; });
                read(root.gasCoarse, root.coarse.patch, root.coarse.index, local);
                solve(root, local, answer, leaves);
                store(root.gasCoarse, root.coarse.patch, root.coarse.index, answer);
                traffic.splitGroups += shared;
                leaves.clear();
            };
            visit([&](Tile const &t, auto sender, auto solver) {
                if (solver != links.me) return;
                bool const remote = sender != solver;
                if (remote && (t.depth || t.levels)) {
                    auto &count = t.gasCoarse ? traffic.dustFiner : traffic.gasFiner;
                    count += t.leaves().volume();
                }
                if (t.depth) {
                    if (!leaves.empty() && root.donor() != t.donor()) finish();
                    if (leaves.empty()) {
                        root = t;
                        firstOwner = sender;
                        shared = false;
                    }
                    shared |= sender != firstOwner;
                    auto const p = t.finePatch;
                    auto const &patch = t.gasCoarse ? dust_.region(p).box : gas_.region(p).box;
                    forEach(t.leaves(), [&](auto const &x) {
                        auto const *in = remote ? input[sender].take(t.gasCoarse ? 4 : 5).data() : nullptr;
                        auto *out = remote ? output[sender].append(t.gasCoarse ? 3 : 4).data() : nullptr;
                        leaves.push_back({order(t, x), p, int(patch.flatten(x)), in, out});
                    });
                    return;
                }
                if (!remote) read(t.gasCoarse, t.coarse.patch, t.coarse.index, local);
                Values const in = remote ? input[sender].take(t.gasCoarse ? 5 : 4) : Values(local);
                Row const out = remote ? output[sender].append(t.gasCoarse ? 4 : 3) : Row(answer);
                if (!t.gasCoarse && t.levels > 1 && gas_.region(t.finePatch).level) {
                    auto const &patch = gas_.region(t.finePatch).box;
                    forEach(t.leaves(), [&](auto const &x) {
                        leaves.push_back({order(t, x), t.finePatch, int(patch.flatten(x)),
                            nullptr, nullptr});
                    });
                    std::sort(leaves.begin(), leaves.end(),
                        [](Leaf const &a, Leaf const &b) { return a.key < b.key; });
                }
                solve(t, in, out, leaves);
                leaves.clear();
                if (!remote) store(t.gasCoarse, t.coarse.patch, t.coarse.index, out);
            });
            finish();
        });
        input.clear();
        Links::checked([&] {
            links.exchange(output, 1, traffic);
            visit([&](Tile const &t, auto sender, auto solver) {
                if (sender != links.me || sender == solver) return;
                sentCells(t, [&](bool isGas, int p, int i) {
                    store(isGas, p, i, output[solver].take(isGas ? 4 : 3));
                });
            });
            validate();
            // The final owner vote covers the whole coupled interval.
            check(traffic);
        });
        publish();
        return traffic;
    }
};

}    // namespace dust
