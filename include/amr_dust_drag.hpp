// Source-only Epstein exchange between independent Euler and pressureless
// finite-volume leaf meshes. The driver owns the clock and both transports.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_coupling.hpp"
#include "amr_dust_links.hpp"
#include "amr_dust_mesh.hpp"
#include "amr_dust_order.hpp"
#include "amr_hydro.hpp"
#include "dust_drag.hpp"

namespace dust {

inline bool agreeGrains(std::span<Grain const> grains) {
    namespace d = amr::distributed;
    if (d::sites() == 1) return true;
    grain_order::Slots const slots(grains);
    std::vector<std::vector<double>> out(d::sites());
    auto &bins = out.front();
    bins.reserve(2 * grains.size());
    for (std::size_t k = 0; k < grains.size(); ++k) {
        auto const &grain = grains[slots[k]];
        bins.push_back(grain.radius);
        bins.push_back(grain.materialDensity);
    }
    auto const rows = d::exchange(std::move(out));
    if (!d::rank())
        for (auto const &row : rows)
            if (row != rows.front()) return false;
    return true;
}

// Per-interval choice for the single-grain owner pilot. The default
// retains the independent drag on every overlapping leaf. gasVolume
// averages dust velocities only when dust is finer than gas.
enum class DragSampling { leaf, gasVolume };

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
    // Only the boundary with resident fields uses local indices. Drag
    // evaluates both peers' inputs in packet order, even for a local tile.
    grain_order::Slots slots_;
    drag_detail::Rates rates_;
    bool verified_ = false;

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
            if (
#ifndef NDEBUG
                !std::isfinite(rho) || !std::isfinite(u[4]) || !std::isfinite(u[5]) ||
#endif
                !(rho > 0 && u[5] > 0))
                throw std::domain_error("Invalid gas mean for Epstein drag");
            for (int d = 0; d < 3; ++d) v[d] = u[d] / rho;
            internal = u.recoverInternalEnergy(u.energyResidual(1 / rho));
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

        Change change(Vector const &dv, double heat) const {
            double const tracer = heat > 0 ?
                Euler::entropyTracer(internal + heat) - Euler::entropyTracer(internal) : 0.;
            return {dv, heat, tracer};
        }
    };

    // Check the canonical list once before any peer uses its length to
    // allocate packets. A standalone source has no run header to check.
    void checkConfiguration() {
        if (verified_) return;
        bool const agree = agreeGrains(rates_.grains());
        Links::checked([&] {
            if (!agree) throw std::invalid_argument("Inconsistent dust grain sizes");
            rates_.prepare(dust_.bins(), 0);
        });
        verified_ = true;
    }

    void prepare(double dt) {
        rates_.prepare(dust_.bins(), dt);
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
    std::size_t inputSize(bool gas) const { return gas ? 5 : 4 * rates_.size(); }
    std::size_t outputSize(bool gas) const { return gas ? 4 : 3 * rates_.size(); }

    static State readBin(double const *in) {
        return {in[0], {in[1], in[2], in[3]}};
    }

    void read(bool gas, int p, int i, Row out) const {
        if (gas) {
            auto const g = gasMean(p, i);
            out[0] = g.rho;
            for (int d = 0; d < 3; ++d) out[1 + d] = g.v[d];
            out[4] = g.internal;
        } else {
            auto const cell = dust_.cell(p, i);
            for (std::size_t k = 0; k < cell.size(); ++k) {
                auto const &u = cell[slots_[k]];
                out[0] = u.rho;
                std::copy_n(u.momentum.begin(), 3, out.begin() + 1);
                out = out.subspan(4);
            }
        }
    }

    void store(bool gas, int p, int i, Values in) {
        if (gas) gasChange_[p][i] = gasMean(p, i).change({in[0], in[1], in[2]}, in[3]);
        else
            for (std::size_t k = 0; k < rates_.size(); ++k)
                std::copy_n(in.data() + 3 * k, 3, momentum_[p][i * rates_.size() + slots_[k]].begin());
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
        std::vector<std::size_t> scratch;
        auto const sample = [&](int p, int i, double volume, double const *in, double *out) {
            if constexpr (gas) {
                auto const g = in ? Mean(Values(in, 5)) : gasMean(p, i);
                Change next;
                fn(g, volume, [&](Vector const &dv, double heat) { next = g.change(dv, heat); });
                if (out) {
                    std::copy_n(next.dv.begin(), 3, out);
                    out[3] = next.heat;
                } else gasChange_[p][i] = next;
            } else {
                auto const get = [&](auto k) {
                    return in ? readBin(in + 4 * k) : dust_.cell(p, i)[slots_[k]];
                };
                for (auto k : rates_.order(get, scratch)) {
                    auto const u = get(k);
                    Vector next{};
                    fn(u, k, volume, next);
                    if (out) std::copy_n(next.begin(), 3, out + 3 * k);
                    else momentum_[p][i * rates_.size() + slots_[k]] = next;
                }
            }
        };
        auto const fineLevel = [&](int p) {
            return gas ? gas_.region(p).level : dust_.region(p).level;
        };
        auto const volume = [&](int level) {
            int const ratio = gas ?
                gas_.baseWidth() * amr::refinementPower(level) /
                    (dust_.baseWidth() * amr::refinementPower(dust_.region(root.coarse.patch).level)) :
                dust_.baseWidth() * amr::refinementPower(level) /
                    (gas_.baseWidth() * amr::refinementPower(gas_.region(root.coarse.patch).level));
            double const h = 1. / ratio;
            return gas ? h * h * h : 1. / (double(ratio) * ratio * ratio);
        };
        if (group.empty()) {
            int const p = root.finePatch;
            auto const &patch = gas ? gas_.region(p).box : dust_.region(p).box;
            double const vol = volume(fineLevel(p));
            forEach(root.leaves(), [&](auto const &x) {
                sample(p, int(patch.flatten(x)), vol, nullptr, nullptr);
            });
        } else {
            // The coarse cell is fixed. Adjacent leaves at the same level
            // have equal volumes even when they belong to different patches.
            int previous = -1;
            double vol = 0;
            for (auto const &leaf : group) {
                int const level = fineLevel(leaf.patch);
                if (level != previous) {
                    vol = volume(level);
                    previous = level;
                }
                sample(leaf.patch, leaf.index, vol, leaf.input, leaf.output);
            }
        }
    }

    // Retry exceptional groups in the original leaf order, with the extra
    // exponent range also used by Rates::coupling. Keep the density in the
    // impulse until the final rounding: even a vanishingly small mass can
    // carry a representable momentum or dissipate finite energy.
    void wideMeanDrag(Tile const &tile, Mean const &g, Row out, std::span<Leaf const> group,
        double dt) {
        long double mass = 0;
        std::array<long double, 3> slip{};
        solveFine<false>(tile, group, [&](State const &u, auto, double vol, Vector &next) {
            next = u.momentum;
            if (!u.rho) return;
            long double const m = static_cast<long double>(vol) * u.rho;
            auto const v = drag_detail::velocity(u);
            mass += m;
            for (int d = 0; d < 3; ++d)
                slip[d] += m * (static_cast<long double>(v[d]) - g.v[d]);
        });
        if (!(mass > 0 && std::isfinite(mass)))
            throw std::overflow_error("Dust mass outside extended drag range");

        auto const narrow = [](long double x) {
            if (!(std::abs(x) <= std::numeric_limits<double>::max()))
                throw std::overflow_error("Unrepresentable common-volume drag update");
            return double(x);
        };
        long double const speed = std::sqrt(static_cast<long double>(Euler::kGammaMinusOne)
            * g.internal / g.rho);
        long double const rate = dt * speed * std::sqrt(8.L / std::numbers::pi_v<long double>)
            / rates_.column(0);
        long double const drag = rate / (1 + rate * (g.rho + mass));
        long double const gasFraction = mass * drag;
        long double const dustFraction = g.rho * drag;
        long double square = 0;
        for (int d = 0; d < 3; ++d) {
            slip[d] /= mass;
            square += slip[d] * slip[d];
            out[d] = narrow(gasFraction * slip[d]);
        }
        out[3] = narrow(.5L * g.rho * gasFraction * (2 - gasFraction - dustFraction) * square);
        solveFine<false>(tile, group, [&](State const &u, auto, double, Vector &next) {
            long double const impulse = dustFraction * u.rho;
            for (int d = 0; d < 3; ++d)
                next[d] = narrow(u.momentum[d] - impulse * slip[d]);
        });
    }

    // Compare gas and dust on the gas volume when dust is finer. Preserve
    // departures from the dust mass mean by translating every fine leaf
    // equally. See benchmark/amr_dust_slip for the closure and its limits.
    void meanDrag(Tile const &tile, Values in, Row out, std::span<Leaf const> group,
        double dt) {
        using namespace drag_detail;
        Mean const g(in);
        Group fine{};
        double least = std::numeric_limits<double>::max();
        solveFine<false>(tile, group, [&](State const &u, auto, double vol, Vector &next) {
            next = u.momentum;
            if (!u.rho) return;
            double const mass = vol * u.rho;
            least = std::min(least, mass);
            fine.add(mass, 1., velocity(u));
        });
        auto const retry = [&] { wideMeanDrag(tile, g, out, group, dt); };
        // A nonempty set of positive leaves can round to zero mass.
        if (least < std::numeric_limits<double>::min()) return retry();
        if (!fine.weight) {
            std::fill(out.begin(), out.end(), 0.);
            return;
        }

        // The coarse gas and mean dust velocities form a single pair.
        double const b = fraction(rates_.coupling(0, g.rho, g.speed()));
        double const weight = fine.weight * b;
        double const total = g.rho + weight;
        if (!std::isnormal(weight) || !std::isfinite(total)) return retry();
        double const gasFraction = weight / total;
        double const dustFraction = b * (g.rho / total);
        Vector slip = difference(fine.reference, g.v);
        for (int d = 0; d < 3; ++d) {
            slip[d] += fine.relative[d] / fine.weight;
            out[d] = gasFraction * slip[d];
        }
        // Guard the square and the products that scale the heat and kick.
        // Leave the ordinary leaf order and binary64 operation order intact.
        double const scale = .5 * g.rho * gasFraction;
        double const peak = std::max({std::abs(slip[0]), std::abs(slip[1]), std::abs(slip[2])});
        if (!(peak < 0x1p511) || (peak && peak < 0x1p-511) ||
                !std::isnormal(scale) || !std::isnormal(least * dustFraction))
            return retry();
        out[3] = scale * (2 - gasFraction - dustFraction) * norm2(slip);
        solveFine<false>(tile, group, [&](State const &u, auto, double, Vector &next) {
            next = kick(u, slip, -dustFraction);
        });
    }

    void solve(Tile const &tile, Values in, Row out, std::span<Leaf const> group,
        DragSampling sampling, double dt) {
        bool const same = !tile.depth && !tile.levels;
        if (!same && tile.gasCoarse && sampling == DragSampling::gasVolume) {
            meanDrag(tile, in, out, group, dt);
            return;
        }
        if (tile.gasCoarse) {
            Mean const g(in);
            Change next;
            drag_detail::gasCell(g, rates_, same,
                [&](auto const &fn) { solveFine<false>(tile, group, fn); },
                [&](Vector const &dv, double heat) { next = g.change(dv, heat); });
            std::copy_n(next.dv.begin(), 3, out.begin());
            out[3] = next.heat;
            return;
        }

        auto const get = [&](std::size_t k) { return readBin(in.data() + 4 * k); };
        auto const put = [&](std::size_t k, Vector const &v) {
            std::copy_n(v.begin(), 3, out.data() + 3 * k);
        };
        for (std::size_t k = 0; k < rates_.size(); ++k) put(k, get(k).momentum);
        auto const visit = [&](auto const &fn) { solveFine<true>(tile, group, fn); };
        if (same) {
            visit([&](Mean const &g, double, auto const &apply) {
                drag_detail::gasCell(g, rates_, true, [&](auto const &fn) {
                    std::vector<std::size_t> scratch;
                    for (auto k : rates_.order(get, scratch)) {
                        auto const u = get(k);
                        Vector next{};
                        fn(u, k, 1., next);
                        put(k, next);
                    }
                }, apply);
            });
        } else {
            drag_detail::dustCell(rates_, get, put, visit);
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
      : OwnerDrag(gas, dust, std::span<Grain const>(&grain, 1)) {}

    OwnerDrag(Gas &gas, LeafMesh &dust, std::span<Grain const> grains)
      : gas_(gas), dust_(dust), slots_(grains), rates_(slots_.rates(grains)),
        gasChange_(gas.size()), momentum_(dust.size()) {}

    DragTraffic exchange(Links const &links, amr::distributed::CouplingPlan const &plan,
        Stamp gas, Stamp dust, double dt) {
        Links::checkInterval(dt);
        if (!dt) return {};
        checkConfiguration();
        return exchangeChecked(links, plan, gas, dust, dt, [](DragTraffic const &) {});
    }

private:
    friend class CoupledStep;
    friend class AdaptiveRun;

    DragTraffic exchangeChecked(Links const &links, amr::distributed::CouplingPlan const &plan,
        Stamp gas, Stamp dust, double dt, auto const &check,
        DragSampling sampling = DragSampling::leaf) {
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
            if (sampling == DragSampling::gasVolume && dust_.bins() != 1)
                throw std::invalid_argument("Common-volume drag requires a single grain size");
            prepare(dt);
            std::vector<std::size_t> sizes(links.sites);
            visit([&](Tile const &t, auto sender, auto solver) {
                if (sender == solver) return;
                if (sender == links.me) {
                    sentCells(t, [&](bool isGas, int p, int i) {
                        read(isGas, p, i, input[solver].append(inputSize(isGas)));
                        output[solver].expected += outputSize(isGas);
                    });
                } else {
                    std::size_t const count = t.depth ? t.leaves().volume() : 1;
                    bool const isGas = t.depth ? !t.gasCoarse : t.gasCoarse;
                    input[sender].expected += count * inputSize(isGas);
                    sizes[sender] += count * outputSize(isGas);
                }
            });
            // Each staged fine result keeps its address until the shared
            // recoil is known. Reserve all outgoing replies up front.
            for (std::size_t p = 0; p < links.sites; ++p) output[p].data.reserve(sizes[p]);
        });

        Links::checked([&] {
            links.exchange(input, 0, traffic);
            std::vector<double> local(std::max(inputSize(true), inputSize(false)));
            std::vector<double> answer(std::max(outputSize(true), outputSize(false)));
            std::vector<Leaf> leaves;
            Tile root{};
            std::size_t firstOwner = 0;
            bool shared = false;
            auto const finish = [&] {
                if (leaves.empty()) return;
                std::sort(leaves.begin(), leaves.end(),
                    [](Leaf const &a, Leaf const &b) { return a.key < b.key; });
                read(root.gasCoarse, root.coarse.patch, root.coarse.index, local);
                solve(root, local, answer, leaves, sampling, dt);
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
                        auto const *in = remote ? input[sender].take(inputSize(!t.gasCoarse)).data() : nullptr;
                        auto *out = remote ? output[sender].append(outputSize(!t.gasCoarse)).data() : nullptr;
                        leaves.push_back({order(t, x), p, int(patch.flatten(x)), in, out});
                    });
                    return;
                }
                if (!remote) read(t.gasCoarse, t.coarse.patch, t.coarse.index, local);
                Values const in = remote ? input[sender].take(inputSize(t.gasCoarse)) : Values(local);
                Row const out = remote ? output[sender].append(outputSize(t.gasCoarse)) : Row(answer);
                if (!t.gasCoarse && t.levels > 1 && gas_.region(t.finePatch).level) {
                    auto const &patch = gas_.region(t.finePatch).box;
                    forEach(t.leaves(), [&](auto const &x) {
                        leaves.push_back({order(t, x), t.finePatch, int(patch.flatten(x)),
                            nullptr, nullptr});
                    });
                    std::sort(leaves.begin(), leaves.end(),
                        [](Leaf const &a, Leaf const &b) { return a.key < b.key; });
                }
                solve(t, in, out, leaves, sampling, dt);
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
                    store(isGas, p, i, output[solver].take(outputSize(isGas)));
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
