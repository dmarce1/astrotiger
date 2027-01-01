// Synchronized ADER-DG and cell-average FO-CCZ4 and densitized Valencia on active leaves.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_distribution.hpp"
#include "relativistic_faces.hpp"
#include "relativistic_metric.hpp"
#include "relativistic_predictors.hpp"

namespace amr::relativistic {

struct Mesh {
    int width = 8, levels = 1, block = 2;
    double length = 1;
    bool isolated = false, distributed = true;
    bool trackOutflow = false;
};

template <int D, class Model, int N = 1>
class Grid {
    static_assert(D == 2 || D == 3);
    static constexpr bool matter = !std::is_same_v<Model, Vacuum>;
    static constexpr bool hybridDg3 = N == 3 && D == 3 && std::is_same_v<Model, valencia::Coupled>;
    static constexpr bool magnetic = std::is_same_v<Model, grmhd::Coupled>;
    using Plan = ExchangePlanD<D>;
    using Layout = typename Plan::Layout;
    using Partition = distributed::Partition<D>;
    using Index = PointD<D>;

public:
    using State = typename Model::State;
    using Parameters = typename Model::Parameters;
    using Position = std::array<double, 3>;
    using Field = std::function<State(Position const &)>;

private:
    static_assert(N >= 1 && N <= 4);
    static constexpr int points = kSquareSize<D, N>;
    using Space = DgNodal<double, 1, N, N == 1 ? Quadrature::gaussLegendre : Quadrature::gaussLobatto>;
    using Element = std::conditional_t<N == 1, State, std::array<State, points>>;
    struct Empty {};
    using Limiter = std::conditional_t<N == 1 || !matter, Empty, typename Model::template Limiter<D, N>>;
    using Flags = std::conditional_t<N == 1 || !matter, Empty, std::vector<unsigned char>>;
    struct Block {
        std::vector<Element> u, rate, balance;
        [[no_unique_address]] Limiter limiter;
        [[no_unique_address]] Flags boundaryFlags;
        // FV stores a reference only for remapped cells. DG moves
        // the reference into balance after completing the transfer.
        std::vector<Element> remapped;
        double invH;
    };
    Mesh mesh_;
    Parameters params_;
    Layout layout_;
    Plan plan_;
    std::optional<Partition> peers_;
    std::vector<Block> blocks_;
    Field equilibrium_;
    bool ready_ = false;
    std::size_t bytes_ = 0, packets_ = 0, changes_ = 0;
    double floorMass_ = 0, floorEnergy_ = 0, outwardMass_ = 0, referenceFlux_ = 0;
    std::size_t rejectedCoarsenings_ = 0;
    std::size_t updates_ = 0, limited_ = 0, retries_ = 0;

    bool owns(int p) const { return !peers_ || peers_->owns(p); }
    std::size_t sites() const { return mesh_.distributed ? distributed::sites() : 1; }
    Topology<D> topology() const {
        Topology<D> t;
        t.physical.fill(mesh_.isolated);
        return t;
    }
    double volume(int p) const {
        double const h = 1 / blocks_[p].invH;
        if constexpr (D == 2) return h * h;
        return h * h * h;
    }
    static Position position(double invH, Index const &i, int n) {
        Position x{};
        for (int d = D - 1; d >= 0; --d, n /= N)
            x[d] = (i[d] + 0.5 * (1 + Space::nodes[n % N])) / invH;
        return x;
    }
    static double weight(int n) {
        double w = 1;
        for (int d = 0; d < D; ++d, n /= N) w *= 0.5 * Space::weights[n % N];
        return w;
    }
    static auto &node(auto &u, int n) {
        if constexpr (N == 1) return u;
        else return u[n];
    }
    Element &state(Cell c) { return blocks_[c.patch].u[c.index]; }

    // Children retain the owner of their base block. No volume migration.
    void plan(Layout layout, bool transfer = false) {
        peers_.reset();
        layout_ = std::move(layout);
        plan_ = Plan(layout_, mesh_.width, validateLayout(layout_, mesh_.width, topology()), false);
        if (sites() > 1) {
            std::vector<std::size_t> owners;
            auto const roots = mesh_.width / mesh_.block;
            for (auto const &[level, box] : layout_) {
                int const scale = mesh_.block << level;
                owners.push_back(std::size_t(box.lowerBound(0) / scale) * sites() / roots);
            }
            peers_.emplace(layout_, plan_, std::move(owners));
        }
        blocks_.resize(layout_.size());
        for (int p = 0; p < int(layout_.size()); ++p) {
            auto &b = blocks_[p];
            auto const &[level, box] = layout_[p];
            b.invH = (mesh_.width << level) / mesh_.length;
            // Unchanged DG blocks retain the old element buffer. Allocate
            // local volume storage only for new leaves during a remap.
            if constexpr (N > 1)
                if (transfer && owns(p)) continue;
            b.u.resize(owns(p) ? box.volume() : peers_->interfaceCount(p));
            if constexpr (N == 1) {
                if (owns(p)) b.rate.resize(b.u.size());
            }
        }
    }

    // All owners, even empty ranks, agree before the next exchange.
    void collective(auto const &work, double *maximum = nullptr) const {
        if (!peers_) return work();
        std::exception_ptr error;
        try {
            work();
        } catch (...) {
            error = std::current_exception();
        }
        auto const vote = distributed::maximum({error ? 1. : 0., maximum ? *maximum : 0., 0, 0});
        if (maximum) *maximum = vote[1];
        if (vote[0]) {
            if (error) std::rethrow_exception(error);
            throw std::runtime_error("Relativistic AMR peer failed");
        }
    }
    void halo() {
        if (!peers_) return;
        peers_->template halos<distributed::HaloStencil::interfaces>(0, layout_, State::size(), 0,
            [&](Cell c, bool, auto const &transfer) {
                auto &u = state(c);
                for (std::size_t i = 0; i < State::size(); ++i) transfer(u[i]);
            });
        bytes_ += std::exchange(peers_->bytes, 0);
        packets_ += std::exchange(peers_->packets, 0);
    }

    void project(State &u, bool floor, double weight) {
        if (!params_.fixedMetric) fo_ccz4::project(u.geometry);
        if constexpr (matter) {
            if (floor && params_.atmosphere.enabled()) {
                double const old = u.fluid[valencia::mass], energy = u.fluid[valencia::tau];
                valencia::applyAtmosphere(u.geometry, u.fluid, params_.eos(), params_.atmosphere);
                floorMass_ += weight * (u.fluid[valencia::mass] - old);
                floorEnergy_ += weight * (u.fluid[valencia::tau] - energy);
            }
            if (!valencia::admissible(u.geometry, u.fluid, params_.eos()))
                throw std::domain_error("Inadmissible relativistic AMR fluid");
        }
#ifndef NDEBUG
        for (std::size_t i = 0; i < State::size(); ++i)
            if (!std::isfinite(u[i])) throw std::domain_error("Nonfinite relativistic AMR state");
#endif
    }

    void interior(int p, auto const &inside) const {
        auto const &box = layout_[p].box;
        auto const stride = box.strides();
        forEach(box, [&](Index const &i) {
            int const j = int(box.flatten(i));
            for (int d = 0; d < D; ++d)
                if (i[d] + 1 < box.upperBound(d))
                    inside(Cell{p, j}, Cell{p, j + int(stride[d])}, d, blocks_[p].invH, blocks_[p].invH);
        });
    }

    void interface(Interface const &face, auto const &inside) const {
        auto const &[l, r, d, half] = face;
        // Fine subface area divided by each destination cell's volume.
        double a = blocks_[l.patch].invH, b = blocks_[r.patch].invH;
        if (half >= 0) (a < b ? a : b) /= 1 << (D - 1);
        inside(l, r, d, owns(l.patch) ? a : 0., owns(r.patch) ? b : 0.);
    }

    void faces(auto const &inside, auto const &outside) {
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!owns(p)) continue;
            interior(p, inside);
            if (mesh_.isolated) plan_.forEachPhysicalFace(layout_, p, outside);
        }
        for (auto const &face : plan_.interfaces) interface(face, inside);
    }

    void source(State const &u, State &rate) const {
        rate.geometry = params_.fixedMetric ? fo_ccz4::State{} :
            fo_ccz4::rhs(u.geometry, {}, params_.gravity);
        if constexpr (matter) {
            typename Model::Point const gas(u.geometry, u.fluid, params_.eos());
            if (!params_.fixedMetric) addMatter(rate.geometry, gas, params_.gravity);
            if constexpr (magnetic) rate.fluid = sources(u.geometry, gas, params_.damping);
            else rate.fluid = sources(u.geometry, gas);
        }
    }
    State *rate(Cell c, double scale) {
        return scale ? &blocks_[c.patch].rate[c.index] : nullptr;
    }
    void flux(Cell l, Cell r, int d, double a, double b) {
        auto const &u = state(l), &v = state(r);
        auto *left = rate(l, a), *right = rate(r, b);
        if (!params_.fixedMetric) {
            auto const jump = fo_ccz4::fluctuations(u.geometry, v.geometry, d, params_.gravity);
            for (std::size_t i = fo_ccz4::firstPde; i < u.geometry.size(); ++i) {
                if (left) left->geometry[i] -= a * jump.left[i];
                if (right) right->geometry[i] -= b * jump.right[i];
            }
        }
        if constexpr (matter) {
            typename Model::Point const x(u.geometry, u.fluid, params_.eos());
            typename Model::Point const y(v.geometry, v.fluid, params_.eos());
            auto const lo = Model::bounds(u.geometry, x, d), hi = Model::bounds(v.geometry, y, d);
            auto const f = valencia::hll(u.fluid, v.fluid, x.flux(u.geometry, u.fluid, d),
                y.flux(v.geometry, v.fluid, d), std::min(lo.lower, hi.lower), std::max(lo.upper, hi.upper));
            for (std::size_t i = 0; i < f.size(); ++i) {
                if (left) left->fluid[i] -= a * f[i];
                if (right) right->fluid[i] += b * f[i];
            }
        }
    }
    double residual() {
        double out = 0;
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!owns(p)) continue;
            auto &b = blocks_[p];
            for (std::size_t j = 0; j < b.u.size(); ++j) source(b.u[j], b.rate[j]);
        }
        faces([&](Cell l, Cell r, int d, double a, double b) { flux(l, r, d, a, b); },
            [&](Cell c, int d, int sign) {
                if constexpr (matter) {
                    // Constant exterior extrapolation. The FO jump vanishes.
                    auto const &u = state(c);
                    typename Model::Point const gas(u.geometry, u.fluid, params_.eos());
                    auto const f = gas.flux(u.geometry, u.fluid, d);
                    auto &b = blocks_[c.patch];
                    if (mesh_.trackOutflow)
                        out += sign * volume(c.patch) * b.invH * f[valencia::mass];
                    for (std::size_t i = 0; i < f.size(); ++i)
                        b.rate[c.index].fluid[i] -= sign * b.invH * f[i];
                }
            });
        return out;
    }

    void fill(Element &e, Field const &field, double invH, Index const &i) {
        for (int n = 0; n < points; ++n) {
            auto &u = node(e, n);
            u = field(position(invH, i, n));
            for (std::size_t f = 0; f < State::size(); ++f)
                if (!std::isfinite(u[f])) throw std::invalid_argument("Nonfinite AMR input");
            if (params_.fixedMetric) (void)fo_ccz4::Metric(u.geometry);
            project(u, true, 0);
        }
    }
    void sample(Field const &field, bool reference = false) {
        collective([&] {
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto &b = blocks_[p];
                if (reference && !b.remapped.empty()) {
                    b.u = b.remapped;
                    continue;
                }
                auto const &box = layout_[p].box;
                forEach(box, [&](Index const &i) {
                    fill(b.u[box.flatten(i)], field, b.invH, i);
                });
            }
        });
    }

    // Cache L_h(U_eq) once per mesh using exactly the same source, flux
    // quadrature, atmosphere, boundary condition and owner ordering as L_h(U).
    void balance(bool transferred = false) {
        if constexpr (N > 1) {
            finish(true);
            if (!equilibrium_) return;
            collective([&] {
                for (int p = 0; p < int(layout_.size()); ++p) {
                    auto &b = blocks_[p];
                    if (!b.remapped.empty()) b.balance = std::move(b.remapped);
                    else b.balance.resize(b.u.size());
                    if (!owns(p) || transferred) continue;
                    auto const &box = layout_[p].box;
                    forEach(box, [&](Index const &i) {
                        fill(b.balance[box.flatten(i)], equilibrium_, b.invH, i);
                    });
                }
            });
            referenceHalo();
        } else balanceFV();
    }

    void balanceFV() {
        if (!equilibrium_) return;
        for (auto &b : blocks_) {
            b.balance.resize(b.u.size());
            b.u.swap(b.balance);
        }
        sample(equilibrium_, true);
        halo();
        collective([&] { referenceFlux_ = residual(); });
        for (auto &b : blocks_) {
            b.u.swap(b.balance);
            if (b.rate.empty()) std::vector<Element>().swap(b.balance);
            else b.balance.swap(b.rate);
        }
    }

    bool prepare(Element &e) const {
        for (int n = 0; n < points; ++n) {
            auto &u = node(e, n);
            if (!params_.fixedMetric) fo_ccz4::project(u.geometry);
            else (void)fo_ccz4::Metric(u.geometry);
            if constexpr (matter) {
                if (valencia::admissible(u.geometry, u.fluid, params_.eos())) continue;
                // A positive, dilute DG trace can be sub-cold in the new
                // metric. Only admit it if the existing atmosphere policy
                // resets it unconditionally, before primitive recovery.
                // Leave the actual update and its ledger to remap().
                if (!params_.eos().hybrid || !params_.atmosphere.enabled() || magnetic) return false;
                valencia::Point const frame(u.geometry, {}, params_.eos());
                double const d = u.fluid[valencia::mass];
                auto const &a = params_.atmosphere;
                if (!(d > 0 && d <= frame.volume * (a.density * a.cutoff))) return false;
                auto trial = u.fluid;
                valencia::applyAtmosphere(u.geometry, trial, params_.eos(), a);
            }
        }
        return true;
    }

    // Use exactly the same projection, operation order and conservative
    // fallback for the coarsening decision and the accepted transfer.
    bool restrictFamily(Element &out, Index const &i, bool reference, auto const &load) const {
        auto const child = [&](int c) -> decltype(auto) { return load(childPoint(i, c), reference); };
        if constexpr (N > 1) {
            Transfer<N>::template restrictChildren<D>(out, child);
            if (prepare(out)) return true;
        }
        // Rebuild the mean from donors, before projection or cancellation
        // between positive and negative L2 weights.
        State avg{};
        for (int c = 0; c < (1 << D); ++c) {
            auto const &v = child(c);
            for (int n = 0; n < points; ++n) {
                double const w = weight(n) / (1 << D);
                for (std::size_t f = 0; f < State::size(); ++f) avg[f] += w * node(v, n)[f];
            }
        }
        if (!params_.fixedMetric) fo_ccz4::project(avg.geometry);
        if constexpr (matter)
            if (!valencia::admissible(avg.geometry, avg.fluid, params_.eos())) return false;
        if constexpr (hybridDg3) {
            if (separateGeometry<Model>(params_) && Transfer<N>::template restrictGeometry<D>(
                out, child, avg, [&](Element &v) { return prepare(v); })) return true;
        }
        if constexpr (N == 1) out = avg;
        else out.fill(avg);
        return true;
    }

    // A mean of densitized cold states need not be admissible in the
    // projected parent metric. Retain the donors instead of adding energy.
    // Even blocks contain complete families, including at slab boundaries.
    bool canCoarsen(int p) {
        auto const &b = blocks_[p];
        auto const &box = layout_[p].box;
        bool ok = true;
        forEach(box, [&](Index const &i) {
            if (!ok || childIndex(i)) return;
            Element candidate;
            auto const check = [&](auto const &values) {
                return restrictFamily(candidate, parent(i), false,
                    [&](Index const &x, bool) -> Element const & { return values[box.flatten(x)]; });
            };
            ok = check(b.u);
            if (!ok || !equilibrium_) return;
            if constexpr (N > 1) ok = check(b.balance);
            else if (!b.remapped.empty()) ok = check(b.remapped);
            else ok = restrictFamily(candidate, parent(i), true, [&](Index const &x, bool) {
                Element eq;
                fill(eq, equilibrium_, b.invH, x);
                return eq;
            });
        });
        return ok;
    }

    // One two-bit decision per owned block. All peers reconstruct identical
    // leaf order and identical sibling and one-level balance closures.
    Layout tagged(auto const &target, bool transfer = false) {
        std::vector<int> depth(layout_.size());
        std::vector<std::uint32_t> bits;
        collective([&] {
            unsigned offset = 0;
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto const &[level, box] = layout_[p];
                int desired = std::max(0, level - 1);
                forEach(box, [&](Index const &i) {
                    auto const &b = blocks_[p];
                    auto const &e = b.u[box.flatten(i)];
                    for (int j = 0; j < points && (N == 1 || desired < level + 1); ++j) {
                        int const n = target(position(b.invH, i, j), node(e, j), level);
                        desired = std::max(desired, std::min({n, level + 1, mesh_.levels}));
                    }
                });
                if constexpr (matter) {
                    if (transfer && desired < level && params_.eos().hybrid && !canCoarsen(p)) {
                        desired = level;
                        ++rejectedCoarsenings_;
                    }
                }
                depth[p] = desired;
                if (!peers_) continue;
                if (!offset) bits.push_back(0);
                bits.back() |= std::uint32_t(desired + 1 - level) << offset;
                offset = (offset + 2) % 32;
            }
        });
        if (peers_) {
            distributed::Words send(sites(), bits);
            send[distributed::rank()].clear();
            auto const received = distributed::exchangeWords(std::move(send));
            std::vector<std::size_t> pos(sites());
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (owns(p)) continue;
                auto const peer = peers_->owner(p);
                auto const j = pos[peer]++;
                int const code = (received[peer].at(j / 16) >> (2 * (j % 16))) & 3;
                depth[p] = layout_[p].level - 1 + code;
            }
        }
        std::vector<std::vector<Index>> tags(mesh_.levels);
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!depth[p]) continue;
            auto const &[level, box] = layout_[p];
            Index i;
            for (int d = 0; d < D; ++d) i[d] = box.lowerBound(d) >> (level + 1 - depth[p]);
            tags[depth[p] - 1].push_back(i);
        }
        return makeLayout<D>(mesh_.width, std::move(tags), LayoutMode::octree, mesh_.block, topology());
    }

    bool change(Layout next, bool transfer) {
        if (std::equal(next.begin(), next.end(), layout_.begin(), layout_.end(),
            [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; }))
            return false;
        ready_ = false;
        auto old = std::move(blocks_);
        auto previous = std::move(layout_);
        auto lookup = std::move(plan_.index);
        for (int p = 0; p < int(previous.size()); ++p) {
            auto &b = old[p];
            if (!owns(p)) {
                // Slab ownership is invariant. No old halo is a donor.
                b = {};
                continue;
            }
            std::vector<Element>().swap(b.rate);
            if constexpr (N > 1) b.remapped = std::move(b.balance);
            else std::vector<Element>().swap(b.balance);
        }
        if (!transfer) old.clear();
        plan(std::move(next), transfer);
        if (!transfer) return true;
        collective([&] {
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto const &[level, box] = layout_[p];
                auto &dest = blocks_[p];
                Index lo;
                for (int d = 0; d < D; ++d) lo[d] = box.lowerBound(d);
                int const first = lookup.locate(previous, level, lo);
                if (previous[first].level == level) {
                    dest.u.swap(old[first].u);
                    dest.boundaryFlags = std::move(old[first].boundaryFlags);
                    dest.remapped = std::move(old[first].remapped);
                    continue;
                }
                if constexpr (N > 1) dest.u.resize(box.volume());
                if (equilibrium_) dest.remapped.resize(dest.u.size());
                forEach(box, [&](Index const &i) {
                    int const q = lookup.locate(previous, level, i);
                    auto const &[l, donor] = previous[q];
                    auto const &block = old[q];
                    auto load = [&](Index const &j, bool reference) {
                        auto const offset = donor.flatten(j);
                        if (!reference) return block.u[offset];
                        if (!block.remapped.empty()) return block.remapped[offset];
                        Element eq;
                        fill(eq, equilibrium_, block.invH, j);
                        return eq;
                    };
                    if constexpr (N > 1) {
                        remap(p, i, l - level, false, load);
                        if constexpr (matter)
                            transferBoundaryFlag(dest.boundaryFlags, box, i, l - level, block.boundaryFlags, donor);
                        if (equilibrium_) remap(p, i, l - level, true, load);
                    } else {
                        auto transferCell = [&](bool reference) {
                            if (l == level - 1) return load(parent(i), reference);
                            if (l != level + 1) throw std::logic_error("AMR transfer skipped a level");
                            State u;
                            if (!restrictFamily(u, i, reference, load))
                                throw std::domain_error("Inadmissible relativistic AMR restriction");
                            return u;
                        };
                        auto const j = box.flatten(i);
                        dest.u[j] = transferCell(false);
                        if (equilibrium_) dest.remapped[j] = transferCell(true);
                    }
                });
            }
        });
        old.clear();
        balance(true);
        ++changes_;
        ready_ = true;
        return true;
    }

    // A whole dyadic family fits in one even block. On a failed
    // prolongation limit the fluid across the whole family together.
    void remap(int p, Index const &i, int delta, bool reference, auto const &load) {
        auto &b = blocks_[p];
        auto const &box = layout_[p].box;
        auto &out = reference ? b.remapped : b.u;
        auto constant = [&](Element const &u) {
            State avg{};
            for (int n = 0; n < points; ++n) {
                double const w = weight(n);
                for (std::size_t f = 0; f < State::size(); ++f) avg[f] += w * u[n][f];
            }
            project(avg, false, 0);
            return avg;
        };
        auto floor = [&](Element &u) {
            if constexpr (matter) {
                if (!params_.atmosphere.enabled()) return;
                for (int n = 0; n < points; ++n) {
                    auto &v = u[n];
                    double const before = v.fluid[valencia::mass], energy = v.fluid[valencia::tau];
                    valencia::applyAtmosphere(v.geometry, v.fluid, params_.eos(), params_.atmosphere);
                    if (!reference) {
                        floorMass_ += volume(p) * weight(n) * (v.fluid[valencia::mass] - before);
                        floorEnergy_ += volume(p) * weight(n) * (v.fluid[valencia::tau] - energy);
                    }
                }
            }
        };
        if (delta == -1) {
            if (childIndex(i)) return;
            auto const x = parent(i);
            auto const u = load(x, reference);
            auto child = [&](int c) -> Element & { return out[box.flatten(childPoint(x, c))]; };
            Transfer<N>::template prolong<D>(u, child, [&](Element &v) { return prepare(v); },
                constant, separateGeometry<Model>(params_));
            for (int c = 0; c < (1 << D); ++c) floor(child(c));
        } else {
            if (delta != 1) throw std::logic_error("AMR transfer skipped a level");
            auto &u = out[box.flatten(i)];
            if (!restrictFamily(u, i, reference, load))
                throw std::domain_error("Inadmissible relativistic AMR restriction");
            floor(u);
        }
    }

    // Use the uniform limiter on the interior of each rectangular leaf.
    // Its pressure workspace has one line per open sweep direction.
    void finish(bool initial) {
        if constexpr (matter) {
            collective([&] {
                std::vector<Element> work;
                if (params_.limiter) work.resize(workSize());
                for (int p = 0; p < int(layout_.size()); ++p) {
                    if (!owns(p)) continue;
                    auto &b = blocks_[p];
                    auto &limiter = b.limiter;
                    double const before = initial ? 0 : limiter.stats.massChange;
                    double const energy = initial ? 0 : limiter.stats.energyChange;
                    limiter.finish(b.u, work, mesh_.block, params_, initial,
                        {mesh_.block / b.invH, false}, bool(equilibrium_));
                    floorMass_ += limiter.stats.massChange - before;
                    floorEnergy_ += limiter.stats.energyChange - energy;
                }
            });
        }
    }
    int workSize() const {
        int total = N + 1;
        for (int d = 0, stride = 1; d < D; ++d, stride *= mesh_.block) total += stride;
        return total;
    }
    int area() const { return D == 2 ? mesh_.block : mesh_.block * mesh_.block; }

    // Base slabs are partitioned only along x. With at least two
    // elements across a block, a remote donor has a unique outward face.
    void exchange(std::size_t count, auto const &visit) {
        if (!peers_) return;
        peers_->template halos<distributed::HaloStencil::interfaces>(0, layout_, count * State::size(), 0,
            [&](Cell c, bool, auto const &transfer) {
                bool const local = owns(c.patch);
                visit(c, local, c.index < area() ? -1 : 1, [&](State &u) {
                    for (std::size_t f = 0; f < State::size(); ++f) transfer(u[f]);
                });
            });
        bytes_ += std::exchange(peers_->bytes, 0);
        packets_ += std::exchange(peers_->packets, 0);
    }

    void referenceHalo() {
        // Only spatial traces, and only at setup or after a mesh change.
        // A compressed remote slot has no direction digit. Aliasing both
        // endpoints there keeps the reference lookup independent of owner.
        exchange(points / N, [&](Cell c, bool local, int sign, auto const &send) {
            auto &v = blocks_[c.patch].balance[c.index];
            for (int i = 0; i < points / N; ++i) {
                auto &s = v[Faces<D, Model, N>::node(0, sign, i)];
                send(s);
                if (!local) v[Faces<D, Model, N>::node(0, -sign, i)] = s;
            }
        });
    }

    Element &edge(Cell c, int d, int sign) {
        if (!owns(c.patch)) return state(c);
        int stride = 1;
        for (int a = D - 1; a > d; --a) stride *= mesh_.block;
        int const j = c.index / (mesh_.block * stride) * stride + c.index % stride;
        return blocks_[c.patch].rate[(2 * d + (sign > 0)) * area() + j];
    }

    // The isolated exterior trace equals the interior predictor. Integrate
    // its physical flux with the same space-time weights as the volume term.
    double boundaryMass(int p, double dt) {
        using Time = DgNodal<double, 1, N, Quadrature::gaussLegendre>;
        double out = 0;
        plan_.forEachPhysicalFace(layout_, p, [&](Cell c, int d, int sign) {
            auto const &trace = edge(c, d, sign);
            auto flux = [&](State const &u) {
                typename Model::Point const gas(u.geometry, u.fluid, params_.eos());
                return gas.flux(u.geometry, u.fluid, d)[valencia::mass];
            };
            for (int a = 0; a < points / N; ++a) {
                int const n = Faces<D, Model, N>::node(d, sign, a);
                double const steady = equilibrium_ ? flux(blocks_[p].balance[c.index][n]) : 0.;
                double sum = 0;
                for (int t = 0; t < N; ++t)
                    sum += Time::weights[t] * (flux(trace[a * N + t]) - steady);
                out += sign * weight(n) * sum;
            }
        });
        return dt * volume(p) * blocks_[p].invH * out / Space::weights[0];
    }

    void stepDG(double dt, int workers = 1) {
        using Face = Faces<D, Model, N>;
        Face const face(params_);
        auto reference = [&](Cell c) -> Element const * {
            return equilibrium_ ? &blocks_[c.patch].balance[c.index] : nullptr;
        };
        auto apply = [&](Cell l, Cell r, int d, int half, Element const &x, Element const &y) {
            bool const troubled = face.apply(d, half, dt, blocks_[l.patch].invH, blocks_[r.patch].invH, x, y,
                owns(l.patch) ? &state(l) : nullptr, owns(r.patch) ? &state(r) : nullptr,
                reference(l), reference(r));
            if constexpr (matter) {
                if (troubled && l.patch != r.patch) {
                    // The pressure sensor in finish() sees only this block.
                    // Mark both owners from the same interface data without
                    // communicating an additional layer of neighbor flags.
                    for (Cell c : {l, r}) {
                        auto &b = blocks_[c.patch];
                        if (owns(c.patch)) markBoundary(b.boundaryFlags, b.u.size(), c.index);
                    }
                }
            }
        };
        auto predict = [&](int lane, int lanes) {
            PredictorCounts counts;
            fo_ccz4::ElementSolver<D, N, Model> solver(params_);
            std::vector<Element> work(workSize() - N);
            auto &incoming = work.back();
            for (int p = lane; p < int(layout_.size()); p += lanes) {
                if (!owns(p)) continue;
                auto &b = blocks_[p];
                b.rate.resize(2 * D * area());
                for (int j = 0; j < int(b.u.size()); ++j) {
                    Cell const cell{p, j};
                    bool limited = false;
                    if constexpr (matter) {
                        limited = b.limiter.limited(j);
                        if (!b.boundaryFlags.empty()) limited |= std::exchange(b.boundaryFlags[j], 0);
                    }
                    auto const q = solver.advance(b.u[j], b.invH, dt, limited, reference(cell),
                        metricTrial<hybridDg3>(incoming, params_, bool(equilibrium_)));
                    int offset = 0;
                    for (int d = D - 1, stride = 1; d >= 0; --d, stride *= mesh_.block) {
                        int const i = j / stride % mesh_.block;
                        auto &last = work[offset + j % stride];
                        auto &low = i ? incoming : edge(cell, d, -1);
                        auto copy = [&](Element &trace, int sign) {
                            for (int a = 0; a < points / N; ++a) {
                                int const n = Face::node(d, sign, a);
                                for (int t = 0; t < N; ++t) trace[a * N + t] = (*q[t])[n];
                            }
                        };
                        copy(low, -1);
                        if (i) apply({p, j - stride}, cell, d, -1, last, low);
                        copy(i + 1 < mesh_.block ? last : edge(cell, d, 1), 1);
                        offset += stride;
                    }
                }
                counts.elements += b.u.size();
            }
            if constexpr (matter) {
                counts.limited = solver.statistics().limitedCells;
                counts.retries = solver.statistics().predictorFallbacks;
            }
            return counts;
        };
        collective([&] {
            auto const counts = workers == 1 ? predict(0, 1) : localPredictors(int(layout_.size()), workers, predict);
            updates_ += counts.elements;
            limited_ += counts.limited;
            retries_ += counts.retries;
        });
        exchange(points, [&](Cell c, bool, int sign, auto const &send) {
            for (auto &u : edge(c, 0, sign)) send(u);
        });
        collective([&] {
            for (auto const &[l, r, d, half] : plan_.interfaces)
                apply(l, r, d, half, edge(l, d, 1), edge(r, d, -1));
            // Open boundaries use the interior predictor as exterior,
            // giving zero strong-form fluctuation.
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                if constexpr (matter)
                    if (mesh_.isolated && mesh_.trackOutflow) outwardMass_ += boundaryMass(p, dt);
                for (auto &e : blocks_[p].u) {
                    for (auto &u : e) {
#ifndef NDEBUG
                        for (std::size_t f = 0; f < State::size(); ++f)
                            if (!std::isfinite(u[f])) throw std::domain_error("Nonfinite DG update");
#endif
                        if (!params_.fixedMetric) fo_ccz4::project(u.geometry);
                        if constexpr (matter) {
                            if (!params_.limiter && !valencia::admissible(u.geometry, u.fluid, params_.eos()))
                                throw std::domain_error("Inadmissible unlimited DG state");
                        }
                    }
                    if constexpr (hybridDg3) {
                        if (params_.limiter && params_.hybrid && !params_.fixedMetric && !equilibrium_ &&
                            params_.gravity.frozenShift) limitMetric(e);
                    }
                }
            }
        });
        finish(false);
    }

    void inspectDG(auto const &observe) {
        collective([&] {
            fo_ccz4::ElementSolver<D, N, Model> solver(params_);
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto const &[level, box] = layout_[p];
                auto const &b = blocks_[p];
                forEach(box, [&](Index const &i) {
                    auto const &e = b.u[box.flatten(i)];
                    for (int n = 0; n < points; ++n) {
                        double div = 0;
                        constexpr int field = magnetic ? int(fo_ccz4::State{}.size()) + grmhd::magnetic : -1;
                        auto const du = solver.template gradient<field>(e, n, b.invH, div);
                        observe(position(b.invH, i, n), e[n], volume(p) * weight(n), level, du, div);
                    }
                });
            }
        });
    }

    void requireReady() const {
        if (!ready_) throw std::logic_error("Initialize relativistic AMR before use");
    }

public:
    explicit Grid(Mesh mesh, Parameters parameters = {}) : mesh_(mesh), params_(parameters) {
        if (refinementRatio() != 2 || !fitsHierarchy<D>(mesh.width, mesh.levels) ||
            mesh.block < 2 || mesh.block % 2 || mesh.width % mesh.block ||
            !(mesh.length > 0 && std::isfinite(mesh.length)))
            throw std::invalid_argument("Need a finite positive box and balanced dyadic AMR blocks");
        params_.validate();
    }
    std::size_t bytes() const { return bytes_; }
    std::size_t packets() const { return packets_; }
    std::size_t changes() const { return changes_; }
    std::size_t updates() const { return updates_; }
    std::size_t limited() const { return limited_; }
    std::size_t retries() const { return retries_; }
    double floorMass() const { return floorMass_; }
    double floorEnergy() const { return floorEnergy_; }
    double outwardMass() const { return outwardMass_; }
    std::size_t rejectedCoarsenings() const { return rejectedCoarsenings_; }
    std::size_t cells() const { requireReady(); return layout_.size() * layout_.front().box.volume(); }
    std::size_t remoteMixed() const {
        return std::count_if(plan_.interfaces.begin(), plan_.interfaces.end(), [&](Interface const &f) {
            return f.half >= 0 && owns(f.left.patch) != owns(f.right.patch);
        });
    }
    void initialize(Field const &initial, auto const &target, Field equilibrium = {}) {
        ready_ = false;
        changes_ = bytes_ = packets_ = 0;
        floorMass_ = floorEnergy_ = outwardMass_ = referenceFlux_ = 0;
        rejectedCoarsenings_ = 0;
        updates_ = limited_ = retries_ = 0;
        if constexpr (!matter && N > 1) {
            if (equilibrium) throw std::invalid_argument("Balanced DG requires a Valencia system");
        }
        equilibrium_ = std::move(equilibrium);
        blocks_.clear();
        plan(makeLayout<D>(mesh_.width, {}, LayoutMode::octree, mesh_.block, topology()));
        // Initial construction may sample analytic data. Evolution never
        // replaces an evolved cell by the initial condition.
        sample(initial);
        for (int l = 0; l < mesh_.levels; ++l) {
            if (!change(tagged(target), false)) break;
            sample(initial);
        }
        balance();
        ready_ = true;
    }
    bool regrid(auto const &target) {
        requireReady();
        return mesh_.levels && change(tagged(target, true), true);
    }
    void visit(auto const &observe) const {
        requireReady();
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!owns(p)) continue;
            auto const &[level, box] = layout_[p];
            forEach(box, [&](Index const &i) {
                auto const &b = blocks_[p];
                auto const &e = b.u[box.flatten(i)];
                for (int n = 0; n < points; ++n)
                    observe(position(b.invH, i, n), node(e, n), volume(p) * weight(n), level);
            });
        }
    }
    double timestep(double cfl) const {
        requireReady();
        if (!(cfl > 0 && cfl <= 1)) throw std::invalid_argument("Need 0 < CFL <= 1");
        double inverse = 0;
        collective([&] {
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto const &b = blocks_[p];
                for (auto const &e : b.u) for (int n = 0; n < points; ++n) {
                    auto const &u = node(e, n);
                    double rate = b.invH * waveSpeedSum<D>(u.geometry, params_.gravity);
                    if constexpr (hybridDg3)
                        if (guardMetric(params_, bool(equilibrium_))) rate = metricInverseStep(u.geometry, rate);
                    inverse = std::max(inverse, rate);
                }
            }
        }, &inverse);
        double courant = cfl / (2 * N - 1);
        if constexpr (matter && N > 1)
            if (params_.limiter) courant = std::min(courant, 1. / (N * (N - 1)));
        return courant / inverse;
    }

    // A failed in-place update requires reinitialization.
    void step(double dt) {
        requireReady();
        bool const valid = dt > 0 && std::isfinite(dt);
        if (peers_) {
            auto const check = distributed::maximum({valid ? dt : 0, valid ? -dt : 0, !valid ? 1. : 0., 0});
            if (check[2] || check[0] != -check[1]) throw std::invalid_argument("Inconsistent AMR step");
        } else if (!valid) throw std::invalid_argument("Invalid AMR step");
        ready_ = false;
        if constexpr (N > 1) stepDG(dt);
        else stepFV(dt);
        ready_ = true;
    }

    // Local CPU driver only. Never start nested teams in an HPX evolution.
    void stepLocal(double dt, int workers) requires (D == 3 && N == 3 && std::is_same_v<Model, valencia::Coupled>) {
        requireReady();
        if (mesh_.distributed || workers < 1 || !(dt > 0 && std::isfinite(dt)))
            throw std::invalid_argument("Expected a local DG grid, positive worker count and finite positive step");
        ready_ = false;
        stepDG(dt, workers);
        ready_ = true;
    }

private:
    void stepFV(double dt) {
        halo();
        collective([&] {
            outwardMass_ += dt * (residual() - referenceFlux_);
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto &b = blocks_[p];
                for (std::size_t j = 0; j < b.u.size(); ++j) {
                    auto &u = b.u[j];
                    auto const &r = b.rate[j];
                    for (std::size_t f = params_.fixedMetric ? u.geometry.size() : 0; f < State::size(); ++f)
                        u[f] += dt * (r[f] - (b.balance.empty() ? 0. : b.balance[j][f]));
                    project(u, true, volume(p));
                }
            }
        });
    }

public:
    // User-requested composite diagnostics only. Form face-centered values
    // by linear interpolation in the normal direction. Subtract the cell
    // value before summation, including zero-gradient physical boundaries.
    void inspect(auto const &observe) {
        requireReady();
        if constexpr (N > 1) inspectDG(observe);
        else inspectFV(observe);
    }

private:
    void inspectFV(auto const &observe) {
        struct Derivatives {
            fo_ccz4::Gradient du{};
            double div = 0;
        };
        halo();
        collective([&] {
            // Keep a single block of gradients, even on the largest grids.
            std::vector<std::vector<std::size_t>> edges(layout_.size());
            for (std::size_t j = 0; j < plan_.interfaces.size(); ++j) {
                auto const &f = plan_.interfaces[j];
                int const l = f.left.patch, r = f.right.patch;
                if (owns(l)) edges[l].push_back(j);
                if (l != r && owns(r)) edges[r].push_back(j);
            }
            std::vector<Derivatives> deriv;
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto const &[level, box] = layout_[p];
                deriv.assign(blocks_[p].u.size(), {});
                auto difference = [&](Cell l, Cell r, int d, double a, double b) {
                    auto const &u = state(l), &v = state(r);
                    double const hl = 1 / blocks_[l.patch].invH, hr = 1 / blocks_[r.patch].invH;
                    auto lift = [&](Cell c, double scale) {
                        if (c.patch != p) return;
                        auto &g = deriv[c.index];
                        for (std::size_t f = 0; f < u.geometry.size(); ++f)
                            g.du[d][f] += scale * (v.geometry[f] - u.geometry[f]);
                        if constexpr (magnetic) {
                            int const k = grmhd::magnetic + d;
                            g.div += scale * (v.fluid[k] - u.fluid[k]);
                        }
                    };
                    lift(l, a * hl / (hl + hr));
                    lift(r, b * hr / (hl + hr));
                };
                interior(p, difference);
                for (auto j : edges[p]) interface(plan_.interfaces[j], difference);
                forEach(box, [&](Index const &i) {
                    auto const j = box.flatten(i);
                    auto const &g = deriv[j];
                    observe(position(blocks_[p].invH, i, 0), blocks_[p].u[j], volume(p), level, g.du, g.div);
                });
            }
        });
    }
};

} // namespace amr::relativistic
