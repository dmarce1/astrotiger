// Synchronized cell-average FO-CCZ4 and densitized Valencia on active leaves.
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
#include "grmhd_coupled.hpp"

namespace amr::relativistic {

struct Vacuum {
    using State = valencia::FluidState<std::array<double, 0>>;
    using Parameters = valencia::Parameters;
};

struct Mesh {
    int width = 8, levels = 1, block = 2;
    double length = 1;
    bool isolated = false, distributed = true;
};

template <int D, class Model>
class Grid {
    static_assert(D == 2 || D == 3);
    static constexpr bool matter = !std::is_same_v<Model, Vacuum>;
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
    struct Block {
        std::vector<State> u, rate, balance;
        // Only blocks changed since initial sampling need this extra copy.
        std::vector<State> remapped;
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
    double floorMass_ = 0;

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
    Position center(int p, Index const &i) const {
        Position x{};
        for (int d = 0; d < D; ++d) x[d] = (i[d] + 0.5) / blocks_[p].invH;
        return x;
    }
    State &state(Cell c) { return blocks_[c.patch].u[c.index]; }

    // Children retain the owner of their base block. No volume migration.
    void plan(Layout layout) {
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
            b.u.resize(owns(p) ? box.volume() : peers_->interfaceCount(p));
            if (owns(p)) b.rate.resize(b.u.size());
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
                double const old = u.fluid[valencia::mass];
                valencia::applyAtmosphere(u.geometry, u.fluid, params_.eos(), params_.atmosphere);
                floorMass_ += weight * (u.fluid[valencia::mass] - old);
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
    void residual() {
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
                    for (std::size_t i = 0; i < f.size(); ++i)
                        b.rate[c.index].fluid[i] -= sign * b.invH * f[i];
                }
            });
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
                    auto &u = b.u[box.flatten(i)];
                    u = field(center(p, i));
                    for (std::size_t f = 0; f < State::size(); ++f)
                        if (!std::isfinite(u[f])) throw std::invalid_argument("Nonfinite AMR input");
                    if (params_.fixedMetric) (void)fo_ccz4::Metric(u.geometry);
                    project(u, true, 0);
                });
            }
        });
    }

    // Cache L_h(U_eq) once per mesh using exactly the same source, flux
    // quadrature, atmosphere, boundary condition and owner ordering as L_h(U).
    void balance() {
        if (!equilibrium_) return;
        for (auto &b : blocks_) {
            b.balance.resize(b.u.size());
            b.u.swap(b.balance);
        }
        sample(equilibrium_, true);
        halo();
        collective([&] { residual(); });
        for (auto &b : blocks_) {
            b.u.swap(b.balance);
            if (b.rate.empty()) std::vector<State>().swap(b.balance);
            else b.balance.swap(b.rate);
        }
    }

    // One two-bit decision per owned block. All peers reconstruct identical
    // leaf order and identical sibling and one-level balance closures.
    Layout tagged(auto const &target) const {
        std::vector<int> depth(layout_.size());
        std::vector<std::uint32_t> bits;
        collective([&] {
            unsigned offset = 0;
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto const &[level, box] = layout_[p];
                int desired = std::max(0, level - 1);
                forEach(box, [&](Index const &i) {
                    int const n = target(center(p, i), blocks_[p].u[box.flatten(i)], level);
                    desired = std::max(desired, std::min({n, level + 1, mesh_.levels}));
                });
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
        for (auto &b : old) {
            std::vector<State>().swap(b.rate);
            std::vector<State>().swap(b.balance);
        }
        if (!transfer) old.clear();
        plan(std::move(next));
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
                    dest.remapped = std::move(old[first].remapped);
                    continue;
                }
                if (equilibrium_) dest.remapped.resize(dest.u.size());
                forEach(box, [&](Index const &i) {
                    int const q = lookup.locate(previous, level, i);
                    auto const &[l, donor] = previous[q];
                    auto const &block = old[q];
                    auto load = [&](Index const &j, bool reference) {
                        auto const offset = donor.flatten(j);
                        if (!reference) return block.u[offset];
                        if (!block.remapped.empty()) return block.remapped[offset];
                        Position x{};
                        for (int d = 0; d < D; ++d) x[d] = (j[d] + 0.5) / block.invH;
                        auto eq = equilibrium_(x);
                        project(eq, true, 0);
                        return eq;
                    };
                    auto transferCell = [&](bool reference) {
                        if (l == level - 1) return load(parent(i), reference);
                        if (l != level + 1) throw std::logic_error("AMR transfer skipped a level");
                        // Even blocks contain complete child families. Average
                        // densitized fields directly, never primitive variables.
                        State u{};
                        for (int c = 0; c < (1 << D); ++c) {
                            auto const v = load(childPoint(i, c), reference);
                            for (std::size_t f = 0; f < State::size(); ++f) u[f] += v[f] / (1 << D);
                        }
                        project(u, false, 0);
                        return u;
                    };
                    auto const j = box.flatten(i);
                    dest.u[j] = transferCell(false);
                    if (equilibrium_) dest.remapped[j] = transferCell(true);
                });
            }
        });
        old.clear();
        balance();
        ++changes_;
        ready_ = true;
        return true;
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
    double floorMass() const { return floorMass_; }
    std::size_t cells() const { requireReady(); return layout_.size() * layout_.front().box.volume(); }
    std::size_t remoteMixed() const {
        return std::count_if(plan_.interfaces.begin(), plan_.interfaces.end(), [&](Interface const &f) {
            return f.half >= 0 && owns(f.left.patch) != owns(f.right.patch);
        });
    }
    void initialize(Field const &initial, auto const &target, Field equilibrium = {}) {
        ready_ = false;
        changes_ = bytes_ = packets_ = 0;
        floorMass_ = 0;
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
        return mesh_.levels && change(tagged(target), true);
    }
    void visit(auto const &observe) const {
        requireReady();
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!owns(p)) continue;
            auto const &[level, box] = layout_[p];
            forEach(box, [&](Index const &i) {
                observe(center(p, i), blocks_[p].u[box.flatten(i)], volume(p), level);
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
                for (auto const &u : b.u) {
                    double speed = 0;
                    for (int d = 0; d < D; ++d)
                        speed += fo_ccz4::maxSpeed(u.geometry, d, params_.gravity);
                    inverse = std::max(inverse, b.invH * speed);
                }
            }
        }, &inverse);
        return cfl / inverse;
    }

    // First-order Godunov. A failed in-place update requires reinitialization.
    void step(double dt) {
        requireReady();
        bool const valid = dt > 0 && std::isfinite(dt);
        if (peers_) {
            auto const check = distributed::maximum({valid ? dt : 0, valid ? -dt : 0, !valid ? 1. : 0., 0});
            if (check[2] || check[0] != -check[1]) throw std::invalid_argument("Inconsistent AMR step");
        } else if (!valid) throw std::invalid_argument("Invalid AMR step");
        ready_ = false;
        halo();
        collective([&] {
            residual();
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
        ready_ = true;
    }

    // User-requested composite diagnostics only. Form face-centered values
    // by linear interpolation in the normal direction. Subtract the cell
    // value before summation, including zero-gradient physical boundaries.
    void inspect(auto const &observe) {
        requireReady();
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
                    observe(center(p, i), blocks_[p].u[j], volume(p), level, g.du, g.div);
                });
            }
        });
    }
};

} // namespace amr::relativistic
