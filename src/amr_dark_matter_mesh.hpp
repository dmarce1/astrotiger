// A fixed, nonoverlapping AMR particle mesh. Only active leaves carry CIC
// density and forces. Periodic multigrid uses separate, distributed x slabs.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_particles.hpp"
#include "amr_partition.hpp"
#include "amr_poisson.hpp"
#include "amr_wide.hpp"
#include "dark_matter_detail.hpp"
#include "options.hpp"

namespace problems::particle_mesh {

namespace d = amr::distributed;
namespace detail = dark_matter::detail;
using dark_matter::Vector;
using Index = amr::PointD<3>;
using Buffers = std::vector<std::vector<double>>;
using Views = std::vector<std::span<double const>>;

enum Counter {
    coarseCells, fineCells, remoteCells, remotePoissonCells, remoteParticles, remoteSteps,
    remoteClouds, remoteMixed, migrations, levelCrossings, periodicCrossings,
    cloudBytes, cloudPackets, meshBytes, meshPackets, migrationBytes, migrationPackets,
    initialBytes, initialPackets, particleCount, counterCount
};

struct Traffic {
    d::Result gravity;
    std::array<std::size_t, counterCount> count{};

    Buffers send(Buffers &&out, Counter bytes) {
        auto const before = gravity.gravityBytes, packets = gravity.gravityPackets;
        auto in = d::exchangeGravity(std::move(out), gravity);
        count[bytes] += gravity.gravityBytes - before;
        count[bytes + 1] += gravity.gravityPackets - packets;
        return in;
    }
};

inline Views views(Buffers const &packets) {
    return Views(packets.begin(), packets.end());
}

inline void consumed(Views const &in) {
    for (auto v : in)
        if (!v.empty()) throw std::runtime_error("Surplus AMR particle mesh data");
}

template <class T>
using Sample = std::array<T, 4>;    // Acceleration and specific potential.

template <class T>
void pack(std::vector<double> &out, Sample<T> const &s) {
    if constexpr (std::is_same_v<T, double>)
        out.insert(out.end(), s.begin(), s.end());
    else
        for (auto v : s) d::appendWide(out, v);
}

template <class T>
Sample<T> take(std::span<double const> &in) {
    Sample<T> s;
    if constexpr (std::is_same_v<T, double>) {
        if (in.size() < 4) throw std::runtime_error("Short AMR particle force packet");
        std::copy_n(in.begin(), 4, s.begin());
        in = in.subspan(4);
    } else {
        for (auto &v : s) v = d::takeWide(in);
    }
    return s;
}

struct Corner {
    std::size_t patch;
    Index first;
    int side;    // A coarse corner touching refined cells visits eight leaves.

    void each(auto const &visit) const {
        for (int i = 0; i < side; ++i)
            for (int j = 0; j < side; ++j)
                for (int k = 0; k < side; ++k)
                    visit(first[0] + i, first[1] + j, first[2] + k);
    }
};

class Mesh {
    std::size_t const me_ = d::rank(), sites_ = d::sites();
    int const width_, block_, levels_, zParts_;
    std::vector<amr::PatchBox<3>> patches_;
    std::vector<std::size_t> first_, owner_, offset_, order_;
    std::array<detail::CloudDensity, 2> const density_;
    std::vector<Sample<double>> leaves_;    // Reuse phi for the next density.
    d::PeriodicPoisson field_;
    Traffic &traffic_;

    void layout() {
        using Box = amr::Region<3>;
        int const b = block_, dz = 2 * b / zParts_;
        for (int x = 0; x < width_; x += b) {
            for (int y = 0; y < width_; y += b) {
                for (int z = 0; z < width_; z += b) {
                    first_.push_back(patches_.size());
                    if (!levels_ || std::max({x, y, z}) >= width_ / 2) {
                        patches_.push_back({0, Box({x, y, z}, {x + b, y + b, z + b})});
                        continue;
                    }
                    // Tag the lower octant. Patch layout merges z siblings.
                    for (int i : {2 * x, 2 * x + b})
                        for (int j : {2 * y, 2 * y + b})
                            for (int k = 2 * z; k < 2 * z + 2 * b; k += dz)
                                patches_.push_back({1, Box({i, j, k}, {i + b, j + b, k + dz})});
                }
            }
        }
        owner_ = d::partition(patches_, 1, sites_, false, AmrPartition::level);
        // Unique Morton ordinals for the ordered rigid-body kick correction.
        order_ = d::partition(patches_, 1, patches_.size(), false, AmrPartition::level);
        offset_.resize(patches_.size());
        std::size_t count = 0;
        for (std::size_t p = 0; p < patches_.size(); ++p) {
            if (owner_[p] != me_) continue;
            offset_[p] = count;
            auto const &[level, box] = patches_[p];
            count += box.volume();
            traffic_.count[level ? fineCells : coarseCells] += box.volume();
        }
        leaves_.resize(count);
        if (me_) {
            traffic_.count[remoteCells] = count;
            traffic_.count[remotePoissonCells] = std::size_t(field_.planeCount()) * auxiliary() * auxiliary();
        }
    }

    // Both owners know the same immutable traversal. No per-cell keys or
    // tables are sent. Multigrid cuts never split a coarse cell's x pair.
    template <bool patchSide>
    void overlap(auto const &visit) const {
        int const lo = field_.firstPlane(), hi = lo + field_.planeCount();
        for (std::size_t p = 0; p < patches_.size(); ++p) {
            auto const &[level, box] = patches_[p];
            if (patchSide && owner_[p] != me_) continue;
            int const r = 1 << (levels_ - level);
            int const first = patchSide ? box.lowerBound(0) : std::max(box.lowerBound(0), lo / r);
            int const last = patchSide ? box.upperBound(0) : std::min(box.upperBound(0), hi / r);
            for (int i = first; i < last; ++i) {
                auto const peer = patchSide ? field_.owner(i * r) : owner_[p];
                for (int j = box.lowerBound(1); j < box.upperBound(1); ++j) {
                    for (int k = box.lowerBound(2); k < box.upperBound(2); ++k) {
                        auto const index = offset_[p] + box.flatten({i, j, k});
                        visit(peer, index, Corner{p, {i * r, j * r, k * r}, r});
                    }
                }
            }
        }
    }

public:
    Mesh(int width, double constant, Traffic &traffic)
      : width_(width), block_(getOptions().amr.blockSize)
      , levels_(getOptions().amr.threshold <= 1), zParts_(getOptions().amr.layout == "octree" ? 2 : 1)
      , density_{detail::CloudDensity(width, 1.), detail::CloudDensity(2 * width, 1.)}
      , field_(auxiliary(), 1., constant), traffic_(traffic) {
        layout();
    }

    int baseWidth() const { return width_; }
    int maxLevel() const { return levels_; }
    int auxiliary() const { return width_ << levels_; }
    bool wide() const { return field_.wideGather(); }
    auto level(std::size_t p) const { return patches_[p].level; }
    auto owner(std::size_t p) const { return owner_[p]; }
    auto order(std::size_t p) const { return order_[p]; }
    auto cells() const { return leaves_.size(); }
    auto patches() const { return patches_.size(); }

    std::size_t leafAt(Index const &x) const {
        int const b = block_ << levels_, t = width_ / block_;
        auto p = first_[(x[0] / b * t + x[1] / b) * t + x[2] / b];
        if (level(p))
            p += (x[0] % b / block_ * 2 + x[1] % b / block_) * zParts_ +
                (zParts_ == 2 ? x[2] % b / block_ : 0);
        return p;
    }
    auto host(Vector const &x) const { return d::particlePatch(*this, 1., x); }

    // Matched CIC deposition and interpolation with a symmetric gradient
    // (Teyssier 2002, A&A 385, 337, sec. 2.2.4). Across a refinement face
    // use the volume adjoint pair: split a coarse corner's mass equally,
    // average its eight samples on return. Even block widths keep that
    // octet on one patch. Fine corners landing on a parent use it directly.
    void visit(Vector const &x, auto const &apply) const {
        int const l = level(host(x)), stride = 1 << (levels_ - l);
        detail::Cloud(width_ << l, 1.).visit(x, [&](int i, int j, int k, double w) {
            if (!w) return;
            Index cell{i * stride, j * stride, k * stride};
            auto const p = leafAt(cell);
            int const target = level(p);
            if (target < levels_)
                for (auto &v : cell) v /= 2;
            apply(owner_[p], Corner{p, cell, target > l ? 2 : 1}, w, target != l);
        });
    }

    void clear() {
        for (auto &s : leaves_) s[3] = 0;
    }
    void deposit(Vector const &x, double mass) {
        visit(x, [&](std::size_t peer, Corner const &c, double w, bool) {
            if (peer != me_) return;
            if (c.side == 2) w *= 0.125;
            density_[level(c.patch)].apply(mass, [&](auto rho) {
                auto const value = w * rho;
                c.each([&](int i, int j, int k) {
                    leaves_[index(c.patch, i, j, k)][3] += value;
                });
            });
        });
    }

    std::size_t index(std::size_t p, int i, int j, int k) const {
        return offset_[p] + patches_[p].box.flatten({i, j, k});
    }

    double solve(double &peak, long double &mass) {
        auto const rhs = field_.scalarSource();
        int const n = auxiliary();
        auto const put = [&](Corner const &c, double rho) {
            c.each([&](int i, int j, int k) {
                rhs[((i - field_.firstPlane()) * n + j) * n + k] = rho;
            });
        };
        Buffers out(sites_);
        peak = 0;
        mass = 0;
        overlap<true>([&](std::size_t peer, std::size_t a, Corner const &c) {
            double const rho = leaves_[a][3];
            peak = std::max(peak, rho);
            mass += static_cast<long double>(rho) * (c.side == 2 ? 8 : 1);
            if (peer == me_) put(c, rho);
            else out[peer].push_back(rho);
        });
        mass /= n * n * n;
        if (sites_ > 1) {
            auto const incoming = traffic_.send(std::move(out), meshBytes);
            auto in = views(incoming);
            overlap<false>([&](std::size_t peer, std::size_t, Corner const &c) {
                if (peer == me_) return;
                auto &v = in[peer];
                if (v.empty()) throw std::runtime_error("Short AMR particle density packet");
                put(c, v.front());
                v = v.subspan(1);
            });
            consumed(in);
        }
        return field_.solve(traffic_.gravity);
    }

    // A second buffer is needed only for the exceptional wide-gradient path.
    auto &samples() { return leaves_; }

    template <class T>
    void restrictField(std::vector<Sample<T>> &force) const {
        Buffers out(sites_);
        overlap<false>([&](std::size_t peer, std::size_t a, Corner const &c) {
            Sample<T> s{};
            T const weight = c.side == 2 ? 0.125 : 1.;
            c.each([&](int i, int j, int k) {
                auto const g = [&] {
                    if constexpr (std::is_same_v<T, double>) return field_.acceleration(i, j, k);
                    else return field_.wideAcceleration(i, j, k);
                }();
                for (int axis = 0; axis < 3; ++axis) s[axis] += weight * g[axis];
                s[3] += weight * field_.potential(i, j, k);
            });
            if (peer == me_) force[a] = s;
            else pack(out[peer], s);
        });
        if (sites_ == 1) return;
        auto const incoming = traffic_.send(std::move(out), meshBytes);
        auto in = views(incoming);
        overlap<true>([&](std::size_t peer, std::size_t a, Corner const &) {
            if (peer != me_) force[a] = take<T>(in[peer]);
        });
        consumed(in);
    }

    template <class T>
    Sample<T> sample(Corner const &c, std::vector<Sample<T>> const &force) const {
        if (c.side == 1)
            return force[index(c.patch, c.first[0], c.first[1], c.first[2])];
        Sample<T> s{};
        c.each([&](int i, int j, int k) {
            auto const &f = force[index(c.patch, i, j, k)];
            for (int axis = 0; axis < 4; ++axis) s[axis] += 0.125 * f[axis];
        });
        return s;
    }
};

}    // namespace problems::particle_mesh
