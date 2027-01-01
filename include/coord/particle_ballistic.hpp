// Synchronized free flight and local emulation of particle transfers between owners.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_particle_ids.hpp"
#include "coord/amr.hpp"
#include "coord/particle.hpp"

namespace coord::particle {

template <int D>
struct Body {
    std::size_t id;
    Point<D> x, velocity;
    double mass;

    bool operator==(Body const &) const = default;
};

template <int D>
class Ballistic {
    static_assert(D == 2 || D == 3);
    using Index = forest::Index;
    using Leaf = forest::Leaf<D>;
    using Ids = amr::distributed::ParticleIds;

public:
    struct Resident {
        Body<D> body;
        Index leaf;
    };

    struct Escape {
        Body<D> body;    // At first exit.
        double elapsed;  // From the start of this drift.
    };

    struct Report {
        std::vector<Escape> escaped;
        std::size_t migrated = 0, packets = 0, words = 0;
    };

private:
    using Buckets = std::vector<std::vector<Resident>>;
    double radius_;
    int radial_;
    forest::Connectivity<D> mesh_;
    std::vector<Root<D>> roots_;
    std::vector<Leaf> leaves_;
    std::vector<Index> owners_;
    std::optional<Locator<D>> locator_;
    Buckets buckets_;

    static void validateOwners(std::size_t count, std::span<Index const> owners, Index sites) {
        if (!sites || owners.size() != count ||
            std::any_of(owners.begin(), owners.end(), [sites](Index i) { return i >= sites; }))
            throw std::invalid_argument("Invalid mapped particle partition");
    }

    static Index locate(Locator<D> const &locator, Point<D> const &x) {
        auto const hit = locator.locate(x);
        if (!hit) throw std::invalid_argument("Unlocated mapped particle");
        return hit->leaf;
    }

    // A filled ball or an infinite periodic tube is convex in the covering space.
    // Only endpoints near or beyond its surface need the quadratic. Evaluate
    // the outgoing root without subtracting two nearly equal positive numbers.
    std::optional<double> exitTime(Body<D> const &p, Point<D> const &end, double dt) const {
        double r2 = 0;
        for (int i = 0; i < radial_; ++i) r2 += end[i] * end[i];
        if (r2 < radius_ * radius_ * (1 - geometry_detail::tolerance)) return {};
        long double a = 0, b = 0, c = static_cast<long double>(radius_) * radius_;
        for (int i = 0; i < radial_; ++i) {
            long double const v = p.velocity[i], x = p.x[i];
            a += v * v;
            b += v * x;
            c -= x * x;
        }
        if (a == 0) return {};
        c = std::max(0.L, c);
        long double const s = std::sqrt(b * b + a * c);
        long double const t = b > 0 ? c / (s + b) : (s - b) / a;
        // Keep an endpoint tie only if the mapped leaf also admits it.
        // A thin wedge can resolve a smaller gap than the time tolerance.
        if (t >= dt || (t >= dt * (1.L - geometry_detail::tolerance) && locator_->locate(end)))
            return {};
        return static_cast<double>(t);
    }

    static Point<D> drift(Body<D> const &p, double dt) {
        Point<D> x;
        for (int d = 0; d < D; ++d) x[d] = std::fma(dt, p.velocity[d], p.x[d]);
        return x;
    }

    // Only the physical record travels. As in the Cartesian particle exchange,
    // encode sorted IDs by pairs and reconstruct the destination leaf on receipt.
    struct Packet {
        Ids ids;
        std::vector<double> data;

        void append(Body<D> const &p) {
            ids.append(data, p.id);
            data.insert(data.end(), p.x.begin(), p.x.end());
            data.insert(data.end(), p.velocity.begin(), p.velocity.end());
            data.push_back(p.mass);
        }

        void deliver(Index dest, Locator<D> const &locator, std::span<Index const> owners,
            std::vector<Resident> &out) {
            std::span<double const> rows(data);
            Ids::visit(rows, 2 * D + 1, [&](std::size_t id, auto row) {
                Body<D> p{id, {}, {}, row.back()};
                std::copy_n(row.begin(), D, p.x.begin());
                std::copy_n(row.begin() + D, D, p.velocity.begin());
                auto const leaf = locate(locator, p.x);
                if (owners[leaf] != dest) throw std::runtime_error("Misrouted mapped particle");
                out.push_back({p, leaf});
            });
            ids = {};
            data.clear();
        }
    };

    // One generation per synchronous call. Keep the original buckets intact
    // until every destination has accepted its complete stream.
    Report route(Locator<D> const &locator, std::span<Index const> owners, Index sites, double dt) {
        Buckets next(sites);
        std::vector<Packet> outgoing(sites);
        std::vector<Index> active;
        Report report;
        for (Index src = 0; src < buckets_.size(); ++src) {
            for (auto const &old : buckets_[src]) {
                auto p = old.body;
                if (dt > 0) {
                    p.x = drift(old.body, dt);
                    if (auto const t = exitTime(old.body, p.x, dt)) {
                        p.x = drift(old.body, *t);
                        locator.wrap(p.x);
                        if constexpr (D == 3)
                            if (!std::isfinite(p.x[2]))
                                throw std::invalid_argument("Unrepresentable axial exit");
                        report.escaped.push_back({p, *t});
                        continue;
                    }
                    locator.wrap(p.x);
                }
                auto const leaf = locate(locator, p.x);
                Index const dest = owners[leaf];
                if (dest == src) {
                    next[dest].push_back({p, leaf});
                } else {
                    auto &packet = outgoing[dest];
                    if (packet.data.empty()) active.push_back(dest);
                    packet.append(p);
                    ++report.migrated;
                }
            }
            for (auto dest : active) {
                auto &packet = outgoing[dest];
                ++report.packets;
                report.words += packet.data.size();
                packet.deliver(dest, locator, owners, next[dest]);
            }
            active.clear();
        }
        auto const byId = [](auto const &a, auto const &b) { return a.body.id < b.body.id; };
        if (report.migrated)
            for (auto &bucket : next)
                if (!std::is_sorted(bucket.begin(), bucket.end(), byId))
                    std::sort(bucket.begin(), bucket.end(), byId);
        std::sort(report.escaped.begin(), report.escaped.end(), byId);
        buckets_.swap(next);
        return report;
    }

public:
    // Without z, use a disk (2D) or ball (3D). With z, extrude a disk
    // periodically in 3D. Restore from ID-ordered live records on any partition.
    Ballistic(double core, double radius, std::vector<Leaf> leaves, std::vector<Index> owners,
        Index sites, std::span<Body<D> const> live,
        std::optional<std::array<double, 2>> z = {})
      : radius_(radius)
      , radial_(z ? 2 : D)
      , mesh_(forest::coreWedges<D>(radial_))
      , leaves_(std::move(leaves))
      , owners_(std::move(owners)) {
        validateOwners(leaves_.size(), owners_, sites);
        roots_.reserve(mesh_.roots());
        for (RootId r = 0; r < mesh_.roots(); ++r) {
            if constexpr (D == 2) {
                if (z) throw std::invalid_argument("Axial period requires 3D");
                roots_.push_back(Root<2>::disk(r, core, radius));
            } else if (z) {
                auto const [lo, hi] = *z;
                roots_.push_back(Root<3>::cylinder(r, core, radius, lo, hi));
                mesh_.periodic({r, 4}, {r, 5}, {0, 0, hi - lo});
            } else {
                roots_.push_back(Root<3>::ball(r, core, radius));
            }
        }
        forest::plan(mesh_, leaves_, [](auto const &) {}, [](auto, auto) {});
        locator_.emplace(mesh_, roots_, leaves_);
        buckets_.resize(sites);
        for (std::size_t i = 0; i < live.size(); ++i) {
            auto p = live[i];
            if ((i && live[i - 1].id >= p.id) || p.id >= (std::size_t{1} << 53) ||
                !(p.mass > 0 && std::isfinite(p.mass)) ||
                !std::all_of(p.velocity.begin(), p.velocity.end(),
                    [](double v) { return std::isfinite(v); }))
                throw std::invalid_argument("Invalid mapped particle record or ID order");
            locator_->wrap(p.x);
            auto const leaf = locate(*locator_, p.x);
            buckets_[owners_[leaf]].push_back({p, leaf});
        }
    }

    // The locator borrows the two vectors. A deep copy would need a new index.
    Ballistic(Ballistic const &) = delete;
    Ballistic &operator=(Ballistic const &) = delete;
    Ballistic(Ballistic &&) noexcept = default;
    Ballistic &operator=(Ballistic &&) noexcept = default;

    auto const &leaves() const { return leaves_; }
    auto const &owners() const { return owners_; }
    auto const &buckets() const { return buckets_; }

    [[nodiscard]] Report advance(double dt) {
        if (!(dt > 0 && std::isfinite(dt))) throw std::invalid_argument("Invalid ballistic timestep");
        return route(*locator_, owners_, buckets_.size(), dt);
    }

    // assign receives the complete balanced candidate layout in Morton order.
    [[nodiscard]] Report adapt(std::span<adaptivity::Tag const> tags, Index sites, auto const &assign) {
        auto leaves = adaptivity::adapt<D>(mesh_, leaves_, tags);
        std::vector<Index> owners = assign(std::span<Leaf const>(leaves));
        validateOwners(leaves.size(), owners, sites);
        Locator<D> locator(mesh_, roots_, leaves);
        auto report = route(locator, owners, sites, 0);
        leaves_.swap(leaves);
        owners_.swap(owners);
        locator_ = std::move(locator);
        return report;
    }
};

}    // namespace coord::particle
