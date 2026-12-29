// One synchronized pressureless FV step on balanced periodic leaves.
// No gas transport, subcycling, or regridding here.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_dust_links.hpp"
#include "amr_dust_mesh.hpp"
#include "amr_dust_order.hpp"
#include "amr_exchange.hpp"

namespace dust {

struct TransportTraffic : Traffic {
    std::size_t remoteFaces = 0, remoteSubfaces = 0;
};

class LeafTransport {
    using Point = amr::PointD<3>;
    using Cell = std::pair<int, int>;

    // One incidence per local side. For an off-site neighbor slot is
    // the row of its unique halo state, otherwise the patch-local index.
    struct Face {
        std::int64_t order;
        std::size_t slot;
        int index, patch, axis;
        bool incoming;
    };
    struct Route {
        std::vector<Cell> send;
        std::size_t receive = 0;
    };

    LeafMesh &mesh_;
    int const ratio_ = amr::refinementRatio();
    std::vector<std::vector<Face>> boundary_;
    std::vector<Route> routes_;
    std::vector<std::vector<State>> next_;
    TransportTraffic counts_;

    // Map only the faces of owned patches. A touching fine cell has
    // exactly one adjacent coarse cell. From the coarse side enumerate
    // the r^2 touching children, possibly in different neighbor patches.
    void neighbors(int level, Point x, int axis, bool incoming, auto const &visit) const {
        auto const locate = [&](int l, Point const &point) {
            return mesh_.spatialIndex().locate(mesh_.layout(), l, point);
        };
        auto const append = [&](int p, Point const &point) {
            visit(p, int(mesh_.region(p).box.flatten(point)));
        };
        int const p = locate(level, x);
        int const delta = mesh_.region(p).level - level;
        if (delta == 0) return append(p, x);
        if (delta == -1) return append(p, amr::parent(x));
        if (delta != 1) throw std::invalid_argument("Unbalanced dust transport interface");
        int const lower = amr::refinementPower(axis);
        for (int h = 0; h < amr::refinementPower(2); ++h) {
            int const id = h % lower + lower * (ratio_ * (h / lower) + (incoming ? ratio_ - 1 : 0));
            auto const y = amr::childPoint(x, id);
            int const q = locate(level + 1, y);
            if (mesh_.region(q).level != level + 1)
                throw std::invalid_argument("Nonuniform dust face refinement");
            append(q, y);
        }
    }

    void plan(int p, std::vector<std::vector<Cell>> &receive) {
        auto const &[level, box] = mesh_.region(p);
        int const n = mesh_.baseWidth() * amr::refinementPower(level);
        auto const stride = box.strides();
        auto &faces = boundary_[p];
        for (int d = 0; d < 3; ++d) {
            for (bool incoming : {true, false}) {
                int const edge = incoming ? box.lowerBound(d) : box.upperBound(d) - 1;
                forEach(box.slice(d, edge), [&](Point x) {
                    int const i = int(box.flatten(x));
                    // Interleave boundary transfers with the row-major
                    // interior sweep. Incoming at x[d]=0 comes from n-1,
                    // after outgoing transfers, in reverse axis order.
                    std::int64_t order = 3LL * i + d;
                    if (incoming) {
                        if (edge) order -= 3LL * std::int64_t(stride[d]);
                        else order = 3LL * (std::int64_t(box.volume()) + i) + 2 - d;
                        x[d] = edge ? edge - 1 : n - 1;
                    } else x[d] = edge + 1 == n ? 0 : edge + 1;
                    neighbors(level, x, d, incoming, [&](int q, int j) {
                        faces.push_back({order, std::size_t(j), i, q, d, incoming});
                        if (mesh_.owns(q)) return;
                        auto const site = mesh_.owner(q);
                        routes_[site].send.emplace_back(p, i);
                        receive[site].emplace_back(q, j);
                        // Count each remote face only at its left cell.
                        if (!incoming) {
                            ++counts_.remoteFaces;
                            counts_.remoteSubfaces += level != mesh_.region(q).level;
                        }
                    });
                });
            }
        }
        std::stable_sort(faces.begin(), faces.end(),
            [](Face const &a, Face const &b) { return a.order < b.order; });
    }

    static void add(State &u, State const &flux, double weight) {
        u.rho += weight * flux.rho;
        u.thermal += weight * flux.thermal;
        for (int d = 0; d < 3; ++d) u.momentum[d] += weight * flux.momentum[d];
    }

    void update(int p, double dt, std::vector<Links::Peer> const &peers,
        grain_order::Slots const &slots) {
        auto const &[level, box] = mesh_.region(p);
        auto const u = mesh_.state(p);
        auto &v = next_[p];
        v.assign(u.size(), {});
        auto const stride = box.strides();
        int const n = mesh_.baseWidth() * amr::refinementPower(level);
        double const volumeRatio = 1. / (double(ratio_) * ratio_ * ratio_);
        auto const bins = mesh_.bins();
        auto const apply = [&](Face const &face) {
            auto const site = mesh_.owner(face.patch);
            auto const offset = face.slot * bins;
            auto const *halo = mesh_.owns(face.patch) ? nullptr : &peers[site];
            // Use the same oriented fine-volume transfer on both sides.
            // A coarse update sums the subfaces in child order.
            bool const coarse = mesh_.region(face.patch).level > level;
            double const weight = coarse ? volumeRatio : 1.;
            for (std::size_t k = 0; k < bins; ++k) {
                auto const other = halo ? halo->state(offset + k) :
                                          mesh_.state(face.patch)[offset + k];
                auto const i = face.index * bins + (halo ? slots[k] : k);
                auto const &local = u[i];
                auto const flux = transport_detail::transfer(face.incoming ? other : local,
                    face.incoming ? local : other, face.axis, dt, coarse ? n * ratio_ : n);
                add(v[i], flux, face.incoming ? weight : -weight);
            }
        };
        auto const &faces = boundary_[p];
        auto face = faces.begin();
        forEach(box, [&](Point const &x) {
            auto const i = box.flatten(x);
            for (int d = 0; d < 3; ++d) {
                while (face != faces.end() && face->order <= 3LL * std::int64_t(i) + d) apply(*face++);
                if (x[d] + 1 == box.upperBound(d)) continue;
                auto const j = i + stride[d];
                for (std::size_t k = 0; k < bins; ++k) {
                    auto const left = i * bins + k, right = j * bins + k;
                    auto const f = transport_detail::transfer(u[left], u[right], d, dt, n);
                    add(v[left], f, -1.);
                    add(v[right], f, 1.);
                }
            }
        });
        while (face != faces.end()) apply(*face++);
        for (std::size_t i = 0; i < u.size(); ++i) {
            add(v[i], u[i], 1.);
            validate(v[i]);
        }
    }

public:
    explicit LeafTransport(LeafMesh &mesh)
      : mesh_(mesh), boundary_(mesh.size()), routes_(amr::distributed::sites()), next_(mesh.size()) {
        std::vector<std::vector<Cell>> receive(routes_.size());
        for (std::size_t p = 0; p < mesh.size(); ++p)
            if (mesh.owns(p)) plan(int(p), receive);
        auto const compact = [](std::vector<Cell> &cells) {
            std::sort(cells.begin(), cells.end());
            cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        };
        for (std::size_t site = 0; site < routes_.size(); ++site) {
            compact(routes_[site].send);
            compact(receive[site]);
            routes_[site].receive = receive[site].size();
        }
        for (auto &faces : boundary_)
            for (auto &face : faces) {
                if (mesh.owns(face.patch)) continue;
                auto const &rows = receive[mesh.owner(face.patch)];
                auto const row = std::lower_bound(rows.begin(), rows.end(), Cell{face.patch, int(face.slot)});
                face.slot = row - rows.begin();
            }
    }

    TransportTraffic step(Links const &links, double dt) {
        Links::checkInterval(dt);
        if (!dt) return {};
        return transport(links, dt, false, {});
    }

private:
    friend class CoupledStep;

    // The coupled clock reduces the minimum of these owner limits
    // before gas transport. An idle owner imposes no restriction.
    double localLimit() const {
        if (amr::refinementRatio() != ratio_)
            throw std::invalid_argument("Stale dust transport ratio");
        double limit = std::numeric_limits<double>::infinity();
        for (std::size_t p = 0; p < mesh_.size(); ++p) {
            if (!mesh_.owns(p)) continue;
            int const n = mesh_.baseWidth() * amr::refinementPower(mesh_.region(p).level);
            double speed = 0;
            for (auto const &u : mesh_.state(p)) speed = std::max(speed, transport_detail::speed(u));
            if (speed) limit = std::min(limit, (.5 / n) / speed);
        }
        return limit;
    }

    void undo() noexcept { mesh_.states_.swap(next_); }

    TransportTraffic transport(Links const &links, double dt, bool checkedCfl,
        grain_order::Slots const &slots) {
        std::vector<Links::Peer> peers;
        Links::checked([&] {
            if (!checkedCfl && dt > localLimit())
                throw std::invalid_argument("Dust transport exceeds the CFL limit");
            peers.resize(routes_.size());
            for (std::size_t site = 0; site < routes_.size(); ++site) {
                auto &peer = peers[site];
                auto const words = 4 * mesh_.bins();
                peer.expected = words * routes_[site].receive;
                peer.data.reserve(words * routes_[site].send.size());
                for (auto const &[p, i] : routes_[site].send) {
                    auto const cell = mesh_.cell(p, i);
                    for (std::size_t k = 0; k < cell.size(); ++k) peer.appendState(cell[slots[k]]);
                }
            }
        }, mesh_.bins());
        auto traffic = counts_;
        Links::checked([&] {
            links.exchange(peers, 2, traffic, true);
            for (std::size_t p = 0; p < mesh_.size(); ++p)
                if (mesh_.owns(p)) update(int(p), dt, peers, slots);
        });
        mesh_.states_.swap(next_);
        return traffic;
    }
};

}    // namespace dust
