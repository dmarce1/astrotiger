// Particle queries travel with gas projection data, directly from the
// current patch owner to the one or two overlapping Poisson slabs.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <ranges>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_field_work.hpp"
#include "amr_particles.hpp"
#include "amr_poisson.hpp"

namespace amr::distributed {

class SlabParticles {
    using Vector = dark_matter::Vector;
    using Views = std::vector<std::span<double const>>;

    PeriodicPoisson const &field_;
    int const n_;
    double const length_;
    dark_matter::detail::Cloud const cloud_;
    size_t const me_ = rank();

    // A cloud is evaluated at the right plane, with the left plane
    // available as a ghost when the stencil crosses a slab boundary.
    int left(Vector const &x) const {
        return int(std::floor(x[0] * cloud_.inverseSpacing - 0.5)) & (n_ - 1);
    }

    static void visit(Views const &queries, auto const &apply) {
        for (size_t peer = 0; peer < queries.size(); ++peer) {
            auto in = queries[peer];
            while (!in.empty()) {
                // A negative tag is an old-position midpoint query only.
                size_t const size = in[0] < 0 ? 4 : 5;
                if (in.size() < size) {
                    throw std::runtime_error("Truncated cloud query");
                }
                apply(peer, Vector{in[1], in[2], in[3]}, in.first(size));
                in = in.subspan(size);
            }
        }
    }

public:
    SlabParticles(PeriodicPoisson const &field, int width, double length)
      : field_(field), n_(width), length_(length), cloud_(width, length) {}

    size_t sampleOwner(Vector const &x) const {
        return field_.owner(left(x) + 1);
    }

    size_t pack(size_t id, dark_matter::Particle const &body, GravityBuffers &out) const {
        auto const &x = body.position;
        int const i = left(x);
        auto const a = field_.owner(i), b = field_.owner(i + 1);
        auto const send = [&](size_t peer) {
            auto &v = out[peer];
            v.insert(v.end(), {double(id), x[0], x[1], x[2], body.mass});
        };
        send(b);
        if (a != b) {
            send(a);
        }
        return b;
    }

    void pack(ParticleBatch const &batch, GravityBuffers &out) const {
        size_t index = 0;
        for (auto const &[id, body] : batch.bodies()) {
            pack(id, body, out);
            if (!batch.previous().empty()) {
                auto const &old = batch.previous()[index++];
                auto &v = out[field_.owner(left(old) + 1)];
                v.insert(v.end(), {-1., old[0], old[1], old[2]});
            }
        }
    }

    double deposit(Views const &queries, std::span<double> rho) const {
        // Interleave the ID-ordered owner streams without duplicating their
        // particle records. Each grid cell sees the serial summation order.
        std::vector<double const *> order;
        visit(queries, [&](size_t, Vector const &, auto v) {
            if (v[0] >= 0) {
                order.push_back(v.data());
            }
        });
        auto const byId = [](auto a, auto b) { return *a < *b; };
        if (!std::is_sorted(order.begin(), order.end(), byId)) {
            std::sort(order.begin(), order.end(), byId);
        }
        struct Source { Vector position; double mass; };
        auto const points = order | std::views::transform([](auto p) {
            return Source{{p[1], p[2], p[3]}, p[4]};
        });
        return dark_matter::detail::depositPlanes(points, rho, n_, length_,
            field_.firstPlane(), field_.planeCount());
    }

    void sample(Views const &queries, gravity_work::FieldWork const &work, bool step,
        GravityBuffers &out, Result &traffic) const {
        // The normal derivative alone needs a point beyond the ghost.
        // Send the four left contributions already accumulated in serial
        // order. Both owners visit the same (source, ID) subsequence.
        GravityBuffers prefixes(out.size());
        visit(queries, [&](size_t, Vector const &x, auto v) {
            if (v[0] < 0) {
                return;
            }
            int const a = left(x);
            auto const right = field_.owner(a + 1);
            if (right != me_) {
                double gx = 0;
                cloud_.visit(x, [&](int i, int j, int k, double weight) {
                    if (i == a) {
                        gx += weight * field_.acceleration(i, j, k)[0];
                    }
                });
                prefixes[right].push_back(gx);
            }
        });
        auto const received = exchangeGravity(std::move(prefixes), traffic);
        auto prefix = std::span<double const>(received[field_.owner(field_.firstPlane() - 1)]);
        double const scale = 0.5 / (length_ / n_);
        visit(queries, [&](size_t peer, Vector const &x, auto v) {
            int const a = left(x);
            if (field_.owner(a + 1) != me_) {
                return;
            }
            bool const old = v[0] < 0;
            bool const split = field_.owner(a) != me_;
            Vector g{};
            if (!old && split) {
                if (prefix.empty()) {
                    throw std::runtime_error("Missing split cloud contribution");
                }
                g[0] = prefix.front();
                prefix = prefix.subspan(1);
            }
            double phi = 0, mid = 0;
            cloud_.visit(x, [&](int i, int j, int k, double weight) {
                double const value = field_.potential(i, j, k);
                if (step) {
                    mid += weight * (work.previous(n_, i, j, k) + value);
                }
                if (old) {
                    return;
                }
                phi += weight * value;
                if (split && i == a) {
                    double const gy = (field_.potential(i, j - 1, k) - field_.potential(i, j + 1, k)) * scale;
                    double const gz = (field_.potential(i, j, k - 1) - field_.potential(i, j, k + 1)) * scale;
                    g[1] += weight * gy;
                    g[2] += weight * gz;
                } else {
                    auto const force = field_.acceleration(i, j, k);
                    for (int d = 0; d < 3; ++d) {
                        g[d] += weight * force[d];
                    }
                }
            });
            auto &reply = out[peer];
            if (!old) {
                reply.insert(reply.end(), {g[0], g[1], g[2], phi});
            }
            if (step) {
                reply.push_back(0.5 * mid);
            }
        });
        if (!prefix.empty()) {
            throw std::runtime_error("Unexpected split cloud contribution");
        }
    }

    void unpack(ParticleBatch &batch, Views &replies, std::span<double> force, auto const &mesh,
        Result &traffic, auto const &add) const {
        auto const read = [&](Vector const &x, size_t count) {
            auto &in = replies[field_.owner(left(x) + 1)];
            if (in.size() < count) {
                throw std::runtime_error("Incomplete cloud response");
            }
            auto const values = in.first(count);
            in = in.subspan(count);
            return values;
        };
        bool const step = !batch.previous().empty();
        std::vector<double> phi(batch.size()), drift(batch.previous().size());
        for (size_t i = 0; i < batch.size(); ++i) {
            auto const &body = batch.bodies()[i].particle;
            auto const v = read(body.position, step ? 5 : 4);
            std::copy_n(v.data(), 3, force.data() + 3 * i);
            phi[i] = v[3];
            if (step) {
                auto const old = read(batch.previous()[i], 1);
                drift[i] = 0.5 * body.mass * (old[0] - v[4]);
            }
        }
        batch.reduce(mesh, force, phi, drift, traffic, add);
    }
};

}    // namespace amr::distributed
