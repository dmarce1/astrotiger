// Particle queries travel with gas projection data, directly from the
// current patch owner to the one or two overlapping Poisson slabs.
// P3M extends the same packets to nearby target slabs.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <ranges>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_apex.hpp"
#include "amr_field_work.hpp"
#include "amr_particles.hpp"
#include "amr_poisson.hpp"
#include "amr_wide.hpp"
#ifdef OCTOII_CUDA
#include "amr_gpu_vote.hpp"
#include "cuda_slab_particles.hpp"
#endif
#include "dark_matter_p3m.hpp"

namespace amr::distributed {

class SlabParticles {
    using Vector = dark_matter::Vector;
    using Views = std::vector<std::span<double const>>;

    PeriodicPoisson const &field_;
    int const n_;
    double const length_;
    dark_matter::detail::Cloud const cloud_;
    size_t const me_ = rank();
    bool const orderedBlocks_;
    int const pairRadius_;

    // A cloud is evaluated at the right plane, with the left plane
    // available as a ghost when the stencil crosses a slab boundary.
    int left(Vector const &x) const {
        // Round the product before subtracting one half, as in the
        // device stencil. Ownership and support must agree at a seam.
        double const u = x[0] * cloud_.inverseSpacing;
        return int(std::floor(u - 0.5)) & (n_ - 1);
    }

    void visit(Views const &queries, auto const &apply) const {
        for (size_t peer = 0; peer < queries.size(); ++peer) {
            auto in = queries[peer];
            while (!in.empty()) {
                // A negative tag is an old-position midpoint query only.
                bool const old = !orderedBlocks_ && in[0] < 0;
                size_t const size = orderedBlocks_ || old ? 4 : 5;
                if (in.size() < size) {
                    throw std::runtime_error("Truncated cloud query");
                }
                auto const x = in.subspan(orderedBlocks_ ? 0 : 1);
                apply(peer, Vector{x[0], x[1], x[2]}, in.first(size), old);
                in = in.subspan(size);
            }
        }
    }

#ifdef OCTOII_CUDA
    astro_cuda::slab::Domain domain() const {
        return {n_, field_.firstPlane(), field_.planeCount(), length_};
    }

    void sampleDevice(Views const &queries, gravity_work::FieldWork const &work, bool step,
        GravityBuffers &out, Result &traffic) const {
        using Query = astro_cuda::slab::Query;
        std::vector<Query> normals, local;
        std::vector<size_t> sizes;
        size_t count = 0, split = 0;
        GravityBuffers prefixes;
        gravity_work::ownerPhase([&] {
            sizes.resize(out.size());
            prefixes.resize(out.size());
            visit(queries, [&](size_t peer, Vector const &x, auto, bool old) {
                int const i = left(x);
                if (field_.owner(i + 1) != me_) {
                    if (!old) normals.push_back({{x[0], x[1], x[2]}, 0, -1});
                    return;
                }
                size_t const width = old ? 1 : 4 + int(step);
                if (count > std::numeric_limits<int>::max() - width)
                    throw std::length_error("Too many CUDA slab cloud samples");
                int const offset = old ? -1 - int(count) : int(count);
                int const prefix = !old && field_.owner(i) != me_ ? int(split++) : -1;
                local.push_back({{x[0], x[1], x[2]}, offset, prefix});
                count += width;
                sizes[peer] += width;
            });

            // A crossing cloud's left owner contributes only gx. All such
            // prefixes go to the next slab, in (requester, ID) packet order.
            if (!normals.empty()) {
                auto &v = prefixes[field_.owner(field_.firstPlane() + field_.planeCount())];
                v.resize(normals.size());
                astro_cuda::slab::prefixes(domain(), field_.deviceSlab(), normals.data(),
                    normals.size(), v.data());
            }
            return 0;
        });
        auto const received = exchangeGravity(std::move(prefixes), traffic);
        auto const &prefix = received[field_.owner(field_.firstPlane() - 1)];
        if (split != prefix.size())
            throw std::runtime_error("Incorrect split cloud contribution count");
        if (local.empty()) return;

        auto const previous = work.previousSlab();
        size_t const planes = field_.planeCount();
        if (step && previous.size() != (planes + (planes < size_t(n_))) * n_ * n_)
            throw std::runtime_error("Incorrect previous cloud slab size");
        std::vector<double> values(count);
        astro_cuda::slab::sample(domain(), field_.deviceSlab(), step ? previous.data() : nullptr,
            local.data(), local.size(), prefix.data(), split, values.data(), values.size());
        auto next = values.begin();
        for (size_t peer = 0; peer < sizes.size(); ++peer) {
            auto const end = next + sizes[peer];
            out[peer].insert(out[peer].end(), next, end);
            next = end;
        }
    }
#endif

public:
    SlabParticles(PeriodicPoisson const &field, int width, double length, bool orderedBlocks = false,
        int pairRadius = 0)
      : field_(field), n_(width), length_(length), cloud_(width, length)
      , orderedBlocks_(orderedBlocks), pairRadius_(std::min(pairRadius, width / 2)) {
        if (pairRadius < 0 || (pairRadius && field.device()))
            throw std::invalid_argument("P3M particle halos require CPU slabs and a nonnegative radius");
    }

    size_t sampleOwner(Vector const &x) const {
        return field_.owner(left(x) + 1);
    }

    size_t pack(size_t id, dark_matter::Particle const &body, GravityBuffers &out) const {
        auto const &x = body.position;
        int const i = left(x);
        auto const b = field_.owner(i + 1);
        auto const send = [&](size_t peer) {
            auto &v = out[peer];
            if (!orderedBlocks_) v.push_back(double(id));
            v.insert(v.end(), {x[0], x[1], x[2], body.mass});
        };
        if (pairRadius_) {
            // Targets are sampled on the right CIC plane. A source within
            // R cells can differ by at most R right planes for integer R.
            // Each owner has one contiguous slab, so only the first owner
            // can recur after crossing the seam. Visit at most one period.
            int const first = i + 1 - pairRadius_;
            int const last = first + std::min(n_ - 1, 2 * pairRadius_);
            auto const start = field_.owner(first);
            auto previous = start;
            send(start);
            for (int plane = first + 1; plane <= last; ++plane) {
                auto const peer = field_.owner(plane);
                if (peer != previous && peer != start)
                    send(peer);
                previous = peer;
            }
        } else {
            send(b);
            auto const a = field_.owner(i);
            if (a != b)
                send(a);
        }
        return b;
    }

    void pack(ParticleBatch const &batch, GravityBuffers &out) const {
        OCTOII_APEX_PHASE(packTime, "particles.pack");
        size_t index = 0;
        for (auto const &[id, body] : batch.bodies()) {
            pack(id, body, out);
            if (!batch.previous().empty()) {
                auto const &old = batch.previous()[index++];
                auto &v = out[field_.owner(left(old) + 1)];
                // A migrant's previous right-plane owner can reconstruct
                // the ID order of its old corrections from the tag alone.
                double const tag = pairRadius_ ? -1. - double(id) : -1.;
                v.insert(v.end(), {tag, old[0], old[1], old[2]});
            }
        }
    }

    double deposit(Views const &queries, std::span<double> rho) const {
        OCTOII_APEX_PHASE(depositTime, "particles.deposit");
        struct Source { Vector position; double mass; };
        // Standalone blocks never migrate. Peer and row order already
        // provide the serial ID order, even when a cloud straddles slabs.
        if (orderedBlocks_) {
            double peak = 0;
            for (auto const packet : queries) {
                if (packet.empty()) continue;
                if (packet.size() % 4) throw std::runtime_error("Truncated ordered cloud");
                auto const points = std::views::iota(size_t{}, packet.size() / 4) |
                    std::views::transform([packet](size_t i) {
                        auto const p = packet.data() + 4 * i;
                        return Source{{p[0], p[1], p[2]}, p[3]};
                    });
                peak = std::max(peak, dark_matter::detail::depositPlanes(points, rho, n_, length_,
                    field_.firstPlane(), field_.planeCount()));
            }
            return peak;
        }
        // Interleave the ID-ordered owner streams without duplicating their
        // particle records. Each grid cell sees the serial summation order.
        std::vector<double const *> order;
        visit(queries, [&](size_t, Vector const &, auto v, bool old) {
            if (!old) {
                order.push_back(v.data());
            }
        });
        auto const byId = [](auto a, auto b) { return *a < *b; };
        if (!std::is_sorted(order.begin(), order.end(), byId)) {
            std::sort(order.begin(), order.end(), byId);
        }
#ifdef OCTOII_CUDA
        if (field_.device())
            return astro_cuda::slab::deposit(domain(), order.data(), order.size(), rho.data());
#endif
        auto const points = order | std::views::transform([](auto p) {
            return Source{{p[1], p[2], p[3]}, p[4]};
        });
        return dark_matter::detail::depositPlanes(points, rho, n_, length_,
            field_.firstPlane(), field_.planeCount());
    }

    void sample(Views const &queries, gravity_work::FieldWork const &work, bool step,
        GravityBuffers &out, Result &traffic) const {
        OCTOII_APEX_PHASE(sampleTime, "particles.sample");
#ifdef OCTOII_CUDA
        if (field_.device()) {
            sampleDevice(queries, work, step, out, traffic);
            return;
        }
#endif
        if (field_.wideGather()) [[unlikely]]
            sampleHost<long double>(queries, work, step, out, traffic);
        else
            sampleHost<double>(queries, work, step, out, traffic);
    }

    struct MixedField {
        GravityBuffers replies;
        std::vector<double> left, phi;
    };

    // The first solve contains the difference of the two mesh responses
    // to particles alone. Complete it with the direct particle force on
    // the same right-plane owners that will return the shared field.
    void mixedCorrection(Views const &queries, MixedField &field, Result &traffic,
        double constant, gravity::Method method = gravity::Method::p3m) const {
        if (orderedBlocks_ || pairRadius_ < std::min(gravity::p3m::radius, n_ / 2))
            throw std::logic_error("Mixed P3M requires tagged queries and a complete pair halo");
        auto &correction = field.replies;
        correction.resize(queries.size());
        // On split clouds the left slab need only send the sum of the
        // two normal derivatives. Hold the first until the shared solve.
        // Preserve the wide path if the first field cannot be narrowed.
        if (field_.wideGather()) [[unlikely]]
            sampleHost<long double>(queries, {}, false, correction, traffic);
        else
            sampleHost<double>(queries, {}, false, correction, traffic, {}, &field.left);
        if (std::ranges::all_of(correction, [](auto const &v) { return v.empty(); })) return;
        struct Row { double const *query; double *result; };
        std::vector<Row> rows;
        size_t words = 0;
        for (auto packet : queries) words += packet.size();
        rows.reserve(words / 5);
        std::vector<size_t> offset(queries.size());
        visit(queries, [&](size_t peer, Vector const &x, auto q, bool old) {
            if (old) return;
            auto &row = rows.emplace_back(q.data(), nullptr);
            if (sampleOwner(x) == me_) {
                auto &i = offset[peer];
                if (i + 4 > correction[peer].size())
                    throw std::runtime_error("Missing mixed P3M correction");
                row.result = correction[peer].data() + i;
                i += 4;
            }
        });
        // A pair on opposite slabs must be oriented identically on both
        // owners, independent of the current patch ownership of either ID.
        auto const byId = [](Row a, Row b) { return *a.query < *b.query; };
        if (!std::is_sorted(rows.begin(), rows.end(), byId))
            std::sort(rows.begin(), rows.end(), byId);
        dark_matter::detail::addPairs(rows.size(), n_, length_, constant, [&](size_t i) {
            auto const [q, result] = rows[i];
            return dark_matter::detail::PairPoint{{q[1], q[2], q[3]}, q[4], result};
        }, [](auto const &target, double phi) { target.force[3] += phi; }, method);
        // The pair pass already sorted the current targets by ID.
        size_t targets = 0;
        for (auto const &v : correction) targets += v.size() / 4;
        field.phi.reserve(targets);
        for (auto const &row : rows)
            if (row.result) field.phi.push_back(row.result[3]);
    }

    // Each endpoint's correction contributes m phi / 2 to the binding.
    // Adding half its potential to that endpoint's midpoint sample lets
    // unpack() share the binding drop equally between the two drift cells.
    void sampleMixed(Views const &queries, gravity_work::FieldWork const &work, bool step,
        GravityBuffers &out, Result &traffic, MixedField &field,
        std::vector<double> &previous) const {
        OCTOII_APEX_PHASE(sampleTime, "particles.sample");
        auto const &correction = field.replies;
        struct Cursor { size_t reply = 0, delta = 0; };
        std::vector<Cursor> offsets(out.size());
        for (size_t peer = 0; peer < out.size(); ++peer)
            offsets[peer].reply = out[peer].size();    // Skip the gas prefix.
        if (field_.wideGather()) [[unlikely]]
            sampleHost<long double>(queries, work, step, out, traffic, field.left);
        else
            sampleHost<double>(queries, work, step, out, traffic, field.left);
        struct Old { double id; double *mid; };
        std::vector<Old> old;
        if (step) old.reserve(previous.size());
        visit(queries, [&](size_t peer, Vector const &x, auto q, bool before) {
            if (sampleOwner(x) != me_) return;
            auto &[reply, delta] = offsets[peer];
            if (before) {
                if (!step || reply >= out[peer].size())
                    throw std::runtime_error("Missing mixed P3M drift sample");
                old.push_back({-1. - q[0], out[peer].data() + reply++});
                return;
            }
            if (reply + 4 + step > out[peer].size() || delta + 4 > correction[peer].size())
                throw std::runtime_error("Truncated mixed P3M reply");
            auto const *adjust = correction[peer].data() + delta;
            for (int d = 0; d < 4; ++d)
                out[peer][reply++] += adjust[d];
            delta += 4;
            if (step) out[peer][reply++] += 0.5 * adjust[3];
        });
        for (size_t peer = 0; peer < out.size(); ++peer)
            if (offsets[peer].reply != out[peer].size() ||
                offsets[peer].delta != correction[peer].size())
                throw std::runtime_error("Unexpected mixed P3M reply");
        // Old and current IDs may leave different slabs entirely. Each
        // old query returns to its previous sampler even after migration.
        if (step) {
            if (old.size() != previous.size())
                throw std::runtime_error("Incomplete mixed P3M drift history");
            auto const byId = [](Old a, Old b) { return a.id < b.id; };
            if (!std::is_sorted(old.begin(), old.end(), byId))
                std::sort(old.begin(), old.end(), byId);
            for (size_t i = 0; i < old.size(); ++i)
                *old[i].mid += 0.5 * previous[i];
        }
        previous = std::move(field.phi);
    }

private:
    template <typename Real>
    void sampleHost(Views const &queries, gravity_work::FieldWork const &work, bool step,
        GravityBuffers &out, Result &traffic, std::span<double const> partial = {},
        std::vector<double> *defer = nullptr) const {
        constexpr bool wide = std::is_same_v<Real, long double>;
        // Both periodic solvers expose the same contiguous x slab with
        // one ghost on either side. Reuse the centre row for phi and all
        // derivatives. No acceleration grid or extra halo is needed.
        auto const slab = field_.potentialSlab();
        int const first = field_.firstPlane(), count = field_.planeCount();
        size_t const plane = size_t(n_) * n_;
        if (count && slab.size() != (count + 2) * plane)
            throw std::runtime_error("Incorrect potential slab size");
        int const mask = n_ - 1;
        Real const h = field_.spacing();
        Real const scale = Real(0.5) / h;
        auto const derivative = [&](double left, double right) {
            if constexpr (wide)
                return (Real(left) - right) / (2 * h);
            else
                return (left - right) * scale;
        };
        // The normal derivative alone needs a point beyond the ghost.
        // Send the four left contributions already accumulated in serial
        // order. Both owners visit the same (source, ID) subsequence.
        GravityBuffers prefixes(defer ? 0 : out.size());
        visit(queries, [&](size_t, Vector const &x, auto, bool old) {
            if (old) {
                return;
            }
            int const a = left(x);
            auto const right = field_.owner(a + 1);
            if (right != me_) {
                if (a < first || a >= first + count) {
                    if (pairRadius_) return;    // Pair source only, no CIC prefix.
                    throw std::runtime_error("Misrouted split cloud");
                }
                Real gx = 0;
                cloud_.visit(x, [&](int i, int j, int k, double weight) {
                    if (i == a) {
                        size_t const p = size_t(i - first + 1) * plane + size_t(j) * n_ + k;
                        gx += weight * derivative(slab[p - plane], slab[p + plane]);
                    }
                });
                if (defer) {
                    defer->push_back(gx);
                    return;
                }
                if (!partial.empty()) {
                    gx += partial.front();
                    partial = partial.subspan(1);
                }
                if constexpr (wide)
                    appendWide(prefixes[right], gx);
                else
                    prefixes[right].push_back(gx);
            }
        });
        if (!partial.empty())
            throw std::runtime_error("Unexpected split P3M contribution");
        GravityBuffers received;
        std::span<double const> prefix;
        if (!defer) {
            received = exchangeGravity(std::move(prefixes), traffic);
            prefix = received[field_.owner(first - 1)];
        }
        visit(queries, [&](size_t peer, Vector const &x, auto, bool old) {
            if (old && !step) return;
            int const a = left(x);
            if (field_.owner(a + 1) != me_) {
                return;
            }
            bool const split = field_.owner(a) != me_;
            std::array<Real, 3> g{};
            if (!old && split && !defer) {
                if constexpr (wide) {
                    g[0] = takeWide(prefix);
                } else {
                    if (prefix.empty())
                        throw std::runtime_error("Missing split cloud contribution");
                    g[0] = prefix.front();
                    prefix = prefix.subspan(1);
                }
            }
            Real phi = 0, mid = 0;
            cloud_.visit(x, [&](int i, int j, int k, double weight) {
                // A split cloud sees its left plane in the low ghost,
                // including the periodic seam. Both planes are physical
                // when one locality owns the entire mesh.
                bool const ghost = split && i == a;
                size_t const base = ghost ? 0 : size_t(i - first + 1) * plane;
                auto const *slice = slab.data() + base;
                auto const *row = slice + size_t(j) * n_;
                double const value = row[k];
                if (step) {
                    mid += weight * (Real(work.previous(n_, i, j, k)) + value);
                }
                if (old) {
                    return;
                }
                phi += Real(weight) * value;
                if (!ghost) {
                    auto const *cell = row + k;
                    g[0] += weight * derivative(*(cell - plane), *(cell + plane));
                }
                auto const y = [&](int t) { return slice[size_t(t & mask) * n_ + k]; };
                g[1] += weight * derivative(y(j - 1), y(j + 1));
                g[2] += weight * derivative(row[(k - 1) & mask], row[(k + 1) & mask]);
            });
            auto &reply = out[peer];
            if (!old) {
                if constexpr (wide) {
                    auto const result = gravity::detail::narrowAcceleration(g);
                    reply.insert(reply.end(), {result[0], result[1], result[2], double(phi)});
                } else {
                    reply.insert(reply.end(), {g[0], g[1], g[2], phi});
                }
            }
            if (step) {
                reply.push_back(double(0.5 * mid));
            }
        });
        if (!prefix.empty()) {
            throw std::runtime_error("Unexpected split cloud contribution");
        }
    }

public:
    void unpack(ParticleBatch &batch, Views &replies, std::span<double> force, auto const &mesh,
        Result &traffic, auto const &add) const {
        OCTOII_APEX_PHASE(unpackTime, "particles.unpack");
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
        std::vector<double> phi, drift;
        auto const unpack = [&] {
            phi.resize(batch.size());
            drift.resize(batch.previous().size());
#ifdef OCTOII_CUDA
            std::vector<double> next(field_.device() ? drift.size() : 0);
#endif
            for (size_t i = 0; i < batch.size(); ++i) {
                auto const &body = batch.bodies()[i].particle;
                auto const v = read(body.position, step ? 5 : 4);
                std::copy_n(v.data(), 3, force.data() + 3 * i);
                phi[i] = v[3];
                if (step) {
                    auto const old = read(batch.previous()[i], 1);
#ifdef OCTOII_CUDA
                    if (!next.empty()) {
                        drift[i] = old[0];
                        next[i] = v[4];
                        continue;
                    }
#endif
                    drift[i] = 0.5 * body.mass * (old[0] - v[4]);
                }
            }
#ifdef OCTOII_CUDA
            if (!next.empty()) batch.driftWork(drift, next);
#endif
            return 0;
        };
#ifdef OCTOII_CUDA
        if (field_.device()) gravity_work::ownerPhase(unpack);
        else
#endif
            unpack();
        batch.reduce(mesh, force, phi, drift, traffic, add);
    }
};

}    // namespace amr::distributed
