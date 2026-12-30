// Composite implicit FLD. Volume-integrated rows are symmetric even
// when a coarse face touches r^2 leaves.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "amr_partition.hpp"
#include "fld_amr.hpp"
#ifdef OCTOII_FLD_CUDA
#include "fld_gpu.hpp"
#endif
#include "fld_levels.hpp"
#include "fld_limiter.hpp"

namespace fld {
namespace dist = amr::distributed;
namespace detail {

using Pair = std::array<double, 2>;
using Gradient = std::array<double, 3>;
Pair globalSum(Pair local);

struct Mesh {
    std::vector<Peer> peers;
    std::size_t bytes = 0, packets = 0;
    std::vector<Width> side;
    std::vector<Level> levels;
    std::vector<Edge> boundary;
    std::vector<unsigned char> axes, borderAxes;
    double dx;

    // A single unrefined cube visits every parent in row-major order.
    // Keep the same first-seen face order as Level::aggregate so the
    // restriction sums and the CUDA row walks remain identical.
    static Level aggregateCube(Level &fine) {
        Index const width = fine.n - 1;
        Index const m = (width + 1) / 2;
        Level next(m, std::size_t(m) * m * m);
        fine.parent.reserve(fine.rows);
        for (Index i = 0; i < width; ++i)
            for (Index j = 0; j < width; ++j) {
                Index const start = (i / 2 * m + j / 2) * m;
                for (Index k = 0; k < width; ++k)
                    fine.parent.push_back(start + k / 2);
            }

        // A surviving edge spans one stride or wraps by (m-1) strides.
        // Key each by its positive-axis origin. At m=2 both directions
        // join the same pair, which must share one coarse conductance.
        std::vector<std::array<Index, 3>> ids(next.rows, {absent, absent, absent});
        next.edges.reserve(3 * next.rows);
        fine.coarseFace.reserve(fine.edges.size());
        for (auto const &edge : fine.edges) {
            Index const a = std::min(fine.parent[edge.a], fine.parent[edge.b]);
            Index const b = std::max(fine.parent[edge.a], fine.parent[edge.b]);
            if (a == b) {
                fine.coarseFace.push_back(absent);
                continue;
            }
            Index const gap = b - a;
            unsigned const axis = gap < m ? 0 : gap < m * m ? 1 : 2;
            Index const stride = axis == 0 ? 1 : axis == 1 ? m : m * m;
            auto &id = ids[gap == stride ? a : b][axis];
            if (id == absent) {
                id = static_cast<Index>(next.edges.size());
                next.edges.push_back({a, b});
            }
            fine.coarseFace.push_back(id);
        }
        return next;
    }

    Mesh(Layout const &layout, int width, double length, bool distributed, Options const &opts) {
        auto const bc = opts.boundary;
        int depth = 0;
        for (auto const &patch : layout)
            depth = std::max(depth, patch.level);
        if (layout.empty() || !amr::fitsHierarchy<3>(width, depth) || depth > 14)
            throw std::invalid_argument("Invalid composite FLD geometry");
        int const finest = width * amr::refinementPower(depth);
        dx = length / finest;
        if (!(dx > 0 && std::isfinite(dx)))
            throw std::invalid_argument("Invalid composite FLD length");
        auto const me = distributed ? dist::rank() : 0;
        peers.resize(distributed ? dist::sites() : 1);
        // The console cuts the Morton curve at the configured depth,
        // even when the highest potential level has no active cells.
        int const cap = distributed ? getOptions().amr.levels : depth;
        auto const owner = dist::partition<3>(layout, cap, peers.size(), false);
        amr::ExchangePlanD<3> plan(layout, width, amr::validateLayout(layout, width, depth), false);

        // Packed owner-local indices followed by deduplicated ghost slots.
        std::vector<Index> offset(layout.size());
        // A validated level-zero singleton covers the whole domain. It needs
        // neither a point list nor sparse lookup tables during CUDA setup.
        bool const cube = opts.cuda && !distributed && !depth && layout.size() == 1;
        std::size_t owned = 0;
        std::vector<Point> points;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (owner[p] != me)
                continue;
            auto const &[level, box] = layout[p];
            int const h = amr::refinementPower(depth - level);
            offset[p] = static_cast<Index>(owned);
            owned = checked(owned + box.volume());
            if (cube)
                continue;
            forEach(box, [&](Point x) {
                for (int &i : x)
                    i *= h;
                points.push_back(x);
            });
        }
        auto &fine = levels.emplace_back(finest, owned);
        fine.edges.reserve(3 * owned);
        axes.reserve(3 * owned);
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (owner[p] != me)
                continue;
            auto const &box = layout[p].box;
            for (int d = 0; d < 3; ++d) {
                forEach(box.shrink(d, {0, 1}), [&](Point const &x) {
                    Index const i = offset[p] + box.flatten(x);
                    fine.edges.push_back({i, Index(i + box.strides()[d])});
                    axes.push_back(d);
                });
            }
        }

        // Both ends traverse interfaces in the same order. The first
        // occurrence of a donor determines its position in the packet.
        std::unordered_map<std::uint64_t, Index> ghosts;
        std::vector<std::unordered_set<Index>> sent(peers.size());
        for (auto const &[left, right, d, half] : plan.interfaces) {
            bool const local = owner[left.patch] == me;
            bool const other = owner[right.patch] == me;
            if (!local && !other)
                continue;
            if (bc == Boundary::reflecting && layout[right.patch].box.lowerBound(d) == 0)
                continue;
            if (local && other) {
                fine.edges.push_back({offset[left.patch] + left.index, offset[right.patch] + right.index});
                axes.push_back(d);
                continue;
            }
            auto const a = local ? left : right;
            auto const b = local ? right : left;
            auto const rank = owner[b.patch];
            Index const i = offset[a.patch] + a.index;
            if (sent[rank].insert(i).second)
                peers[rank].send.push_back(i);
            auto const key = (std::uint64_t(b.patch) << 32) | unsigned(b.index);
            auto const [it, fresh] = ghosts.try_emplace(key, checked(owned + ghosts.size()));
            if (fresh)
                peers[rank].receive.push_back(it->second);
            boundary.push_back({i, it->second});
            borderAxes.push_back(d + (local ? 0 : 3));
        }
        // Wait for the deduplicated ghost count. Growing a full owner array
        // for a single remote slot can otherwise double its allocation.
        side.reserve(owned + ghosts.size());
        for (std::size_t p = 0; p < layout.size(); ++p) {
            if (owner[p] == me)
                side.insert(side.end(), layout[p].box.volume(),
                    Width(amr::refinementPower(depth - layout[p].level)));
        }
        side.resize(owned + ghosts.size());
        for (auto const &[key, slot] : ghosts)
            side[slot] = Width(amr::refinementPower(depth - layout[key >> 32].level));
        if (cube) {
            while (levels.back().n != 2)
                levels.push_back(aggregateCube(levels.back()));
            return;
        }
        while (levels.back().n != 2) {
            int const ratio = depth-- > 0 ? amr::refinementRatio() : 2;
            levels.push_back(levels.back().aggregate(points, ratio));
        }
    }

    template <int fields>
    void exchange(auto access) {
        if (peers.size() == 1)
            return;
        std::vector<Vector> out(peers.size());
        for (std::size_t p = 0; p < peers.size(); ++p) {
            if (peers[p].send.empty())
                continue;
            out[p].reserve(fields * peers[p].send.size());
            for (Index i : peers[p].send)
                for (int d = 0; d < fields; ++d)
                    out[p].push_back(access(i, d));
            bytes += out[p].size() * sizeof(double);
            ++packets;
        }
        auto const in = dist::exchange(std::move(out));
        for (std::size_t p = 0; p < peers.size(); ++p) {
            std::size_t j = 0;
            for (Index i : peers[p].receive)
                for (int d = 0; d < fields; ++d)
                    access(i, d) = in[p][j++];
        }
    }

    void halos(Vector &v) {
        exchange<1>([&](Index i, int) -> double & { return v[i]; });
    }

    Pair sum(Pair local) const {
        return peers.size() == 1 ? local : globalSum(local);
    }

    std::array<double, 4> maximum(std::array<double, 4> local) const {
        return peers.size() == 1 ? local : dist::maximum(local);
    }

    void faces(auto visit) {
        auto &edges = levels.front().edges;
        for (std::size_t i = 0; i < edges.size(); ++i)
            visit(edges[i], axes[i]);
        for (std::size_t i = 0; i < boundary.size(); ++i)
            visit(boundary[i], borderAxes[i]);
    }
};

}    // namespace detail

struct Composite::Impl : detail::Mesh {
    using Vector = detail::Vector;
    using Edge = detail::Edge;
    Options options;
    std::size_t const cells;
#ifdef OCTOII_FLD_CUDA
    std::unique_ptr<gpu::Engine> device;
#endif
    Vector x, direction, product;
    std::vector<detail::Gradient> gradient;

    Impl(Layout const &layout, int width, double length, bool distributed, Options opts)
      : Mesh(layout, width, length, distributed, opts)
      , options(opts)
      , cells(levels.front().rows)
      , x(opts.cuda ? 0 : side.size())
      , direction(x.size())
      , product(opts.cuda ? 0 : cells)
      , gradient(x.size()) {
        if (!(opts.tolerance > 0 && opts.tolerance < 1) || opts.maxCycles < 1 ||
            !(opts.maxDiffusionLength > 0) ||
            (opts.boundary != Boundary::periodic && opts.boundary != Boundary::reflecting))
            throw std::invalid_argument("Invalid FLD boundary or convergence limits");
        if (opts.cuda) {
#ifdef OCTOII_FLD_CUDA
            std::vector<gpu::Topology> graph;
            graph.reserve(levels.size());
            for (auto const &level : levels)
                graph.push_back({level.rows, level.edges, level.parent, level.coarseFace});
            device = std::make_unique<gpu::Engine>(graph, peers, side, boundary, axes,
                borderAxes, gpu::Controls{dx, opts.tolerance, opts.maxDiffusionLength, opts.maxCycles});
            // The device hierarchy owns all iteration and packing storage.
            levels.clear();
            for (auto &peer : peers)
                peer = {};
            std::vector<detail::Width>().swap(side);
            std::vector<Edge>().swap(boundary);
            std::vector<unsigned char>().swap(axes);
            std::vector<unsigned char>().swap(borderAxes);
#else
            throw std::runtime_error("FLD CUDA requires a CUDA-enabled build");
#endif
        } else {
            for (auto &level : levels)
                level.allocate();
        }
    }

    // Side lengths in finest cell widths. Centered slopes on each side
    // of a coarse face are area averages of the fine subface slopes.
    void coefficients(double chi, double courant) {
        std::fill(gradient.begin(), gradient.end(), detail::Gradient{});
        faces([&](Edge const &edge, int axis) {
            auto const [a, b, unused] = edge;
            double const ha = side[a], hb = side[b];
            double const h = std::min(ha, hb);
            double const diff = axis < 3 ? x[b] - x[a] : x[a] - x[b];
            double const sum = h * h * diff / (ha + hb);
            gradient[a][axis % 3] += sum / (ha * ha);
            if (b < cells)
                gradient[b][axis % 3] += sum / (hb * hb);
        });
        exchange<3>([&](auto i, int d) -> double & { return gradient[i][d]; });
        faces([&](Edge &edge, int axis) {
            auto const a = edge.a, b = edge.b;
            double const distance = .5 * (side[a] + side[b]);
            double const h = std::min(side[a], side[b]);
            double const normal = x[b] - x[a];
            auto const transverse = [&](int d) {
                return .5 * distance * (gradient[a][d] + gradient[b][d]);
            };
            double const y = transverse((axis + 1) % 3), z = transverse((axis + 2) % 3);
            double const jump = std::sqrt(normal * normal + y * y + z * z);
            double const path = detail::diffusivity(.5 * (x[a] + x[b]), jump, chi * (dx * distance));
            edge.weight = courant * h * h * std::min(path, options.maxDiffusionLength);
        });
    }

    void rebuild() {
        auto &fine = levels.front();
        for (std::size_t i = 0; i < cells; ++i)
            fine.mass[i] = detail::cellVolume(side[i]);
        for (auto const &e : boundary)
            fine.mass[e.a] += e.weight;
        fine.prepare();
        for (std::size_t l = 1; l < levels.size(); ++l) {
            levels[l - 1].coarsen(levels[l]);
            levels[l].prepare();
        }
    }

    void apply(Vector const &v) {
        for (std::size_t i = 0; i < cells; ++i)
            product[i] = detail::cellVolume(side[i]) * v[i];
        for (auto const &[a, b, weight] : levels.front().edges) {
            double const flux = weight * (v[a] - v[b]);
            product[a] += flux;
            product[b] -= flux;
        }
        for (auto const &[a, b, weight] : boundary)
            product[a] += weight * (v[a] - v[b]);
    }

    void solve(std::span<double> values, std::size_t stride, std::size_t g, double chi,
        double courant, double tolerance, Result &result) {
        auto const n = cells;
        double hi = 0, lo = std::numeric_limits<double>::infinity();
        auto const field = [&](std::size_t i) -> double & { return values[i * stride + g]; };
        for (std::size_t i = 0; i < n; ++i) {
            hi = std::max(hi, field(i));
            lo = std::min(lo, field(i));
        }
        auto const range = maximum({hi, -lo, 0., 0.});
        double const peak = range[0];
        if (peak == -range[1])
            return;
        long double total = 0, squared = 0;
        for (std::size_t i = 0; i < n; ++i) {
            x[i] = field(i) / peak;
            double const volume = detail::cellVolume(side[i]);
            total += volume * x[i];
            squared += volume * x[i] * x[i];
        }
        auto const [integral, norm] = sum({double(total), double(squared)});
        double const target = tolerance * tolerance * norm;

        halos(x);
        coefficients(chi, courant);
        rebuild();
        // The cycle reads its fine RHS without modifying it.
        auto &fine = levels.front();
        auto &residual = fine.rhs;
        // The residual contains the volume factor. Divide it out once
        // in the volume-weighted L2 norm. Recompute before accepting.
        auto const trueResidual = [&] {
            apply(x);
            double rr = 0;
            for (std::size_t i = 0; i < n; ++i) {
                double const volume = detail::cellVolume(side[i]);
                residual[i] = volume * (field(i) / peak) - product[i];
                rr += residual[i] * residual[i] / volume;
            }
            return rr;
        };
        // Initial halos were exchanged for the limiter. Re-limiting
        // also changes only weights, so those values remain current.
        trueResidual();
        double previous = 0;
        int cycles = 0;
        while (true) {
            // Reduce the defect and preconditioned product together. At
            // the budget limit only a final convergence check is needed.
            bool const last = cycles >= options.maxCycles;
            if (!last) {
                std::fill(fine.phi.begin(), fine.phi.end(), 0.);
                multigrid::cycle<2>(levels.data());
                ++result.cycles;
                ++cycles;
            }
            double rz = 0, rr = 0;
            for (std::size_t i = 0; i < n; ++i) {
                rz += residual[i] * fine.phi[i];
                rr += residual[i] * residual[i] / detail::cellVolume(side[i]);
            }
            auto const dots = sum({rz, rr});
            if (!std::isfinite(dots[1]))
                break;
            if (dots[1] <= target) {
                long double positive = 0;
                for (std::size_t i = 0; i < n; ++i)
                    positive += detail::cellVolume(side[i]) * std::max(0., x[i]);
                double const mass = sum({double(positive), 0})[0];
                if (!(mass > 0))
                    break;
                double const factor = integral / mass;
                if (!(factor > 0 && std::isfinite(factor)))
                    break;
                for (std::size_t i = 0; i < n; ++i)
                    x[i] = factor * std::max(0., x[i]);
                halos(x);
                double const check = trueResidual();
                // A lagged coefficient may violate causality at the new
                // time. Re-limit the same subfaces on both adjacent owners.
                bool changed = false;
                faces([&](Edge &edge, int) {
                    auto const [a, b, w] = edge;
                    double const h = std::min(side[a], side[b]);
                    double const safe = .5 * courant * h * h;
                    if (w > safe && w * std::abs(x[a] - x[b]) > safe * (x[a] + x[b])) {
                        edge.weight = safe;
                        changed = true;
                    }
                });
                auto const verified = sum({check, double(changed)});
                if (!verified[1] && verified[0] <= target) {
                    for (std::size_t i = 0; i < n; ++i)
                        field(i) = peak * x[i];
                    result.relativeResidual = std::max(result.relativeResidual,
                        std::sqrt(verified[0] / norm));
                    return;
                }
                if (verified[1]) {
                    rebuild();
                    trueResidual();
                }
                if (cycles >= options.maxCycles)
                    break;
                previous = 0;
                continue;
            }
            if (last || !(dots[0] > 0))
                break;
            double const beta = previous ? dots[0] / previous : 0.;
            for (std::size_t i = 0; i < n; ++i)
                direction[i] = std::fma(beta, direction[i], fine.phi[i]);
            halos(direction);
            apply(direction);
            double pAp = 0;
            for (std::size_t i = 0; i < n; ++i)
                pAp += direction[i] * product[i];
            double const denominator = sum({pAp, 0})[0];
            if (!(denominator > 0))
                break;
            double const alpha = dots[0] / denominator;
            if (!(alpha > 0 && std::isfinite(alpha)))
                break;
            for (std::size_t i = 0; i < n; ++i) {
                x[i] = std::fma(alpha, direction[i], x[i]);
                residual[i] = std::fma(-alpha, product[i], residual[i]);
            }
            previous = dots[0];
        }
        throw std::runtime_error("Composite FLD multigrid PCG did not converge");
    }
};

Composite::Composite(Layout const &layout, int width, double length, bool distributed, Options opts)
  : impl_(std::make_unique<Impl>(layout, width, length, distributed, opts)) {}

Composite::~Composite() = default;

bool cudaAvailable() noexcept {
#ifdef OCTOII_FLD_CUDA
    return gpu::available();
#else
    return false;
#endif
}

#ifdef OCTOII_FLD_CUDA
gpu::Engine &gpu::Access::get(Composite &solver) {
    return *solver.impl_->device;
}
#endif

std::size_t Composite::bytes() const {
#ifdef OCTOII_FLD_CUDA
    if (impl_->device) return impl_->device->bytes();
#endif
    return impl_->bytes;
}

std::size_t Composite::packets() const {
#ifdef OCTOII_FLD_CUDA
    if (impl_->device) return impl_->device->packets();
#endif
    return impl_->packets;
}

Result Composite::advance(std::span<double> values, std::span<double const> extinction,
    double lightTravel) {
    return advanceImpl(values, extinction, lightTravel, nullptr);
}

Result Composite::advanceImpl(std::span<double> values, std::span<double const> extinction,
    double lightTravel, StepRange *range) {
    auto const fields = extinction.size() + 1;
    double const courant = lightTravel / impl_->dx;
    auto const valid = [](double x) { return x >= 0 && std::isfinite(x); };
    bool const bad = extinction.empty() || values.size() % fields ||
        values.size() / fields != impl_->cells ||
        !(courant > 0 && std::isfinite(courant)) ||
        !std::all_of(values.begin(), values.end(), valid) ||
        !std::all_of(extinction.begin(), extinction.end(), valid);
    // Zero is an invalid field count. Encoding rejection there frees
    // two slots in the same reduction for the global radiation range.
    double const count = bad ? 0. : double(fields);
    auto const vote = impl_->maximum({count, -count, range ? range->high : 0., range ? -range->low : 0.});
    if (!vote[0] || vote[0] != -vote[1])
        throw std::invalid_argument("Invalid composite FLD state, opacity or step");
    double tolerance = impl_->options.tolerance;
    if (range) {
        range->high = vote[2];
        range->low = -vote[3];
        if (range->scaledTarget > 0.) {
            if (!(range->low > 0.))
                throw std::runtime_error("FLD pointwise check requires positive input");
            // Divide before multiplying so a common tiny energy scale
            // cannot underflow the budget. Never loosen the owner's cap.
            long double const limit = range->scaledTarget *
                (static_cast<long double>(range->low) / range->high);
            if (!(limit >= std::numeric_limits<double>::epsilon()))
                throw std::runtime_error("FLD measured pointwise budget below working precision");
            if (limit < tolerance) {
                tolerance = double(limit);
                if (tolerance > limit) tolerance = std::nextafter(tolerance, 0.);
            }
        }
        range->tolerance = tolerance;
    }
#ifdef OCTOII_FLD_CUDA
    if (impl_->device) {
        auto &engine = *impl_->device;
        engine.load(values.data(), extinction.size(), true);
        auto const stats = engine.transport(values.data(), extinction.data(), lightTravel);
        return {stats.cycles, stats.relativeResidual};
    }
#endif
    Result result;
    for (std::size_t g = 0; g < extinction.size(); ++g)
        impl_->solve(values, fields, g, extinction[g], courant, tolerance, result);
    return result;
}

}    // namespace fld
