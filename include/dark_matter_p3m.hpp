// Direct complement to the Gaussian-screened CIC potential.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <vector>

#if defined(OCTOII_CUDA) && defined(OCTOII_GRAVITY_FFTW)
#include "cuda_backend.hpp"
#include "cuda_p3m_pairs.hpp"
#endif
#include "dark_matter.hpp"
#include "gravity_p3m.hpp"
#include "treepm_tree.hpp"

namespace dark_matter::detail {

struct PairPoint {
    Vector position;
    double mass;
    double *force;    // Null for a halo source sampled on another slab.
};

struct PairKernel {
    double potential, attraction;    // -phi and -grad(phi) / displacement, G = h = 1.
};

// Subtract erf(r/2)/r from the softened Newtonian potential. A uniform
// core of radius h/4 joins 1/r with a continuous first derivative.
// Use the regular series inside the core, including at exact coincidence.
inline PairKernel pairKernel(double r2) {
    constexpr double c = std::numbers::inv_sqrtpi;
    constexpr double b = gravity::p3m::refinement;
    constexpr double radius = gravity::p3m::radius;
    static double const shift = std::erfc(.5 * radius) / radius;
    if (r2 < 1 / (b * b)) {
        double const t = .25 * r2;
        double const smooth = c * (1 - t * (1./3 - t * (1./10 - t * (1./42 -
            t * (1./216 - t / 1320)))));
        double const force = c * (1./6 - t * (1./10 - t * (1./28 - t * (1./108 -
            t * (1./528 - t / 3120)))));
        return {.5 * b * (3 - b * b * r2) - smooth - shift, b * b * b - force};
    }
    double const r = std::sqrt(r2);
    double const phi = std::erfc(.5 * r) / r;
    return {phi - shift, (phi + c * std::exp(-.25 * r2)) / r2};
}

// Periodic images exchange angular momentum with the box (Kuzkin 2014).
// A global torque fit would change close-pair forces at a periodic seam.
struct PairMoments {
    long double mass = 0;
    std::array<long double, 3> force{};
    double potential = 0;

    void add(double m, Vector const &g) {
        mass += m;
        for (int d = 0; d < 3; ++d)
            force[d] += static_cast<long double>(m) * g[d];
    }

    Vector correction() const {
        Vector result{};
        if (mass > 0)
            for (int d = 0; d < 3; ++d)
                result[d] = double(-force[d] / mass);
        return result;
    }

    void serialize(auto &ar, unsigned) {
        ar & mass & force & potential;
    }
};

inline gravity::KickCorrection pairBalance(gravity::KickMoments const &moments) {
    return {.translation = PairMoments{moments.mass, moments.force}.correction()};
}

inline Vector pairKick(Vector const &translation, Vector g) {
    for (int d = 0; d < 3; ++d)
        g[d] += translation[d];
    return g;
}

// Insert in ID order. Each pair is visited once per owning slab and both
// local endpoints are updated together. Bin sides are at least the cutoff
// except on a four-cell mesh. In small boxes visit distinct periodic images,
// not repeated minimum images, when the cutoff exceeds half a box length.
template <typename Id = unsigned>
inline void addPairs(std::size_t count, int n, double length, double constant,
    auto const &point, auto const &addPhi, gravity::Method method = gravity::Method::p3m) {
    using gravity::p3m::radius;
    if (count < 2) return;
    if constexpr (sizeof(Id) < sizeof(std::size_t)) {
        if (count > std::numeric_limits<Id>::max())
            return addPairs<std::size_t>(count, n, length, constant, point, addPhi, method);
    }
    int const bins = std::max(1, std::min(n / radius, int(std::cbrt(double(count)))));
    double const inverse = n / length;
    // G/h or G/h^2 can overflow before multiplication by a tiny mass.
    long double const unit = static_cast<long double>(constant) * inverse;
    long double const acceleration = unit * inverse;
    // The core coefficient is bounded by (h/b)^3. Leave room for the
    // smallest resolved coefficient near the cutoff as well.
    constexpr double high = std::numeric_limits<double>::max() / 64;
    constexpr double low = std::numeric_limits<double>::min() * 65536;
    bool const wide = unit > high || unit < low || acceleration > high || acceleration < low;
    double const G = wide ? 0 : double(unit);
    double const A = wide ? 0 : double(acceleration);
    // A tiny transverse component can underflow before mass weighting
    // even when A and the radial force are both normal.
    double const small = wide ? 0 : low / std::min(A, 65536.);
    auto const binCount = std::size_t(bins) * bins * bins;
    auto const index = [bins](int i, int j, int k) {
        return (std::size_t(i) * bins + j) * bins + k;
    };
    double const scale = bins / length;
    double const reach = double(radius) * bins / n;
    bool const normal = !wide && count <= std::numeric_limits<unsigned>::max();
#if defined(OCTOII_CUDA) && defined(OCTOII_GRAVITY_FFTW)
    bool const device = normal && astro_cuda::enabled(count);
    static double const shift = std::erfc(.5 * radius) / radius;
    astro_cuda::p3m::PairGrid const grid{bins, length, inverse, scale, reach, G, A, small,
        double(radius * radius), gravity::p3m::refinement, shift, std::numbers::inv_sqrtpi};
#endif
    if (method == gravity::Method::treepm && normal) {
        static_assert(treepm::cutoff == radius && treepm::refinement == gravity::p3m::refinement);
        treepm::Tree tree;
        if (tree.build(unsigned(count), length, inverse, point)) {
            auto *const rows = tree.rows.data();
            auto const *nodes = tree.nodes.data();
#if defined(OCTOII_CUDA) && defined(OCTOII_GRAVITY_FFTW)
            if (device) {
                if (astro_cuda::p3m::gatherTree(grid, nodes, tree.nodes.size(), rows, count)) {
                    for (unsigned i = 0; i < count; ++i) {
                        auto const body = point(tree.ids[i]);
                        if (!body.force) continue;
                        for (int d = 0; d < 3; ++d) body.force[d] += rows[i].x[d];
                        addPhi(body, rows[i].mass);
                    }
                    return;
                }
                // No target has been committed. Retry with the direct
                // extended-range host path below, using the original data.
            } else
#endif
            {
                for (unsigned i = 0; i < count; ++i) {
                    auto const body = point(tree.ids[i]);
                    if (!body.force) continue;
                    treepm::walk(nodes, rows, i, length, inverse,
                        [&](double const *dx, double r2, double mass) {
                            auto const [phi, force] = pairKernel(r2);
                            for (int d = 0; d < 3; ++d) {
                                if (std::abs(dx[d]) < small && dx[d] != 0.) [[unlikely]]
                                    body.force[d] += double(mass * (acceleration * force * dx[d]));
                                else
                                    body.force[d] += mass * (A * force * dx[d]);
                            }
                            addPhi(body, -mass * (G * phi));
                        });
                }
                return;
            }
        }
    }
    auto const bin = [&](Vector const &x) {
        auto const cell = [&](double u) { return std::min(bins - 1, int(u * scale)); };
        return index(cell(x[0]), cell(x[1]), cell(x[2]));
    };
#if defined(OCTOII_CUDA) && defined(OCTOII_GRAVITY_FFTW)
    if (device && method != gravity::Method::treepm) {
        // Stable counting sort during staging. Replaying the same bins
        // on download restores ID order without an inverse permutation.
        using astro_cuda::p3m::PairRow;
        std::vector<unsigned> starts(binCount + 1);
        for (std::size_t i = 0; i < count; ++i)
            ++starts[bin(point(i).position)];
        for (std::size_t i = 1; i <= binCount; ++i)
            starts[i] += starts[i - 1];
        auto rows = std::make_unique_for_overwrite<PairRow[]>(count);
        for (std::size_t i = count; i--;) {
            auto const body = point(i);
            auto const &x = body.position;
            rows[--starts[bin(x)]] = {{x[0], x[1], x[2]}, body.force ? body.mass : -body.mass};
        }
        // No callback or force is updated until every device batch has
        // passed its range check. A retry therefore starts with the PM field.
        if (astro_cuda::p3m::gatherPairs(grid, starts.data(), starts.size(), rows.get(), count)) {
            for (std::size_t i = 0; i < count; ++i) {
                auto const body = point(i);
                auto const &result = rows[starts[bin(body.position)]++];
                if (!body.force) continue;
                for (int d = 0; d < 3; ++d)
                    body.force[d] += result.x[d];
                addPhi(body, result.mass);
            }
            return;
        }
    }
#endif
    // Reserve one contiguous ID range per bin. Prepend each ID only after
    // visiting its neighbors, so the newest previous ID is still seen first.
    // This preserves both endpoint updates and the binding-energy sum in
    // their original order, without copying particles or reordering forces.
    struct Range { Id first, end; };
    std::vector<Range> ranges(binCount);
    if (binCount == 1) {
        ranges[0].first = ranges[0].end = Id(count);
    } else {
        for (std::size_t i = 0; i < count; ++i)
            ++ranges[bin(point(i).position)].end;
        Id end = 0;
        for (auto &range : ranges) {
            end += range.end;
            range.first = range.end = end;
        }
    }
    auto ids = std::make_unique_for_overwrite<Id[]>(count);
    struct Neighbor { int bin; double origin, shift; };
    for (std::size_t i = 0; i < count; ++i) {
        auto const a = point(i);
        // Limit the search to bins intersecting the cutoff cube.
        std::array<int, 3> cell, lo, hi;
        for (int d = 0; d < 3; ++d) {
            double const u = a.position[d] * scale;
            cell[d] = std::min(bins - 1, int(u));
            lo[d] = int(std::floor(u - reach));
            hi[d] = int(std::floor(u + reach));
        }
        auto const neighbor = [&](int d, int j) -> Neighbor {
            if (j >= 0 && j < bins) return {j, a.position[d], 0.};
            int const image = j < 0 ? (j + 1) / bins - 1 : j / bins;
            // Shift the high coordinate down as in TreePM. Adding a box to
            // the low coordinate can round an interior pair onto the cutoff.
            double const offset = image * length;
            return {j - image * bins, image > 0 ? a.position[d] - offset : a.position[d],
                image < 0 ? offset : 0.};
        };
        for (int u = lo[0]; u <= hi[0]; ++u) {
            auto const x = neighbor(0, u);
            for (int v = lo[1]; v <= hi[1]; ++v) {
                auto const y = neighbor(1, v);
                for (int w = lo[2]; w <= hi[2]; ++w) {
                    auto const z = neighbor(2, w);
                    bool const shiftSource = u < 0 || v < 0 || w < 0;
                    auto const range = ranges[index(x.bin, y.bin, z.bin)];
                    for (auto j = range.first; j != range.end; ++j) {
                        auto const b = point(ids[j]);
                        if (!a.force && !b.force) continue;
                        Vector source = b.position;
                        if (shiftSource) {
                            source[0] += x.shift;
                            source[1] += y.shift;
                            source[2] += z.shift;
                        }
                        Vector const dx{(source[0] - x.origin) * inverse,
                            (source[1] - y.origin) * inverse, (source[2] - z.origin) * inverse};
                        double const r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
                        if (r2 >= radius * radius) continue;
                        auto const [phi, force] = pairKernel(r2);
                        auto const apply = [&](auto factor, auto potential) {
                            // Form the vector before multiplying by the masses.
                            // Even a very massive coincident pair has zero force.
                            for (int d = 0; d < 3; ++d) {
                                auto const kick = [&](auto g) {
                                    if (a.force) a.force[d] += double(b.mass * g);
                                    if (b.force) b.force[d] -= double(a.mass * g);
                                };
                                if (std::abs(dx[d]) < small && dx[d] != 0.) [[unlikely]]
                                    kick(acceleration * force * dx[d]);
                                else
                                    kick(factor * dx[d]);
                            }
                            if (a.force) addPhi(a, double(-b.mass * potential));
                            if (b.force) addPhi(b, double(-a.mass * potential));
                        };
                        if (wide)
                            apply(acceleration * force, unit * phi);
                        else
                            apply(A * force, G * phi);
                    }
                }
            }
        }
        auto &range = ranges[index(cell[0], cell[1], cell[2])];
        ids[--range.first] = Id(i);
    }
}

// Keep the four-double request and reply rows in place. Only the sampler
// of the right CIC plane has a reply for a given particle.
inline void correctSlabs(std::vector<std::span<double const>> const &queries,
    std::vector<std::vector<double>> &replies, int width, double length, double constant,
    auto const &owned, gravity::Method method = gravity::Method::p3m) {
    if (std::ranges::all_of(replies, [](auto const &v) { return v.empty(); })) return;
    struct Row { double const *source; double *result; };
    std::vector<Row> rows;
    std::size_t count = 0;
    for (auto q : queries) count += q.size() / 4;
    rows.reserve(count);
    for (std::size_t peer = 0; peer < queries.size(); ++peer) {
        auto out = std::span(replies[peer]);
        for (auto q = queries[peer]; !q.empty(); q = q.subspan(4)) {
            auto &row = rows.emplace_back(q.data(), nullptr);
            if (owned(Vector{q[0], q[1], q[2]})) {
                if (out.size() < 4) throw std::runtime_error("Missing P3M reply");
                row.result = out.data();
                out = out.subspan(4);
            }
        }
        if (!out.empty()) throw std::runtime_error("Unexpected P3M reply");
    }
    addPairs(count, width, length, constant, [&](std::size_t i) {
        auto const [p, result] = rows[i];
        return PairPoint{{p[0], p[1], p[2]}, p[3], result};
    }, [](PairPoint const &target, double phi) { target.force[3] += phi; }, method);
}

}    // namespace dark_matter::detail
