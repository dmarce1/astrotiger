// Cartesian FMM for the cell-centered Poisson problem. Box coordinates
// are in units of the current box width. All levels share the same kernels.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <utility>
#include <vector>

#include "gravity_boundary.hpp"

namespace gravity::detail {
namespace {

    using Index = std::array<int, 3>;

    constexpr Index operator+(Index a, Index b) {
        return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
    }

    constexpr Index operator-(Index a, Index b) {
        return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    }

    constexpr int rank(Index a) {
        return a[0] + a[1] + a[2];
    }

    constexpr int norm2(Index a) {
        return a[0] * a[0] + a[1] * a[1] + a[2] * a[2];
    }

    template <int D>
    constexpr void cube(int begin, int end, auto const& visit) {
        for (int i = begin; i < end; ++i)
            for (int j = begin; j < end; ++j)
                if constexpr (D == 3) {
                    for (int k = begin; k < end; ++k)
                        visit(Index{i, j, k});
                } else {
                    visit(Index{i, j, 0});
                }
    }

    template <int D>
    constexpr std::size_t offset(Index a, int width) {
        std::size_t const row = std::size_t(a[0]) * width + a[1];
        return D == 3 ? row * width + a[2] : row;
    }

    template <int D>
    constexpr std::size_t volume(int width) {
        return std::size_t(width) * width * (D == 3 ? width : 1);
    }

    // Like CosmicTiger's Cartesian kernels, keep at most one derivative on
    // the last axis, except for the full Hessian. The periodic Green function
    // has a constant Laplacian. Only its third and higher ranks are harmonic.
    template <int D>
    struct Cartesian {
        static constexpr int degree = D == 3 ? 8 : 12;

        static constexpr int count(int p) {
            return (D == 3 ? (p + 1) * (p + 1) : 2 * p + 1) + (p >= 2);
        }

        static constexpr int fullCount(int p) {
            int const triangle = (p + 1) * (p + 2) / 2;
            return D == 3 ? triangle * (p + 3) / 3 : triangle;
        }

        static constexpr int size = count(degree);
        static constexpr int full = fullCount(degree);
        using Tensor = std::array<double, size>;
        using Green = std::array<double, full>;

        // Rank first, then exponent of the last axis. At fixed rank the
        // trace identity thus references only earlier slots.
        static constexpr int index(Index a) {
            int const n = rank(a), z = a[D - 1];
            int const start = fullCount(n - 1);
            return D == 3 ? start + z * (n + 1) - z * (z - 1) / 2 + a[0] : start + z;
        }

        static constexpr auto indices = [] {
            std::array<Index, full> list{};
            cube<D>(0, degree + 1, [&](Index a) {
                if (rank(a) <= degree)
                    list[index(a)] = a;
            });
            return list;
        }();

        static constexpr auto slots = [] {
            std::array<int, size> result{};
            int p = 0;
            for (int i = 0; i < full; ++i)
                if (indices[i][D - 1] < 2 || rank(indices[i]) == 2)
                    result[p++] = i;
            return result;
        }();

        static constexpr auto sums = [] {
            // Both degrees use fewer than 256 distinct derivatives.
            static_assert(full <= 256);
            std::array<std::array<unsigned char, size>, size> table{};
            for (int i = 0; i < size; ++i)
                for (int j = 0; j < count(degree - rank(indices[slots[i]])); ++j)
                    table[i][j] = index(indices[slots[i]] + indices[slots[j]]);
            return table;
        }();

        static int traceSlot(Index a, int axis) {
            a[D - 1] -= 2;
            a[axis] += 2;
            return index(a);
        }

        // Reduce source moments by the transpose of derivative reconstruction.
        static Tensor reduce(Green& m) {
            for (int i = full - 1; i >= fullCount(2); --i) {
                auto const a = indices[i];
                if (a[D - 1] >= 2)
                    for (int d = 0; d < D - 1; ++d)
                        m[traceSlot(a, d)] -= m[i];
            }
            Tensor out;
            for (int i = 0; i < size; ++i)
                out[i] = m[slots[i]];
            return out;
        }

        static Green expand(Tensor const& l) {
            Green out{};
            for (int i = 0; i < size; ++i)
                out[slots[i]] = l[i];
            for (int i = fullCount(2); i < full; ++i) {
                auto const a = indices[i];
                if (a[D - 1] >= 2)
                    for (int d = 0; d < D - 1; ++d)
                        out[i] -= out[traceSlot(a, d)];
            }
            return out;
        }

        // Divided powers x^a/a! for leaf samples and for octant shifts.
        static Tensor powers(Index cell, int width) {
            double axes[3][degree + 1]{};
            for (int d = 0; d < D; ++d) {
                double const x = (cell[d] + 0.5) / width - 0.5;
                axes[d][0] = 1;
                for (int n = 1; n <= degree; ++n)
                    axes[d][n] = x * axes[d][n - 1] / n;
            }
            axes[2][0] = 1;
            Green result;
            for (int i = 0; i < full; ++i) {
                auto const a = indices[i];
                result[i] = axes[0][a[0]] * axes[1][a[1]] * axes[2][a[2]];
            }
            return reduce(result);
        }

        // Truncation by total rank gives the same approximate pair potential
        // in both directions. Retain the top source rank for the scalar field.
        // Consecutive x powers at fixed rank and z use consecutive Green
        // derivatives. Broadcast each source moment over that entire row.
        template <int first = 0>
        static void contract(Green const& g, Tensor const& m, Tensor& l) {
            constexpr auto a = indices[slots[first]];
            constexpr int terms = count(degree - rank(a));
            constexpr int lanes = D == 3 ? a[1] + 1 : 1;
            std::array<double, lanes> row;
            std::copy_n(l.data() + first, lanes, row.begin());
            for (int j = 0; j < terms; ++j) {
                auto const* kernel = g.data() + sums[first][j];
                for (int k = 0; k < lanes; ++k)
                    row[k] += kernel[k] * m[j];
            }
            std::copy_n(row.begin(), lanes, l.data() + first);
            if constexpr (first + lanes < size)
                contract<first + lanes>(g, m, l);
        }

        static void shiftSource(Tensor const& child, Tensor const& shift, Green& parent) {
            for (int i = 0; i < size; ++i) {
                int const n = rank(indices[slots[i]]);
                double const v = child[i] / (1 << n);
                for (int j = 0; j < count(degree - n); ++j)
                    parent[sums[i][j]] += v * shift[j];
            }
        }

        static Tensor shiftLocal(Green const& parent, Tensor const& shift) {
            Tensor child{};
            contract(parent, shift, child);
            for (int i = 0; i < size; ++i) {
                // The 3D potential itself scales as inverse box width.
                int const n = rank(indices[slots[i]]) + (D == 3);
                child[i] /= 1 << n;
            }
            return child;
        }
    };

    // Boxes closer than three widths are opened together. At the leaves their
    // cells interact directly. The same criterion defines the explicit lattice
    // images subtracted from the periodic root operator.
    constexpr int near2 = 9;

    template <int D>
    struct Kernel {
        using Basis = Cartesian<D>;
        using Green = typename Basis::Green;
        static constexpr int p = Basis::degree;
        using Radial = std::array<long double, p + 1>;
        using Derivatives = std::array<long double, Basis::full>;

        // q[j] = (r^-1 d/dr)^j K(r). Differentiating x_i q[j+1] needs only
        // two entries of the previous row. Reverse order permits in-place use.
        static Derivatives radial(Index x, Radial const& q) {
            Derivatives g;
            for (int j = p; j >= 0; --j) {
                for (int i = Basis::fullCount(p - j) - 1; i > 0; --i) {
                    auto a = Basis::indices[i];
                    int const d = a[0] ? 0 : (a[1] ? 1 : 2);
                    --a[d];
                    g[i] = x[d] * g[Basis::index(a)];
                    if (a[d]) {
                        --a[d];
                        g[i] += (a[d] + 1) * g[Basis::index(a)];
                    }
                }
                g[0] = q[j];
            }
            return g;
        }

        static Radial freeSpace(int r2) {
            Radial q;
            q[0] = D == 3 ? -1.L / std::sqrt((long double) r2) : std::log((long double) r2);
            q[1] = D == 3 ? -q[0] / r2 : 2.L / r2;
            for (int j = 2; j <= p; ++j)
                q[j] = -(2 * j + D - 4) * q[j - 1] / r2;
            return q;
        }

        static Green freeGreen(Index x) {
            auto const g = radial(x, freeSpace(norm2(x)));
            Green result;
            std::copy(g.begin(), g.end(), result.begin());
            return result;
        }

        Green periodic{};
        double self;

        // Unit lattice, alpha = 2. Match CosmicTiger's negative Newton
        // potential in 3D. For the planar Laplacian the real kernel is
        // Ei(-alpha^2 r^2), with the same reciprocal kernel in both dimensions.
        // The origin is analytic after removing -1/r or 2 log r.
        Kernel() {
            constexpr long double pi = std::numbers::pi_v<long double>;
            constexpr long double a2 = 4;
            long double const prefactor = D == 3 ? 4 / std::sqrt(pi) : 2;
            Radial origin;
            origin[0] = D == 3 ? prefactor : std::numbers::egamma_v<long double> + std::log(a2);
            long double factor = 1;
            for (int j = 1; j <= p; ++j) {
                factor *= -2 * a2;
                origin[j] = D == 3 ? prefactor * factor / (2 * j + 1) : factor / j;
            }
            auto g = radial({}, origin);
            g[0] += pi / a2;    // Remove the mean of the real-space kernel.
            long double regular = g[0];
            cube<D>(-5, 6, [&](Index image) {
                int const r2 = norm2(image);
                if (!r2 || r2 > 25)
                    return;
                Radial q;
                long double const r = std::sqrt((long double) r2);
                q[0] = D == 3 ? -std::erfc(2 * r) / r : std::expint(-a2 * r2);
                regular += q[0];
                long double gaussian = prefactor * std::exp(-a2 * r2);
                for (int j = 1; j <= p; ++j) {
                    q[j] = (gaussian - (2 * j + D - 4) * q[j - 1]) / r2;
                    gaussian *= -2 * a2;
                }
                if (r2 < near2) {
                    auto const direct = freeSpace(r2);
                    for (int j = 0; j <= p; ++j)
                        q[j] -= direct[j];
                }
                auto const term = radial(image, q);
                for (int i = 0; i < Basis::full; ++i)
                    g[i] += term[i];
            });
            // Reflection symmetry at the origin eliminates all odd powers.
            // Sum one orthant with the multiplicity of each wave.
            cube<D>(0, 7, [&](Index wave) {
                int const k2 = norm2(wave);
                if (!k2 || k2 > 36)
                    return;
                long double weight = -std::exp(-pi * pi * k2 / a2) / (pi * k2);
                long double powers[3][p + 1]{};
                for (int d = 0; d < 3; ++d) {
                    if (wave[d])
                        weight *= 2;
                    powers[d][0] = 1;
                    long double const k = 2 * pi * wave[d];
                    for (int j = 2; j <= p; j += 2)
                        powers[d][j] = -k * k * powers[d][j - 2];
                }
                regular += weight;
                for (int i = 0; i < Basis::full; ++i) {
                    auto const a = Basis::indices[i];
                    g[i] += weight * powers[0][a[0]] * powers[1][a[1]] * powers[2][a[2]];
                }
            });
            // Central correction to the punctured trapezoidal rule. The
            // lattice of unit-spaced equal sources has zero periodic potential.
            self = -double(regular);
            for (int i = 0; i < Basis::full; ++i) {
                auto const a = Basis::indices[i];
                if (!((a[0] | a[1] | a[2]) & 1))
                    periodic[i] = double(g[i]);
            }
        }
    };

    template <int D>
    struct Tables {
        using Basis = Cartesian<D>;
        using Tensor = typename Basis::Tensor;
        using Green = typename Basis::Green;
        static constexpr int children = 1 << D;
        struct Translation {
            Index delta;
            int kernel;
        };

        using Groups = std::array<std::vector<Translation>, children>;
        Kernel<D> kernel;
        std::array<Tensor, children> shift, signs;
        std::vector<Index> near;
        Groups far;
        std::vector<Green> green;

        static Index reflect(Index x, int mask) {
            for (int d = 0; d < D; ++d)
                if (mask & (1 << (D - 1 - d)))
                    x[d] = -x[d];
            return x;
        }

        static int parity(Index a, int mask) {
            int sum = 0;
            for (int d = 0; d < D; ++d)
                if (mask & (1 << (D - 1 - d)))
                    sum += a[d];
            return sum & 1 ? -1 : 1;
        }

        Tables() {
            cube<D>(-2, 3, [&](Index delta) {
                if (norm2(delta) < near2)
                    near.push_back(delta);
            });
            cube<D>(0, 2, [&](Index child) {
                auto const octant = offset<D>(child, 2);
                shift[octant] = Basis::powers(child, 2);
                for (int i = 0; i < Basis::size; ++i)
                    signs[octant][i] = parity(Basis::indices[Basis::slots[i]], octant);
            });

            // Store the list for the low child only. Mirror it for the other
            // targets. Group by reflection so each |r| component tuple needs
            // just one kernel, and reflect each group of output moments once.
            std::array<int, volume<D>(6)> keys{};
            green.reserve(volume<D>(6));
            for (Index parent : near)
                cube<D>(0, 2, [&](Index source) {
                    Index const r = parent + parent - source;
                    if (norm2(r) < near2)
                        return;
                    int mask = 0;
                    for (int d = 0; d < D; ++d)
                        mask = 2 * mask + (r[d] < 0);
                    Index const positive = reflect(r, mask);
                    int& key = keys[offset<D>(positive, 6)];
                    if (!key) {
                        green.push_back(Kernel<D>::freeGreen(positive));
                        key = int(green.size());
                    }
                    far[mask].push_back({r, key - 1});
                });
        }

        // Multiple lattice images of the same physical box occur at the
        // coarsest levels. Sum their derivative tensors before contracting.
        struct Folded {
            Groups far;
            std::vector<Green> green;

            Folded(Tables const& table, int width)
              : green(volume<D>(width)) {
                cube<D>(
                    0, width, [&](Index d) { far[0].push_back({d, int(offset<D>(d, width))}); });
                for (int mask = 0; mask < children; ++mask) {
                    for (auto const& entry : table.far[mask]) {
                        auto d = entry.delta;
                        for (int k = 0; k < D; ++k)
                            d[k] &= width - 1;
                        auto& sum = green[offset<D>(d, width)];
                        auto const& g = table.green[entry.kernel];
                        for (int i = 0; i < Basis::full; ++i)
                            sum[i] += parity(Basis::indices[i], mask) * g[i];
                        if constexpr (D == 2)
                            sum[0] -= 2 * std::log(width);
                    }
                }
            }
        };

        Folded const& folded(int width) const {
            if (width == 2) {
                static Folded const first(*this, 2);
                return first;
            }
            static Folded const second(*this, 4);
            return second;
        }
    };

    template <int D>
    class Tree final : public Fmm {
        using Basis = Cartesian<D>;
        using Tensor = typename Basis::Tensor;
        using Green = typename Basis::Green;
        static constexpr int block = D == 3 ? 4 : 8;
        static constexpr int children = 1 << D;

        struct Level {
            int width;    // Boxes per axis.
            std::vector<Tensor> moments;
            std::vector<unsigned char> active;
            double logarithm;

            explicit Level(int width)
              : width(width)
              , moments(volume<D>(width))
              , active(moments.size())
              , logarithm(D == 2 ? -2 * std::log(width) : 0) {}
        };

        static Tables<D> const& tables() {
            static Tables<D> const data;
            return data;
        }

        int const n, side;
        bool const periodic;
        Tables<D> const& table;
        std::vector<Level> levels;
        std::vector<Tensor> samples;
        struct Neighbor {
            Index delta;
            std::size_t center;
        };
        int pitch;
        std::vector<Neighbor> neighbors;
        std::vector<double> direct;

        void setupDirect() {
            int const width = n / side;
            double const shift = D == 2 ? -2 * std::log(n) : 0;
            auto const weight = [&](Index x) {
                int const r2 = norm2(x);
                double const value =
                    r2 ? (D == 3 ? -1 / std::sqrt(r2) : std::log(r2)) : table.kernel.self;
                return value + shift;
            };
            if (periodic && width <= 2) {
                // Multiple near images also coincide when the entire domain
                // fits in one or two leaves per axis. Fold their stencils so
                // each physical source cell is visited once per target.
                int const center = side - 1;
                pitch = 2 * center + 1;
                auto const stride = volume<D>(pitch);
                direct.resize(volume<D>(width) * stride);
                cube<D>(0, width, [&](Index d) {
                    neighbors.push_back({d,
                        offset<D>(d, width) * stride + offset<D>({center, center, center}, pitch)});
                });
                for (auto delta : table.near) {
                    Index d{};
                    for (int k = 0; k < D; ++k) {
                        d[k] = delta[k] & (width - 1);
                        delta[k] *= side;
                    }
                    auto const start = offset<D>(d, width) * stride;
                    cube<D>(-center, center + 1, [&](Index x) {
                        auto const i = offset<D>(x + Index{center, center, center}, pitch);
                        direct[start + i] += weight(delta + x);
                    });
                }
            } else {
                int const center = 3 * side - 1;
                pitch = 2 * center + 1;
                direct.resize(volume<D>(pitch));
                cube<D>(-center, center + 1, [&](Index x) {
                    direct[offset<D>(x + Index{center, center, center}, pitch)] = weight(x);
                });
                for (auto delta : table.near) {
                    Index origin{};
                    for (int d = 0; d < D; ++d)
                        origin[d] = center + side * delta[d];
                    neighbors.push_back({delta, offset<D>(origin, pitch)});
                }
            }
        }

        // Return the physical source index while preserving the *unwrapped*
        // displacement for the corresponding kernel, including on tiny grids
        // where several different images map to the same box.
        std::size_t sourceBox(Level const& level, Index x) const {
            for (int d = 0; d < D; ++d) {
                if (periodic)
                    x[d] &= level.width - 1;
                else if (x[d] < 0 || x[d] >= level.width)
                    return level.moments.size();
            }
            return offset<D>(x, level.width);
        }

        // P2M and M2M. Coordinates of sources are negated. Reflection in
        // all axes reverses the divided-power table in linear cell order.
        void upward(std::span<double const> rho) {
            auto& leaf = levels.back();
            cube<D>(0, leaf.width, [&](Index box) {
                auto const b = offset<D>(box, leaf.width);
                auto& m = leaf.moments[b];
                m.fill(0);
                leaf.active[b] = 0;
                auto const start = side * offset<D>(box, n);
                cube<D>(0, side, [&](Index cell) {
                    auto const mass = rho[start + offset<D>(cell, n)];
                    if (mass == 0)
                        return;
                    leaf.active[b] = 1;
                    auto const& sample = samples[samples.size() - 1 - offset<D>(cell, side)];
                    for (int i = 0; i < Basis::size; ++i)
                        m[i] += mass * sample[i];
                });
            });
            for (int depth = int(levels.size()) - 2; depth >= 0; --depth) {
                auto& parent = levels[depth];
                auto const& fine = levels[depth + 1];
                cube<D>(0, parent.width, [&](Index box) {
                    auto const b = offset<D>(box, parent.width);
                    Green raw{};
                    parent.active[b] = 0;
                    cube<D>(0, 2, [&](Index child) {
                        auto const c = offset<D>(box + box + child, fine.width);
                        if (fine.active[c]) {
                            parent.active[b] = 1;
                            Basis::shiftSource(fine.moments[c],
                                table.shift[children - 1 - offset<D>(child, 2)], raw);
                        }
                    });
                    parent.moments[b] = Basis::reduce(raw);
                });
            }
        }

        // The near field is a small, translation-invariant stencil. Process a
        // contiguous row of targets per source. No square roots in this loop.
        template <int B>
        void evaluate(
            Mesh& mesh, std::span<double const> rho, Index box, Tensor const& local) const {
            auto const& leaf = levels.back();
            std::array<double, volume<D>(B)> values{};
            for (auto const& [delta, center] : neighbors) {
                auto const s = sourceBox(leaf, box - delta);
                if (s == leaf.active.size() || !leaf.active[s])
                    continue;
                Index source = box - delta;
                for (int d = 0; d < D; ++d)
                    source[d] &= leaf.width - 1;
                auto const start = B * offset<D>(source, n);
                cube<D>(0, B, [&](Index cell) {
                    double const mass = rho[start + offset<D>(cell, n)];
                    if (mass == 0)
                        return;
                    auto const* weights = direct.data() + center - offset<D>(cell, pitch);
                    for (int i = 0; i < B; ++i) {
                        for (int j = 0; j < (D == 3 ? B : 1); ++j) {
                            auto const row = D == 3 ? i * B + j : i;
                            auto const* kernel = weights + (D == 3 ? i * pitch + j : i) * pitch;
                            for (int k = 0; k < B; ++k)
                                values[row * B + k] += mass * kernel[k];
                        }
                    }
                });
            }
            cube<D>(0, B, [&](Index cell) {
                Index x{};
                for (int d = 0; d < D; ++d) {
                    x[d] = B * box[d] + cell[d];
                    if (x[d] < -mesh.layers || x[d] >= n + mesh.layers)
                        return;
                }
                auto const i = offset<D>(cell, B);
                double const far =
                    std::inner_product(local.begin(), local.end(), samples[i].begin(), 0.);
                mesh.phi[mesh.cell(x[0], x[1], x[2])] = values[i] + (D == 3 ? far / B : far);
            });
        }

        // Depth-first traversal keeps only one local expansion per level.
        // Empty boxes outside the isolated domain supply the gradient ghosts.
        void downward(Mesh& mesh, std::span<double const> rho, int depth, Index box,
            Tensor const& local) const {
            if (depth + 1 == int(levels.size())) {
                if (side == block)
                    evaluate<block>(mesh, rho, box, local);
                else if constexpr (D == 2) {
                    if (side == 4)
                        evaluate<4>(mesh, rho, box, local);
                    else
                        evaluate<2>(mesh, rho, box, local);
                } else
                    evaluate<2>(mesh, rho, box, local);
                return;
            }
            Green const parent = Basis::expand(local);
            auto const& level = levels[depth + 1];
            cube<D>(0, 2, [&](Index child) {
                Index const target = box + box + child;
                for (int d = 0; d < D; ++d)
                    if (target[d] < -1 || target[d] > level.width)
                        return;
                auto const c = offset<D>(child, 2);
                auto field = Basis::shiftLocal(parent, table.shift[c]);
                auto const* folded =
                    periodic && level.width <= 4 ? &table.folded(level.width) : nullptr;
                auto const& groups = folded ? folded->far : table.far;
                auto const& green = folded ? folded->green : table.green;
                for (int mask = 0; mask < children; ++mask) {
                    if (groups[mask].empty())
                        continue;
                    auto const& sign = table.signs[mask ^ c];
                    Tensor part{};
                    for (auto const& entry : groups[mask]) {
                        auto const delta = Tables<D>::reflect(entry.delta, c);
                        auto const s = sourceBox(level, target - delta);
                        if (s == level.active.size() || !level.active[s])
                            continue;
                        Tensor source;
                        for (int i = 0; i < Basis::size; ++i)
                            source[i] = sign[i] * level.moments[s][i];
                        Basis::contract(green[entry.kernel], source, part);
                        if constexpr (D == 2)
                            if (!folded)
                                part[0] += level.logarithm * source[0];
                    }
                    for (int i = 0; i < Basis::size; ++i)
                        field[i] += sign[i] * part[i];
                }
                downward(mesh, rho, depth + 1, target, field);
            });
        }

    public:
        Tree(int width, bool wrap)
          : n(width)
          , side(std::min(width, block))
          , periodic(wrap)
          , table(tables())
          , samples(volume<D>(side)) {
            for (int w = 1; w <= n / side; w *= 2)
                levels.emplace_back(w);
            cube<D>(0, side,
                [&](Index cell) { samples[offset<D>(cell, side)] = Basis::powers(cell, side); });
            setupDirect();
        }

        void solve(Mesh& mesh, std::span<double const> rho) override {
            upward(rho);
            if (periodic) {
                Tensor root{};
                Basis::contract(table.kernel.periodic, levels.front().moments.front(), root);
                downward(mesh, rho, 0, {}, root);
                long double sum = 0;
                cube<D>(0, n, [&](Index x) { sum += mesh.phi[mesh.cell(x[0], x[1], x[2])]; });
                double const mean = double(sum / rho.size());
                cube<D>(0, n, [&](Index x) { mesh.phi[mesh.cell(x[0], x[1], x[2])] -= mean; });
                cube<D>(-mesh.layers, n + mesh.layers, [&](Index x) {
                    Index y = x;
                    for (int d = 0; d < D; ++d)
                        y[d] &= n - 1;
                    if (x != y)
                        mesh.phi[mesh.cell(x[0], x[1], x[2])] =
                            mesh.phi[mesh.cell(y[0], y[1], y[2])];
                });
            } else {
                cube<D>(-1, 2, [&](Index box) { downward(mesh, rho, 0, box, {}); });
            }
        }
    };

}    // namespace

std::unique_ptr<Fmm> makeFmm(int n, int dimensions, bool periodic) {
    if (dimensions == 2)
        return std::make_unique<Tree<2>>(n, periodic);
    return std::make_unique<Tree<3>>(n, periodic);
}

}    // namespace gravity::detail
