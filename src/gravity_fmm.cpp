// Cartesian FMM for the cell-centered Poisson problem. Box coordinates
// are in units of the current box width. All levels share the same kernels.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gravity_boundary.hpp"
#include "gravity_fmm_kernels.hpp"
#include "gravity_fmm_rows.hpp"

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
    template <int D, int P>
    struct Cartesian {
        static constexpr int degree = P;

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

        // Store only admissible pairs. Both local and source shifts use
        // this table. In the generated M2L rows every index is constant.
        static constexpr auto starts = [] {
            std::array<int, size + 1> row{};
            for (int i = 0; i < size; ++i)
                row[i + 1] = row[i] + count(degree - rank(indices[slots[i]]));
            return row;
        }();

        static constexpr auto sums = [] {
            static_assert(full <= 65536);
            std::array<unsigned short, starts[size]> table{};
            // Use raw array views to keep degree 14 within Clang's constexpr step limit.
            auto const* powers = indices.data();
            auto const* slot = slots.data();
            for (int i = 0; i < size; ++i) {
                int const terms = starts[i + 1] - starts[i];
                auto* row = table.data() + starts[i];
                auto const a = powers[slot[i]];
                for (int j = 0; j < terms; ++j)
                    row[j] = index(a + powers[slot[j]]);
            }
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
                auto const* kernel = g.data() + sums[starts[first] + j];
                for (int k = 0; k < lanes; ++k)
                    row[k] = std::fma(kernel[k], m[j], row[k]);
            }
            std::copy_n(row.begin(), lanes, l.data() + first);
            if constexpr (first + lanes < size)
                contract<first + lanes>(g, m, l);
        }

        static void shiftSource(Tensor const& child, Tensor const& shift, Green& parent) {
            for (int i = 0; i < size; ++i) {
                int const n = rank(indices[slots[i]]);
                double const v = child[i] / (1 << n);
                for (int j = 0; j < count(degree - n); ++j) {
                    auto& entry = parent[sums[starts[i] + j]];
                    entry = std::fma(v, shift[j], entry);
                }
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

    // Use the same separation threshold in the tree and in the subtraction
    // of explicitly represented lattice images from the root Ewald operator.

    template <int D, int P>
    struct Kernel {
        using Basis = Cartesian<D, P>;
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
        explicit Kernel(int near2) {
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

    template <int D, int P>
    struct Tables {
        using Basis = Cartesian<D, P>;
        using Tensor = typename Basis::Tensor;
        using Green = typename Basis::Green;
        static constexpr int children = 1 << D;
        struct Translation {
            Index delta;
            int kernel;
        };

        using Groups = std::array<std::vector<Translation>, children>;
        struct Reflections {
            Index distance;
            unsigned masks;
        };

        Kernel<D, P> kernel;
        int const radius;
        std::vector<Reflections> reflections;
        using Signs = std::array<std::int8_t, Basis::size>;
        std::array<Tensor, children> shift;
        std::array<Signs, children> signs;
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

        explicit Tables(int near2)
          : kernel(near2)
          , radius(int(std::sqrt(near2 - 1))) {
            cube<D>(-radius, radius + 1, [&](Index delta) {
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
            int const width = 2 * radius + 2;
            std::vector<int> keys(volume<D>(width));
            for (Index parent : near)
                cube<D>(0, 2, [&](Index source) {
                    Index const r = parent + parent - source;
                    if (norm2(r) < near2)
                        return;
                    int mask = 0;
                    for (int d = 0; d < D; ++d)
                        mask = 2 * mask + (r[d] < 0);
                    Index const positive = reflect(r, mask);
                    int& key = keys[offset<D>(positive, width)];
                    if (!key) {
                        reflections.push_back({positive, 0});
                        key = int(reflections.size());
                    }
                    reflections[key - 1].masks |= 1u << mask;
                    far[mask].push_back({r, key - 1});
                });
            green.reserve(reflections.size());
            for (auto const& entry : reflections)
                green.push_back(Kernel<D, P>::freeGreen(entry.distance));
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
    };

    template <int D, int P>
    class Tree final : public CellSolver {
        using Basis = Cartesian<D, P>;
        using Tensor = typename Basis::Tensor;
        using Green = typename Basis::Green;
        using Geometry = Tables<D, P>;
        using Folded = typename Geometry::Folded;
        static constexpr int children = 1 << D;

        struct Level {
            int width;    // Boxes per axis.
            fmm_kernel::MomentRows<Tensor> moments;
            double logarithm;

            explicit Level(int width)
              : width(width)
              , moments(volume<D>(width))
              , logarithm(D == 2 ? -2 * std::log(width) : 0) {}
        };

        static Tables<D, P> const& tables() {
            static Geometry const data(9);
            return data;
        }

        int const n, side;
        bool const periodic;
        std::unique_ptr<Geometry const> custom;
        Geometry const& table;
        std::unique_ptr<Folded> folded2, folded4;
        std::vector<Level> levels;
        std::vector<Tensor> samples;
        std::vector<unsigned char> orders;

        // Truncate by total rank, symmetrically in the source and target.
        // Shifts, the root and folded periodic tensors always use degree P.
        static void translate(int q, Green const& g, Tensor const& m, Tensor& l) {
            if (q == P) {
                Basis::contract(g, m, l);
                return;
            }
            for (int i = 0; i < Basis::count(q); ++i) {
                auto const terms = Basis::count(q - rank(Basis::indices[Basis::slots[i]]));
                double value = l[i];
                for (int j = 0; j < terms; ++j)
                    value = std::fma(g[Basis::sums[Basis::starts[i] + j]], m[j], value);
                l[i] = value;
            }
        }
        struct Neighbor {
            Index delta;
            std::size_t center;
        };
        int pitch;
        std::vector<Neighbor> neighbors;
        std::vector<double> direct;

        void setupDirect(bool smooth) {
            int const width = n / side;
            double const shift = D == 2 ? -2 * std::log(n) : 0;
            auto const weight = [&](Index x) {
                int const r2 = norm2(x);
                double const value =
                    r2 ? (D == 3 ? -1 / std::sqrt(r2) : std::log(r2)) : table.kernel.self;
                // Smooth 3D density samples only. Remove the leading lattice
                // alias with the negative seven-point Laplacian. The stencil
                // sums to zero and preserves source-target reciprocity.
                constexpr double pi = std::numbers::pi;
                // Cubic lattice sum of |m|^-4 over nonzero integer triples.
                constexpr double weight2 = 16.532315959 / (12 * pi * pi * pi);
                double const correction = r2 == 0 ? 6 * weight2 : r2 == 1 ? -weight2 : 0.;
                return value + shift + (smooth ? correction : 0.);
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
                int const center = (table.radius + 1) * side - 1;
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
            // Dense fields normally require only one probe per box. For a
            // sparse field the empty boxes never enter the tensor loop.
            leaf.moments.clear();
            cube<D>(0, leaf.width, [&](Index box) {
                auto const start = side * offset<D>(box, n);
                bool found = rho[start] != 0;
                if (!found)
                    cube<D>(0, side, [&](Index cell) {
                        found = found || rho[start + offset<D>(cell, n)] != 0;
                    });
                if (found)
                    leaf.moments.mark(offset<D>(box, leaf.width));
            });
            leaf.moments.prepare();
            cube<D>(0, leaf.width, [&](Index box) {
                auto const b = offset<D>(box, leaf.width);
                if (!leaf.moments.active(b))
                    return;
                auto& m = leaf.moments[b];
                m.fill(0);
                auto const start = side * offset<D>(box, n);
                cube<D>(0, side, [&](Index cell) {
                    auto const mass = rho[start + offset<D>(cell, n)];
                    if (mass == 0)
                        return;
                    auto const& sample = samples[samples.size() - 1 - offset<D>(cell, side)];
                    for (int i = 0; i < Basis::size; ++i)
                        m[i] = std::fma(mass, sample[i], m[i]);
                });
            });
            for (int depth = int(levels.size()) - 2; depth >= 0; --depth) {
                auto& parent = levels[depth];
                auto const& fine = levels[depth + 1];
                if (!fine.moments.dense()) {
                    parent.moments.clear();
                    cube<D>(0, fine.width, [&](Index box) {
                        if (fine.moments.active(offset<D>(box, fine.width))) {
                            for (int& x : box)
                                x /= 2;
                            parent.moments.mark(offset<D>(box, parent.width));
                        }
                    });
                }
                parent.moments.prepare(fine.moments.dense());
                cube<D>(0, parent.width, [&](Index box) {
                    auto const b = offset<D>(box, parent.width);
                    if (!parent.moments.active(b))
                        return;
                    Green raw{};
                    cube<D>(0, 2, [&](Index child) {
                        auto const c = offset<D>(box + box + child, fine.width);
                        if (fine.moments.active(c)) {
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
            Index begin{}, end{};
            for (int d = 0; d < D; ++d) {
                begin[d] = std::max(0, -mesh.layers - B * box[d]);
                end[d] = std::min(B, n + mesh.layers - B * box[d]);
            }
            std::array<fmm_kernel::Source, volume<D>(B)> sources;
            for (auto const& [delta, center] : neighbors) {
                auto const s = sourceBox(leaf, box - delta);
                if (s == leaf.moments.size() || !leaf.moments.active(s))
                    continue;
                Index source = box - delta;
                for (int d = 0; d < D; ++d)
                    source[d] &= leaf.width - 1;
                auto const start = B * offset<D>(source, n);
                int size = 0;
                cube<D>(0, B, [&](Index cell) {
                    double const mass = rho[start + offset<D>(cell, n)];
                    if (mass != 0)
                        sources[size++] = {mass, direct.data() + center - offset<D>(cell, pitch)};
                });
                fmm_kernel::direct<D, B>(values.data(), sources.data(), size, pitch, begin, end);
            }
            // Interleave independent dot products along each target row.
            // Visit coefficients in the same order for every target.
            for (int i = begin[0]; i < end[0]; ++i)
                for (int j = D == 3 ? begin[1] : 0; j < (D == 3 ? end[1] : 1); ++j) {
                    int const row = (D == 3 ? i * B + j : i) * B;
                    std::array<double, B> far{};
                    for (int a = 0; a < Basis::size; ++a)
                        for (int k = 0; k < B; ++k)
                            far[k] = std::fma(local[a], samples[row + k][a], far[k]);
                    for (int k = begin[D - 1]; k < end[D - 1]; ++k) {
                        auto const cell = mesh.cell(B * box[0] + i, B * box[1] + (D == 3 ? j : k),
                            D == 3 ? B * box[2] + k : 0);
                        mesh.phi[cell] = values[row + k] + (D == 3 ? far[k] / B : far[k]);
                    }
                }
        }

#if defined(__AVX512F__) || defined(__AVX2__)
        // As in CosmicTiger, make each SIMD lane an independent interaction.
        // Here all lanes can share g: a reflection changes the signs of the
        // source and target moments but leaves the Green index unchanged.
        static constexpr int lanes = fmm_kernel::lanes, count = Basis::size;
        using Lane = fmm_kernel::Lane;
        struct Workspace {
            Lane source[count], part[count], sign[count];
        };
        std::unique_ptr<Workspace> work;
        std::vector<std::array<Tensor, 8>> fields;

        template <int Q = P>
        static void packet(int q, Green const& g, Workspace& w) {
            if constexpr (Q > 6) {
                if (q < Q) {
                    packet<Q - 2>(q, g, w);
                    return;
                }
            }
            fmm_kernel::Rows<Cartesian<3, Q>>::apply(g.data(), w.source, w.part);
        }

        // In a full periodic level each octant owns one lane. No reduction,
        // padding or scattered destination writes in the translation loop.
        void denseM2L(
            Level const& level, Folded const* folded, Index const* target, Tensor* field) const
            requires(D == 3)
        {
            auto const& groups = folded ? folded->far : table.far;
            auto const& green = folded ? folded->green : table.green;
            auto& w = *work;
            for (int base = 0; base < 8; base += lanes) {
                for (int mask = 0; mask < 8; ++mask) {
                    if (groups[mask].empty())
                        continue;
                    for (int i = 0; i < count; ++i) {
                        w.part[i] = Lane{};
                        for (int k = 0; k < lanes; ++k)
                            w.sign[i][k] = table.signs[mask ^ (base + k)][i];
                    }
                    for (auto const& entry : groups[mask]) {
                        Tensor const* input[lanes];
                        for (int k = 0; k < lanes; ++k) {
                            int const c = base + k;
                            auto const delta = Geometry::reflect(entry.delta, c);
                            input[k] = level.moments.data() + sourceBox(level, target[c] - delta);
                        }
                        int const q = folded ? P : orders[entry.kernel];
                        for (int i = 0; i < Basis::count(q); ++i) {
                            Lane gathered;
                            for (int k = 0; k < lanes; ++k)
                                gathered[k] = (*input[k])[i];
                            w.source[i] = gathered * w.sign[i];
                        }
                        packet(q, green[entry.kernel], w);
                    }
                    for (int i = 0; i < count; ++i) {
                        auto const value = w.part[i] * w.sign[i];
                        for (int k = 0; k < lanes; ++k)
                            field[base + k][i] += value[k];
                    }
                }
            }
        }

        struct Pair {
            Tensor const* input;
            typename Geometry::Signs const* sign;
            Tensor* output;
        };

        void flush(int q, Green const& green, Pair const* pairs, int live) const
            requires(D == 3)
        {
            // A short tail costs less in the original single-pair loop.
            if (live < lanes / 4 + 1) {
                for (int k = 0; k < live; ++k) {
                    auto const& [input, sign, output] = pairs[k];
                    Tensor source, part{};
                    for (int i = 0; i < Basis::count(q); ++i)
                        source[i] = (*sign)[i] * (*input)[i];
                    translate(q, green, source, part);
                    for (int i = 0; i < Basis::count(q); ++i)
                        (*output)[i] += (*sign)[i] * part[i];
                }
                return;
            }
            auto& w = *work;
            for (int i = 0; i < Basis::count(q); ++i) {
                w.source[i] = Lane{};
                w.part[i] = Lane{};
            }
            for (int k = 0; k < live; ++k)
                for (int i = 0; i < Basis::count(q); ++i)
                    w.source[i][k] = (*pairs[k].input)[i] * (*pairs[k].sign)[i];
            packet(q, green, w);
            // Several lanes may contribute to the same target.
            for (int k = 0; k < live; ++k)
                for (int i = 0; i < Basis::count(q); ++i)
                    (*pairs[k].output)[i] += w.part[i][k] * (*pairs[k].sign)[i];
        }

        // Compact active pairs from all reflections sharing one Green tensor.
        // A signed box with vanishing monopole can still have higher moments.
        void sparseM2L(Level const& level, Index const* target, unsigned valid, Tensor* field) const
            requires(D == 3)
        {
            for (std::size_t k = 0; k < table.reflections.size(); ++k) {
                auto const& [distance, masks] = table.reflections[k];
                Pair pairs[lanes];
                int live = 0;
                for (unsigned m = masks; m; m &= m - 1) {
                    for (unsigned bits = valid; bits; bits &= bits - 1) {
                        int const c = std::countr_zero(bits);
                        int const mask = std::countr_zero(m) ^ c;
                        auto const delta = Geometry::reflect(distance, mask);
                        auto const s = sourceBox(level, target[c] - delta);
                        if (s == level.moments.size() || !level.moments.active(s))
                            continue;
                        pairs[live++] = {&level.moments[s], &table.signs[mask], field + c};
                        if (live == lanes) {
                            flush(orders[k], table.green[k], pairs, live);
                            live = 0;
                        }
                    }
                }
                if (live)
                    flush(orders[k], table.green[k], pairs, live);
            }
        }
#endif

        // Depth-first traversal bounds local storage by the tree depth.
        // Empty boxes outside the isolated domain supply the gradient ghosts.
        void downward(
            Mesh& mesh, std::span<double const> rho, int depth, Index box, Tensor const& local) {
            if (depth + 1 == int(levels.size())) {
                if (side == 8)
                    evaluate<8>(mesh, rho, box, local);
                else if (side == 4)
                    evaluate<4>(mesh, rho, box, local);
                else
                    evaluate<2>(mesh, rho, box, local);
                return;
            }
            Green const parent = Basis::expand(local);
            auto const& level = levels[depth + 1];
            auto const* folded = level.width == 2 ? folded2.get() :
                level.width == 4                  ? folded4.get() :
                                                    nullptr;
#if defined(__AVX512F__) || defined(__AVX2__)
            if constexpr (D == 3) {
                if (level.moments.dense() || !folded) {
                    auto* field = fields[depth].data();
                    Index target[8];
                    unsigned valid = 0;
                    cube<3>(0, 2, [&](Index child) {
                        auto const c = offset<3>(child, 2);
                        target[c] = box + box + child;
                        for (int d = 0; d < 3; ++d)
                            if (target[c][d] < -1 || target[c][d] > level.width)
                                return;
                        valid |= 1u << c;
                        field[c] = Basis::shiftLocal(parent, table.shift[c]);
                    });
                    if (periodic && level.moments.dense())
                        denseM2L(level, folded, target, field);
                    else
                        sparseM2L(level, target, valid, field);
                    for (unsigned bits = valid; bits; bits &= bits - 1) {
                        int const c = std::countr_zero(bits);
                        downward(mesh, rho, depth + 1, target[c], field[c]);
                    }
                    return;
                }
            }
#endif
            cube<D>(0, 2, [&](Index child) {
                Index const target = box + box + child;
                for (int d = 0; d < D; ++d)
                    if (target[d] < -1 || target[d] > level.width)
                        return;
                auto const c = offset<D>(child, 2);
                auto field = Basis::shiftLocal(parent, table.shift[c]);
                auto const& groups = folded ? folded->far : table.far;
                auto const& green = folded ? folded->green : table.green;
                for (int mask = 0; mask < children; ++mask) {
                    if (groups[mask].empty())
                        continue;
                    auto const& sign = table.signs[mask ^ c];
                    Tensor part{};
                    for (auto const& entry : groups[mask]) {
                        auto const delta = Tables<D, P>::reflect(entry.delta, c);
                        auto const s = sourceBox(level, target - delta);
                        if (s == level.moments.size() || !level.moments.active(s))
                            continue;
                        Tensor source;
                        for (int i = 0; i < Basis::size; ++i)
                            source[i] = sign[i] * level.moments[s][i];
                        translate(folded ? P : orders[entry.kernel], green[entry.kernel],
                            source, part);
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
        Tree(int width, bool wrap, FmmOptions tune)
          : n(width)
          , side(std::min(width, tune.leaf ? tune.leaf : (D == 3 ? 4 : 8)))
          , periodic(wrap)
          , custom(tune.separation2 == 9 ? nullptr : std::make_unique<Geometry>(tune.separation2))
          , table(custom ? *custom : tables())
          , samples(volume<D>(side)) {
            if (periodic && n / side >= 2)
                folded2 = std::make_unique<Folded>(table, 2);
            if (periodic && n / side >= 4)
                folded4 = std::make_unique<Folded>(table, 4);
            for (int w = 1; w <= n / side; w *= 2)
                levels.emplace_back(w);
#if defined(__AVX512F__) || defined(__AVX2__)
            if (D == 3 && levels.size() > 1) {
                work = std::make_unique<Workspace>();
                fields.resize(levels.size() - 1);
            }
#endif
            cube<D>(0, side,
                [&](Index cell) { samples[offset<D>(cell, side)] = Basis::powers(cell, side); });
            setupDirect(tune.smooth);
            orders.reserve(table.reflections.size());
            for (auto const& entry : table.reflections) {
                int q = P;
                for (int cut : tune.degreeCuts2) {
                    if (!cut || norm2(entry.distance) < cut)
                        break;
                    q -= 2;
                }
                orders.push_back(q);
            }
        }

        void solve(Mesh& mesh, std::span<double const> rho) override {
            upward(rho);
            if (periodic) {
                Tensor root{};
                if (levels.front().moments.active(0))
                    Basis::contract(table.kernel.periodic, levels.front().moments[0], root);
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

std::unique_ptr<CellSolver> makeFmm(int n, int dimensions, bool periodic, FmmOptions tune) {
    if (dimensions == 2)
        return std::make_unique<Tree<2, 12>>(n, periodic, tune);
    switch (tune.degree) {
    case 6:
        return std::make_unique<Tree<3, 6>>(n, periodic, tune);
    case 8:
        return std::make_unique<Tree<3, 8>>(n, periodic, tune);
    case 10:
        return std::make_unique<Tree<3, 10>>(n, periodic, tune);
    case 12:
        return std::make_unique<Tree<3, 12>>(n, periodic, tune);
    case 14:
        return std::make_unique<Tree<3, 14>>(n, periodic, tune);
    default:
        throw std::invalid_argument("Unsupported FMM degree");
    }
}

}    // namespace gravity::detail
