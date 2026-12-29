#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#if __has_include(<experimental/simd>)
#include <experimental/simd>
#endif
#include <limits>
#include <memory>
#include <numbers>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#include "cuda_gravity.hpp"
#endif
#include "gravity.hpp"
#include "gravity_boundary.hpp"
#include "gravity_gradient.hpp"
#include "gravity_simd.hpp"
#include "multigrid.hpp"
#include "stellar_profile.hpp"

namespace gravity {
namespace {

#if __has_include(<experimental/simd>)
    using Row = std::experimental::native_simd<double>;
    constexpr int nativeWidth = Row::size();
    using HalfRow = std::experimental::resize_simd_t<(nativeWidth + 1) / 2, Row>;
#else
    constexpr int nativeWidth = 1;
#endif
    using detail::load;
    using detail::store;

    void scaleField(std::span<double> dest, std::span<double const> src, double factor) {
        detail::forRow(std::size_t(0), src.size(), [&]<typename V>(std::size_t i) {
            store(&dest[i], factor * load<V>(&src[i]));
        });
    }

    // An uncentered Hermite plane needs just the peak. The scalar source
    // can alias the RHS, so read each pack before storing its centered value.
    double sourcePeak(std::span<double const> density, std::span<double> centered = {},
        double background = 0., double correction = 0.) {
        double peak = 0;
        detail::forRow(std::size_t(0), density.size(), [&]<typename V>(std::size_t i) {
            using std::abs;
            V value = load<V>(&density[i]);
            if (!centered.empty()) {
                value = (value - background) - correction;
                store(&centered[i], value);
            }
            if constexpr (std::is_same_v<V, double>)
                peak = std::max(peak, abs(value));
            else
                peak = std::max(peak, hmax(abs(value)));
        });
        return peak;
    }

    // The near-shell multiplier is an exact power of two. Fuse only
    // this difference, keeping shell sums and residual reductions in order.
    template <int weight, class V>
    V stencilDifference(V near, V far) {
        static_assert(weight == 8 || weight == 16);
#ifdef FP_FAST_FMA
        using std::fma;
        return fma(V(double(weight)), near, -far);
#else
        return weight * near - far;
#endif
    }

    using multigrid::Layout;
    using multigrid::cycle;

    // Four-color 16-cell rows and two-color 8-cell rows have four members per color.
    constexpr int packWidth(int n, int order) {
        return n == 4 * order ? std::min(4, nativeWidth) : nativeWidth;
    }

    struct Level : detail::Mesh {
        std::vector<double> rhs;
        double *rowScratch = nullptr;    // Shared by all vectorized levels.
        bool periodic;
        double reflection;

        Level(int width, int finest, bool wrap, int order, int dimensions = 3)
          : Mesh(width, width == finest ? order / 2 : 1, dimensions)
          , rhs(std::size_t(n) * n * (dimensions == 3 ? n : 1))
          , periodic(wrap)
          // The Dirichlet plane stays half a fine cell outside the box. Linear
          // interpolation through zero there fixes the coarse error ghosts.
          , reflection(double(n - finest) / (n + finest)) {}

        template <int colors = 0>
        void updateGhosts() {
            if (!periodic && reflection == 0) {
                return;    // Preserve the inhomogeneous fine boundary.
            }
            STELLAR_REGION(ghosts, n);
            // Include the previously filled edges for trilinear interpolation.
            for (int d = 0; d < 3; ++d) {
                if constexpr (colors != 0) {
                    if (d == 2) {
                        // Wrapping by n leaves the residue class unchanged.
                        int const run = pitch / colors;
                        for (std::size_t p = 0; p < phi.size(); p += pitch) {
                            if (!periodic) {
                                // Coarse Dirichlet levels have one ghost on each side.
                                phi[p] = reflection * phi[p + run];
                                phi[p + pitch - 1] = reflection * phi[p + run - 1];
                                continue;
                            }
                            for (int l = 0; l < colors / 2; ++l) {
                                auto const lo = p + l * run, hi = lo + pitch / 2;
                                phi[lo] = phi[lo + run - 1];
                                phi[hi + run - 1] = phi[hi];
                            }
                        }
                        break;
                    }
                }
                auto const step = stride[d];
                auto const block = step * pitch;
                for (std::size_t base = 0; base < phi.size(); base += block) {
                    for (std::size_t p = base; p < base + step; ++p) {
                        if (periodic) {
                            for (int l = 0; l < layers; ++l) {
                                phi[p + l * step] = phi[p + (l + n) * step];
                                phi[p + (l + n + layers) * step] = phi[p + (l + layers) * step];
                            }
                        } else {
                            phi[p] = reflection * phi[p + step];
                            phi[p + (n + 1) * step] = reflection * phi[p + n * step];
                        }
                    }
                }
            }
        }

        template <int order, typename V = double>
        V neighbors(std::size_t p) const {
            auto const shell = [&](int r) {
                auto const pair = [&](std::size_t s) {
                    return load<V>(phi.data() + p - s) + load<V>(phi.data() + p + s);
                };
                return pair(r * stride[0]) + pair(r * stride[1]) + pair(r);
            };
            if constexpr (order == 4) {
                return stencilDifference<16>(shell(1), shell(2)) * (1.0 / 12);
            }
            return shell(1);
        }

        template <int order>
        static constexpr double diagonal = order == 4 ? 7.5 : 6.0;

        template <int order, typename V = double>
        V defect(std::size_t p, std::size_t b) const {
            return load<V>(rhs.data() + b) + neighbors<order, V>(p) -
                diagonal<order> * load<V>(phi.data() + p);
        }

        void markSweep(bool reverse) const {
            if (reverse)
                STELLAR_REGION(reverse, n);
            else
                STELLAR_REGION(forward, n);
        }

        // Color by (k-i-j) modulo 2 or 4 so even the distance-two
        // neighbors of the 13-point stencil always have a different color.
        template <int order, bool reverse = false>
        void smoothScalar(int sweeps) {
            for (int pass = 0; pass < order * sweeps; ++pass) {
                markSweep(reverse);
                int const color = reverse ? order - 1 - pass % order : pass % order;
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        auto const start = index(i + 1, j + 1, 1);
                        auto const b = (std::size_t(i) * n + j) * n;
                        for (int k = (i + j + color) % order; k < n; k += order) {
                            phi[start + k] = (rhs[b + k] + neighbors<order>(start + k)) *
                                (1.0 / diagonal<order>);
                        }
                    }
                }
                updateGhosts();
            }
        }

#if __has_include(<experimental/simd>)
        // Each padded row has one extra point per color. The equal runs
        // permit contiguous loads all the way out to the face ghosts.
        template <int colors, bool pack>
        void transposeRows(int line) {
            int const run = line / colors;
            for (std::size_t p = 0; p < phi.size(); p += line) {
                double * const data = phi.data() + p;
                std::copy_n(data, line, rowScratch);
                for (int t = 0; t < run; ++t) {
                    for (int r = 0; r < colors; ++r) {
                        if constexpr (pack) {
                            data[r * run + t] = rowScratch[colors * t + r];
                        } else {
                            data[colors * t + r] = rowScratch[r * run + t];
                        }
                    }
                }
            }
        }

        // Each lane visits k = phase + order*t. Only points within one color
        // move together. The next pass sees all writes and refreshed ghosts.
        template <int order, int width>
        void smoothPacked(int sweeps, bool reverse, Layout layout) {
            constexpr int lanes = packWidth(width, order);
            using Pack = std::experimental::simd<double,
                std::experimental::simd_abi::deduce_t<double, lanes>>;
            int const side = width ? width : n;
            int const line = side + order;
            int const run = line / order;
            auto const offset = [run](int k) { return (k % order) * run + k / order; };
            auto const sx = std::size_t(line) * line;
            auto const sy = std::size_t(line);
            constexpr auto flags = std::experimental::element_aligned;
            if (layout != Layout::packedInput) {
                markSweep(reverse);
                transposeRows<order, true>(line);
            }
            for (int pass = 0; pass < order * sweeps; ++pass) {
                markSweep(reverse);
                int const color = reverse ? order - 1 - pass % order : pass % order;
                for (int i = 0; i < side; ++i) {
                    for (int j = 0; j < side; ++j) {
                        int const phase = (i + j + color) % order;
                        constexpr int depth = order / 2;
                        auto * const base = phi.data() + (i + depth) * sx + (j + depth) * sy;
                        auto const * const source =
                            rhs.data() + (std::size_t(i) * side + j) * side + phase;
                        for (int t = 0; t < side / order; t += lanes) {
                            auto * const p = base + offset(phase + depth) + t;
                            auto const shell = [&](int r) {
                                return (Pack(p - r * sx, flags) + Pack(p + r * sx, flags)) +
                                    (Pack(p - r * sy, flags) + Pack(p + r * sy, flags)) +
                                    (Pack(base + offset(phase + depth - r) + t, flags) +
                                        Pack(base + offset(phase + depth + r) + t, flags));
                            };
                            Pack const b([&](auto l) { return source[order * (t + l)]; });
                            Pack values = shell(1);
                            if constexpr (order == 4)
                                values = stencilDifference<16>(values, shell(2)) * (1.0 / 12);
                            Pack const next = (b + values) * (1.0 / diagonal<order>);
                            next.copy_to(p, flags);
                        }
                    }
                }
                updateGhosts<order>();
            }
            if (layout != Layout::packedOutput) {
                markSweep(reverse);
                transposeRows<order, false>(line);
            }
        }
#endif

        template <int order, bool reverse>
        void smoothRows(int sweeps, Layout layout) {
#if __has_include(<experimental/simd>)
            if (rowScratch) {
                // Unroll rows with four or eight points of each color.
                if (n == 4 * order) {
                    smoothPacked<order, 4 * order>(sweeps, reverse, layout);
                } else if (n == 8 * order) {
                    smoothPacked<order, 8 * order>(sweeps, reverse, layout);
                } else {
                    smoothPacked<order, 0>(sweeps, reverse, layout);
                }
                return;
            }
#endif
            smoothScalar<order, reverse>(sweeps);
        }

        template <int order, bool reverse = false>
        void smooth(int sweeps, Layout layout = Layout::canonical) {
#ifdef OCTOII_SMOOTHER_TIMING
            if constexpr (order == 4) {
                stellar_profile::SmootherTimer timer;
                return smoothRows<order, reverse>(sweeps, layout);
            }
#endif
            smoothRows<order, reverse>(sweeps, layout);
        }

        // Fuse the defect and its restriction so no residual volume is needed.
        // The stencil is scaled by h^2. A coarse source is 4 times the mean.
        template <int order, bool packed>
        double residualRows(Level *coarse) const {
            constexpr int width = packed ? nativeWidth : 2;
            double norm2 = 0;
            std::size_t cell = 0;
            for (int i = 0; i < n; i += 2) {
                for (int j = 0; j < n; j += 2) {
                    for (int k = 0; k < n; k += width) {
                        std::array<std::array<double, width>, 4> rows;
                        for (int q = 0; q < 4; ++q) {
                            int const x = i + q / 2, y = j + q % 2;
                            auto const b = (std::size_t(x) * n + y) * n + k;
                            auto const p = index(x + 1, y + 1, k + 1);
#if __has_include(<experimental/simd>)
                            if constexpr (packed) {
                                store(rows[q].data(), defect<order, Row>(p, b));
                                continue;
                            }
#endif
                            rows[q] = {defect<order>(p, b), defect<order>(p + 1, b + 1)};
                        }
                        // Keep the original 2x2x2 addition order, including
                        // the scalar convergence norm. Restriction needs no norm.
                        for (int z = 0; z < width; z += 2) {
                            if (coarse) {
                                double sum = 0;
                                for (auto const &r : rows)
                                    sum = (sum + r[z]) + r[z + 1];
                                coarse->rhs[cell++] = 0.5 * sum;
                            } else {
                                for (auto const &r : rows) {
                                    norm2 += r[z] * r[z];
                                    norm2 += r[z + 1] * r[z + 1];
                                }
                            }
                        }
                    }
                }
            }
            return norm2;
        }

        template <int order>
        double residual(Level *coarse) const {
            if constexpr (nativeWidth > 1) {
                if (rowScratch && n % nativeWidth == 0)
                    return residualRows<order, true>(coarse);
            }
            return residualRows<order, false>(coarse);
        }

        // A coarse RHS is scaled by (2h)^2 instead of h^2. The adjoint
        // restriction is therefore 4/8 times the transpose of addCorrection.
        // Fold each coarse ghost contribution into its owner while scattering.
        template <int order>
        void restrictAdjoint(Level& coarse) const {
            int const m = coarse.n;
            struct Neighbor {
                int index;
                double weight;
            };
            auto const neighbor = [&](int i) -> Neighbor {
                int const j = i / 2 + (i % 2 ? 1 : -1);
                if (j >= 0 && j < m) {
                    return {j, 1};
                }
                if (periodic) {
                    return {j < 0 ? m - 1 : 0, 1};
                }
                return {i / 2, coarse.reflection};
            };
            auto& v = coarse.rhs;
            std::fill(v.begin(), v.end(), 0);
            auto const low = neighbor(0), high = neighbor(n - 1);
            for (int i = 0; i < n; ++i) {
                auto const x = neighbor(i);
                for (int j = 0; j < n; ++j) {
                    auto const y = neighbor(j);
                    auto const row = [m](int a, int b) { return (std::size_t(a) * m + b) * m; };
                    auto const a = row(i / 2, j / 2), b = row(x.index, j / 2);
                    auto const c = row(i / 2, y.index), d = row(x.index, y.index);
                    auto const scatter = [&]<typename V>(int z, V r) {
                        r *= 1.0 / 128;
                        auto const add = [&](std::size_t row, V value) {
                            auto * const dest = v.data() + row + z;
                            store(dest, load<V>(dest) + value);
                        };
                        add(a, 9 * r);
                        add(b, 3 * x.weight * r);
                        add(c, 3 * y.weight * r);
                        add(d, x.weight * y.weight * r);
                    };
                    auto const p = index(i + 1, j + 1, 1);
                    auto const start = (std::size_t(i) * n + j) * n;
                    // Contract the [1,3,3,1] stencil in z first. Each fine
                    // residual is evaluated once, with no scratch volume.
#if __has_include(<experimental/simd>)
                    if (rowScratch && n % nativeWidth == 0) {
                        double * const r = rowScratch + 1;
                        r[-1] = r[n] = 0;
                        for (int k = 0; k < n; k += nativeWidth)
                            store(r + k, defect<order, Row>(p + k, start + k));
                        scatter(low.index, low.weight * r[0]);
                        for (int k = 0; k < n; k += nativeWidth) {
                            auto const sample = [&](int offset) {
                                auto const * const src = r + k + offset;
                                return HalfRow([&](auto l) { return src[2 * l]; });
                            };
                            scatter(k / 2, sample(-1) + 3 * (sample(0) + sample(1)) + sample(2));
                        }
                        scatter(high.index, high.weight * r[n - 1]);
                        continue;
                    }
#endif
                    double prev = 0, left = defect<order>(p, start);
                    scatter(low.index, low.weight * left);
                    for (int k = 0; k < n; k += 2) {
                        double const right = defect<order>(p + k + 1, start + k + 1);
                        double const next = k + 2 < n ?
                            defect<order>(p + k + 2, start + k + 2) : 0;
                        scatter(k / 2, prev + 3 * (left + right) + next);
                        prev = right;
                        left = next;
                    }
                    scatter(high.index, high.weight * prev);
                }
            }
        }

#ifdef OCTOII_CUDA
        // The device wraps periodic indices directly, so only the compact
        // interior is downloaded. Expand in place from the last row back.
        // Each padded row starts beyond its compact counterpart's end.
        void unpackPeriodic() {
            auto const sum = std::accumulate(phi.begin(), phi.begin() + rhs.size(), 0.L);
            double const mean = double(sum / rhs.size());
            for (int i = n; i > 0; --i) {
                for (int j = n; j > 0; --j) {
                    auto const src = (std::size_t(i - 1) * n + j - 1) * n;
                    auto const dst = index(i, j, 1);
                    detail::forRow(0, n, [&]<typename V>(int k) {
                        store(phi.data() + dst + k, load<V>(phi.data() + src + k) - mean);
                    });
                }
            }
            updateGhosts();
        }
#endif

        void fixGauge() {
            long double sum = 0;
            for (int i = 1; i <= n; ++i) {
                for (int j = 1; j <= n; ++j) {
                    auto const p = index(i, j, 1);
                    for (int k = 0; k < n; ++k) {
                        sum += phi[p + k];
                    }
                }
            }
            double const mean = double(sum / rhs.size());
            for (double& value : phi) {
                value -= mean;
            }
        }
    };

}    // namespace

struct Solver::Impl {
    Options opts;
    double h;
    std::unique_ptr<double[]> rowScratch;
    std::vector<Level> levels;
    std::unique_ptr<detail::CellSolver> cells;
#ifdef OCTOII_CUDA
    std::optional<astro_cuda::Gravity> gpu;
#endif
    std::vector<double> fields;
    int components = 1;
    bool wideGradient;
#ifdef OCTOII_JAMES
    std::unique_ptr<detail::James> james;
#endif

    Impl(int n, double length, Options options)
      : opts(options) {
        bool const fft = opts.method == Method::fft || opts.method == Method::p3m;
        if (opts.p3mClouds && (opts.method != Method::p3m || opts.boundary != Boundary::periodic))
            throw std::invalid_argument("P3M cloud filtering requires periodic P3M gravity");
        if ((opts.order != 2 && opts.order != 4 && !(fft && opts.order == 6)) || n < opts.order ||
            !std::has_single_bit(unsigned(n)) ||
            std::size_t(n + 6) > std::vector<double>().max_size() / (n + 6) / (n + 6) ||
            !(length > 0 && std::isfinite(length)) ||
            !(opts.gravitationalConstant > 0 && std::isfinite(opts.gravitationalConstant)) ||
            !(opts.tolerance > 0 && opts.tolerance < 1) || opts.maxCycles < 1 ||
            opts.symmetricCycles < 0) {
            throw std::invalid_argument(
                "Gravity requires order 2 or 4 (also 6 for FFT/P3M), power-of-two width >= order, "
                "positive length and G, and valid convergence limits");
        }
        h = length / n;
        wideGradient = detail::needsWideGradient(h);
        if (h == 0)
            throw std::invalid_argument("Gravity cell width underflows");
        if (opts.method == Method::fmm || fft) {
            if ((opts.dimensions != 2 && opts.dimensions != 3) || opts.hermiteDegree ||
                opts.symmetricCycles || (opts.boundary != Boundary::periodic &&
                    opts.boundary != Boundary::multipole && opts.boundary != Boundary::james))
                throw std::invalid_argument("FMM and Fourier solvers require scalar 2D or 3D gravity, a known "
                    "boundary and no fixed multigrid cycles");
            auto const& tune = opts.fmm;
            bool const periodic = opts.boundary == Boundary::periodic;
            if (fft) {
#ifdef OCTOII_GRAVITY_FFTW
                cells = detail::makeFft(n, opts);
                levels.emplace_back(n, n, periodic, opts.order, opts.dimensions);
                return;
#else
                throw std::invalid_argument("FFT and P3M gravity require a build with FFTW3");
#endif
            }
            if (tune.degree < 6 || tune.degree > 14 || tune.degree % 2 || tune.separation2 < 4 ||
                tune.separation2 > 16 || (tune.leaf != 0 && tune.leaf != 4 && tune.leaf != 8) ||
                (opts.dimensions == 2 && tune != FmmOptions{.degreeCuts2 = tune.degreeCuts2}) ||
                (tune.smooth && opts.order != 4))
                throw std::invalid_argument("Unsupported FMM expansion, separation, leaf or "
                                            "smooth-density setting");
            int last = tune.separation2 - 1;
            int degree = tune.degree;
            for (int cut : tune.degreeCuts2) {
                if (!cut)
                    last = std::numeric_limits<int>::max();
                else {
                    degree -= 2;
                    if (cut <= last || degree < 6)
                        throw std::invalid_argument("Invalid FMM squared degree cutoffs");
                    last = cut;
                }
            }
            levels.emplace_back(n, n, periodic, tune.smooth ? 6 : opts.order, opts.dimensions);
            cells = detail::makeFmm(n, opts.dimensions, periodic, tune);
            return;
        }
        if (opts.fmm != FmmOptions{})
            throw std::invalid_argument("FMM parameters require the FMM gravity solver");
        if (opts.method != Method::multigrid || opts.dimensions != 3)
            throw std::invalid_argument("Expected 3D multigrid/P3M or 2D/3D FMM/FFT gravity");
        if (opts.hermiteDegree < 0 || opts.hermiteDegree > 3 ||
            (opts.hermiteDegree && opts.boundary == Boundary::james))
            throw std::invalid_argument(
                "Hermite requires degree 1..3 with multipole or periodic boundaries");
        switch (opts.boundary) {
        case Boundary::multipole:
            if (opts.symmetricCycles && !opts.hermiteDegree) {
                throw std::invalid_argument(
                    "Symmetric gravity requires periodic or James boundaries");
            }
            if (opts.degree < 0 || opts.degree > 16) {
                throw std::invalid_argument("Gravity multipole degree must be in [0,16]");
            }
            break;
        case Boundary::james:
#ifdef OCTOII_JAMES
            james = std::make_unique<detail::James>(n, opts.order / 2);
            break;
#else
            throw std::invalid_argument("James boundaries require OCTOII_JAMES=ON and FFTW3");
#endif
        case Boundary::periodic:
            break;
        default:
            throw std::invalid_argument("Unknown gravity boundary");
        }
        if (opts.hermiteDegree) {
            int const r = opts.hermiteDegree + 1;
            components = r * r * r;
            std::size_t const pitch = n + 2;
            if (pitch > fields.max_size() / pitch / pitch / components)
                throw std::length_error("Hermite fields too large");
            fields.resize(components * pitch * pitch * pitch);
        }
#ifdef OCTOII_CUDA
        // Select once per solver. Boundary data and the result live on the
        // host, but only the selected backend needs a coarse hierarchy.
        if (astro_cuda::enabled(std::size_t(n) * n * n)) {
            bool const periodic = opts.boundary == Boundary::periodic;
            levels.emplace_back(n, n, periodic, opts.order);
            gpu.emplace(n, opts.order, periodic);
            return;
        }
#endif
        for (int width = n; width >= 2; width /= 2) {
            levels.emplace_back(width, n, opts.boundary == Boundary::periodic, opts.order);
            int const order = width == n ? opts.order : 2;
            int const lanes = packWidth(width, order);
            if (opts.simdSmoother && lanes > 1 && width % (order * lanes) == 0) {
                if (!rowScratch)
                    rowScratch = std::make_unique_for_overwrite<double[]>(width + order);
                levels.back().rowScratch = rowScratch.get();
            }
        }
    }

    template <int order>
    Convergence poisson(double sourceNorm, [[maybe_unused]] bool screening = false) {
        auto& fine = levels.front();
#ifdef OCTOII_CUDA
        if (gpu) {
            using Pass = astro_cuda::Gravity::Pass;
            Pass pass = Pass::exterior;
            if (fine.periodic)
                pass = Pass::compactPeriodic;
            else if (opts.boundary == Boundary::james)
                pass = screening ? Pass::grounded : Pass::screened;
            auto const [count, relative] = gpu->solvePass(pass, fine.phi.data(), fine.rhs.data(),
                sourceNorm, opts.tolerance, opts.maxCycles, opts.symmetricCycles);
            if (fine.periodic)
                fine.unpackPeriodic();
            return {count, relative};
        }
#endif
        int const fixed = opts.symmetricCycles;
        int const limit = fixed ? fixed : opts.maxCycles;
        for (int count = 1; count <= limit; ++count) {
            if (fixed) {
                cycle<order, true>(levels.data(), count == 1, count == fixed);
                if (count < fixed) {
                    continue;
                }
            } else {
                cycle<order>(levels.data());
            }
            STELLAR_REGION(poisson);
            double const norm = std::sqrt(fine.residual<order>(nullptr));
            if (norm <= opts.tolerance * sourceNorm) {
                if (fine.periodic) {
                    fine.fixGauge();
                }
                return {count, norm / sourceNorm};
            }
            if (!std::isfinite(norm)) {
                break;
            }
        }
        throw std::runtime_error("Gravity multigrid did not converge");
    }

    void restoreUnits(long double scale,
        long double normalization = -4 * std::numbers::pi_v<long double>) {
        auto& fine = levels.front();
        // G and the source scaling may cancel even when 4*pi*G overflows double.
        long double const units =
            normalization * opts.gravitationalConstant * h * h / scale;
        if (units >= std::numeric_limits<double>::min() &&
            units <= std::numeric_limits<double>::max()) {
            scaleField(fine.phi, fine.phi, static_cast<double>(units));
        } else {
            // The potential itself may be representable even if its scale factor is not.
            for (double& value : fine.phi) {
                value = static_cast<double>(value * units);
            }
        }
        if (!opts.hermiteDegree)
            wideGradient = detail::needsWideGradient(h, units, fine.phi, /*interpolate=*/true);
    }

    Result solveHermite(std::span<double const> density, MultipoleMoments *moments = nullptr) {
        auto &fine = levels.front();
        auto const size = fine.rhs.size();
        if (density.size() != components * size)
            throw std::invalid_argument("Expected all tensor density derivatives");

        // The exterior is determined solely by the undifferentiated mass.
        // Differentiate that same expansion for every right-hand side.
        std::optional<detail::Multipoles> exterior;
        double scale = 1.;
        if (!fine.periodic) {
            // Supplied quadrature need not have any mass at cell centers.
            double const peak = moments ? detail::Multipoles::peak(*moments) :
                                          sourcePeak(density.first(size));
            if (!std::isfinite(peak))
                throw std::invalid_argument("Nonfinite gravity source");
            int exponent;
            std::frexp(peak, &exponent);
            scale = std::ldexp(-1., std::clamp(-exponent, -1022, 1023));
            if (moments) {
                exterior.emplace(fine.n, std::move(*moments), opts.degree, scale);
            } else {
                scaleField(fine.rhs, density.first(size), scale);
                exterior.emplace(fine.n, fine.rhs, opts.degree);
            }
        }
        Result result;
        result.outsideExpansion = exterior && exterior->outside();
        int const r = opts.hermiteDegree + 1;
        double const length = fine.n * h;
        int const lengthExponent = std::ilogb(length);
        double const fraction = std::ldexp(length, -lengthExponent);
        int const massShift = std::ilogb(-scale);
        std::size_t const pitch = fine.n + 2;
        // Expand compact inputs into ghosted planes in reverse order. This
        // permits aliasing the input with fields and leaves Phi in fine.phi.
        for (int q = components - 1; q >= 0; --q) {
            auto const input = density.subspan(q * size, size);
            Convergence stats;
            if (fine.periodic) {
                stats = solveScalar(input).final;
            } else {
                std::fill(fine.phi.begin(), fine.phi.end(), 0.);
                // Each derivative contributes 1/length. Leave the power of
                // two out of the exterior evaluation so even a high derivative
                // can be squared safely when computing the residual norm.
                std::array<int, 3> const powers{q / (r * r), q / r % r, q % r};
                exterior->fill(fine, powers, fraction);
                int const order = powers[0] + powers[1] + powers[2];
                int const boundaryShift = massShift + order * lengthExponent;
                int shift = boundaryShift;
                if (q != 0 || moments) {
                    // The plane can be independent of the exterior mass. Pick
                    // common units for the source and the harmonic forcing.
                    double const peak = sourcePeak(input);
                    if (!std::isfinite(peak))
                        throw std::invalid_argument("Nonfinite Hermite source");
                    if (peak > 0) {
                        shift = -std::ilogb(peak);
                        if (shift > boundaryShift &&
                            std::ranges::any_of(fine.phi, [](double x) { return x != 0; }))
                            shift = boundaryShift;
                    }
                }
                if (shift < boundaryShift) {
                    double const factor = std::ldexp(1., shift - boundaryShift);
                    scaleField(fine.phi, fine.phi, factor);
                }
                long double const planeScale = std::ldexp(-1.L, shift);
                if (shift >= -1022 && shift <= 1023) {
                    scaleField(fine.rhs, input, static_cast<double>(planeScale));
                } else {
                    for (std::size_t p = 0; p < size; ++p)
                        fine.rhs[p] = std::ldexp(-input[p], shift);
                }
                // A vanishing density derivative can have a nonzero harmonic
                // solution. Include the inhomogeneous ghosts in the norm.
                double const norm = std::sqrt(
                    opts.order == 4 ? fine.residual<4>(nullptr) : fine.residual<2>(nullptr));
                if (!std::isfinite(norm))
                    throw std::invalid_argument("Nonfinite Hermite source or boundary");
                if (norm > 0)
                    stats = opts.order == 4 ? poisson<4>(norm) : poisson<2>(norm);
                restoreUnits(planeScale);
            }
            result.final.cycles = std::max(result.final.cycles, stats.cycles);
            result.final.relativeResidual =
                std::max(result.final.relativeResidual, stats.relativeResidual);
            double *dest = fields.data() + q * pitch * pitch * pitch;
            for (int i = 0; i <= fine.n + 1; ++i)
                for (int j = 0; j <= fine.n + 1; ++j) {
                    std::copy_n(fine.phi.data() + fine.index(i, j, 0), pitch, dest);
                    dest += pitch;
                }
        }
        return result;
    }

    Result solveScalar(std::span<double const> density) {
        auto& fine = levels.front();
        if (density.size() != fine.rhs.size()) {
            throw std::invalid_argument("Expected one density per gravity cell");
        }
        // A nonzero periodic GPU solve overwrites the entire host field.
#ifdef OCTOII_CUDA
        if (!gpu || !fine.periodic)
#endif
            std::fill(fine.phi.begin(), fine.phi.end(), 0);
        // Center twice. A large isolated spike in the first cell should
        // not set the reference for every summand in a periodic mean.
        double background = 0, correction = 0;
        if (fine.periodic) {
            background =
                double(std::accumulate(density.begin(), density.end(), 0.L) / density.size());
            long double sum = 0;
            for (double rho : density) {
                sum += rho - background;
            }
            correction = double(sum / density.size());
        }
        double const peak = sourcePeak(density, fine.rhs, background, correction);
        if (!std::isfinite(peak)) {
            throw std::invalid_argument("Nonfinite gravity source");
        }
        // Scale to code units after the solve. The residual and multipole
        // arithmetic then remain well scaled even at extreme densities.
        int exponent;
        std::frexp(peak, &exponent);
        double const scale = std::ldexp(cells ? 1. : -1., std::clamp(-exponent, -1022, 1023));
        double norm2 = 0;
        for (double& b : fine.rhs) {
            b *= scale;
            norm2 += b * b;
        }
        if (!std::isfinite(norm2)) {
            throw std::invalid_argument("Nonfinite gravity source norm");
        }
        if (norm2 == 0) {
            wideGradient = detail::needsWideGradient(h);
#ifdef OCTOII_CUDA
            if (gpu && fine.periodic)
                std::fill(fine.phi.begin(), fine.phi.end(), 0);
#endif
            return {};
        }
        if (cells) {
            cells->solve(fine, fine.rhs);
            restoreUnits(scale, 1);
            return {};
        }
        double const norm = std::sqrt(norm2);
        auto const run = [&](bool screening = false) {
            return opts.order == 2 ? poisson<2>(norm, screening) : poisson<4>(norm, screening);
        };
        Result result;
        if (opts.boundary == Boundary::multipole) {
            result.outsideExpansion = detail::multipole(fine, fine.rhs, opts.degree);
        }
#ifdef OCTOII_JAMES
        if (james) {
            result.screening = run(true);
            STELLAR_REGION(james);
            james->apply(fine);
            // Keep the grounded solution as the initial guess for the second solve.
            // For a fixed symmetric inverse S, grounded operator A and symmetric
            // screening feedback H, this gives 2S - SAS + SHS, also symmetric.
        }
#endif
        STELLAR_REGION(poisson);
        result.final = run();
        restoreUnits(scale);
        return result;
    }
};

Solver::Solver(int width, double length, Options options)
  : impl_(std::make_unique<Impl>(width, length, options)) {}

Solver::~Solver() = default;

Result Solver::solve(std::span<double const> density) {
    return impl_->opts.hermiteDegree ? impl_->solveHermite(density) : impl_->solveScalar(density);
}

Result Solver::solve(std::span<double const> density, MultipoleMoments moments) {
    if (!impl_->opts.hermiteDegree || impl_->opts.boundary != Boundary::multipole)
        throw std::invalid_argument("Explicit mass moments require Hermite multipole gravity");
    return impl_->solveHermite(density, &moments);
}

std::span<double> Solver::scalarSource() {
    if (impl_->opts.hermiteDegree)
        throw std::logic_error("Expected scalar gravity");
    return impl_->levels.front().rhs;
}

std::span<double> Solver::hermiteSources() {
    if (!impl_->opts.hermiteDegree)
        throw std::logic_error("Hermite is disabled");
    return std::span(impl_->fields).first(impl_->components * impl_->levels.front().rhs.size());
}

Solver::Cell Solver::hermiteCell(int i, int j, int k, int degree) const {
    int const n = impl_->levels.front().n;
    if (degree <= 0 || degree != impl_->opts.hermiteDegree || std::min({i, j, k}) < -1 ||
        std::max({i, j, k}) >= n)
        throw std::invalid_argument("Invalid Hermite cell or degree");
    std::size_t const pitch = n + 2;
    auto const p = ((i + 1) * pitch + j + 1) * pitch + k + 1;
    return {impl_->fields.data() + p, pitch, pitch * pitch * pitch};
}

int Solver::smootherWidth() const {
    auto const &fine = impl_->levels.front();
    return fine.rowScratch ? packWidth(fine.n, impl_->opts.order) : 1;
}

std::span<double const> Solver::potentialRow(int i, int j) const {
    auto const &grid = impl_->levels.front();
    assert(impl_->opts.dimensions == 3 && i >= 0 && i < grid.n && j >= 0 && j < grid.n);
    return {grid.phi.data() + grid.cell(i, j), std::size_t(grid.n)};
}

std::span<double const> Solver::potentialRow(int i) const {
    auto const &grid = impl_->levels.front();
    assert(impl_->opts.dimensions == 2 && i >= 0 && i < grid.n);
    return {grid.phi.data() + grid.cell(i, 0), std::size_t(grid.n)};
}

double Solver::potential(int i, int j, int k) const {
    auto const& grid = impl_->levels.front();
    assert(std::min({i, j, k}) >= -grid.layers && std::max({i, j, k}) < grid.n + grid.layers);
    assert(impl_->opts.dimensions == 3 || k == 0);
    return grid.phi[grid.cell(i, j, k)];
}

bool Solver::wideGather() const { return impl_->wideGradient && !impl_->opts.hermiteDegree; }

std::array<long double, 3> Solver::wideAcceleration(int i, int j, int k) const {
    auto const &grid = impl_->levels.front();
    assert(i >= 0 && i < grid.n && j >= 0 && j < grid.n && k >= 0 && k < grid.n);
    assert(impl_->opts.dimensions == 3 || k == 0);
    auto const p = grid.cell(i, j, k);
    return detail::wideForce(impl_->opts.dimensions, grid.layers, impl_->h, [&](int axis, int offset) {
        auto const shift = grid.stride[axis] * std::abs(offset);
        return grid.phi[offset < 0 ? p - shift : p + shift];
    });
}

namespace {
    [[gnu::cold, gnu::noinline]] auto gatherWideForce(Solver const &field, CicStencil const &cloud) {
        // Keep each corner and the ordered partial sums wide. Opposite
        // out-of-range forces can cancel within a single cloud.
        std::array<long double, 3> sum{};
        cloud.visit([&](int i, int j, int k, double w) {
            if (w == 0.)
                return;
            auto const g = field.wideAcceleration(i, j, k);
            for (int d = 0; d < 3; ++d)
                sum[d] += w * g[d];
        });
        return detail::narrowAcceleration(sum);
    }

    [[gnu::always_inline]] inline std::array<double, 3> centeredAcceleration(
        detail::Mesh const &grid, std::size_t p, int dimensions, int layers, double h) {
        std::array<double, 3> g{};
        for (int d = 0; d < dimensions; ++d) {
            auto const s = grid.stride[d];
            double const delta = grid.phi[p - s] - grid.phi[p + s];
            if (layers == 1) {
                g[d] = delta * (0.5 / h);
            } else {
                double const second = grid.phi[p - 2 * s] - grid.phi[p + 2 * s];
                g[d] = layers == 2 ?
                    stencilDifference<8>(delta, second) / (12 * h) :
                    (45 * delta - 9 * second + (grid.phi[p - 3 * s] - grid.phi[p + 3 * s])) /
                        (60 * h);
            }
        }
        return g;
    }
}    // namespace

std::array<double, 3> Solver::acceleration(int i, int j, int k) const {
    auto const& grid = impl_->levels.front();
    assert(i >= 0 && i < grid.n && j >= 0 && j < grid.n && k >= 0 && k < grid.n);
    if (int const n = impl_->opts.hermiteDegree) {
        auto const cell = hermiteCell(i, j, k, n);
        return {-cell(0, 0, 0, (n + 1) * (n + 1)), -cell(0, 0, 0, n + 1), -cell(0, 0, 0, 1)};
    }
    assert(impl_->opts.dimensions == 3 || k == 0);
    if (impl_->wideGradient) [[unlikely]]
        return detail::narrowAcceleration(wideAcceleration(i, j, k));
    return centeredAcceleration(grid, grid.cell(i, j, k), impl_->opts.dimensions, grid.layers, impl_->h);
}

std::array<double, 3> Solver::interpolateAcceleration(CicStencil const &cloud) const {
    auto const &grid = impl_->levels.front();
    if (wideGather()) [[unlikely]]
        return gatherWideForce(*this, cloud);
    if (impl_->opts.hermiteDegree || impl_->opts.dimensions != 3)
        return cloud.gather([&](int i, int j, int k) { return acceleration(i, j, k); });

    // For a CIC cloud the smallest corner is the product of the three
    // axis minima. Use the visit order so this also catches underflow.
    auto const minimum = [&](int d) { return std::min(cloud.weight[d][0], cloud.weight[d][1]); };
    double const smallest = minimum(0) * minimum(1) * minimum(2);

    // Select the force stencil once per particle, without materializing a
    // three-component force mesh or changing the corner reduction order.
    auto const gather = [&]<int layers>() {
        auto const sample = [&] [[gnu::always_inline]] (int i, int j, int k) {
            assert(i >= 0 && i < grid.n && j >= 0 && j < grid.n && k >= 0 && k < grid.n);
            return centeredAcceleration(grid, grid.cell(i, j, k), 3, layers, impl_->h);
        };
        return smallest > 0. ? cloud.accumulate<true>(sample) : cloud.gather(sample);
    };
    if (grid.layers == 1)
        return gather.operator()<1>();
    if (grid.layers == 2)
        return gather.operator()<2>();
    return gather.operator()<3>();
}

}    // namespace gravity
