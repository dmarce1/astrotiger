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
#include <utility>
#include <vector>

#ifdef ASTROTIGER_CUDA
#include "cuda_backend.hpp"
#include "cuda_gravity.hpp"
#endif
#include "gravity.hpp"
#include "gravity_boundary.hpp"
#include "stellar_profile.hpp"

namespace gravity {
namespace {

#if __has_include(<experimental/simd>)
    constexpr int nativeWidth = std::experimental::native_simd<double>::size();
#else
    constexpr int nativeWidth = 1;
#endif
    enum class Layout { canonical, packedInput, packedOutput };

    // A 16-cell row has four members per color even on a wider target.
    constexpr int packWidth(int n) {
        return n == 16 ? std::min(4, nativeWidth) : nativeWidth;
    }

    struct Level : detail::Mesh {
        std::vector<double> rhs;
        std::unique_ptr<double[]> rowScratch;    // Scratch only on the SIMD level.
        bool periodic;
        double reflection;

        Level(int width, int finest, bool wrap, int order)
          : Mesh(width, width == finest ? order / 2 : 1)
          , rhs(std::size_t(n) * n * n)
          , periodic(wrap)
          // The Dirichlet plane stays half a fine cell outside the box. Linear
          // interpolation through zero there fixes the coarse error ghosts.
          , reflection(double(n - finest) / (n + finest)) {}

        template <bool packed = false>
        void updateGhosts() {
            if (!periodic && reflection == 0) {
                return;    // Preserve the inhomogeneous fine boundary.
            }
            STELLAR_REGION(ghosts, n);
            // Include the previously filled edges for trilinear interpolation.
            for (int d = 0; d < 3; ++d) {
                if constexpr (packed) {
                    if (d == 2) {
                        // Wrapping by n leaves the residue class unchanged.
                        int const run = pitch / 4;
                        for (std::size_t p = 0; p < phi.size(); p += pitch) {
                            for (int l = 0; l < 2; ++l) {
                                auto const lo = p + l * run, hi = lo + 2 * run;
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

        double shell(std::size_t p, int r) const {
            return (phi[p - r * stride[0]] + phi[p + r * stride[0]]) +
                (phi[p - r * stride[1]] + phi[p + r * stride[1]]) + (phi[p - r] + phi[p + r]);
        }

        template <int order>
        double neighbors(std::size_t p) const {
            if constexpr (order == 4) {
                return (16 * shell(p, 1) - shell(p, 2)) * (1.0 / 12);
            }
            return shell(p, 1);
        }

        template <int order>
        static constexpr double diagonal = order == 4 ? 7.5 : 6.0;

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
        // Transpose each padded k-row into four residue classes in place.
        // Including the two ghosts on each end gives four equal runs and
        // permits contiguous loads even for the k +/- 2 stencil at a face.
        template <bool pack>
        void transposeRows(int line) {
            int const run = line / 4;
            for (std::size_t p = 0; p < phi.size(); p += line) {
                double * const data = phi.data() + p;
                std::copy_n(data, line, rowScratch.get());
                for (int t = 0; t < run; ++t) {
                    for (int r = 0; r < 4; ++r) {
                        if constexpr (pack) {
                            data[r * run + t] = rowScratch[4 * t + r];
                        } else {
                            data[4 * t + r] = rowScratch[r * run + t];
                        }
                    }
                }
            }
        }

        // Each lane visits k = phase + 4*t. Only points within one color
        // move together. The next pass sees all writes and refreshed ghosts.
        template <int width>
        void smoothPacked(int sweeps, bool reverse, Layout layout) {
            constexpr int lanes = packWidth(width);
            using Pack = std::experimental::simd<double,
                std::experimental::simd_abi::deduce_t<double, lanes>>;
            int const side = width ? width : n;
            int const line = side + 4;
            int const run = line / 4;
            auto const offset = [run](int k) { return (k % 4) * run + k / 4; };
            auto const sx = std::size_t(line) * line;
            auto const sy = std::size_t(line);
            constexpr auto flags = std::experimental::element_aligned;
            if (layout != Layout::packedInput) {
                markSweep(reverse);
                transposeRows<true>(line);
            }
            for (int pass = 0; pass < 4 * sweeps; ++pass) {
                markSweep(reverse);
                int const color = reverse ? 3 - pass % 4 : pass % 4;
                for (int i = 0; i < side; ++i) {
                    for (int j = 0; j < side; ++j) {
                        int const phase = (i + j + color) % 4;
                        auto * const base = phi.data() + (i + 2) * sx + (j + 2) * sy;
                        auto const * const source =
                            rhs.data() + (std::size_t(i) * side + j) * side + phase;
                        for (int t = 0; t < side / 4; t += lanes) {
                            auto * const p = base + offset(phase + 2) + t;
                            auto const shell = [&](int r) {
                                return (Pack(p - r * sx, flags) + Pack(p + r * sx, flags)) +
                                    (Pack(p - r * sy, flags) + Pack(p + r * sy, flags)) +
                                    (Pack(base + offset(phase + 2 - r) + t, flags) +
                                        Pack(base + offset(phase + 2 + r) + t, flags));
                            };
                            Pack const b([&](auto l) { return source[4 * (t + l)]; });
                            Pack const values = (16 * shell(1) - shell(2)) * (1.0 / 12);
                            Pack const next = (b + values) * (1.0 / diagonal<4>);
                            next.copy_to(p, flags);
                        }
                    }
                }
                updateGhosts<true>();
            }
            if (layout != Layout::packedOutput) {
                markSweep(reverse);
                transposeRows<false>(line);
            }
        }
#endif

        template <int order, bool reverse = false>
        void smooth(int sweeps, Layout layout = Layout::canonical) {
            if constexpr (order == 4) {
#ifdef ASTROTIGER_SMOOTHER_TIMING
                stellar_profile::SmootherTimer timer;
#endif
#if __has_include(<experimental/simd>)
                if (rowScratch) {
                    // Unroll the short rows of the two smallest AVX2 grids.
                    if (n == 16) {
                        smoothPacked<16>(sweeps, reverse, layout);
                    } else if (n == 32) {
                        smoothPacked<32>(sweeps, reverse, layout);
                    } else {
                        smoothPacked<0>(sweeps, reverse, layout);
                    }
                    return;
                }
#endif
                smoothScalar<order, reverse>(sweeps);
            } else {
                smoothScalar<order, reverse>(sweeps);
            }
        }

        // Fuse the defect and its restriction so no residual volume is needed.
        // The stencil is scaled by h^2. A coarse source is 4 times the mean.
        template <int order>
        double residual(Level* coarse) const {
            double norm2 = 0;
            std::size_t cell = 0;
            for (int i = 0; i < n; i += 2) {
                for (int j = 0; j < n; j += 2) {
                    for (int k = 0; k < n; k += 2) {
                        double sum = 0;
                        for (int x = i; x < i + 2; ++x) {
                            for (int y = j; y < j + 2; ++y) {
                                auto const b = (std::size_t(x) * n + y) * n + k;
                                auto const p = index(x + 1, y + 1, k + 1);
                                for (int z = 0; z < 2; ++z) {
                                    double const r = rhs[b + z] + neighbors<order>(p + z) -
                                        diagonal<order> * phi[p + z];
                                    sum += r;
                                    norm2 += r * r;
                                }
                            }
                        }
                        if (coarse) {
                            coarse->rhs[cell++] = 0.5 * sum;
                        }
                    }
                }
            }
            return norm2;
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
                    auto const scatter = [&](int z, double r) {
                        r *= 1.0 / 128;
                        v[a + z] += 9 * r;
                        v[b + z] += 3 * x.weight * r;
                        v[c + z] += 3 * y.weight * r;
                        v[d + z] += x.weight * y.weight * r;
                    };
                    auto const p = index(i + 1, j + 1, 1);
                    auto const start = (std::size_t(i) * n + j) * n;
                    auto const defect = [&](int k) {
                        return rhs[start + k] + neighbors<order>(p + k) -
                            diagonal<order> * phi[p + k];
                    };
                    // Contract the [1,3,3,1] stencil in z first. Each fine
                    // residual is evaluated once, with no scratch volume.
                    double prev = 0, left = defect(0);
                    scatter(low.index, low.weight * left);
                    for (int k = 0; k < n; k += 2) {
                        double const right = defect(k + 1);
                        double const next = k + 2 < n ? defect(k + 2) : 0;
                        scatter(k / 2, prev + 3 * (left + right) + next);
                        prev = right;
                        left = next;
                    }
                    scatter(high.index, high.weight * prev);
                }
            }
        }

        void addCorrection(Level const& coarse) {
            auto const& v = coarse.phi;
            auto const sx = coarse.stride[0], sy = coarse.stride[1];
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    auto const p = index(i + 1, j + 1, 1);
                    auto const a = coarse.index(i / 2 + 1, j / 2 + 1, 1);
                    auto const b = (i & 1) ? a + sx : a - sx;
                    auto const c = (j & 1) ? a + sy : a - sy;
                    auto const d = (j & 1) ? b + sy : b - sy;
                    auto const xy = [&](int z) {
                        return (9 * v[a + z] + 3 * (v[b + z] + v[c + z]) + v[d + z]) * (1.0 / 64);
                    };
                    double left = xy(-1), middle = xy(0);
                    for (int k = 0; k < n; k += 2) {
                        double const right = xy(k / 2 + 1);
                        phi[p + k] += 3 * middle + left;
                        phi[p + k + 1] += 3 * middle + right;
                        left = middle;
                        middle = right;
                    }
                }
            }
            updateGhosts();
        }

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

    template <int order, bool symmetric = false>
    void cycle(Level* level, bool first = true, bool last = true) {
        if (level->n == 2) {
            if constexpr (symmetric) {
                level->smooth<order>(8);
                level->smooth<order, true>(8);
            } else {
                level->smooth<order>(16);
            }
            return;
        }
        // Consecutive fixed cycles have no intervening residual check.
        // Keep the fine rows packed from post-smoothing to the next pre-sweep.
        // Transfers and the final residual always see canonical k order.
        level->smooth<order>(2, first ? Layout::canonical : Layout::packedInput);
        auto& coarse = level[1];
        if constexpr (symmetric) {
            STELLAR_REGION(restrict_adjoint, level->n);
            level->restrictAdjoint<order>(coarse);
        } else {
            level->residual<order>(&coarse);
        }
        std::fill(coarse.phi.begin(), coarse.phi.end(), 0);
        // A second-order coarse operator only preconditions the fine solve.
        cycle<2, symmetric>(&coarse);
        STELLAR_REGION(prolong, level->n);
        level->addCorrection(coarse);
        level->smooth<order, symmetric>(2, last ? Layout::canonical : Layout::packedOutput);
    }

}    // namespace

struct Solver::Impl {
    Options opts;
    double h;
    std::vector<Level> levels;
#ifdef ASTROTIGER_CUDA
    std::optional<astro_cuda::Gravity> gpu;
#endif
    std::vector<double> fields;
    int components = 1;
#ifdef ASTROTIGER_JAMES
    std::unique_ptr<detail::James> james;
#endif

    Impl(int n, double length, Options options)
      : opts(options) {
        if ((opts.order != 2 && opts.order != 4) || n < opts.order ||
            !std::has_single_bit(unsigned(n)) ||
            std::size_t(n + 4) > std::vector<double>().max_size() / (n + 4) / (n + 4) ||
            !(length > 0 && std::isfinite(length)) ||
            !(opts.gravitationalConstant > 0 && std::isfinite(opts.gravitationalConstant)) ||
            !(opts.tolerance > 0 && opts.tolerance < 1) || opts.maxCycles < 1 ||
            opts.symmetricCycles < 0) {
            throw std::invalid_argument(
                "Gravity requires order 2 or 4, a power-of-two width at least equal to the order, "
                "positive length and G, and valid convergence limits");
        }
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
#ifdef ASTROTIGER_JAMES
            james = std::make_unique<detail::James>(n, opts.order / 2);
            break;
#else
            throw std::invalid_argument("James boundaries require ASTROTIGER_JAMES=ON and FFTW3");
#endif
        case Boundary::periodic:
            break;
        default:
            throw std::invalid_argument("Unknown gravity boundary");
        }
        h = length / n;
        if (h == 0)
            throw std::invalid_argument("Gravity cell width underflows");
        if (opts.hermiteDegree) {
            int const r = opts.hermiteDegree + 1;
            components = r * r * r;
            std::size_t const pitch = n + 2;
            if (pitch > fields.max_size() / pitch / pitch / components)
                throw std::length_error("Hermite fields too large");
            fields.resize(components * pitch * pitch * pitch);
        }
#ifdef ASTROTIGER_CUDA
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
        }
        int const lanes = packWidth(n);
        if (opts.simdSmoother && opts.order == 4 && lanes > 1 && n % (4 * lanes) == 0) {
            levels.front().rowScratch = std::make_unique_for_overwrite<double[]>(n + 4);
        }
    }

    template <int order>
    Convergence poisson(double sourceNorm) {
        auto& fine = levels.front();
#ifdef ASTROTIGER_CUDA
        if (gpu) {
            auto const [count, relative] = gpu->solve(fine.phi.data(), fine.rhs.data(),
                sourceNorm, opts.tolerance, opts.maxCycles, opts.symmetricCycles);
            if (fine.periodic) {
                fine.updateGhosts();
                fine.fixGauge();
            }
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

    void restoreUnits(long double scale) {
        auto& fine = levels.front();
        // G and the source scaling may cancel even when 4*pi*G overflows double.
        long double const units =
            -4 * std::numbers::pi_v<long double> * opts.gravitationalConstant * h * h / scale;
        if (units >= std::numeric_limits<double>::min() &&
            units <= std::numeric_limits<double>::max()) {
            double const factor = static_cast<double>(units);
            for (double& value : fine.phi) {
                value *= factor;
            }
        } else {
            // The potential itself may be representable even if its scale factor is not.
            for (double& value : fine.phi) {
                value = static_cast<double>(value * units);
            }
        }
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
            double peak = 0;
            for (double x : density.first(size))
                peak = std::max(peak, std::abs(x));
            if (!std::isfinite(peak))
                throw std::invalid_argument("Nonfinite gravity source");
            int exponent;
            std::frexp(peak, &exponent);
            scale = std::ldexp(-1., std::clamp(-exponent, -1022, 1023));
            if (moments) {
                exterior.emplace(fine.n, std::move(*moments), opts.degree, scale);
            } else {
                for (std::size_t p = 0; p < size; ++p)
                    fine.rhs[p] = scale * density[p];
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
                if (q != 0) {
                    // A density derivative is independent of the mass. Pick
                    // common units for the source and the harmonic forcing.
                    double peak = 0;
                    for (double x : input)
                        peak = std::max(peak, std::abs(x));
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
                    for (double& x : fine.phi)
                        x *= factor;
                }
                long double const planeScale = std::ldexp(-1.L, shift);
                if (shift >= -1022 && shift <= 1023) {
                    double const factor = static_cast<double>(planeScale);
                    for (std::size_t p = 0; p < size; ++p)
                        fine.rhs[p] = factor * input[p];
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
        double peak = 0;
        for (std::size_t p = 0; p < density.size(); ++p) {
            double const value = (density[p] - background) - correction;
            fine.rhs[p] = value;
            peak = std::max(peak, std::abs(value));
        }
        if (!std::isfinite(peak)) {
            throw std::invalid_argument("Nonfinite gravity source");
        }
        // Scale to code units after the solve. The residual and multipole
        // arithmetic then remain well scaled even at extreme densities.
        int exponent;
        std::frexp(peak, &exponent);
        double const scale = std::ldexp(-1.0, std::clamp(-exponent, -1022, 1023));
        double norm2 = 0;
        for (double& b : fine.rhs) {
            b *= scale;
            norm2 += b * b;
        }
        if (!std::isfinite(norm2)) {
            throw std::invalid_argument("Nonfinite gravity source norm");
        }
        if (norm2 == 0) {
            return {};
        }
        double const norm = std::sqrt(norm2);
        auto const run = [&] { return opts.order == 2 ? poisson<2>(norm) : poisson<4>(norm); };
        Result result;
        if (opts.boundary == Boundary::multipole) {
            result.outsideExpansion = detail::multipole(fine, fine.rhs, opts.degree);
        }
#ifdef ASTROTIGER_JAMES
        if (james) {
            result.screening = run();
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
    return fine.rowScratch ? packWidth(fine.n) : 1;
}

std::span<double const> Solver::potentialRow(int i, int j) const {
    auto const &grid = impl_->levels.front();
    assert(i >= 0 && i < grid.n && j >= 0 && j < grid.n);
    return {grid.phi.data() + grid.index(i + 1, j + 1, 1), std::size_t(grid.n)};
}

double Solver::potential(int i, int j, int k) const {
    auto const& grid = impl_->levels.front();
    assert(std::min({i, j, k}) >= -grid.layers && std::max({i, j, k}) < grid.n + grid.layers);
    return grid.phi[grid.index(i + 1, j + 1, k + 1)];
}

std::array<double, 3> Solver::acceleration(int i, int j, int k) const {
    auto const& grid = impl_->levels.front();
    assert(i >= 0 && i < grid.n && j >= 0 && j < grid.n && k >= 0 && k < grid.n);
    if (int const n = impl_->opts.hermiteDegree) {
        auto const cell = hermiteCell(i, j, k, n);
        return {-cell(0, 0, 0, (n + 1) * (n + 1)), -cell(0, 0, 0, n + 1), -cell(0, 0, 0, 1)};
    }
    auto const p = grid.index(i + 1, j + 1, k + 1);
    std::array<double, 3> g;
    for (int d = 0; d < 3; ++d) {
        auto const s = grid.stride[d];
        double const delta = grid.phi[p - s] - grid.phi[p + s];
        g[d] = grid.layers == 1 ?
            delta * (0.5 / impl_->h) :
            (8 * delta - (grid.phi[p - 2 * s] - grid.phi[p + 2 * s])) / (12 * impl_->h);
    }
    return g;
}

}    // namespace gravity
