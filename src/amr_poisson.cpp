// Slab-distributed V-cycle. Match the order-two stencil, colors,
// 2x2x2 defect fold and trilinear correction in gravity.cpp.
#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <limits>
#include <memory>
#include <numbers>
#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include <optional>
#endif
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/collectives/create_communicator.hpp>
#include <hpx/serialization/serialize_buffer.hpp>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "amr_composite_poisson.hpp"
#include "amr_launch.hpp"
#include "amr_parallel.hpp"
#include "amr_poisson.hpp"
#ifdef OCTOII_CUDA
#include "cuda_slab_poisson.hpp"
#endif
#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include "distributed_fft.hpp"
#include "gravity_boundary.hpp"
#endif
#include "gravity_center.hpp"
#include "gravity_gradient.hpp"

namespace amr::distributed {
namespace c = hpx::collectives;
namespace slab_poisson {

using Buffers = std::vector<std::vector<double>>;
using Read = std::span<double const>;
using Write = std::span<double>;

struct Range {
    int first, end;
    int size() const { return end - first; }
    Range half() const { return {first / 2, end / 2}; }
};

// Boundaries on pairs of x planes keep every restriction stencil local.
// Only a two-plane finest mesh splits its sole pair between two owners.
struct Slabs {
    int n, active;
    int step = 1, doubled = 0;

    // Select the first contributor of each new pair of planes. At the
    // first contraction, A owners share B = bit_ceil(A) fine pairs.
    // The first B-A owners hold two pairs each, the rest hold one.
    // Later levels keep every other selected owner, including for odd A.
    void spread(int owners) {
        if (active > 1 && active < owners) {
            int const pairs = int(std::bit_ceil(unsigned(owners)));
            step = pairs / active;
            doubled = pairs - owners;
        }
    }

    int physical(int rank) const {
        int const first = rank * step;
        return first - std::min(first / 2, doubled);
    }

    int logical(int site) const {
        int const first = site + std::min(site, doubled);
        return first % step == 0 ? first / step : active;
    }

    Range range(int site) const {
        site = logical(site);
        if (site >= active) {
            return {n, n};
        }
        int const unit = n == 2 ? 1 : 2;
        int const pairs = n / unit;
        auto const cut = [&](int i) {
            return unit * (i * (pairs / active) + std::min(i, pairs % active));
        };
        return {cut(site), cut(site + 1)};
    }

    size_t owner(int i) const {
        int const unit = n == 2 ? 1 : 2;
        int const pair = (i & (n - 1)) / unit;
        int const size = (n / unit) / active;
        int const extra = (n / unit) % active;
        int const split = extra * (size + 1);
        return physical(pair < split ? pair / (size + 1) : extra + (pair - split) / size);
    }
};

#include "amr_poisson_level.ipp"

int coarseWidth(int fallback) {
    auto const *value = std::getenv("OCTOII_POISSON_COARSE");
    if (!value) {
        return fallback;
    }
    auto const *end = value + std::string_view(value).size();
    int result = 0;
    auto const parsed = std::from_chars(value, end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || result < 2 ||
        !std::has_single_bit(unsigned(result))) {
        throw std::invalid_argument("OCTOII_POISSON_COARSE must be a power of two >= 2");
    }
    return result;
}

struct PoissonHierarchy {
    int const n, fixed;
    bool const gpu;
    std::exception_ptr deviceFailure;
#ifdef OCTOII_DISTRIBUTED_GRAVITY
    std::optional<gravity::DistributedFft> fft;
#include "amr_poisson_isolated.ipp"
#endif
#ifdef OCTOII_CUDA
    std::unique_ptr<astro_cuda::SlabPoisson> deviceGrid;
#endif
    int const me = int(rank()), count = int(sites());
    double const h, constant;
    // Reuse the centered difference scale. Keep division on demand for
    // subnormal spacings where it could overflow on an unused mesh.
    double const gradientScale = h >= std::numeric_limits<double>::min() ? 0.5 / h : 0.;
    bool wide = gravity::detail::needsWideGradient(h);
    bool treeReduction = false, spreadOwners = false;
    enum class Smoothing { full, fine, one };
    Smoothing smoothing = Smoothing::full;
    bool pairColors = false, prefix = false, nested = false;
    bool weighted = false, parallelFaces = false, wideSlabs = false;
    int coarseLimit = 0, firstCheck = 1;
    double background = 0;
    std::vector<Level> levels;
    std::vector<double> scratch;
    size_t bytes = 0, packets = 0;

    PoissonHierarchy(int width, double length, double gravitationalConstant, int cycles, bool useDevice,
        gravity::Method method, bool p3mClouds = false)
      : n(width), fixed(cycles), gpu(useDevice), h(length / width), constant(gravitationalConstant) {
        PeriodicPoisson::checkMethod(method);
        if (p3mClouds && method != gravity::Method::p3m)
            throw std::invalid_argument("Cloud filtering requires distributed P3M gravity");
#ifndef OCTOII_CUDA
        if (gpu) throw std::invalid_argument("CUDA Poisson slabs require a CUDA build");
#endif
        if (fixed < 0 || width < 2 || !std::has_single_bit(unsigned(width)) ||
            size_t(width) + 2 > scratch.max_size() / width / width ||
            !(h > 0 && std::isfinite(length) && constant > 0 && std::isfinite(constant))) {
            throw std::invalid_argument("Invalid distributed Poisson mesh");
        }
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        if (method == gravity::Method::fft || method == gravity::Method::p3m) {
            if (fixed || gpu)
                throw std::invalid_argument("Distributed FFT gravity requires CPU slabs and no V-cycles");
            using Split = gravity::DistributedFft::Split;
            auto const split = p3mClouds ? Split::particle :
                method == gravity::Method::p3m ? Split::grid : Split::none;
            fft.emplace(n, length, constant, gravity::Boundary::periodic, 3, 2, split);
            return;
        }
#endif
        // The local source must be available before the first solve.
        // Reserve level handles so its span remains valid on allocation.
        levels.reserve(std::bit_width(unsigned(n)));
        levels.emplace_back(Slabs{n, std::min(count, n == 2 ? 2 : n / 2)}, me);
    }

    // A uniform split on the coarse level gives every owner exactly
    // half its fine x extent. Restriction and prolongation are local.
    static bool aligned(Level const &fine, Level const &coarse) {
        return fine.slabs.active == coarse.slabs.active &&
            (coarse.slabs.n / 2) % coarse.slabs.active == 0;
    }

    void allocate(int threshold) {
        size_t workspace = 0;
        for (int m = n / 2; m >= 2; m /= 2) {
            // Only the coarse layouts can change. External deposition and
            // interpolation rely on the original finest slab partition.
            int const active = m <= threshold ? 1 : std::min(count, m / (wideSlabs ? 4 : 2));
            Slabs layout{m, active};
            if (spreadOwners)
                layout.spread(levels.front().slabs.active);
            levels.emplace_back(layout, me, !gpu);
            if (nested && !levels.front().sides.empty())
                levels.back().sides.reserve(size_t(4) * levels.back().x.size() * m);
            auto const &fine = levels[levels.size() - 2];
            if (fine.x.size() && !aligned(fine, levels.back())) {
                if (!gpu)
                    plan(fine, levels.back());
                workspace = std::max(workspace, (fine.x.size() / 2 + 2) * levels.back().plane);
            }
        }
#ifdef OCTOII_CUDA
        if (gpu) {
            std::vector<astro_cuda::SlabPoisson::Level> layout;
            for (auto const &level : levels)
                layout.push_back({level.slabs.n, level.x.first, level.x.size()});
            deviceGrid = std::make_unique<astro_cuda::SlabPoisson>(
                layout.data(), int(layout.size()), workspace);
            return;
        }
#endif
        scratch.resize(workspace);
    }

#include "amr_poisson_channels.ipp"
#include "amr_poisson_paired.ipp"

    template <bool isolated>
    void smooth(Level &level, int sweeps, bool reverse = false) {
        if (pairColors && level.slabs.active > 2) {
            for (int pass = 0; pass < sweeps; ++pass)
                pairedSweep<isolated>(level);
            return;
        }
        int const planes = level.x.size();
        for (int pass = 0; pass < 2 * sweeps; ++pass) {
            int const color = (pass & 1) ^ reverse;
            auto const interior = [&] { level.relax<isolated>(1, planes - 1, color); };
            if (planes) {
                if (level.slabs.active == 1)
                    level.relax<isolated>(0, planes, color);
                else
                    level.relax<isolated>(planes > 1 ? -1 : 0, 1, color);
            }
            if constexpr (isolated)
                level.reflect();
            halos<isolated>(level, color, interior);
        }
    }

    // Redistribute only the intersection of each restricted fine slab and
    // its coarse owner. On the way back include both outer ghost planes
    // of the requesting slice, each supplied by the adjacent interior owner.
    void slices(Level const &fine, Level const &coarse, bool returning, auto const &apply) const {
        auto const put = [&](int src, int dst) {
            auto const f = fine.slabs.range(src).half();
            auto const c = coarse.slabs.range(dst);
            int const lo = std::max(f.first, c.first), hi = std::min(f.end, c.end);
            if (lo >= hi) return;
            int const first = lo - (returning && lo == f.first);
            int const last = hi + (returning && hi == f.end);
            auto const fineOffset = (first - f.first + int(returning)) * coarse.plane;
            auto const coarseOffset = (first - c.first + int(returning)) * coarse.plane;
            auto const size = (last - first) * coarse.plane;
            if (returning)
                apply(dst, src, coarseOffset, fineOffset, size);
            else
                apply(src, dst, fineOffset, coarseOffset, size);
        };
        for (int peer = 0; peer < count; ++peer) {
            put(me, peer);
            if (me != peer) put(peer, me);
        }
    }

#ifdef OCTOII_CUDA
    // A failed owner still exchanges correctly sized placeholders. Latch
    // its exception until the next shared residual or completion vote.
    void onDevice(auto const &operation) {
        if (deviceFailure) return;
        try {
            operation(*deviceGrid);
        } catch (...) {
            deviceFailure = std::current_exception();
        }
    }

    void checkDevice() {
        if (maximum({double(bool(deviceFailure)), 0, 0, 0})[0]) {
            if (deviceFailure) std::rethrow_exception(deviceFailure);
            throw std::runtime_error("A peer failed to update its CUDA Poisson slab");
        }
    }

    void redistributeDevice(int depth, bool returning) {
        auto const &fine = levels[depth], &coarse = levels[depth + 1];
        Buffers outgoing(count);
        slices(fine, coarse, returning, [&](int src, int dst, size_t from, size_t to, size_t size) {
            if (src != me) return;
            if (dst == me) {
                onDevice([&](auto &d) { d.local(depth, returning, from, to, size); });
            } else {
                outgoing[dst].resize(size);
                onDevice([&](auto &d) { d.send(depth, returning, from, size, outgoing[dst].data()); });
                bytes += size * sizeof(double);
                ++packets;
            }
        });
        auto const incoming = exchange(std::move(outgoing));
        slices(fine, coarse, returning, [&](int src, int dst, size_t, size_t to, size_t size) {
            if (dst == me && src != me) {
                onDevice([&](auto &d) {
                    if (incoming[src].size() != size)
                        throw std::runtime_error("Inconsistent distributed CUDA Poisson slice");
                    d.receive(depth, returning, to, size, incoming[src].data());
                });
            }
        });
    }

    // The same parity and z-contracted packets as halos() and restrictAdjoint().
    // Two owners share one two-sided packet, except at width two where the
    // single physical plane supplies both of the receiving owner's ghosts.
    void deviceFaces(int depth, int color) {
        auto const &level = levels[depth];
        int const m = level.slabs.n, active = level.slabs.active;
        int const left = (me + active - 1) % active, right = (me + 1) % active;
        size_t const face = color < 0 ? size_t(m) * (m / 2 + 2) : level.plane / 2;
        size_t const size = left == right && level.x.size() > 1 ? 2 * face : face;
        Buffers outgoing(count);
        if (level.x.size()) {
            outgoing[left].resize(size);
            if (left != right) outgoing[right].resize(size);
            onDevice([&](auto &d) {
                d.pack(depth, color, outgoing[left].data(),
                    left == right ? nullptr : outgoing[right].data());
            });
            packets += left == right ? 1 : 2;
            bytes += size * sizeof(double) * (left == right ? 1 : 2);
        }
        auto const incoming = exchange(std::move(outgoing));
        if (level.x.size()) {
            onDevice([&](auto &d) {
                if (incoming[left].size() != size || incoming[right].size() != size)
                    throw std::runtime_error("Inconsistent distributed CUDA Poisson face");
                d.unpack(depth, color, incoming[left].data(),
                    left == right ? nullptr : incoming[right].data());
            });
        }
    }

    void smoothDevice(int depth, int sweeps, bool reverse) {
        if (levels[depth].slabs.active == 1) {
            onDevice([&](auto &d) { d.smooth(depth, int(reverse), 2 * sweeps); });
        } else {
            for (int pass = 0; pass < 2 * sweeps; ++pass) {
                int const color = (pass & 1) ^ reverse;
                onDevice([&](auto &d) { d.smooth(depth, color, 1); });
                deviceFaces(depth, color);
            }
        }
    }

    void cycleDevice(int depth) {
        auto const &fine = levels[depth];
        if (fine.slabs.n == 2) {
            smoothDevice(depth, fixed ? 8 : 16, false);
            if (fixed) smoothDevice(depth, 8, true);
            return;
        }
        smoothDevice(depth, 2, false);
        bool const local = aligned(fine, levels[depth + 1]);
        if (fixed && fine.slabs.active > 1) deviceFaces(depth, -1);
        onDevice([&](auto &d) { d.restrictSource(depth, local, fixed != 0); });
        if (!local) redistributeDevice(depth, false);
        cycleDevice(depth + 1);
        if (!local) redistributeDevice(depth, true);
        onDevice([&](auto &d) { d.prolong(depth, local); });
        smoothDevice(depth, 2, fixed != 0);
    }
#endif

    // Apply (4/8) P^T, with P the trilinear prolongation. Contract z
    // before crossing the slab boundary. Preserve the serial scatter
    // order even for the wrap planes (global i = 0 and n-1).
    void restrictAdjoint(Level const &fine, Write out) {
        int const width = fine.slabs.n, active = fine.slabs.active;
        auto const x = fine.x;
        int const m = width / 2;
        int const first = x.first / 2, last = x.end / 2;
        size_t const face = size_t(width) * (m + 2);
        auto const rows = [&](int i, auto const &emit) {
            for (int j = 0; j < width; ++j) {
                auto const defect = [&](int k) {
                    size_t const p = fine.at(i, j, k);
                    return fine.stencil<false>(i, j, k, p) - 6 * fine.phi[p];
                };
                double prev = 0, low = defect(0);
                emit(j, m - 1, low);
                for (int k = 0; k < width; k += 2) {
                    double const high = defect(k + 1);
                    double const next = k + 2 < width ? defect(k + 2) : 0.;
                    emit(j, k / 2, prev + 3 * (low + high) + next);
                    prev = high;
                    low = next;
                }
                emit(j, 0, prev);
            }
        };
        Faces faces;
        if (active > 1) {
            auto const pack = [&](int i, Write packet) {
                size_t p = 0;
                rows(i, [&](int, int, double v) { packet[p++] = v; });
            };
            faces = exchangeFaces<false>(fine, face, pack, [] {});
        }
        if (!x.size()) {
            return;
        }
        std::fill_n(out.begin(), size_t(last - first) * m * m, 0.);
        auto const scatter = [&](int i, auto const &visit) {
            int const a = i / 2, b = (a + (i % 2 ? 1 : -1)) & (m - 1);
            visit([&](int j, int k, double r) {
                int const c = j / 2, d = (c + (j % 2 ? 1 : -1)) & (m - 1);
                r *= 1. / 128;
                auto const add = [&](int u, int v, double value) {
                    if (first <= u && u < last) {
                        out[(size_t(u - first) * m + v) * m + k] += value;
                    }
                };
                add(a, c, 9 * r);
                add(b, c, 3 * r);
                add(a, d, 3 * r);
                add(b, d, r);
            });
        };
        auto const ghost = [&](bool low) {
            auto const &packet = faces[low || active == 2 ? 0 : 1];
            size_t p = low && active == 2 ? face : 0;
            scatter((low ? x.first - 1 : x.end) & (width - 1), [&](auto const &emit) {
                for (int j = 0; j < width; ++j) {
                    emit(j, m - 1, packet[p++]);
                    for (int k = 0; k < m; ++k) {
                        emit(j, k, packet[p++]);
                    }
                    emit(j, 0, packet[p++]);
                }
            });
        };
        if (active > 1) {
            if (x.end == width) ghost(false);
            if (x.first > 0) ghost(true);
        }
        for (int i = x.first; i < x.end; ++i) {
            scatter(i, [&](auto const &emit) { rows(i - x.first, emit); });
        }
        if (active > 1) {
            if (x.end < width) ghost(false);
            if (x.first == 0) ghost(true);
        }
    }

    template <bool isolated>
    void cycle(size_t depth) {
        auto &level = levels[depth];
        if (level.slabs.n == 2) {
            smooth<isolated>(level, fixed ? 8 : 16);
            if (fixed) {
                smooth<isolated>(level, 8, true);
            }
            return;
        }
        // Coarse sources change on every descent. The fine source and
        // its isolated boundary samples stay fixed for the entire solve.
        if (depth)
            level.refresh = true;
        int const sweeps = smoothing == Smoothing::one ||
            (smoothing == Smoothing::fine && !depth) ? 1 : 2;
        smooth<isolated>(level, sweeps);
        auto &coarse = levels[depth + 1];
        bool const local = aligned(level, coarse);
        auto const output = local ? Write(coarse.rhs) : Write(scratch);
        if (fixed) {
            restrictAdjoint(level, output);
        } else {
            // Scale only the finest periodic defect, never the physical
            // source used by nested iteration or the norm being tested.
            double const factor = weighted && !isolated && !depth ? .55 : .5;
            level.residual<isolated>(output, 0., 0., factor);
        }
        if (!local) {
            redistribute(coarse, false);
        }
        std::fill(coarse.phi.begin(), coarse.phi.end(), 0.);
        cycle<isolated>(depth + 1);
        if (local) {
            level.prolong<isolated>(coarse.phi, coarse.reflection);
        } else {
            redistribute(coarse, true);
            level.prolong<isolated>(scratch, coarse.reflection);
        }
        smooth<isolated>(level, sweeps, fixed != 0);
    }

#include "amr_poisson_fmg.ipp"

    // The serial route carries the running sum between slabs. The tree
    // route computes each slab partial once, then combines adjacent ranges.
    // Norms use double. Means keep a long double significand and exponent
    // until after division, since the sum need not fit in a double.
    template <typename T>
    double reduceScalar(auto const &fold, bool *range = nullptr) {
        constexpr bool mean = std::is_same_v<T, long double>;
        constexpr int digits = std::numeric_limits<double>::digits;
        constexpr int parts = (std::numeric_limits<T>::digits + digits - 1) / digits;
        std::array<double, mean ? parts + 1 : 1> wire{};
        int const active = levels.front().slabs.active;
        T sum = 0;
        bool invalid = false;
        auto const checked = [&](T value) {
            if (std::isfinite(value))
                return value;
            // Do not strand peers. Complete the links and vote below.
            invalid = true;
            return T(0);
        };
        auto const unpack = [](Read data) -> T {
            if constexpr (mean) {
                T fraction = 0;
                for (int p = 0; p < parts; ++p)
                    fraction += data[p];
                return std::ldexp(fraction, int(data.back()));
            } else {
                return data.front();
            }
        };
        auto const pack = [&] {
            if constexpr (mean) {
                int exponent;
                auto fraction = std::frexp(sum, &exponent);
                for (int p = 0; p < parts; ++p) {
                    wire[p] = double(fraction);
                    fraction -= wire[p];
                }
                wire.back() = exponent;
            } else {
                wire.front() = sum;
            }
        };
        if (treeReduction) {
            if (me < active)
                sum = checked(fold(T(0)));
            tree(wire, [&](Read data) { sum = checked(unpack(data) + sum); }, pack);
        } else {
            chain(wire, [&] {
                sum = checked(fold(me ? unpack(wire) : T(0)));
                if (me + 1 < active)
                    pack();
            });
        }
        double result = -std::numeric_limits<double>::infinity();
        if (me == active - 1) {
            if constexpr (mean)
                result = gravity::detail::boundedMean(sum / (levels.front().plane * n));
            else
                result = sum;
        }
        auto const all = maximum({result, double(invalid), double(range && *range), 0});
        if (range) *range = all[2] != 0;
        if (all[1] || !std::isfinite(all[0]))
            throw std::invalid_argument("Nonfinite distributed Poisson reduction");
        return all[0];
    }

    double mean(Read values, double offset = 0., bool *range = nullptr) {
        return reduceScalar<long double>([&](long double sum) {
            for (double x : values) {
                sum += x - offset;
            }
            return sum;
        }, range);
    }

    // A sum of nonnegative terms can only grow. Until every slab is
    // below the tolerance, a maximum is sufficient to reject the cycle.
    // The tree can reuse these partial sums at a candidate endpoint.
    // The ordered mode reevaluates noninitial slabs for serial parity.
    template <bool isolated>
    double residual(double tolerance, bool final) {
        auto const &fine = levels.front();
        // A rejected prefix can defer seeing a nonfinite suffix. The
        // normalized source has already passed a collective finite check.
        // Never truncate a candidate endpoint or the last allowed cycle.
        double const limit = prefix && !final ? tolerance : 0.;
        double const sum = deviceFailure ? 0. : fine.residual<isolated>({}, 0., limit);
        auto const bound = maximum({sum, double(!std::isfinite(sum)), double(bool(deviceFailure)), 0});
        if (bound[2]) {
            if (deviceFailure) std::rethrow_exception(deviceFailure);
            throw std::runtime_error("A peer failed in the CUDA Poisson V-cycle");
        }
        if (bound[1]) {
            throw std::runtime_error("Nonfinite distributed Poisson residual");
        }
        if (std::sqrt(bound[0]) > tolerance) {
            return std::sqrt(bound[0]);
        }
        return std::sqrt(reduceScalar<double>([this, sum](double previous) {
            return me && !treeReduction ? levels.front().residual<isolated>({}, previous) : sum;
        }));
    }

    // Center twice, as in the scalar periodic solver.
    template <bool isolated>
    double normalize(long double &physicalScale) {
        auto &rhs = levels.front().rhs;
        gravity::detail::Centering center;
        if constexpr (!isolated) {
            background = mean(rhs);
            Read samples(rhs);
            center = gravity::detail::centerOffsets(samples, rhs, background,
                [&](Read values, double offset) { return mean(values, offset); });
        }
        double peak = 0;
        for (double &rho : rhs) {
            if constexpr (!isolated)
                rho = (rho - center.offset) - center.correction;
            if (!std::isfinite(rho)) {
                peak = std::numeric_limits<double>::infinity();
                break;
            }
            peak = std::max(peak, std::abs(rho));
        }
        peak = maximum({peak, 0, 0, 0})[0];
        if (!std::isfinite(peak)) {
            throw std::invalid_argument("Nonfinite distributed Poisson source");
        }
        int exponent;
        std::frexp(peak, &exponent);
        double const scale = std::ldexp(-1., std::clamp(-exponent, -1022, 1023));
        physicalScale = static_cast<long double>(scale) * center.factor;
        return std::sqrt(reduceScalar<double>([&](double sum) {
            for (double &rho : rhs) {
                rho *= scale;
                sum += rho * rho;
            }
            return sum;
        }));
    }

    template <bool isolated>
    void restore(long double scale) {
        auto &fine = levels.front();
        // The final sweep left both parity halos current. They receive
        // the same gauge and unit conversion but do not enter the mean.
        auto const offset = fine.x.size() ? fine.plane : 0;
        long double const units = -4 * std::numbers::pi_v<long double> * constant * h * h / scale;
        double gauge = 0;
        if constexpr (!isolated) {
            // The gauge is bounded by max |phi|. Allow for both its subtraction
            // and the centered difference. Only scan for extreme unit scales.
            // Share the prefix format in the existing gauge reduction.
            auto const interior = Read(fine.phi).subspan(offset, fine.rhs.size());
            long double const fraction = std::min(.125L, .25L * h);
            wide = gravity::detail::needsWideGradient(h);
            if (!wide && std::abs(units) > fraction) {
                double const bound = double(std::numeric_limits<double>::max() * fraction /
                    std::abs(units));
                wide = std::any_of(interior.begin(), interior.end(),
                    [bound](double x) { return std::abs(x) >= bound; });
            }
            gauge = mean(interior, 0., &wide);
        }
        bool const ordinary = units >= std::numeric_limits<double>::min() &&
            units <= std::numeric_limits<double>::max();
#ifdef OCTOII_CUDA
        if (gpu && ordinary)
            onDevice([&](auto &d) { d.restore(gauge, double(units), nullptr); });
#endif
        if constexpr (isolated) {
            for (double &v : fine.sides)
                v = ordinary ? v * double(units) : double(v * units);
        }
        if (ordinary) {
            for (double &v : fine.phi) {
                v = (v - gauge) * double(units);
            }
        } else {
            for (double &v : fine.phi) {
                v = double((v - gauge) * units);
            }
#ifdef OCTOII_CUDA
            if (gpu) onDevice([&](auto &d) { d.restore(gauge, 0., fine.phi.data()); });
#endif
        }
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        if constexpr (isolated)
            wide = gravity::detail::needsWideGradient(h, units, fine.phi) ||
                gravity::detail::needsWideGradient(h, units, fine.sides);
#endif
    }

    // Choose routes once on the console, reusing the cutoff vote. Every
    // locality, including empty owners, must agree on the schedule.
    template <bool isolated>
    void configure() {
        std::array<double, 4> control{};
        std::exception_ptr failure;
        if (!me) {
            try {
                auto const select = [](char const *key, char const *yes, char const *no, bool fallback) {
                    char const *value = std::getenv(key);
                    if (!value)
                        return fallback;
                    if (std::string_view(value) == yes)
                        return true;
                    if (std::string_view(value) == no)
                        return false;
                    throw std::invalid_argument(std::string(key) + " must be " + yes + " or " + no);
                };
                control[0] = n == 2 ? 2 : coarseWidth(fixed || gpu ? 4 : 16);
                // Preserve serial particle/restart sums by default. The
                // separate CUDA redistribution still uses consecutive IDs.
                control[1] = !gpu && select("OCTOII_POISSON_REDUCTION", "tree", "ordered", isolated);
                // Pack the policy in the existing four-value vote. Fixed
                // adjoint cycles and CUDA retain their exact schedules.
                int flags = !gpu && select("OCTOII_POISSON_PLACEMENT", "spaced", "compact", true);
                if (!gpu && !fixed) {
                    if (select("OCTOII_POISSON_NORM", "prefix", "full", true))
                        flags |= 16;
                    auto const *start = std::getenv("OCTOII_POISSON_START");
                    bool const tune = start && std::string_view(start) == "weighted";
                    if (tune)
                        flags |= 32 | 64;
                    else if (start && std::string_view(start) == "fmg")
                        flags |= 32;
                    else if (start && std::string_view(start) != "zero")
                        throw std::invalid_argument("OCTOII_POISSON_START must be zero, fmg or weighted");
                    if (select("OCTOII_POISSON_PACK", "parallel", "serial", tune))
                        flags |= 128;
                    if (select("OCTOII_POISSON_CHECK", "defer", "each", tune))
                        flags |= 256;
                    if (select("OCTOII_POISSON_SLAB", "wide", "paired", false))
                        flags |= 512;
                    if (select("OCTOII_POISSON_HALO", "paired", "color", true))
                        flags |= 2;
                    if (auto const *mode = std::getenv("OCTOII_POISSON_SMOOTH")) {
                        std::string_view const name(mode);
                        if (name == "fine")
                            flags |= 4;
                        else if (name == "one")
                            flags |= 8;
                        else if (name != "full")
                            throw std::invalid_argument("OCTOII_POISSON_SMOOTH must be full, fine or one");
                    } else if (tune) {
                        flags |= 4; // one finest sweep, two on intermediate grids
                    }
                }
                control[2] = flags;
            } catch (...) {
                failure = std::current_exception();
                control[3] = 1;
            }
        }
        control = maximum(control);
        if (control[3]) {
            if (failure)
                std::rethrow_exception(failure);
            throw std::invalid_argument("Invalid distributed Poisson settings");
        }
        coarseLimit = int(control[0]);
        treeReduction = control[1] != 0;
        int const flags = int(control[2]);
        spreadOwners = flags & 1;
        pairColors = flags & 2;
        smoothing = static_cast<Smoothing>((flags >> 2) & 3);
        prefix = flags & 16;
        nested = flags & 32;
        weighted = flags & 64;
        parallelFaces = flags & 128;
        // A short initial block amortizes global votes on larger grids.
        // Zero sources return immediately. No cycle can accept a partial norm.
        firstCheck = (flags & 256) && n >= 64 ? 4 : 1;
        wideSlabs = flags & 512;
    }

    void prepareCoarse() {
        std::exception_ptr failure;
        try {
            allocate(coarseLimit);
        } catch (...) {
            failure = std::current_exception();
        }
        if (maximum({double(bool(failure)), 0, 0, 0})[0]) {
            levels.erase(levels.begin() + 1, levels.end());
#ifdef OCTOII_CUDA
            deviceGrid.reset();
#endif
            if (failure) {
                std::rethrow_exception(failure);
            }
            throw std::runtime_error("A peer failed to allocate a Poisson slab");
        }
    }

    template <bool isolated = false>
    double solve(Result &report, [[maybe_unused]] double *boundarySeconds = nullptr) {
        OCTOII_APEX_PHASE(solveTime, "gravity.multigrid");
        if (!coarseLimit)
            configure<isolated>();
        connect();
        packets = bytes = 0;
        auto &fine = levels.front();
        auto const account = [&] {
            report.poissonBytes += bytes;
            report.gravityBytes += bytes;
            report.poissonPackets += packets;
            report.gravityPackets += packets;
        };
        long double scale;
        double const norm = normalize<isolated>(scale);
#ifdef OCTOII_CUDA
        if (gpu) {
            if (!deviceGrid) prepareCoarse();
            deviceFailure = {};
            onDevice([&](auto &d) { d.begin(norm == 0 ? nullptr : fine.rhs.data()); });
        }
#endif
        if (!gpu || norm == 0) std::fill(fine.phi.begin(), fine.phi.end(), 0.);
#ifdef OCTOII_DISTRIBUTED_GRAVITY
        if constexpr (isolated)
            boundaries(norm, boundarySeconds);
#endif
        if (norm == 0) {
            wide = gravity::detail::needsWideGradient(h);
#ifdef OCTOII_CUDA
            if (gpu) checkDevice();
#endif
            account();
            return 0;
        }
        if (n > 2 && levels.size() == 1) {
            prepareCoarse();
            if constexpr (isolated) {
                for (auto &level : levels)
                    level.reflection = double(level.slabs.n - n) / (level.slabs.n + n);
            }
        }
        fine.refresh = true;
        // Fixed cycles also have independent rows. Level::rows keeps small
        // slabs serial, and adjoint restriction retains its ordered scatter.
        if (!gpu) {
            auto const workers = patchWorkers();
            for (auto &level : levels) {
                level.workers = workers;
                level.weighted = weighted && level.slabs.n >= 16;
            }
        }
        if (nested && n > 2)
            initialize<isolated>(0);
        double const tolerance = 1.e-11 * norm;
        for (int step = 1; step <= (fixed ? fixed : 50); ++step) {
#ifdef OCTOII_CUDA
            if (gpu) {
                cycleDevice(0);
                // Preserve the ordered host residual, gauge and diagnostics.
                if (step >= fixed) onDevice([&](auto &d) { d.read(fine.phi.data()); });
            } else
#endif
            {
                cycle<isolated>(0);
            }
            if (step < fixed || step < firstCheck) {
                continue;
            }
            double const error = residual<isolated>(tolerance, step == 50);
            if (error <= tolerance) {
                restore<isolated>(scale);
#ifdef OCTOII_CUDA
                if (gpu) checkDevice();
#endif
                account();
                report.poissonCells += fine.rhs.size();
                if (gpu) report.gpuPoissonCells += fine.rhs.size();
                report.poissonCycles += step;
                return error / norm;
            }
        }
        throw std::runtime_error("Distributed Poisson solve did not converge");
    }
};

}    // namespace slab_poisson

using slab_poisson::Level;
using slab_poisson::PoissonHierarchy;
using slab_poisson::Range;
using slab_poisson::Read;
using slab_poisson::Write;

struct PeriodicPoisson::Impl : PoissonHierarchy {
    using PoissonHierarchy::PoissonHierarchy;
};

#include "amr_poisson_access.ipp"
#ifdef OCTOII_DISTRIBUTED_GRAVITY
#include "amr_composite_poisson.ipp"
#endif

}    // namespace amr::distributed
