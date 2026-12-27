// Slab-distributed periodic V-cycle. Match the order-two stencil, colors,
// 2x2x2 defect fold and trilinear correction in gravity.cpp.
#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <limits>
#include <memory>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#ifdef ASTROTIGER_CUDA
#include "cuda_slab_poisson.hpp"
#endif

namespace amr::distributed {
namespace {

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

    Range range(int site) const {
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
        return pair < split ? pair / (size + 1) : extra + (pair - split) / size;
    }
};

struct Level {
    Slabs slabs;
    Range x;
    size_t plane;
    std::vector<double> phi, rhs;

    Level(int n, int sites, int me, bool host = true)
      : slabs{n, sites}
      , x(slabs.range(me))
      , plane(size_t(n) * n)
      , phi(host && x.size() ? (x.size() + 2) * plane : 0)
      , rhs(host ? x.size() * plane : 0) {}

    int localPlane(int i, bool ghosts) const {
        int const mask = slabs.n - 1;
        int const offset = ((i & mask) - x.first) & mask;
        if (offset < x.size()) {
            return offset;
        }
        if (ghosts && x.size()) {
            if (offset == mask) {
                return -1;
            }
            if (offset == x.size()) {
                return offset;
            }
        }
        throw std::out_of_range("Poisson plane outside the local slab");
    }

    // i is local, with ghost planes at -1 and x.size(). The two remaining
    // axes are contiguous periodic rows, including on the coarsest grid.
    size_t at(int i, int j, int k) const {
        int const mask = slabs.n - 1;
        return size_t(i + 1) * plane + size_t(j & mask) * slabs.n + (k & mask);
    }

    double stencil(int i, int j, int k, size_t p) const {
        auto const dx = phi[p - plane] + phi[p + plane];
        auto const dy = phi[at(i, j - 1, k)] + phi[at(i, j + 1, k)];
        auto const dz = phi[at(i, j, k - 1)] + phi[at(i, j, k + 1)];
        return rhs[p - plane] + ((dx + dy) + dz);
    }

    // One pass serves both restriction and the final residual check.
    // The sum may continue a preceding slab's serial floating-point fold.
    double residual(Write coarse = {}, double sum = 0.) const {
        int const n = slabs.n;
        size_t out = 0;
        for (int i = 0; i < x.size(); i += 2) {
            for (int j = 0; j < n; j += 2) {
                for (int k = 0; k < n; k += 2) {
                    double block = 0;
                    for (int a = i; a < std::min(i + 2, x.size()); ++a) {
                        for (int b = j; b < j + 2; ++b) {
                            for (int c = k; c < k + 2; ++c) {
                                auto const p = at(a, b, c);
                                double const defect = stencil(a, b, c, p) - 6 * phi[p];
                                if (coarse.empty()) {
                                    sum += defect * defect;
                                } else {
                                    block += defect;
                                }
                            }
                        }
                    }
                    if (!coarse.empty()) {
                        coarse[out++] = 0.5 * block;
                    }
                }
            }
        }
        return sum;
    }

    void prolong(Read v) {
        int const n = slabs.n, m = n / 2;
        // The coarse slice includes one ghost on either side. Correct
        // the fine ghosts too, avoiding another boundary exchange before
        // the first post-sweep. Idle owners have no ghost storage.
        if (!x.size()) {
            return;
        }
        for (int i = -1; i <= x.size(); ++i) {
            int const a = (i + 2) / 2;
            int const b = (i & 1) ? a + 1 : a - 1;
            for (int j = 0; j < n; ++j) {
                int const c = j / 2;
                int const d = (c + ((j & 1) ? 1 : -1)) & (m - 1);
                auto const xy = [&](int k) {
                    auto const get = [&](int u, int w) {
                        return v[(size_t(u) * m + w) * m + (k & (m - 1))];
                    };
                    return (9 * get(a, c) + 3 * (get(b, c) + get(a, d)) + get(b, d)) * (1. / 64);
                };
                double left = xy(-1), middle = xy(0);
                auto p = at(i, j, 0);
                for (int k = 0; k < m; ++k) {
                    double const right = xy(k + 1);
                    phi[p++] += 3 * middle + left;
                    phi[p++] += 3 * middle + right;
                    left = middle;
                    middle = right;
                }
            }
        }
    }
};

int coarseWidth() {
    auto const *value = std::getenv("ASTROTIGER_POISSON_COARSE");
    if (!value) {
        return 4;
    }
    auto const *end = value + std::string_view(value).size();
    int result = 0;
    auto const parsed = std::from_chars(value, end, result);
    if (parsed.ec != std::errc{} || parsed.ptr != end || result < 2 ||
        !std::has_single_bit(unsigned(result))) {
        throw std::invalid_argument("ASTROTIGER_POISSON_COARSE must be a power of two >= 2");
    }
    return result;
}

}    // namespace

struct PeriodicPoisson::Impl {
    int const n, fixed;
    bool const gpu;
    std::exception_ptr deviceFailure;
#ifdef ASTROTIGER_CUDA
    std::unique_ptr<astro_cuda::SlabPoisson> deviceGrid;
#endif
    int const me = int(rank()), count = int(sites());
    double const h, constant;
    // Reuse the centered difference scale. Keep division on demand for
    // subnormal spacings where it could overflow on an unused mesh.
    double const gradientScale = h >= std::numeric_limits<double>::min() ? 0.5 / h : 0.;
    double background = 0;
    std::vector<Level> levels;
    std::vector<double> scratch;
    std::vector<Read> sends;
    std::vector<Write> receives;
    size_t bytes = 0, packets = 0;

    Impl(int width, double length, double gravitationalConstant, int cycles, bool useDevice)
      : n(width), fixed(cycles), gpu(useDevice), h(length / width), constant(gravitationalConstant),
        sends(count), receives(count) {
#ifndef ASTROTIGER_CUDA
        if (gpu) throw std::invalid_argument("CUDA Poisson slabs require a CUDA build");
#endif
        if (fixed < 0 || width < 2 || !std::has_single_bit(unsigned(width)) ||
            size_t(width) + 2 > scratch.max_size() / width / width ||
            !(h > 0 && std::isfinite(length) && constant > 0 && std::isfinite(constant))) {
            throw std::invalid_argument("Invalid distributed periodic Poisson mesh");
        }
        // The local source must be available before the first solve.
        // Reserve level handles so its span remains valid on allocation.
        levels.reserve(std::bit_width(unsigned(n)));
        levels.emplace_back(n, std::min(count, n == 2 ? 2 : n / 2), me);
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
            int const active = m <= threshold ? 1 : std::min(count, m / 2);
            levels.emplace_back(m, active, me, !gpu);
            auto const &fine = levels[levels.size() - 2];
            if (fine.x.size() && !aligned(fine, levels.back())) {
                workspace = std::max(workspace, (fine.x.size() / 2 + 2) * levels.back().plane);
            }
        }
#ifdef ASTROTIGER_CUDA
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

    // Slab and level transfers may include a local intersection. Copy
    // it directly and construct HPX packets only for remote slices.
    void transfer() {
        Buffers outgoing(count);
        for (int peer = 0; peer < count; ++peer) {
            auto const slice = sends[peer];
            if (peer != me && !slice.empty()) {
                bytes += slice.size_bytes();
                ++packets;
                outgoing[peer].assign(slice.begin(), slice.end());
            }
        }
        auto const incoming = exchange(std::move(outgoing));
        for (int peer = 0; peer < count; ++peer) {
            auto const slice = peer == me ? sends[peer] : Read(incoming[peer]);
            if (slice.size() != receives[peer].size()) {
                throw std::runtime_error("Inconsistent distributed Poisson slice");
            }
            if (!slice.empty()) {
                std::copy(slice.begin(), slice.end(), receives[peer].begin());
            }
            sends[peer] = {};
            receives[peer] = {};
        }
    }

    // Pack only the parity updated by this pass. With two slab owners the
    // periodic left and right faces share a peer and go in one message.
    void halos(Level &level, int color, auto const &interior) {
        auto const [m, active] = level.slabs;
        auto const x = level.x;
        auto const plane = level.plane;
        if (active == 1) {
            if (!me) {
                auto *const v = level.phi.data();
                std::copy_n(v + x.size() * plane, plane, v);
                std::copy_n(v + plane, plane, v + (x.size() + 1) * plane);
            }
            return;
        }
        // Pack directly into HPX's owning buffers. The second half of
        // a two-owner packet is the sender's right face. For n=2 both
        // faces coincide, so the single half-plane serves both ghosts.
        auto const visit = [&](int i, auto const &apply) {
            for (int j = 0; j < m; ++j) {
                for (int k = (x.first + i + j + color) & 1; k < m; k += 2) {
                    apply(level.phi[level.at(i, j, k)]);
                }
            }
        };
        int const left = (me + active - 1) % active;
        int const right = (me + 1) % active;
        auto const half = plane / 2;
        auto const second = left == right && x.size() > 1 ? half : 0;
        Buffers outgoing(count);
        if (x.size()) {
            outgoing[left].reserve(half + second);
            visit(0, [&](double v) { outgoing[left].push_back(v); });
            if (x.size() > 1) {
                outgoing[right].reserve(half + second);
                visit(x.size() - 1, [&](double v) { outgoing[right].push_back(v); });
            }
            packets += left == right ? 1 : 2;
            bytes += sizeof(double) * (x.size() == 1 ? half : plane);
        }
        auto const incoming = x.size() > 2 ?
            exchangeDuring(std::move(outgoing), InteriorWork{interior}) :
            exchange(std::move(outgoing));
        if (x.size()) {
            if (incoming[left].size() != half + second || incoming[right].size() != half + second) {
                throw std::runtime_error("Inconsistent distributed Poisson face");
            }
            size_t p = second;
            visit(-1, [&](double &v) { v = incoming[left][p++]; });
            p = 0;
            visit(x.size(), [&](double &v) { v = incoming[right][p++]; });
        }
    }

    void smooth(Level &level, int sweeps, bool reverse = false) {
        int const m = level.slabs.n;
        int const planes = level.x.size();
        for (int pass = 0; pass < 2 * sweeps; ++pass) {
            int const color = (pass & 1) ^ reverse;
            auto const update = [&](int i) {
                for (int j = 0; j < m; ++j) {
                    for (int k = (level.x.first + i + j + color) & 1; k < m; k += 2) {
                        auto const p = level.at(i, j, k);
                        level.phi[p] = level.stencil(i, j, k, p) * (1. / 6.);
                    }
                }
            };
            // The even periodic stencil reads only the opposite color.
            // Finish the outgoing faces first and join before changing color.
            auto const interior = [&] {
                for (int i = 1; i < planes - 1; ++i) {
                    update(i);
                }
            };
            if (planes) {
                update(0);
                if (planes > 1) {
                    update(planes - 1);
                }
                if (level.slabs.active == 1) {
                    interior();
                }
            }
            halos(level, color, interior);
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

    void redistribute(Level const &fine, Level &coarse, bool returning) {
        Read const source = returning ? Read(coarse.phi) : Read(scratch);
        Write const target = returning ? Write(scratch) : Write(coarse.rhs);
        slices(fine, coarse, returning, [&](int src, int dst, size_t from, size_t to, size_t size) {
            if (me == src) sends[dst] = source.subspan(from, size);
            if (me == dst) receives[src] = target.subspan(to, size);
        });
        transfer();
    }

#ifdef ASTROTIGER_CUDA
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
        auto const [m, active] = level.slabs;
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
        auto const [width, active] = fine.slabs;
        auto const x = fine.x;
        int const m = width / 2;
        int const first = x.first / 2, last = x.end / 2;
        size_t const face = size_t(width) * (m + 2);
        auto const rows = [&](int i, auto const &emit) {
            for (int j = 0; j < width; ++j) {
                auto const defect = [&](int k) {
                    size_t const p = fine.at(i, j, k);
                    return fine.stencil(i, j, k, p) - 6 * fine.phi[p];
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
        int const left = (me + active - 1) % active, right = (me + 1) % active;
        Buffers incoming;
        if (active > 1) {
            Buffers outgoing(count);
            if (x.size()) {
                auto const send = [&](int peer, int i) {
                    auto &packet = outgoing[peer];
                    packet.reserve(left == right ? 2 * face : face);
                    rows(i, [&](int, int, double v) { packet.push_back(v); });
                };
                send(left, 0);
                send(right, x.size() - 1);
                bytes += 2 * face * sizeof(double);
                packets += left == right ? 1 : 2;
            }
            incoming = exchange(std::move(outgoing));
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
            auto const &packet = incoming[low ? left : right];
            if (packet.size() != (left == right ? 2 * face : face)) {
                throw std::runtime_error("Incorrect Poisson restriction halo size");
            }
            size_t p = low && left == right ? face : 0;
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

    void cycle(size_t depth) {
        auto &level = levels[depth];
        if (level.slabs.n == 2) {
            smooth(level, fixed ? 8 : 16);
            if (fixed) {
                smooth(level, 8, true);
            }
            return;
        }
        smooth(level, 2);
        auto &coarse = levels[depth + 1];
        bool const local = aligned(level, coarse);
        auto const output = local ? Write(coarse.rhs) : Write(scratch);
        if (fixed) {
            restrictAdjoint(level, output);
        } else {
            level.residual(output);
        }
        if (!local) {
            redistribute(level, coarse, false);
        }
        std::fill(coarse.phi.begin(), coarse.phi.end(), 0.);
        cycle(depth + 1);
        if (local) {
            level.prolong(coarse.phi);
        } else {
            redistribute(level, coarse, true);
            level.prolong(scratch);
        }
        smooth(level, 2, fixed != 0);
    }

    // Pass the running sum along contiguous slabs in global x order.
    // Squared norms use double throughout. For means, send the normalized
    // long double significand in exact double pieces and a separate exponent.
    // The partial sum may exceed DBL_MAX even when the mean is representable.
    template <typename T>
    double ordered(auto const &fold) {
        constexpr bool mean = std::is_same_v<T, long double>;
        constexpr int digits = std::numeric_limits<double>::digits;
        constexpr int parts = (std::numeric_limits<T>::digits + digits - 1) / digits;
        std::array<double, mean ? parts + 1 : 1> wire{};
        int const active = levels.front().slabs.active;
        T sum = 0;
        bool invalid = false;
        for (int site = 0; site < active; ++site) {
            if (me == site) {
                if (site) {
                    if constexpr (mean) {
                        for (int p = 0; p < parts; ++p) {
                            sum += wire[p];
                        }
                        sum = std::ldexp(sum, int(wire.back()));
                    } else {
                        sum = wire.front();
                    }
                }
                sum = fold(sum);
                if (!std::isfinite(sum)) {
                    // Complete the same exchanges on all ranks before failing.
                    invalid = true;
                    sum = 0;
                }
            }
            if (site + 1 == active) {
                break;
            }
            if (me == site) {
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
                sends[site + 1] = wire;
            } else if (me == site + 1) {
                receives[site] = wire;
            }
            transfer();
        }
        if constexpr (mean) {
            sum /= levels.front().plane * n;
        }
        // Only the last active slab has the completed (possibly negative) sum.
        double const result = me == active - 1 ? double(sum) : -std::numeric_limits<double>::infinity();
        auto const all = maximum({result, double(invalid), 0, 0});
        if (all[1] || !std::isfinite(all[0])) {
            throw std::invalid_argument("Nonfinite distributed Poisson reduction");
        }
        return all[0];
    }

    double mean(Read values, double offset = 0.) {
        return ordered<long double>([&](long double sum) {
            for (double x : values) {
                sum += x - offset;
            }
            return sum;
        });
    }

    // A sum of nonnegative terms can only grow. Until every slab is
    // below the tolerance, a maximum is sufficient to reject the cycle.
    // For a candidate endpoint pass just one running sum along the slabs,
    // so the accepted norm and cycle exactly reproduce the serial fold.
    double residual(double tolerance) {
        auto const &fine = levels.front();
        double const sum = deviceFailure ? 0. : fine.residual();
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
        return std::sqrt(ordered<double>([&](double previous) {
            return me ? fine.residual({}, previous) : sum;
        }));
    }

    // Center twice in the same order as the scalar periodic solver.
    double center(double &scale) {
        auto &rhs = levels.front().rhs;
        background = mean(rhs);
        double const correction = mean(rhs, background);
        double peak = 0;
        for (double &rho : rhs) {
            rho = (rho - background) - correction;
            peak = std::max(peak, std::abs(rho));
        }
        peak = maximum({peak, 0, 0, 0})[0];
        if (!std::isfinite(peak)) {
            throw std::invalid_argument("Nonfinite distributed Poisson source");
        }
        int exponent;
        std::frexp(peak, &exponent);
        scale = std::ldexp(-1., std::clamp(-exponent, -1022, 1023));
        return std::sqrt(ordered<double>([&](double sum) {
            for (double &rho : rhs) {
                rho *= scale;
                sum += rho * rho;
            }
            return sum;
        }));
    }

    void restore(double scale) {
        auto &fine = levels.front();
        // The final sweep left both parity halos current. They receive
        // the same gauge and unit conversion but do not enter the mean.
        auto const offset = fine.x.size() ? fine.plane : 0;
        double const gauge = mean(Read(fine.phi).subspan(offset, fine.rhs.size()));
        long double const units = -4 * std::numbers::pi_v<long double> * constant * h * h / scale;
        bool const ordinary = units >= std::numeric_limits<double>::min() &&
            units <= std::numeric_limits<double>::max();
#ifdef ASTROTIGER_CUDA
        if (gpu && ordinary)
            onDevice([&](auto &d) { d.restore(gauge, double(units), nullptr); });
#endif
        if (ordinary) {
            for (double &v : fine.phi) {
                v = (v - gauge) * double(units);
            }
        } else {
            for (double &v : fine.phi) {
                v = double((v - gauge) * units);
            }
#ifdef ASTROTIGER_CUDA
            if (gpu) onDevice([&](auto &d) { d.restore(gauge, 0., fine.phi.data()); });
#endif
        }
    }

    void prepareCoarse() {
        std::array<double, 4> control{};
        std::exception_ptr failure;
        if (!me) {
            try {
                control[0] = n == 2 ? 2 : coarseWidth();
            } catch (...) {
                failure = std::current_exception();
                control[1] = 1;
            }
        }
        control = maximum(control);
        if (control[1]) {
            if (failure) {
                std::rethrow_exception(failure);
            }
            throw std::invalid_argument("Invalid distributed Poisson coarse width");
        }
        try {
            allocate(int(control[0]));
        } catch (...) {
            failure = std::current_exception();
        }
        if (maximum({double(bool(failure)), 0, 0, 0})[0]) {
            levels.erase(levels.begin() + 1, levels.end());
#ifdef ASTROTIGER_CUDA
            deviceGrid.reset();
#endif
            if (failure) {
                std::rethrow_exception(failure);
            }
            throw std::runtime_error("A peer failed to allocate a Poisson slab");
        }
    }

    double solve(Result &report) {
        packets = bytes = 0;
        auto &fine = levels.front();
        auto const account = [&] {
            report.poissonBytes += bytes;
            report.gravityBytes += bytes;
            report.poissonPackets += packets;
            report.gravityPackets += packets;
        };
        double scale;
        double const norm = center(scale);
#ifdef ASTROTIGER_CUDA
        if (gpu) {
            if (!deviceGrid) prepareCoarse();
            deviceFailure = {};
            onDevice([&](auto &d) { d.begin(norm == 0 ? nullptr : fine.rhs.data()); });
        }
#endif
        if (!gpu || norm == 0) std::fill(fine.phi.begin(), fine.phi.end(), 0.);
        if (norm == 0) {
#ifdef ASTROTIGER_CUDA
            if (gpu) checkDevice();
#endif
            account();
            return 0;
        }
        if (n > 2 && levels.size() == 1) {
            prepareCoarse();
        }
        double const tolerance = 1.e-11 * norm;
        for (int step = 1; step <= (fixed ? fixed : 50); ++step) {
#ifdef ASTROTIGER_CUDA
            if (gpu) {
                cycleDevice(0);
                // Preserve the ordered host residual, gauge and diagnostics.
                if (step >= fixed) onDevice([&](auto &d) { d.read(fine.phi.data()); });
            } else
#endif
            {
                cycle(0);
            }
            if (step < fixed) {
                continue;
            }
            double const error = residual(tolerance);
            if (error <= tolerance) {
                restore(scale);
#ifdef ASTROTIGER_CUDA
                if (gpu) checkDevice();
#endif
                account();
                report.poissonCells += fine.rhs.size();
                if (gpu) report.gpuPoissonCells += fine.rhs.size();
                report.poissonCycles += step;
                return error / norm;
            }
        }
        throw std::runtime_error("Distributed periodic Poisson solve did not converge");
    }
};

PeriodicPoisson::PeriodicPoisson(int width, double length, double constant, int symmetricCycles,
    bool gpu)
  : impl_(std::make_unique<Impl>(width, length, constant, symmetricCycles, gpu)) {}

PeriodicPoisson::~PeriodicPoisson() = default;

bool PeriodicPoisson::device() const {
    return impl_->gpu;
}

double PeriodicPoisson::spacing() const {
    return impl_->h;
}

std::span<double const> PeriodicPoisson::potentialSlab() const {
    return impl_->levels.front().phi;
}

double const *PeriodicPoisson::deviceSlab() const {
#ifdef ASTROTIGER_CUDA
    if (impl_->deviceGrid) return impl_->deviceGrid->potential();
#endif
    return nullptr;
}

int PeriodicPoisson::firstPlane() const {
    return impl_->levels.front().x.first;
}

int PeriodicPoisson::planeCount() const {
    return impl_->levels.front().x.size();
}

size_t PeriodicPoisson::owner(int i) const {
    return impl_->levels.front().slabs.owner(i);
}

std::span<double> PeriodicPoisson::scalarSource() {
    return impl_->levels.front().rhs;
}

double PeriodicPoisson::solve(Result &traffic) {
    return impl_->solve(traffic);
}

double PeriodicPoisson::background() const {
    return impl_->background;
}

std::span<double const> PeriodicPoisson::potentialRow(int i, int j) const {
    auto const &fine = impl_->levels.front();
    return Read(fine.phi).subspan(fine.at(fine.localPlane(i, true), j, 0), impl_->n);
}

double PeriodicPoisson::potential(int i, int j, int k) const {
    return potentialRow(i, j)[k & (impl_->n - 1)];
}

std::array<double, 3> PeriodicPoisson::acceleration(int i, int j, int k) const {
    auto const &fine = impl_->levels.front();
    int const x = fine.localPlane(i, false);
    int const y = j & (impl_->n - 1), z = k & (impl_->n - 1);
    size_t const p = fine.at(x, y, z);
    auto const &v = fine.phi;
    double const factor = impl_->gradientScale ? impl_->gradientScale : 0.5 / impl_->h;
    return {(v[p - fine.plane] - v[p + fine.plane]) * factor,
        (v[fine.at(x, y - 1, z)] - v[fine.at(x, y + 1, z)]) * factor,
        (v[fine.at(x, y, z - 1)] - v[fine.at(x, y, z + 1)]) * factor};
}

}    // namespace amr::distributed
