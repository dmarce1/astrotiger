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
#include <numeric>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"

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
};

struct Level {
    Slabs slabs;
    Range x;
    size_t plane;
    std::vector<double> phi, storage;
    Write rhs;

    Level(int n, int sites, int me, Write console)
      : slabs{n, sites}
      , x(slabs.range(me))
      , plane(size_t(n) * n)
      , phi(x.size() ? (x.size() + 2) * plane : 0)
      , storage(console.empty() ? x.size() * plane : 0)
      , rhs(console.empty() ? Write(storage) : console.first(x.size() * plane)) {}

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
    int const me = int(rank()), count = int(sites());
    double const h, constant;
    std::vector<double> grid;    // Console input, then potential, in canonical cell order.
    std::vector<Level> levels;
    std::vector<double> scratch;
    std::vector<Read> sends;
    std::vector<Write> receives;
    size_t bytes = 0, packets = 0;

    Impl(int width, double length, double gravitationalConstant, int cycles)
      : n(width), fixed(cycles), h(length / width), constant(gravitationalConstant), sends(count), receives(count) {
        if (fixed < 0 || width < 2 || !std::has_single_bit(unsigned(width)) ||
            size_t(width) + 2 > grid.max_size() / width / width ||
            !(h > 0 && std::isfinite(length) && constant > 0 && std::isfinite(constant))) {
            throw std::invalid_argument("Invalid distributed periodic Poisson mesh");
        }
        if (!me) {
            grid.resize(size_t(n) * n * n);
        }
    }

    // A uniform split on the coarse level gives every owner exactly
    // half its fine x extent. Restriction and prolongation are local.
    static bool aligned(Level const &fine, Level const &coarse) {
        return fine.slabs.active == coarse.slabs.active &&
            (coarse.slabs.n / 2) % coarse.slabs.active == 0;
    }

    void allocate(int threshold) {
        size_t workspace = 0;
        for (int m = n; m >= 2; m /= 2) {
            int const active = m < n && m <= threshold ? 1 : std::min(count, m == 2 ? 2 : m / 2);
            levels.emplace_back(m, active, me, m == n ? Write(grid) : Write{});
            if (m < n) {
                auto const &fine = levels[levels.size() - 2];
                if (fine.x.size() && !aligned(fine, levels.back())) {
                    workspace = std::max(workspace, (fine.x.size() / 2 + 2) * levels.back().plane);
                }
            }
        }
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

    void scatterSource() {
        auto &fine = levels.front();
        if (!me) {
            for (int peer = 1; peer < fine.slabs.active; ++peer) {
                auto const x = fine.slabs.range(peer);
                sends[peer] = Read(grid).subspan(x.first * fine.plane, x.size() * fine.plane);
            }
        } else {
            receives[0] = fine.rhs;
        }
        transfer();
    }

    void gatherPotential() {
        auto const &fine = levels.front();
        if (!me) {
            for (int peer = 0; peer < fine.slabs.active; ++peer) {
                auto const x = fine.slabs.range(peer);
                receives[peer] = Write(grid).subspan(x.first * fine.plane, x.size() * fine.plane);
            }
        }
        if (fine.x.size()) {
            sends[0] = Read(fine.phi).subspan(fine.plane, fine.rhs.size());
        }
        transfer();
    }

    // Pack only the parity updated by this pass. With two slab owners the
    // periodic left and right faces share a peer and go in one message.
    void halos(Level &level, int color) {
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
        auto const incoming = exchange(std::move(outgoing));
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
        for (int pass = 0; pass < 2 * sweeps; ++pass) {
            int const color = (pass & 1) ^ reverse;
            for (int i = 0; i < level.x.size(); ++i) {
                for (int j = 0; j < m; ++j) {
                    for (int k = (level.x.first + i + j + color) & 1; k < m; k += 2) {
                        auto const p = level.at(i, j, k);
                        level.phi[p] = level.stencil(i, j, k, p) * (1. / 6.);
                    }
                }
            }
            halos(level, color);
        }
    }

    // Redistribute only the intersection of each restricted fine slab and
    // its coarse owner. On the way back include both outer ghost planes
    // of the requesting slice, each supplied by the adjacent interior owner.
    void redistribute(Level const &fine, Level &coarse, bool returning) {
        auto const put = [&](int src, int dst) {
            Range const f = fine.slabs.range(src).half();
            Range const c = coarse.slabs.range(dst);
            int const lo = std::max(f.first, c.first), hi = std::min(f.end, c.end);
            if (lo >= hi) {
                return;
            }
            int const first = lo - (returning && lo == f.first);
            int const last = hi + (returning && hi == f.end);
            auto const part = [&](Write data, Range range) {
                return data.subspan((first - range.first + int(returning)) * coarse.plane,
                    (last - first) * coarse.plane);
            };
            if (src == me) {
                auto view = part(scratch, f);
                if (returning) {
                    receives[dst] = view;
                } else {
                    sends[dst] = view;
                }
            }
            if (dst == me) {
                if (returning) {
                    sends[src] = part(coarse.phi, c);
                } else {
                    receives[src] = part(coarse.rhs, c);
                }
            }
        };
        for (int peer = 0; peer < count; ++peer) {
            put(me, peer);
            if (me != peer) {
                put(peer, me);
            }
        }
        transfer();
    }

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
        auto const output = local ? coarse.rhs : Write(scratch);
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

    // A sum of nonnegative terms can only grow. Until every slab is
    // below the tolerance, a maximum is sufficient to reject the cycle.
    // For a candidate endpoint pass just one running sum along the slabs,
    // so the accepted norm and cycle exactly reproduce the serial fold.
    double residual(double tolerance) {
        auto const &fine = levels.front();
        double sum = fine.residual();
        auto const bound = maximum({sum, double(!std::isfinite(sum)), 0, 0});
        if (bound[1]) {
            throw std::runtime_error("Nonfinite distributed Poisson residual");
        }
        if (std::sqrt(bound[0]) > tolerance) {
            return std::sqrt(bound[0]);
        }
        for (int site = 1; site < fine.slabs.active; ++site) {
            if (me == site - 1) {
                sends[site] = {&sum, 1};
            } else if (me == site) {
                receives[site - 1] = {&sum, 1};
            }
            transfer();
            if (me == site) {
                sum = fine.residual({}, sum);
            }
        }
        return std::sqrt(maximum({sum, 0, 0, 0})[0]);
    }

    // Preserve the serial two-pass removal of the periodic zero mode, and
    // normalize the source before splitting it into disjoint slab slices.
    double center(double &scale) {
        double const background = double(std::accumulate(grid.begin(), grid.end(), 0.L) / grid.size());
        long double sum = 0;
        for (double rho : grid) {
            sum += rho - background;
        }
        double const correction = double(sum / grid.size());
        double peak = 0;
        for (double &rho : grid) {
            rho = (rho - background) - correction;
            peak = std::max(peak, std::abs(rho));
        }
        if (!std::isfinite(peak)) {
            throw std::invalid_argument("Nonfinite distributed Poisson source");
        }
        int exponent;
        std::frexp(peak, &exponent);
        scale = std::ldexp(-1., std::clamp(-exponent, -1022, 1023));
        double norm2 = 0;
        for (double &rho : grid) {
            rho *= scale;
            norm2 += rho * rho;
        }
        if (!std::isfinite(norm2)) {
            throw std::invalid_argument("Nonfinite distributed Poisson source");
        }
        return std::sqrt(norm2);
    }

    void restore(double scale) {
        double const mean = double(std::accumulate(grid.begin(), grid.end(), 0.L) / grid.size());
        long double const units = -4 * std::numbers::pi_v<long double> * constant * h * h / scale;
        if (units >= std::numeric_limits<double>::min() && units <= std::numeric_limits<double>::max()) {
            for (double &v : grid) {
                v = (v - mean) * double(units);
            }
        } else {
            for (double &v : grid) {
                v = double((v - mean) * units);
            }
        }
    }

    double solve(Result &report) {
        double scale = 0;
        std::array<double, 4> control{};
        std::exception_ptr failure;
        if (!me) {
            try {
                control[0] = center(scale);
                if (levels.empty()) {
                    control[1] = coarseWidth();
                }
            } catch (...) {
                failure = std::current_exception();
                control[2] = 1;
            }
        }
        control = maximum(control);
        if (control[2]) {
            if (failure) {
                std::rethrow_exception(failure);
            }
            throw std::runtime_error("Failed to prepare the distributed Poisson source");
        }
        double const norm = control[0];
        if (norm == 0) {
            std::fill(grid.begin(), grid.end(), 0.);
            return 0;
        }
        if (levels.empty()) {
            try {
                allocate(int(control[1]));
            } catch (...) {
                failure = std::current_exception();
            }
            if (maximum({double(bool(failure)), 0, 0, 0})[0]) {
                if (failure) {
                    std::rethrow_exception(failure);
                }
                throw std::runtime_error("A peer failed to allocate a Poisson slab");
            }
        }
        packets = bytes = 0;
        scatterSource();
        auto &fine = levels.front();
        std::fill(fine.phi.begin(), fine.phi.end(), 0.);
        double const tolerance = 1.e-11 * norm;
        for (int step = 1; step <= (fixed ? fixed : 50); ++step) {
            cycle(0);
            if (step < fixed) {
                continue;
            }
            double const error = residual(tolerance);
            if (error <= tolerance) {
                gatherPotential();
                if (!me) {
                    restore(scale);
                }
                report.poissonBytes += bytes;
                report.gravityBytes += bytes;
                report.poissonPackets += packets;
                report.gravityPackets += packets;
                report.poissonCells += fine.rhs.size();
                report.poissonCycles += step;
                return error / norm;
            }
        }
        throw std::runtime_error("Distributed periodic Poisson solve did not converge");
    }
};

PeriodicPoisson::PeriodicPoisson(int width, double length, double constant, int symmetricCycles)
  : impl_(std::make_unique<Impl>(width, length, constant, symmetricCycles)) {}

PeriodicPoisson::~PeriodicPoisson() = default;

std::span<double> PeriodicPoisson::scalarSource() {
    return impl_->grid;
}

double PeriodicPoisson::solve(Result &traffic) {
    return impl_->solve(traffic);
}

std::span<double const> PeriodicPoisson::potentialRow(int i, int j) const {
    size_t const n = impl_->n;
    return Read(impl_->grid).subspan((i * n + j) * n, n);
}

double PeriodicPoisson::potential(int i, int j, int k) const {
    int const mask = impl_->n - 1;
    return potentialRow(i & mask, j & mask)[k & mask];
}

std::array<double, 3> PeriodicPoisson::acceleration(int i, int j, int k) const {
    double const factor = 0.5 / impl_->h;
    return {(potential(i - 1, j, k) - potential(i + 1, j, k)) * factor,
        (potential(i, j - 1, k) - potential(i, j + 1, k)) * factor,
        (potential(i, j, k - 1) - potential(i, j, k + 1)) * factor};
}

}    // namespace amr::distributed
