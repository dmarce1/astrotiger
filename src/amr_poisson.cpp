// Slab-distributed periodic V-cycle. Match the order-two stencil, colors,
// 2x2x2 defect fold and trilinear correction in gravity.cpp.
#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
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

void exchangeSlices(std::span<Read const> outgoing,
    std::span<Write const> incoming) {
    std::size_t const count = sites(), me = rank();
    if (outgoing.size() != count || incoming.size() != count || me >= count) {
        throw std::invalid_argument("AMR slice peer count mismatch");
    }
    if (outgoing[me].size() != incoming[me].size()) {
        throw std::invalid_argument("AMR self slice size mismatch");
    }
    if (count > 1) {
        // HPX needs owning buffers. Leave the self entry empty and validate
        // every receive before writing any of the caller's storage.
        std::vector<std::vector<double>> packets(count);
        for (std::size_t peer = 0; peer < count; ++peer) {
            auto const slice = outgoing[peer];
            if (peer != me && !slice.empty()) {
                packets[peer].assign(slice.begin(), slice.end());
            }
        }
        auto const received = exchange(std::move(packets));
        if (received.size() != count) {
            throw std::runtime_error("AMR received slice count mismatch");
        }
        for (std::size_t peer = 0; peer < count; ++peer) {
            if (received[peer].size() != (peer == me ? 0 : incoming[peer].size())) {
                throw std::runtime_error("AMR received slice size mismatch");
            }
        }
        for (std::size_t peer = 0; peer < count; ++peer) {
            auto const &packet = received[peer];
            if (!packet.empty()) {
                std::copy(packet.begin(), packet.end(), incoming[peer].begin());
            }
        }
    }
    if (!outgoing[me].empty() && outgoing[me].data() != incoming[me].data()) {
        std::memmove(incoming[me].data(), outgoing[me].data(), outgoing[me].size_bytes());
    }
}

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
    int const n;
    int const me = int(rank()), count = int(sites());
    double const h, constant;
    std::vector<double> grid;    // Console input, then potential, in canonical cell order.
    std::vector<Level> levels;
    std::vector<double> scratch, sendFaces, recvFaces;
    std::vector<Read> sends;
    std::vector<Write> receives;
    size_t bytes = 0, packets = 0;

    Impl(int width, double length, double gravitationalConstant)
      : n(width), h(length / width), constant(gravitationalConstant), sends(count), receives(count) {
        if (width < 2 || !std::has_single_bit(unsigned(width)) ||
            size_t(width) + 2 > grid.max_size() / width / width ||
            !(h > 0 && std::isfinite(length) && constant > 0 && std::isfinite(constant))) {
            throw std::invalid_argument("Invalid distributed periodic Poisson mesh");
        }
        if (!me) {
            grid.resize(size_t(n) * n * n);
        }
    }

    void allocate(int threshold) {
        size_t workspace = 0;
        for (int m = n; m >= 2; m /= 2) {
            int const active = m < n && m <= threshold ? 1 : std::min(count, m == 2 ? 2 : m / 2);
            auto const &level = levels.emplace_back(m, active, me, m == n ? Write(grid) : Write{});
            if (m > 2 && level.x.size()) {
                workspace = std::max(workspace, (level.x.size() / 2 + 2) * size_t(m / 2) * (m / 2));
            }
        }
        scratch.resize(workspace);
        if (levels.front().x.size() && levels.front().slabs.active > 1) {
            sendFaces.resize(size_t(n) * n);
            recvFaces.resize(size_t(n) * n);
        }
    }

    void transfer() {
        for (int peer = 0; peer < count; ++peer) {
            if (peer != me && !sends[peer].empty()) {
                bytes += sends[peer].size_bytes();
                ++packets;
            }
        }
        exchangeSlices(sends, receives);
        std::fill(sends.begin(), sends.end(), Read{});
        std::fill(receives.begin(), receives.end(), Write{});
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
        auto const copy = [&](int i, double *data, bool pack) {
            size_t p = 0;
            for (int j = 0; j < m; ++j) {
                for (int k = (x.first + i + j + color) & 1; k < m; k += 2) {
                    auto &v = level.phi[level.at(i, j, k)];
                    if (pack) {
                        data[p++] = v;
                    } else {
                        v = data[p++];
                    }
                }
            }
        };
        auto const half = plane / 2;
        auto const second = x.size() == 1 ? 0 : half;
        if (x.size()) {
            copy(0, sendFaces.data(), true);
            if (second) {
                copy(x.size() - 1, sendFaces.data() + second, true);
            }
            int const left = (me + active - 1) % active;
            int const right = (me + 1) % active;
            if (left == right) {
                sends[left] = Read(sendFaces).first(half + second);
                receives[left] = Write(recvFaces).first(half + second);
            } else {
                sends[left] = Read(sendFaces).first(half);
                sends[right] = Read(sendFaces).subspan(half, half);
                receives[left] = Write(recvFaces).subspan(half, half);
                receives[right] = Write(recvFaces).first(half);
            }
        }
        transfer();
        if (x.size()) {
            copy(-1, recvFaces.data() + second, false);
            copy(x.size(), recvFaces.data(), false);
        }
    }

    void smooth(Level &level, int sweeps) {
        int const m = level.slabs.n;
        for (int pass = 0; pass < 2 * sweeps; ++pass) {
            int const color = pass & 1;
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

    void cycle(size_t depth) {
        auto &level = levels[depth];
        if (level.slabs.n == 2) {
            smooth(level, 16);
            return;
        }
        smooth(level, 2);
        auto &coarse = levels[depth + 1];
        bool const aligned = level.slabs.active == coarse.slabs.active &&
            (coarse.slabs.n / 2) % coarse.slabs.active == 0;
        if (aligned) {
            level.residual(coarse.rhs);
        } else {
            level.residual(scratch);
            redistribute(level, coarse, false);
        }
        std::fill(coarse.phi.begin(), coarse.phi.end(), 0.);
        cycle(depth + 1);
        if (aligned) {
            level.prolong(coarse.phi);
        } else {
            redistribute(level, coarse, true);
            level.prolong(scratch);
        }
        smooth(level, 2);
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
        for (int step = 1; step <= 50; ++step) {
            cycle(0);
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

PeriodicPoisson::PeriodicPoisson(int width, double length, double constant)
  : impl_(std::make_unique<Impl>(width, length, constant)) {}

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
