// Planar two-owner reference for the production periodic Q3 Sod step.
// One transverse element repeats exactly, including all four Lobatto nodes.
// Advance each half independently, exchanging traces and FV boundary densities.
// Compare every node, including every transverse copy, against serial SimdHydro.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "nodal_simd.hpp"

namespace {
namespace dist = amr::distributed;
constexpr int cells = 16, n = 4, half = cells / 2;
constexpr double h = 1. / cells;
using Gas = EulerState<double, 2>;
using Cell = std::array<Gas, n * n>;
using Strip = std::array<Cell, half>;
using Face = std::array<Gas, n>;
using Line = nodal::detail::Line<n>;
constexpr auto policy = nodal::DensityBounds::boundedCubic;

struct Mean {
    double p, v, a;
};

Mean mean(Cell const& u) {
    Gas avg{};
    for (int i = 0; i < n * n; ++i)
        avg += (.25 * Line::weights[i % n] * Line::weights[i / n]) * u[i];
    double const irho = 1 / avg.getDensity();
    double const p = avg.getPressure(irho);
    return {p, avg[0] * irho, std::sqrt(Gas::kGamma * p * irho)};
}

bool flagged(Mean l, Mean r) {
    return strongPressureJump(l.p, r.p, std::numbers::sqrt2 / 2) &&
        strongCompression(l.v, r.v, l.a, r.a);
}

struct Ghost {
    Mean avg;
    Face face;
};

template <bool densityOnly>
auto exchange(Strip const& u) {
    // Both ends meet the other owner. Aggregate them into a single packet.
    size_t const peer = 1 - dist::rank();
    std::vector<std::vector<double>> msg(2);
    auto& out = msg[peer];
    out.reserve(2 * (densityOnly ? n : 3 + n * Gas::kFields));
    for (int side : {1, 0}) {
        auto const& cell = side ? u.back() : u.front();
        if constexpr (!densityOnly) {
            auto const m = mean(cell);
            out.insert(out.end(), {m.p, m.v, m.a});
        }
        for (int j = 0; j < n; ++j) {
            auto const& node = cell[side * n * (n - 1) + j];
            if constexpr (densityOnly)
                out.push_back(node.getDensity());
            else
                out.insert(out.end(), node.begin(), node.end());
        }
    }
    auto const data = dist::exchange(std::move(msg));
    auto const& in = data[peer];
    size_t i = 0;
    std::array<Ghost, 2> halo{};
    for (auto& g : halo) {
        if constexpr (!densityOnly)
            g.avg = {in.at(i++), in.at(i++), in.at(i++)};
        for (auto& v : g.face) {
            if constexpr (densityOnly)
                v.setDensity(in.at(i++));
            else
                for (auto& x : v)
                    x = in.at(i++);
        }
    }
    return halo;
}

template <RiemannSolver solver>
void step(Strip& u, double dt, nodal::detail::InitialBounds const& floors) {
    using Correction = nodal::detail::FluxCorrection<2, n, nodal::DensityBounds::cubic, solver>;
    using Surface =
        nodal::detail::FluxCorrection<2, n, nodal::DensityBounds::cubic, RiemannSolver::hllc>;
    Strip anchor{}, low{};
    dt /= 6;
    std::array<double, n> scale;
    for (int k = 0; k < n; ++k)
        scale[k] = 2 * dt / (h * Line::weights[k]);
    for (int stage = 1; stage <= 10; ++stage) {
        auto const edge = exchange<false>(u);
        std::array<std::array<bool, 2>, half> shocks{};
        auto prev = edge[0].avg;
        auto here = mean(u[0]);
        for (int e = 0; e < half; ++e) {
            auto const next = e + 1 < half ? mean(u[e + 1]) : edge[1].avg;
            shocks[e][1] = flagged(prev, here) || flagged(here, next);
            prev = here;
            here = next;
            auto const& q = u[e];
            low[e] = {};
            Correction::forEachLine([&](int d, int start, int stride) {
                int const end = start + (n - 1) * stride;
                auto const& l = d ? q[end] : e ? u[e - 1][end] : edge[0].face[start];
                auto const& r = d ? q[start] : e + 1 < half ? u[e + 1][start] : edge[1].face[start];
                auto left = Surface::lowFlux(l, q[start], d, shocks[e]);
                for (int k = 0; k < n; ++k) {
                    int const i = start + k * stride;
                    auto const right = i == end ?
                        Surface::lowFlux(q[i], r, d, shocks[e]) :
                        Correction::lowFlux(q[i], q[i + stride], d, shocks[e]);
                    low[e][i] += (2 / (h * Line::weights[k])) * (left - right);
                    left = right;
                }
            });
            for (int i = 0; i < n * n; ++i)
                low[e][i] = q[i] + dt * low[e][i];
        }
        auto const rho = exchange<true>(low);
        for (int e = 0; e < half; ++e) {
            auto const bounds = [&](int i, double value) {
                int const j = i % n;
                auto const& a = low[e];
                double const l = i >= n ? a[i - n].getDensity() :
                    e                   ? low[e - 1][i + n * (n - 1)].getDensity() :
                                          rho[0].face[j].getDensity();
                double const r = i + n < n * n ? a[i + n].getDensity() :
                    e + 1 < half               ? low[e + 1][j].getDensity() :
                                                 rho[1].face[j].getDensity();
                double const b = a[j ? i - 1 : i + n - 1].getDensity();
                double const t = a[j + 1 == n ? i + 1 - n : i + 1].getDensity();
                return std::pair{std::min({value, l, r, b, t}), std::max({value, l, r, b, t})};
            };
            Cell delta{};
            nodal::Statistics stats;
            double const factor = Correction::apply([&](int i) -> Gas const& { return u[e][i]; },
                [&](int i) -> Gas const& { return low[e][i]; }, bounds, scale, delta, stats, 0.,
                nullptr, shocks[e]);
            nodal::detail::boundedUpdate<n>(floors, low[e], delta, factor, stats);
            for (int i = 0; i < n * n; ++i) {
                auto& a = anchor[e][i];
                Gas v = delta[i];
                if (stage == 1)
                    a = u[e][i];
                if (stage == 5) {
                    auto const diff = v - a;
                    v = a + .4 * diff;
                    a += .9 * diff;
                } else if (stage == 10) {
                    v = a + .6 * (v - a);
                }
                u[e][i] = v;
            }
        }
    }
}

template <RiemannSolver solver>
bool run(int owner) {
    // Cut the periodic ring at both Riemann problems. Swap owners to
    // exercise both orientations without changing the arithmetic.
    using Grid = nodal::SimdHydro<2, n, policy, solver>;
    Grid serial(cells, RiemannSolver::hllc, nodal::Integrator::ssprk104);
    auto const initial = [](size_t i) { return initSodShockTube<double, 2>({(i + .5) * h, 0.}); };
    serial.initialize([&](auto const&, size_t i) { return initial(i / (cells * n * n)); });
    auto const offset = dist::rank() == size_t(owner) ? cells / 4 : 3 * cells / 4;
    Strip u{};
    for (int e = 0; e < half; ++e)
        u[e].fill(initial((e + offset) % cells));
    nodal::detail::InitialBounds floors;
    double maxPressure = 0;
    for (auto const& cell : u)
        maxPressure = std::max(maxPressure, floors.observe(cell));
    auto& b = floors.lower;
    auto const neg = dist::maximum({-b.rho, -b.p, -b.tau, maxPressure});
    b = {-neg[0], -neg[1], -neg[2]};
    floors.finish(neg[3]);
    double time = 0;
    int steps = 0;
    constexpr double end = .06;
    while (time < end) {
        double const cfl = (steps ? 1. : .5) / 7;
        std::array<double, 4> speeds{};
        for (auto const& cell : u) {
            for (auto const& q : cell) {
                double const inv = 1 / q.getDensity();
                double const c = std::sqrt(Gas::kGamma * q.getPressure(inv) * inv);
                for (int a = 0; a < 2; ++a)
                    speeds[a] = std::max(speeds[a], c + std::abs(q[a] * inv));
            }
        }
        auto const fastest = dist::maximum(speeds);
        double const left = end - time;
        double const dt = std::min(left, 6 * cfl * h / (fastest[0] + fastest[1]));
        step<solver>(u, dt, floors);
        bool ok = serial.advance(left, cfl) == dt;
        time = dt == left ? end : time + dt;
        ++steps;
        for (int e = 0; ok && e < half; ++e) {
            for (int i = 0; ok && i < n * n; ++i) {
                int const row = (e + offset) % cells * n + i / n;
                for (int y = 0; ok && y < cells; ++y) {
                    auto const q = serial.state()[(row * cells + y) * n + i % n];
                    for (int f = 0; f < Gas::kFields; ++f) {
                        double const value = u[e][i][f];
                        if (!std::isfinite(value) ||
                            std::bit_cast<std::uint64_t>(value) !=
                                std::bit_cast<std::uint64_t>(q[f])) {
                            std::fprintf(stderr,
                                "step=%d row=%d node=%d y=%d f=%d owner=%a serial=%a\n", steps, row,
                                i, y, f, value, q[f]);
                            ok = false;
                            break;
                        }
                    }
                }
            }
        }
        if (dist::maximum({ok ? 0. : 1., 0., 0., 0.})[0])
            return false;
    }
    if (dist::rank() == 0)
        std::printf("split solver=%s owner=%d cells=%d steps=%d values=%d bitwise=1\n",
            solver == RiemannSolver::hllc ? "HLLC" : "LLF", owner, cells, steps,
            steps * cells * cells * n * n * Gas::kFields);
    return serial.statistics().boundCuts > 0;
}

bool check(bool hllc, int owner) {
    return hllc ? run<RiemannSolver::hllc>(owner) : run<RiemannSolver::llf>(owner);
}
}    // namespace

HPX_PLAIN_ACTION(check, check_nodal_split_action);

int main(int argc, char** argv) {
    return hpx::init(
        [](int, char**) {
            auto const peers = hpx::find_remote_localities();
            bool ok = dist::sites() == 2 && peers.size() == 1 && dist::rank() == 0;
            if (ok) {
                for (bool hllc : {false, true})
                    for (int owner : {0, 1}) {
                        auto remote =
                            hpx::async<check_nodal_split_action>(peers.front(), hllc, owner);
                        ok &= check(hllc, owner);
                        ok &= remote.get();
                    }
            }
            hpx::finalize();
            return ok ? 0 : 1;
        },
        argc, argv);
}
