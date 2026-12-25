#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <experimental/simd>

#include "nodal_surface_flux.hpp"

namespace nodal::stellar::surface_simd {

// Reuse the two endpoint quantities for all incident edges in one element.
// Compact wet links in the original axis, line and edge order. Reversing a
// transfer swaps donor and receiver without reversing the traversal.
template <class P>
void wetLinks(auto const &run, State const &s, State const &out, int base, V const &direction,
    auto const &visit) {
    constexpr int width = P::size();
    static_assert(N % width == 0);
    auto const *u = out.u.data() + base;
    auto const *geo = run.m.geo.data() + base;
    auto const *phi = s.phi.data() + base;
    std::array<double, N> mass{}, heat;
    for (int j = 0; j < N; j += width) {
        Gas<P> gas;
        gas[rho] = P([&](auto lane) { return u[j + lane][rho]; });
        if (sx::none_of(gas[rho] > 0.))
            continue;
        for (int f = 0; f < 3; ++f)
            gas[f] = P([&](auto lane) { return u[j + lane][f]; });
        gas[E] = P([&](auto lane) { return u[j + lane][E]; });
        thermal(gas).copy_to(heat.data() + j, sx::element_aligned);
        P const weights([&](auto lane) { return geo[j + lane].w; });
        (weights * gas[rho]).copy_to(mass.data() + j, sx::element_aligned);
    }
    for (int a = 2; a >= 0; --a) {
        if (!direction[a])
            continue;
        int const step = stride[a], delta = direction[a] > 0 ? step : -step;
        std::array<int, width> donor;
        int count = 0;
        auto const emit = [&] {
            auto const load = [&](auto value) {
                return P([&](auto lane) { return value(donor[lane]); });
            };
            P const rise = load([&](int i) { return phi[i + delta] - phi[i]; });
            P const cap = 0.3 * load([&](int i) { return std::min(mass[i], mass[i + delta]); });
            auto const allowance = [&](int offset, P const &climb) {
                // A downhill packet has the full allowance, since its
                // positive thermal energy is divided by itself.
                if (sx::none_of(climb > 0.))
                    return cap;
                P const e = load([&](int i) { return heat[i + offset]; });
                P const d = load([&](int i) { return u[i + offset][rho]; });
                return cap * (e / (e + d * sx::max(P(0), climb)));
            };
            visit(a, delta, donor, count, load, rise, allowance);
            count = 0;
        };
        for (int block = 0; block < N; block += 4 * step)
            for (int start = block; start < block + step; ++start)
                for (int j = 0; j < 3; ++j) {
                    int const i = start + j * step;
                    if (!mass[i] || !mass[i + step])
                        continue;
                    donor[count++] = delta > 0 ? i : i + step;
                    if (count == width)
                        emit();
                }
        if (count) {
            std::fill(donor.begin() + count, donor.end(), donor[0]);
            emit();
        }
    }
}

template <class P>
void capacity(auto const &run, State const &s, State const &out, Surface &q) {
    auto const *geo = run.m.geo.data() + q.base;
    wetLinks<P>(run, s, out, q.base, V{1., 1., 1.},
        [&](int a, int step, auto const &, int count, auto load, P const &rise, auto allowance) {
            P const gap = load([&](int i) { return geo[i + step].x[a] - geo[i].x[a]; });
            P const right = gap * allowance(0, rise);
            P const left = gap * allowance(step, -rise);
            for (int lane = 0; lane < count; ++lane) {
                q.right[a] += right[lane];
                q.left[a] += left[lane];
            }
        });
}

template <class P>
void transfer(auto &run, State const &s, State const &out, int base, V const &factor,
    std::array<U, N> &change) {
    if (factor == V{})
        return;
    auto const *u = out.u.data() + base;
    auto const *geo = run.m.geo.data() + base;
    auto &audit = run.stats.flux;
    wetLinks<P>(run, s, out, base, factor,
        [&](int a, int delta, auto const &donor, int count, auto load, P const &rise,
            auto allowance) {
            P const amount = std::abs(factor[a]) * allowance(0, rise);
            if (sx::none_of(amount > 0.))
                return;
            P const fraction = amount / load([&](int i) { return u[i][rho]; });
            P const from = 1. / load([&](int i) { return geo[i].w; });
            P const to = 1. / load([&](int i) { return geo[i + delta].w; });
            Gas<P> cost, credit;
            for (int f = 0; f < U::kFields; ++f) {
                P const packet = fraction * load([&](int i) { return u[i][f]; });
                cost[f] = from * (f == E ? packet + amount * sx::max(P(0), rise) : packet);
                credit[f] = to * (f == E ? packet + amount * sx::max(P(0), -rise) : packet);
            }
            // Adjacent links can touch the same node. Accumulate each
            // signed contribution and long-double diagnostic in scalar order.
            for (int lane = 0; lane < count; ++lane) {
                if (!amount[lane])
                    continue;
                int const i = donor[lane], k = i + delta;
                for (int f = 0; f < U::kFields; ++f) {
                    change[i][f] -= cost[f][lane];
                    change[k][f] += credit[f][lane];
                }
                audit.sent[a] += 0.6L * amount[lane] * (geo[k].x[a] - geo[i].x[a]);
                audit.exchanged += 0.6L * amount[lane];
            }
        });
}

}    // namespace nodal::stellar::surface_simd
