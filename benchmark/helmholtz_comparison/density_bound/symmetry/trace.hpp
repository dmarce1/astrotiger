// Scratch observer for the pinned total-degree P2 Helmholtz Sedov benchmark.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <experimental/simd>
#include <stdexcept>

namespace trace {
constexpr int nc = 4096;
int option(char const *s, int fallback = -1) {
    return std::getenv(s) ? std::atoi(std::getenv(s)) : fallback;
}
int const patch = option("PATCH"), until = option("UNTIL", patch), watch = option("WATCH"),
          stop = option("STOP", 10000), selected = option("CELL"), trial = option("TRIAL"),
          watchEnd = option("LAST", watch);
int visit = 0, priorFlips = 0;
bool preview = false;
double original[nc];
bool syncPhi() { return trial == 3 && visit >= patch && visit <= until; }
struct Cell {
    double raw[4][6], mm[4][6], low, high, a, b, theta, phi;
    unsigned mask;
};
struct Point {
    double u[4], pressure;
};
Cell c[nc];
Point points[nc][16];
FILE *openTrace(char const *name) {
    auto *file = std::fopen(name, "w");
    if (!file)
        throw std::runtime_error("cannot open diagnostic stream");
    return file;
}
auto *history = openTrace("history.csv");
auto *events = openTrace("events.csv");
auto *details = openTrace("details.csv");
auto *modes = openTrace("modes.csv");
// Compare exchange of axes (0), reflection in x (1) and reflection in y (2).
// Cells are indexed as x * 64 + y.
int pair(int i, int d) { return d == 0 ? (i % 64) * 64 + i / 64 : (d == 1 ? i ^ 4032 : i ^ 63); }
auto orbit(int i) {
    int const j = pair(i, 0);
    return std::array<int, 8>{i, i ^ 4032, i ^ 63, i ^ 4095, j, j ^ 4032, j ^ 63, j ^ 4095};
}
[[gnu::noinline]] void before(auto const &g, bool afterMinmod) {
    for (int i = 0; i < nc; ++i) {
        for (int f = 0; f < 4; f++)
            for (int m = 0; m < 6; m++)
                (afterMinmod ? c[i].mm : c[i].raw)[f][m] = g[f][m][i];
    }
}
[[gnu::noinline]] void probe(int k, double lo, double hi, double a, double b, double theta,
                             double &phi) {
    auto &s = c[k];
    s.low = lo;
    s.high = hi;
    s.a = a;
    s.b = b;
    s.theta = theta;
    s.mask = 0;
    if (preview) {
        original[k] = phi;
    } else if (syncPhi()) {
        for (int j : orbit(k))
            phi = std::min(phi, original[j]);
    }
    s.phi = phi;
}
template <class V> double get(V const &v, int l) {
    if constexpr (std::experimental::is_simd_v<V>)
        return v[l];
    else
        return v;
}
[[gnu::noinline]] void record(auto const &u, auto const &p, int first, int q, int n) {
    for (int l = 0; l < n; ++l) {
        auto &pt = points[first + l][q];
        pt.pressure = get(p, l);
        if (!(pt.pressure > 0))
            c[first + l].mask |= 1u << q;
        for (int f = 0; f < 4; ++f)
            pt.u[f] = get(u[f], l);
    }
}
void dump(int i) {
    auto const &s = c[i];
    std::fprintf(modes, "%d,%d,%u", visit, i, s.mask);
    for (double const x : {s.low, s.high, s.a, s.b, s.theta, s.phi})
        std::fprintf(modes, ",%.17g", x);
    for (auto const &f : s.raw)
        for (double x : f)
            std::fprintf(modes, ",%.17g", x);
    for (auto const &f : s.mm)
        for (double x : f)
            std::fprintf(modes, ",%.17g", x);
    std::fputc('\n', modes);
    for (int q = 0; q < 16; ++q) {
        auto const &p = points[i][q];
        std::fprintf(details, "%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g\n", visit, i, q, p.u[0], p.u[1],
                     p.u[2], p.u[3], p.pressure);
    }
}
struct Peak {
    double value = 0;
    int index = -1;
    void add(double x, int i) {
        if (std::abs(x) > value) {
            value = std::abs(x);
            index = i;
        }
    }
};
[[gnu::noinline]] void after(auto &g) {
    if (visit == 0) {
        std::fprintf(history, "v,d,resets,flips,extra,rho,i_rho,mom,i_mom,E,i_E,raw,i_raw,mm,i_mm,theta,"
                              "i_theta,phi,i_phi,impact,i_impact,bound,i_bound,post,i_post\n");
        std::fprintf(events, "v,d,i,j,mask_i,mask_j\n");
        std::fprintf(details, "v,i,q,mx,my,rho,E,p\n");
    }
    bool extra[nc] = {};
    int failed = 0, added = 0;
    for (int i = 0; i < nc; i++) {
        if (!c[i].mask)
            continue;
        ++failed;
        // A control can additionally flatten the other members of a failed orbit.
        // No failed state is ever kept.
        if (trial == 1 && visit >= patch && visit <= until && (selected < 0 || selected == i)) {
            for (int j : orbit(i))
                if (!c[j].mask && !extra[j]) {
                    extra[j] = true;
                    ++added;
                    for (int f = 0; f < 4; f++)
                        for (int m = 1; m < 6; m++)
                            g[f][m][j] = 0;
                }
        }
    }
    bool emitted[nc] = {};
    auto const show = [&](int i) {
        if (i >= 0 && !emitted[i]) {
            dump(i);
            emitted[i] = true;
        }
    };
    for (int d = 0; d < 3; d++) {
        Peak rho, mom, E, raw, mm, theta, phi, impact, bound, post;
        int flips = 0;
        for (int i = 0; i < nc; i++) {
            int const j = pair(i, d);
            if (j <= i)
                continue;
            auto const &a = c[i], &b = c[j];
            if (bool(a.mask) != bool(b.mask)) {
                ++flips;
                std::fprintf(events, "%d,%d,%d,%d,%u,%u\n", visit, d, i, j, a.mask, b.mask);
                if (priorFlips++ < 80) {
                    show(i);
                    show(j);
                }
            }
            theta.add(a.theta - b.theta, i);
            phi.add(a.phi - b.phi, i);
            for (int f = 0; f < 4; ++f) {
                int const ff = d == 0 && f < 2 ? 1 - f : f;
                double const sg = (d && f == d - 1) ? -1 : 1;
                (f == 2 ? rho : (f == 3 ? E : mom)).add(a.mm[f][0] - sg * b.mm[ff][0], i);
                double const sa = f == 2 ? a.theta : a.phi, sb = f == 2 ? b.theta : b.phi;
                for (int m = 1; m < 6; ++m) {
                    // Mode order is 1, y, x, P2(y), xy, P2(x).
                    constexpr int tr[] = {0, 2, 1, 5, 4, 3};
                    int const mt = d == 0 ? tr[m] : m;
                    double const sign = (d && (m == 4 || m == 3 - d)) ? -sg : sg;
                    double const va = a.mm[f][m], vb = sign * b.mm[ff][mt];
                    raw.add(a.raw[f][m] - sign * b.raw[ff][mt], i);
                    mm.add(va - vb, i);
                    if (f != 2)
                        impact.add((sa - sb) * std::max(std::abs(va), std::abs(vb)), i);
                    bound.add(sa * va - sb * vb, i);
                    post.add(g[f][m][i] - sign * g[ff][mt][j], i);
                }
            }
        }
        std::fprintf(history, "%d,%d,%d,%d,%d", visit, d, failed, flips, added);
        for (auto const &p : {rho, mom, E, raw, mm, theta, phi, impact, bound, post})
            std::fprintf(history, ",%.17g,%d", p.value, p.index);
        std::fputc('\n', history);
        if ((visit >= watch && visit <= watchEnd) || (visit >= 2 && visit < 24)) {
            for (auto const &p : {rho, raw, mm, phi, impact, bound, post})
                if (p.index >= 0) {
                    show(p.index);
                    show(pair(p.index, d));
                }
        }
    }
    if (visit >= watch && visit <= watchEnd && selected >= 0)
        for (int i : orbit(selected))
            show(i);
    ++visit;
    std::fflush(history);
    std::fflush(events);
    std::fflush(modes);
    std::fflush(details);
}

// Store only the conserved polynomial at the boundary between accepted steps.
void snapshot(auto &g, int &n, double &t, bool read) {
    char file[96];
    std::snprintf(file, sizeof(file), "step_%d.bin", n);
    auto *f = std::fopen(read ? std::getenv("RESTART") : file, read ? "rb" : "wb");
    if (!f)
        throw std::runtime_error("missing replay state");
    auto const transfer = [&](void *p, std::size_t bytes) {
        if ((read ? std::fread(p, 1, bytes, f) : std::fwrite(p, 1, bytes, f)) != bytes)
            throw std::runtime_error("bad replay state");
    };
    transfer(&n, sizeof(n));
    transfer(&t, sizeof(t));
    for (int field = 0; field < 4; field++)
        for (int m = 0; m < 6; m++)
            transfer(&g[field][m][0], nc * sizeof(double));
    std::fclose(f);
}
} // namespace trace
