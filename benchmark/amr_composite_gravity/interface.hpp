// Private two-slab, 2:1 cell-average Poisson experiment on the unit cube.
// Owner 0 covers x < 1/2, owner 1 covers x > 1/2. No covered cells are stored.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_collectives.hpp"

namespace composite {
namespace d = amr::distributed;
using Field = std::vector<double>;

struct Traffic {
    std::size_t doubles = 0, packets = 0;

    Field swap(Field message) {
        std::size_t const peer = 1 - d::rank();
        auto const count = message.size();
        std::vector<Field> send(2);
        send[peer] = std::move(message);
        auto result = d::exchange(std::move(send));
        if (result[peer].size() != count)
            throw std::runtime_error("Mismatched owner payload");
        doubles += count;
        ++packets;
        return std::move(result[peer]);
    }

    // For two owners, get a deterministic componentwise sum with one
    // outgoing message each. Use one packet for simultaneous dot products.
    Field sum(Field values) {
        auto const other = swap(values);
        for (std::size_t i = 0; i != values.size(); ++i)
            values[i] += other[i];
        return values;
    }
};

// Interpolate a coarse *average* to either half interval. For a quadratic,
// the two half averages differ from the full average only by the linear
// moment about its center. Use a one-sided slope at a physical edge.
inline double half(int j, int n, bool periodic, bool cubic, auto const &at) {
    int const i = j / 2;
    double const c = at(i);
    if (cubic) {
        // Cubic continuation of the four closest coarse averages when
        // a centered five-point stencil would leave the isolated domain.
        auto const sample = [&](int k) {
            if (periodic)
                return at((k + n) % n);
            if (k >= 0 && k < n)
                return at(k);
            int const p = k < 0 ? 0 : n - 1, s = k < 0 ? 1 : -1;
            if (std::abs(k - p) == 1)
                return 4 * (at(p) + at(p + 2 * s)) - 6 * at(p + s) - at(p + 3 * s);
            return 10 * at(p) - 20 * at(p + s) + 15 * at(p + 2 * s) - 4 * at(p + 3 * s);
        };
        double const correction = (22 * (sample(i + 1) - sample(i - 1)) -
            3 * (sample(i + 2) - sample(i - 2))) / 128;
        return j % 2 ? c + correction : c - correction;
    }
    double const delta = !periodic && i == 0 ? 4 * (at(1) - c) - (at(2) - c) :
        !periodic && i == n - 1 ? 4 * (c - at(n - 2)) - (c - at(n - 3)) :
        at((i + 1) % n) - at((i + n - 1) % n);
    return c + (j % 2 ? .125 : -.125) * delta;
}

enum class Reconstruction { uniform, quadratic, tangential, cubic };

struct Slab {
    int const base, owner, ratio, n, nx, plane, size;
    bool const periodic, transverse, normal, fourthYZ;
    double const h, volume;
    Traffic &traffic;

    Slab(int width, Reconstruction mode, bool wrap, Traffic &messages, bool highOrderYZ = false)
      : base(width)
      , owner(int(d::rank()))
      , ratio(mode == Reconstruction::uniform ? 1 : 2)
      , n(owner ? ratio * base : base)
      , nx(n / 2)
      , plane(n * n)
      , size(nx * plane)
      , periodic(wrap)
      , transverse(mode == Reconstruction::tangential || mode == Reconstruction::cubic)
      , normal(mode == Reconstruction::cubic)
      , fourthYZ(highOrderYZ)
      , h(1. / n)
      , volume(h * h * h)
      , traffic(messages) {
        if (fourthYZ && !wrap)
            throw std::invalid_argument("Fourth-order transverse control requires periodicity");
        if (d::sites() != 2 || base < 6 || base % 2 || base > 64)
            throw std::invalid_argument("Two owners and even width in [6,64] required");
    }

    // Side 0 is the internal face x=1/2. Side 1 is the periodic seam.
    int edge(int side) const { return owner == side ? nx - 1 : 0; }
    int inward(int side) const { return owner == side ? -plane : plane; }
    int sides() const { return periodic ? 2 : 1; }
    int payload() const { return sides() * base * base; }

    // The normal cubic formula for d(phi)/dx from coarse to fine
    // is (4*C1 - 46*C0 + 37*F0 + 5*F1)/(60*h), with index 0 closest
    // to the face. Pack one trace scalar per coarse face in
    // each direction, even in this case. Both seams share one message.
    double trace(Field const &u, int a, int side) const {
        if (!normal)
            return u[a];
        return u[a] + (owner ? -5. / 42 : 2. / 21) * (u[a] - u[a + inward(side)]);
    }

    Field halo(Field const &u) const {
        Field send(payload());
        for (int side = 0; side < sides(); ++side) {
            int const start = edge(side) * plane;
            auto *out = send.data() + side * base * base;
            if (n == base) {
                for (int p = 0; p < plane; ++p)
                    out[p] = trace(u, start + p, side);
                continue;
            }
            for (int j = 0; j < base; ++j)
                for (int k = 0; k < base; ++k) {
                    int const a = start + 2 * (n * j + k), b = a + inward(side);
                    auto const sum = [&](int i) {
                        return (u[i] + u[i + 1]) + (u[i + n] + u[i + n + 1]);
                    };
                    double const front = sum(a), back = sum(b);
                    out[base * j + k] = normal ? .25 * (front - (5. / 42) * (front - back)) :
                                                 .125 * (front + back);
                }
        }
        return traffic.swap(std::move(send));
    }

    // Outward derivative times this owner's spacing. F0,F1 are the two
    // adjacent fine averages, C the coarse average on this subface footprint.
    // Integrating 1,x,x^2 over [-2h,0], [0,h] and [h,2h] gives
    // (2C-F0-F1)/(4h) outward from fine to coarse. Its area restriction
    // cancels the reverse derivative (average(F)-C_coarse)/(2h).
    double interface(Field const &u, Field const &other, int side, int j, int k) const {
        auto const *remote = other.data() + side * base * base;
        int const a = edge(side) * plane + n * j + k;
        if (n == base)
            return (normal ? 1.4 : 1.) * (remote[n * j + k] - trace(u, a, side));
        double const c = half(j, base, periodic, transverse, [&](int y) {
            return half(k, base, periodic, transverse, [&](int z) { return remote[y * base + z]; });
        });
        if (normal)
            return 0.7 * (c - trace(u, a, side));
        return .25 * ((c - u[a]) + (c - u[a + inward(side)]));
    }

    // Linear -Laplacian. Known isolated exterior contributions go on the RHS.
    void apply(Field const &u, Field &out) const {
        Field const other = halo(u);
        double const inv = double(n) * n;
        for (int i = 0, a = 0; i < nx; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k, ++a) {
                    double const x0 = i ? u[a - plane] - u[a] :
                        owner || periodic ? interface(u, other, 1 - owner, j, k) : -u[a];
                    double const x1 = i + 1 < nx ? u[a + plane] - u[a] :
                        !owner || periodic ? interface(u, other, owner, j, k) : -u[a];
                    double const y0 = j ? u[a - n] : periodic ? u[a + plane - n] : 0;
                    double const y1 = j + 1 < n ? u[a + n] : periodic ? u[a - plane + n] : 0;
                    double const z0 = k ? u[a - 1] : periodic ? u[a + n - 1] : 0;
                    double const z1 = k + 1 < n ? u[a + 1] : periodic ? u[a - n + 1] : 0;
                    double yz = 4 * u[a] - (y0 + y1) - (z0 + z1);
                    if (fourthYZ) {
                        // Each periodic y,z line is local. Change only its
                        // second difference, with no additional halo.
                        double const wideY = u[a - 2 * n + (j < 2 ? plane : 0)] +
                            u[a + 2 * n - (j + 2 >= n ? plane : 0)];
                        double const wideZ = u[a - 2 + (k < 2 ? n : 0)] +
                            u[a + 2 - (k + 2 >= n ? n : 0)];
                        yz = (16 * yz - (4 * u[a] - wideY - wideZ)) / 12;
                    }
                    out[a] = inv * (yz - (x0 + x1));
                }
    }

    double dot(Field const &x, Field const &y) const {
        double local = 0;
        for (int i = 0; i < size; ++i)
            local += x[i] * y[i];
        return volume * local;
    }

    void removeMean(Field &v) const {
        if (!periodic)
            return;
        double total = 0;
        for (double x : v)
            total += x;
        double const mean = traffic.sum({volume * total})[0];
        for (double &x : v)
            x -= mean;
    }
};

// Unpreconditioned BiCGStab. The shared flux guarantees conservation,
// but the interpolation has no symmetry guarantee. A zero start allows
// the unchanged RHS to serve as shadow residual. Reuse r as s.
inline int solve(Slab const &m, Field const &rhs, Field &x) {
    Field r = rhs, p(m.size), v(m.size), t(m.size);
    auto &comm = m.traffic;
    double const norm = comm.sum({m.dot(r, r)})[0];
    if (!norm)
        return 0;
    double const tol = 1.e-24 * norm;
    double rho = norm, alpha = 1, omega = 1, beta = 0;
    for (int step = 1; step <= 30 * m.base; ++step) {
        for (int i = 0; i < m.size; ++i)
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        m.apply(p, v);
        double const den = comm.sum({m.dot(rhs, v)})[0];
        if (!std::isfinite(den) || den == 0)
            throw std::runtime_error("BiCGStab shadow product breakdown");
        alpha = rho / den;
        for (int i = 0; i < m.size; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * v[i];
        }
        m.apply(r, t);
        auto const products = comm.sum({m.dot(t, r), m.dot(t, t), m.dot(r, r)});
        if (products[2] <= tol)
            return step;
        if (!(products[1] > 0 && std::isfinite(products[1])) || products[0] == 0)
            throw std::runtime_error("BiCGStab stabilization breakdown");
        omega = products[0] / products[1];
        for (int i = 0; i < m.size; ++i) {
            x[i] += omega * r[i];
            r[i] -= omega * t[i];
        }
        auto const next = comm.sum({m.dot(rhs, r), m.dot(r, r)});
        if (next[1] <= tol)
            return step;
        if (!std::isfinite(next[0]) || next[0] == 0)
            throw std::runtime_error("BiCGStab residual breakdown");
        beta = (next[0] / rho) * (alpha / omega);
        rho = next[0];
    }
    throw std::runtime_error("BiCGStab did not converge");
}
}    // namespace composite
