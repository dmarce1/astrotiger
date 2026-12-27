// Compare the compact CPU sweep with the original halo-padded reference.
#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>
#include <vector>

#include <gtest/gtest.h>

#include "../src/gaussian_octant.hpp"
#include "constants.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "radiation_plane.hpp"

namespace {
using M1 = radiation::detail::M1Cell;

template <class State>
void check(int n, double dt) {
    constexpr bool first = std::is_same_v<State, M1>;
    int const h = (n + 1) / 2, p = h + 2;
    std::vector<State> a(h * h * h), b(a.size()), old(p * p * p), next(old.size());
    auto const index = [=](int i) {
        return i % h + 1 + p * ((i / h) % h + 1 + p * (i / (h * h) + 1));
    };
    for (int i = 0; i < int(a.size()); ++i) {
        double const e = 1 + .001 * (i % h + 2 * (i / h % h) + 3 * (i / (h * h)));
        if constexpr (first) {
            a[i] = M1({0, 0, 0, e});
        } else {
            a[i] = {e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
            if constexpr (std::is_same_v<State, radiation::M4>)
                radiation::setIsotropicFourth(a[i]);
        }
        old[index(i)] = a[i];
    }
    constexpr double chi = 4.5, ratio = 1.75;
    double const dx = 2. / n;
    double const cdt = (first ? 1 : getCodeConstants().c) * dt / ratio;
    double const courant = first ? dt / (dx * ratio) : cdt / dx;
    double const damping = 1 / (1 + (first ? chi * dt / ratio : chi * cdt));
    for (int step = 0; step < 3; ++step) {
        for (int d = 0, stride = 1; d < 3; ++d, stride *= p)
            for (int i = 0; i < int(old.size()); ++i) {
                int const y = i / p % p, z = i / (p * p);
                if ((d < 2 && (!z || z == p - 1)) || (d == 0 && (!y || y == p - 1)))
                    continue;
                int const x = i / stride % p;
                if (x && x < p - 1)
                    continue;
                old[i] = old[i + (x ? -1 : std::min(h, 1 + n % 2)) * stride];
                if constexpr (first)
                    old[i][d] *= -1;
                else
                    problems::periodic::reflectTensor(old[i], d);
            }
        int const mirror = h == 1 ? 0 : n % 2;
        if constexpr (first) {
            next = old;
            for (int d = 0, stride = 1; d < 3; ++d, stride *= p)
                for (int i = 0; i < int(old.size()); i += stride * p)
                    radiation::detail::m1Faces(old.data(), next.data(), i, i + stride,
                        stride * (p - 1), d, courant, chi * dx);
            for (auto &cell : next)
                for (int d = 0; d < 3; ++d)
                    cell[d] *= damping;
            problems::periodic::octantM1(a, b, h, mirror, courant, damping, chi * dx);
        } else {
            auto const m = std::size_t(p);
            if constexpr (std::is_same_v<State, radiation::M2>)
                radiation::transportM2(old, next, {m, m, m}, dx, dt, chi, ratio);
            else if constexpr (std::is_same_v<State, radiation::M3>)
                radiation::transportM3(old, next, {m, m, m}, dx, dt, chi, ratio);
            else
                radiation::transportM4(old, next, {m, m, m}, dx, dt, chi, ratio);
            problems::periodic::octantGray(a, b, h, mirror, courant,
                radiation::scatteringFactors(chi * cdt));
        }
        for (int i = 0; i < int(a.size()); ++i) {
            for (int f = 0; f < int(a[i].size()); ++f) {
                EXPECT_NEAR(b[i][f], next[index(i)][f], 1.e-13)
                    << "fields " << a[i].size() << " n " << n << " step " << step
                    << " cell " << i << " component " << f;
            }
        }
        a.swap(b);
        old.swap(next);
    }
}

template <class State>
void checkThinScattering() {
    auto const beam = problems::plane::beam<State>(1., 0.);
    State u = beam;
    for (auto& field : u) {
        field *= 3;
    }
    constexpr double depth = 0x1p-55;
    auto const check = [](State const& result) {
        EXPECT_DOUBLE_EQ(result[0], 3.);
        EXPECT_DOUBLE_EQ(result[7], depth);
        if constexpr (std::is_same_v<State, radiation::M4>) {
            EXPECT_DOUBLE_EQ(result[19], depth / 5);
            EXPECT_DOUBLE_EQ(result[23], 3 * depth / 5);
        }
    };
    std::vector<State> input{u}, output(1);
    if constexpr (std::is_same_v<State, radiation::M2>) {
        radiation::transportM2(input, output, {1, 1, 1}, 1, 1, depth, 1);
    } else if constexpr (std::is_same_v<State, radiation::M3>) {
        radiation::transportM3(input, output, {1, 1, 1}, 1, 1, depth, 1);
    } else {
        radiation::transportM4(input, output, {1, 1, 1}, 1, 1, depth, 1);
    }
    check(output[0]);
    problems::periodic::octantGray(input, output, 1, 0, .125,
        radiation::scatteringFactors(depth));
    check(output[0]);
    problems::plane::scatter(u, depth);
    check(u);
}

TEST(PeriodicRadiation, ThinScatteringPopulatesEmptyEvenMoments) {
    checkThinScattering<radiation::M2>();
    checkThinScattering<radiation::M3>();
    checkThinScattering<radiation::M4>();
}

TEST(PeriodicRadiation, CompactMirrorMatchesPaddedOctant) {
    for (int n : {1, 2, 3, 5, 8, 9}) {
        for (double dt : {0., .07}) {
            check<M1>(n, dt);
            check<radiation::M2>(n, dt);
            check<radiation::M3>(n, dt);
            check<radiation::M4>(n, dt);
        }
    }
}

}    // namespace
