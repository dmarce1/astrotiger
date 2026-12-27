// Gray photon entropy closure with a quartic denominator.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "gray_entropy.hpp"
#include "gray_m4.hpp"
#include "m4_closure.hpp"

namespace radiation {

ThirdMoment thirdMoment(M4 const& u) {
    return {{u[9], u[10], u[11], u[12], u[13], u[1] - u[9] - u[12], u[14], u[15],
        u[2] - u[10] - u[14], u[3] - u[11] - u[15]}};
}

FourthMoment fourthMoment(M4 const& u) {
    FourthMoment r{{u[16], u[17], u[18], u[19], u[20], u[4] - u[16] - u[19], u[21], u[22],
        u[5] - u[17] - u[21], u[6] - u[18] - u[22], u[23], u[24], u[7] - u[19] - u[23],
        u[8] - u[20] - u[24]}};
    r.r[14] = u[0] - u[4] - u[7] - r.r[5] - r.r[12];
    return r;
}

bool detail::positiveP4(M4 const& u) {
    // Addition theorem and Cauchy-Schwarz. For independent directions n,n'
    // the degree-l block is bounded by (2l+1) sqrt(<P_l(n.n')>).
    // Contracting each symmetric tensor with itself gives <(n.n')^l>.
    auto const q = thirdMoment(u).q;
    auto const r = fourthMoment(u).r;
    double const h2 = sqr(u[1]) + sqr(u[2]) + sqr(u[3]);
    double const p2 =
        sqr(u[4]) + sqr(u[7]) + sqr(1 - u[4] - u[7]) + 2 * (sqr(u[5]) + sqr(u[6]) + sqr(u[8]));
    double const q2 = sqr(q[0]) + sqr(q[6]) + sqr(q[9]) + 6 * sqr(q[4]) +
        3 * (sqr(q[1]) + sqr(q[2]) + sqr(q[3]) + sqr(q[5]) + sqr(q[7]) + sqr(q[8]));
    double const r2 = sqr(r[0]) + sqr(r[10]) + sqr(r[14]) +
        4 * (sqr(r[1]) + sqr(r[2]) + sqr(r[6]) + sqr(r[9]) + sqr(r[11]) + sqr(r[13])) +
        6 * (sqr(r[3]) + sqr(r[5]) + sqr(r[12])) + 12 * (sqr(r[4]) + sqr(r[7]) + sqr(r[8]));
    auto const root = [](double x) { return std::sqrt(std::max(0., x)); };
    return 3 * root(h2) + 5 * root((3 * p2 - 1) / 2) + 7 * root((5 * q2 - 3 * h2) / 2) +
        9 * root((35 * r2 - 30 * p2 + 3) / 8) <
        .99;
}

FifthMoment gray::fitM4(M4 const& u, bool interior, double roundoff, bool slab) {
    if (u == M4{})
        return {};
    double const energy = u[0];
    if (!(energy > 0 && std::isfinite(energy)))
        throw std::domain_error("Invalid M4 energy");
    // Preserve the boundary identities in every DG direction, just as
    // in closeM4Slab. Require the complete pole state, since the axial
    // pressure alone can round to E for a slightly oblique beam.
    if (!interior && (u[4] == energy || u[7] == energy || (u[4] == 0 && u[7] == 0))) {
        int const d = u[4] == energy ? 0 : u[7] == energy ? 1 : 2;
        double const h = u[1 + d];
        M4 poles{energy};
        poles[1 + d] = h;
        if (d < 2) {
            poles[4 + 3 * d] = poles[16 + 7 * d] = energy;
            poles[9 + 5 * d] = h;
        }
        if (u == poles && std::abs(h) <= energy) {
            FifthMoment result;
            result.s[d == 0 ? 0 : d == 1 ? 15 : 20] = h;
            return result;
        }
    }
    M4 target{1};
    bool reflectY = true, reflectZ = true;
    for (std::size_t i = 1; i < u.size(); ++i) {
        if (!(std::abs(u[i]) - energy <= roundoff * energy))
            throw std::domain_error("Invalid M4 moment");
        target[i] = u[i] / energy;
        if (u[i] != 0) {
            reflectY &= basis[i].y % 2 == 0;
            reflectZ &= basis[i].z == 0;
        }
    }
    FifthMoment result;
    auto& s = result.s;
    if (beams(target, result, roundoff)) {
        if (interior)
            throw std::domain_error("M4 beam outside the angular grid interior");
    } else {
        checkAngularGrid<Rule4>(target, slab);
        auto const closing =
            slab ? Entropy<4, Rule4, true>::invert(target) : Entropy<4, Rule4>::invert(target);
        constexpr int indices[] = {0, 1, 2, 3, 4, 6, 7, 10, 11, 15, 16};
        for (std::size_t i = 0; i < closing.size(); ++i)
            s[indices[i]] = closing[i];
    }
    // S_ijkll = Q_ijk. Within each group, complete increasing z counts
    // so both terms subtracted from the trace are already available.
    auto const q = thirdMoment(target);
    for (int k = 0; k <= 5; ++k) {
        int const base = k * (k + 1) / 2;
        for (int z = 0; z <= k; ++z) {
            if ((reflectY && (k - z) % 2) || (reflectZ && z % 2)) {
                s[base + z] = 0;
            } else if (z >= 2) {
                int const trace = (k - 2) * (k - 1) / 2 + z - 2;
                s[base + z] = q.q[trace] - s[trace] - s[base + z - 2];
            }
        }
    }
    for (double& value : s)
        value *= energy;
    return result;
}

FifthMoment closeM4(M4 const& u, double roundoff) {
    return gray::fitM4(u, false, roundoff, false);
}

M4 m4Flux(M4 const& u, FifthMoment const& s, int d) {
    if (d < 0 || d > 2)
        throw std::out_of_range("M4 flux direction");
    auto const q = thirdMoment(u);
    auto const r = fourthMoment(u);
    double const p[3][3] = {
        {u[4], u[5], u[6]}, {u[5], u[7], u[8]}, {u[6], u[8], u[0] - u[4] - u[7]}};
    return {u[1 + d], p[0][d], p[1][d], p[2][d], q(0, 0, d), q(0, 1, d), q(0, 2, d), q(1, 1, d),
        q(1, 2, d), r(0, 0, 0, d), r(0, 0, 1, d), r(0, 0, 2, d), r(0, 1, 1, d), r(0, 1, 2, d),
        r(1, 1, 1, d), r(1, 1, 2, d), s(0, 0, 0, 0, d), s(0, 0, 0, 1, d), s(0, 0, 0, 2, d),
        s(0, 0, 1, 1, d), s(0, 0, 1, 2, d), s(0, 1, 1, 1, d), s(0, 1, 1, 2, d), s(1, 1, 1, 1, d),
        s(1, 1, 1, 2, d)};
}

M4 m4Flux(M4 const& u, int d) {
    return m4Flux(u, closeM4(u), d);
}

}    // namespace radiation
