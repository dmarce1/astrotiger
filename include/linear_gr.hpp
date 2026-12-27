// Standard first-order harmonic 1PM in Cartesian coordinates, (-+++), G=c=1.
// Flanagan & Hughes, arXiv:gr-qc/0501041, Eqs. (2.10) and (2.15).
#pragma once

#include <array>
#include <cassert>
#include <cstddef>
#include <numbers>

namespace linear_gr {

// Covariant, packed tt, tx, ty, tz, xx, xy, xz, yy, yz, zz.
using Tensor = std::array<double, 10>;
using Position = std::array<double, 3>;

constexpr int index(int mu, int nu) {
    assert(0 <= mu && mu < 4 && 0 <= nu && nu < 4);
    return mu > nu ? index(nu, mu) : mu * (7 - mu) / 2 + nu;
}

struct State {
    Tensor h{};                     // trace-reversed perturbation, not the full metric
    Tensor pi{};                    // +d_t h
    std::array<Tensor, 3> phi{};    // d_i h, i = 0,1,2 for x,y,z

    static constexpr std::size_t size() {
        return 5 * Tensor{}.size();
    }

    double &operator[](std::size_t f) {
        return f < 10 ? h[f] : f < 20 ? pi[f - 10] : phi[(f - 20) / 10][f % 10];
    }
    double const &operator[](std::size_t f) const {
        return f < 10 ? h[f] : f < 20 ? pi[f - 10] : phi[(f - 20) / 10][f % 10];
    }
};
static_assert(sizeof(State) == 50 * sizeof(double));

using Gradient = std::array<State, 3>;
inline constexpr double coupling = 16 * std::numbers::pi;

constexpr Tensor reverseTrace(Tensor const &h) {
    double const half = 0.5 * (-h[0] + h[4] + h[7] + h[9]);
    Tensor result = h;
    result[0] += half;
    for (int i = 1; i < 4; ++i) {
        result[index(i, i)] -= half;
    }
    return result;
}

// Flat-background Eulerian projections. E includes rest energy, S_i = -T_0i.
// Stress is undensitized and packed xx, xy, xz, yy, yz, zz.
constexpr Tensor stressEnergy(
    double energy, std::array<double, 3> const &momentum, std::array<double, 6> const &stress) {
    return {energy, -momentum[0], -momentum[1], -momentum[2], stress[0], stress[1], stress[2],
        stress[3], stress[4], stress[5]};
}

struct Constraints {
    std::array<double, 4> harmonic{};    // C_nu = partial^mu hbar_mu,nu
    std::array<double, 4> harmonicRate{};
    std::array<Tensor, 3> reduction{};
};

State rhs(State const &u, Gradient const &du, Tensor const &stress = {});
Constraints constraints(State const &u, Gradient const &du, Tensor const &stress = {});

struct Fluctuations {
    State left, right;
};

// Left and right receive A^- [u] and A^+ [u] respectively, for a positive-axis face.
Fluctuations fluctuations(State const &left, State const &right, int axis);

namespace detail {
    struct Trace {
        double pi, normal;
    };

    // Characteristic speeds -1,+1 for pi+phi_n, pi-phi_n. Both stationary
    // tangential derivatives and h have zero fluctuation.
    struct Jump {
        double left, right;
    };
    constexpr Jump split(Trace left, Trace right) {
        double const p = 0.5 * (right.pi - left.pi);
        double const f = 0.5 * (right.normal - left.normal);
        return {-p - f, p - f};
    }
}    // namespace detail

}    // namespace linear_gr

namespace problems {
struct Run;
void runLinearGr(Run const &run);
void runLinearGrHydro(Run const &run);
void runGrhdPoisson(Run const &run);
}    // namespace problems
