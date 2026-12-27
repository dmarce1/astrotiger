#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "pn_dg.hpp"
#include "radiation_problems.hpp"

namespace {

void check(bool ok, char const* reason) {
    if (!ok) {
        throw std::runtime_error(reason);
    }
}

template <int degree>
void checkWaves() {
    using Rule = dg_detail::Rule<degree + 1, Quadrature::gaussLegendre>;
    radiation::PnSlab angular(degree);
    std::array<double, degree + 1> wave, zero{}, f, g, h;
    for (auto x : Rule::nodes) {
        for (int l = 0; l <= degree; ++l) {
            wave[l] = double(dg_detail::legendre(l, x));
        }
        angular.flux(wave, f);
        angular.upwind(wave, zero, g);
        angular.upwind(zero, wave, h);
        for (int l = 0; l <= degree; ++l) {
            check(std::abs(f[l] - x * wave[l]) < 2e-14, "P_N characteristic");
            check(std::abs(g[l] - std::max(0.L, x) * wave[l]) < 2e-14, "P_N right mover");
            check(std::abs(h[l] - std::min(0.L, x) * wave[l]) < 2e-14, "P_N left mover");
        }
    }
}

void checkClosures() {
    using P1 = problems::P1State<double, 1>;
    auto const p1 = solveRiemannProblem(P1({.25, 1.}), P1({-.2, .75}), 0);
    std::array<double, 2> result;
    radiation::PnSlab(1).upwind(std::array{1., .25}, std::array{.75, -.2}, result);
    check(std::abs(p1[0] - result[1]) < 1e-15 && std::abs(p1[1] - result[0]) < 1e-15,
        "Existing P1 Riemann solver");
    for (int n = 1; n <= 4; ++n) {
        std::array u{1., -.15, .06, .02, -.01};
        std::array<double, 6> m{};
        radiation::PnSlab(n).rawMoments(std::span(u).first(n + 1), std::span(m).first(n + 2));
        std::array expected{
            m[0] / 3, .6 * m[1], (30 * m[2] - 3 * m[0]) / 35, (70 * m[3] - 15 * m[1]) / 63};
        check(std::abs(m[n + 1] - expected[n - 1]) < 1e-15, "Raw moment closure");
    }
}

constexpr double timeEnd = .125, chi = 5, waveNumber = 2 * std::numbers::pi;
using Complex = std::complex<double>;

// Independent matrix exponential of one Fourier mode of the coupled
// continuum P_N equations. |t (ik A + S)|_infinity < 1.5 here.
std::vector<Complex> reference(int n) {
    std::vector<Complex> term(n + 1), next(n + 1);
    term[0] = .1;
    auto sum = term;
    for (int k = 1; k <= 32; ++k) {
        for (int l = 0; l <= n; ++l) {
            auto const a = l > 0 ? term[l - 1] * double(l) : Complex{};
            auto const b = l < n ? term[l + 1] * double(l + 1) : Complex{};
            next[l] = timeEnd / k *
                (Complex(0, -waveNumber) * (a + b) / (2. * l + 1) - (l ? chi : 0.) * term[l]);
            sum[l] += next[l];
        }
        term.swap(next);
    }
    return sum;
}

template <int order>
double error(int n, int cells) {
    using Grid = radiation::PnDG<order>;
    using DG = typename Grid::DG;
    double const dx = 1. / cells;
    Grid grid(n, cells, dx);
    auto const phase = [dx](int i, int q) {
        return waveNumber * dx * (i + .5 * (1 + DG::nodes[q]));
    };
    for (int i = 0; i < cells; ++i) {
        for (int q = 0; q < order; ++q) {
            grid.point(i, q)[0] = 1 + .1 * std::cos(phase(i, q));
        }
    }
    int const steps = cells / 2 * order;
    for (int k = 0; k < steps; ++k) {
        grid.scatter(2 * timeEnd / steps, chi, 2);
    }
    auto const ref = reference(n);
    double sum = 0, energy = 0;
    for (int i = 0; i < cells; ++i) {
        for (int q = 0; q < order; ++q) {
            auto const u = grid.point(i, q);
            auto const wave = std::polar(1., phase(i, q));
            double const weight = .5 * dx * DG::weights[q];
            energy += weight * u[0];
            for (int l = 0; l <= n; ++l) {
                double const diff = u[l] - (l == 0) - std::real(wave * ref[l]);
                sum += weight * diff * diff;
            }
        }
    }
    check(std::abs(energy - 1) < 2e-13, "P_N energy conservation");
    return std::sqrt(sum);
}

// A homogeneous material slab with nonzero velocity exercises the
// feedback from both gas variables during every implicit RK stage.
template <int order>
void material(int n) {
    constexpr double gamma = 5. / 3, heat = .01, speed = .01, ratio = 4;
    auto const c = getCodeConstants();
    double const mu = std::pow(1.e-4 / c.aR, .25) * c.kB / ((gamma - 1) * c.amu * heat);
    radiation::PnDG<order> grid(n, 1, 1.);
    std::array<std::array<double, 4>, order> gas;
    constexpr double initialGas = heat + .5 * speed * speed;
    gas.fill({speed, 0., 0., initialGas});
    for (int q = 0; q < order; ++q) {
        grid.point(0, q)[0] = 2.e-4;
    }
    for (int step = 0; step < 5; ++step) {
        grid.exchange(.01, gas, 1., mu, {10, 40, 30}, gamma, ratio);
    }
    for (int q = 0; q < order; ++q) {
        auto const u = grid.point(0, q);
        check(u[0] < 2.e-4 && u[1] > 0, "Material energy and drag directions");
        check(std::abs((gas[q][3] - initialGas) + ratio * (u[0] - 2.e-4)) < 1e-16,
            "P_N weighted energy");
        check(std::abs(gas[q][0] - speed + ratio * u[1] / c.c) < 1e-16, "P_N weighted momentum");
    }
}

void failedStep() {
    radiation::PnDG<1> grid(2, 2, .5);
    grid.point(0, 0)[0] = .002;
    grid.point(1, 0)[0] = .003;
    std::array<std::array<double, 4>, 2> gas{{{.01, 0, 0, .01}, {0, .1, 0, .01}}};
    auto const old = gas;
    try {
        grid.exchange(.01, gas, 1., 1., {0, 5, 5}, 5. / 3);
        throw std::runtime_error("Accepted invalid gas");
    } catch (std::invalid_argument const&) {
        check(old == gas && grid.point(0, 0)[0] == .002 && grid.point(0, 0)[1] == 0,
            "Partial update after a failed material solve");
    }
}

template <int order>
void refinement(int n) {
    material<order>(n);
    double const coarse = error<order>(n, 32);
    double const fine = error<order>(n, 64);
    double const rate = std::log2(coarse / fine);
    std::printf("P%d order=%d L2_32=%.7g L2_64=%.7g rate=%.5f\n", n, order, coarse, fine, rate);
    check(rate > order - .20, "P_N Fourier refinement");
}

}    // namespace

int main() {
    checkWaves<1>();
    checkWaves<2>();
    checkWaves<3>();
    checkWaves<4>();
    checkWaves<11>();
    checkClosures();
    failedStep();
    for (int n : {1, 2, 3, 4, 7}) {
        refinement<1>(n);
        refinement<2>(n);
        refinement<3>(n);
        refinement<4>(n);
    }
}
