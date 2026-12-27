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
    std::array<double, 3> isotropic{};
    radiation::PnSlab(0).rawMoments(std::array{1.5}, isotropic);
    check(isotropic == std::array{1.5, 0., .5}, "P0 isotropic closure");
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

template <int order>
void stationaryPulse() {
    radiation::PnDG<order> grid(0, 3, .25);
    check(grid.angular().fields() == 1, "P0 field count");
    for (int i = 0; i < 3; ++i) {
        for (int q = 0; q < order; ++q) {
            grid.point(i, q)[0] = 1 + 4 * i + q;
        }
    }
    grid.scatter(100., 1.e8, 2.);    // No transport CFL even across jumps.
    for (int i = 0; i < 3; ++i) {
        for (int q = 0; q < order; ++q) {
            check(grid.point(i, q)[0] == 1 + 4 * i + q, "P0 transported a scattering pulse");
        }
    }
    try {
        grid.scatter(-1., 0.);
        throw std::runtime_error("P0 accepted a negative step");
    } catch (std::invalid_argument const&) {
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

// An optically thick diagonal can erase the entire residual if we rebuild
// the implicit solution by adding the rounded source to its predictor.
void stationaryExchange() {
    using Grid = radiation::PnDG<1>;
    auto const c = getCodeConstants();
    constexpr double ratio = 4, chi = 0x1p62;
    for (bool absorption : {false, true}) {
        Grid grid(4, 1, 2.);
        std::array<Grid::Gas, 1> gas{{{0., 0., 0., 1.}}};
        std::array<double, 5> const initial{.25, 0., .125, -.0625, .03125};
        std::copy(initial.begin(), initial.end(), grid.point(0, 0).begin());
        grid.exchange(1., gas, 1., 1.e-20, {absorption ? chi : 0., chi, absorption ? 0. : chi},
            2., ratio);
        auto const u = grid.point(0, 0);
        double const damping = 1 / (1 + chi * c.c / ratio);
        for (int l = 2; l <= 4; ++l) {
            check(std::abs(u[l] / (initial[l] * damping) - 1) < 2.e-14,
                "P_N lost a damped angular moment");
        }
        double const expected = absorption ? initial[0] * damping : initial[0];
        check(std::abs(u[0] / expected - 1) < 2.e-14, "P_N lost residual radiation");
        check(u[1] == 0 && gas[0][0] == 0, "Stationary exchange introduced momentum");
        check(std::abs(gas[0][3] + ratio * u[0] - 2.) < 2.e-14,
            "Stationary exchange lost total energy");
    }

    // B(e) = 2^240 e^4. With unit absorption depth the gas solves
    // e + B(e)/2 = 1.25, leaving e below one ulp of the initial energy.
    Grid grid(1, 1, 2.);
    std::array<Grid::Gas, 1> gas{{{0., 0., 0., 1.}}};
    grid.point(0, 0)[0] = .5;
    double const mu = 0x1p60 * c.kB / (c.amu * std::sqrt(std::sqrt(c.aR)));
    grid.exchange(1., gas, 1., mu, {1., 1., 0.}, 2.);
    double const expected = 0x1p-60 * std::sqrt(std::sqrt(2.5));
    check(std::abs(gas[0][3] / expected - 1) < 2.e-14, "P_N lost residual heat");
    check(std::abs(grid.point(0, 0)[0] - 1.5) < 2.e-14, "P_N emission balance");
}

void inPlaceMean() {
    radiation::PnDG<2> grid(2, 1, 1.);
    for (int l = 0; l < 3; ++l) {
        grid.point(0, 0)[l] = l + 1;
        grid.point(0, 1)[l] = l + 3;
    }
    auto const output = grid.point(0, 1);
    grid.mean(0, output);
    for (int l = 0; l < 3; ++l) {
        check(output[l] == l + 2, "P_N mean overwrote an input node");
    }
}

// Each monopole exchanges energy with its own gas, even with neighboring
// nodes on opposite sides of thermal equilibrium.
template <int order>
void isotropicExchange() {
    constexpr double ratio = 4., heat = .01;
    auto const c = getCodeConstants();
    double const mu = std::pow(1.e-4 / c.aR, .25) * c.kB / (c.amu * heat);
    radiation::PnDG<order> grid(0, 2, .5);
    std::array<std::array<double, 4>, 2 * order> gas;
    gas.fill({0, 0, 0, heat});
    for (int i = 0; i < 2 * order; ++i) {
        grid.point(i / order, i % order)[0] = i % 2 ? 2.e-4 : 5.e-5;
    }
    grid.exchange(.01, gas, 1., mu, {10, 40, 30}, 2., ratio);
    for (int i = 0; i < 2 * order; ++i) {
        double const e = grid.point(i / order, i % order)[0];
        double const delta = e - (i % 2 ? 2.e-4 : 5.e-5);
        check(i % 2 ? delta < 0 : delta > 0, "P0 absorption and emission");
        check(std::abs(gas[i][3] - heat + ratio * delta) < 1.e-16, "P0 local energy balance");
        check(gas[i][0] == 0, "P0 introduced momentum");
    }
}

void failedStep(int degree) {
    radiation::PnDG<1> grid(degree, 2, .5);
    grid.point(0, 0)[0] = .002;
    grid.point(1, 0)[0] = .003;
    std::array<std::array<double, 4>, 2> gas{{{.01, 0, 0, .01}, {0, .1, 0, .01}}};
    if (degree == 0) {
        gas[0][0] = 0;
        gas[1] = {.01, 0, 0, .01};
    }
    auto const old = gas;
    try {
        grid.exchange(.01, gas, 1., 1., {1, 5, 4}, 5. / 3);
        throw std::runtime_error("Accepted invalid gas");
    } catch (std::invalid_argument const&) {
        check(old == gas && grid.point(0, 0)[0] == .002 && grid.point(1, 0)[0] == .003 &&
                (!degree || grid.point(0, 0)[1] == 0),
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
    checkWaves<0>();
    stationaryPulse<1>();
    stationaryPulse<4>();
    checkWaves<1>();
    checkWaves<2>();
    checkWaves<3>();
    checkWaves<4>();
    checkWaves<11>();
    checkClosures();
    inPlaceMean();
    stationaryExchange();
    isotropicExchange<1>();
    isotropicExchange<2>();
    isotropicExchange<3>();
    isotropicExchange<4>();
    failedStep(0);
    failedStep(2);
    for (int n : {1, 2, 3, 4, 7}) {
        refinement<1>(n);
        refinement<2>(n);
        refinement<3>(n);
        refinement<4>(n);
    }
}
