// Run from the repository root as described in benchmark/implicit_ader/README.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "gaussian_pulse.hpp"
#include "imex_runge_kutta.hpp"
#include "implicit_ader.hpp"
#include "opacities.hpp"
#include "quadratic.hpp"
#include "radiation_problems.hpp"

namespace {

using P1 = problems::P1State<double, 1>;
using problems::GaussianPulse;
template <int N>
using Radiation = implicit_ader::Step<N, P1>;
template <int N>
using Reaction = implicit_ader::Step<N, experiment::Advection, experiment::QuadraticLoss<N>>;

void check(bool success, char const* message) {
    if (!success) {
        throw std::runtime_error(message);
    }
}

template <int N>
void checkLocal() {
    using DG = typename Radiation<N>::DG;
    using Cell = typename Radiation<N>::Cell;
    constexpr double dt = 0.05, chi = 5;
    Radiation<N> const radiation(dt, implicit_ader::LinearDecay<N>(chi * dt));

    // A right-moving polynomial tests all CK coefficients, including the
    // factor of two from the reference element and the factorials.
    Cell u;
    for (int i = 0; i < N; ++i) {
        u[1][i] = std::pow(DG::nodes[i], N - 1);
        u[0][i] = P1::speed * u[1][i];
    }
    Radiation<N> const free(dt, implicit_ader::LinearDecay<N>(0));
    auto const moved = free.endpoint(free.predict(u));
    for (int i = 0; i < N; ++i) {
        double const expected = std::pow(DG::nodes[i] - 2 * dt * P1::speed, N - 1);
        check(std::abs(moved[1][i] - expected) < 2e-13, "CK translation");
        check(std::abs(moved[0][i] - P1::speed * expected) < 2e-13, "CK characteristic");
    }

    // Test the one-cell periodic seam and damping in isolation.
    u[0].fill(0.125);
    u[1].fill(1);
    std::array<Cell, 1> single{u};
    radiation.advance(single);
    double denominator = 1;
    for (int k = N; k > 0; --k) {
        denominator = 1 + chi * dt * denominator / k;
    }
    for (int i = 0; i < N; ++i) {
        check(std::abs(single[0][0][i] - 0.125 / denominator) < 2e-14, "Backward Taylor damping");
        check(std::abs(single[0][1][i] - 1) < 2e-14, "Periodic energy");
    }

    if constexpr (N == 3) {
        // F=x^2, E=1, x=xi/2. This makes the old transport of F vanish,
        // while its time coefficients A1=2*dt^2/3 and A2=-z*dt^2/3 do not.
        // The endpoint shift changes the A1 weight from z/2+z^2/6 to z/3+z^2/6.
        double const z = chi * dt;
        for (int i = 0; i < N; ++i) {
            u[0][i] = 0.25 * sqr(DG::nodes[i]);
        }
        auto const v = radiation.endpoint(radiation.predict(u));
        double const increment = dt * dt * (1.0 / 3 - z / 9 + (2.0 / 3) * (z / 3 + z * z / 6));
        for (int i = 0; i < N; ++i) {
            check(std::abs(v[0][i] - (u[0][i] + increment) / denominator) < 2e-14,
                "Time-dependent forcing in the endpoint solve");
        }
    }

    if constexpr (N >= 2) {
        // Stationary linear E, F = -E_x/(3 chi). Both mixed derivatives matter.
        for (int i = 0; i < N; ++i) {
            u[1][i] = 1 + 0.15 * DG::nodes[i];
            u[0][i] = -0.1 / chi;
        }
        auto const stationary = radiation.endpoint(radiation.predict(u));
        for (int i = 0; i < N; ++i) {
            for (int f = 0; f < 2; ++f) {
                check(std::abs(stationary[f][i] - u[f][i]) < 2e-14, "Mixed derivative balance");
            }
        }
    }
}

// Same initial F_x = 1 as the affine P1 predictor below. In this invariant
// subspace the explicit derivative of E is -F_x and (F_x)' = -chi F_x.
// Integrate with the project's IMEX table as an independent time control.
template <int N>
double imexTransfer(double z, bool isotropic = false) {
    using RK = ImexRungeKutta<N>;
    std::array<double, RK::stageCount()> slope;
    double result = 0;
    for (int i = 0; i < RK::stageCount(); ++i) {
        // For initially isotropic quadratic E, use F_x/(-dt E_xx/3).
        // Its stage equation instead has a constant explicit forcing of 1.
        double rhs = isotropic ? RK::c(i) : 1;
        for (int j = 0; j < i; ++j) {
            rhs -= z * RK::implicitA(i, j) * slope[j];
        }
        slope[i] = rhs / (1 + z * RK::implicitA(i, i));
        result += RK::b(i) * slope[i];
    }
    return result;
}

template <int N>
void transient() {
    using DG = typename Radiation<N>::DG;
    typename Radiation<N>::Cell u;
    constexpr double dt = 0.01;
    for (int i = 0; i < N; ++i) {
        u[0][i] = 0.5 * DG::nodes[i];
        u[1][i] = 1;
    }
    for (double z : {0.01, 0.1, 1., 3., 10., 100.}) {
        Radiation<N> const step(dt, implicit_ader::LinearDecay<N>(z));
        auto const v = step.endpoint(step.predict(u));
        double const transfer = (1 - DG::mean(v[1])) / dt;
        double const damp = v[0].back() / u[0].back();
        double polynomial = 1, denominator = 1;
        for (int j = N; j > 0; --j) {
            denominator = 1 + z * denominator / j;
            if (j > 1) {
                polynomial = 1 - z * polynomial / j;
            }
        }
        check(std::abs(transfer - polynomial) < 2e-11 * (1 + std::abs(polynomial)),
            "Affine P1 explicit transfer");
        check(std::abs(damp - 1 / denominator) < 2e-12, "Affine P1 damping");
        std::cout << N << ',' << z << ',' << -std::expm1(-z) / z << ',' << transfer << ','
                  << imexTransfer<N>(z) << ',' << std::exp(-z) << ',' << damp << '\n';
    }
}

// Isotropic radiation is also vulnerable. For E=1+x^2/2 and F=0,
// E_tt + chi*E_t = 1/3 exactly until boundary disturbances arrive.
template <int N>
void isotropic() {
    static_assert(N == 3 || N == 4);
    using DG = typename Radiation<N>::DG;
    typename Radiation<N>::Cell u{};
    constexpr double dt = 0.05;
    for (int i = 0; i < N; ++i) {
        u[1][i] = 1 + 0.125 * sqr(DG::nodes[i]);
    }
    for (double z : {0.1, 1., 3., 10., 100.}) {
        Radiation<N> const step(dt, implicit_ader::LinearDecay<N>(z));
        auto const v = step.endpoint(step.predict(u));
        double const exact = (z + std::expm1(-z)) / sqr(z);
        double const result = 3 * (DG::mean(v[1]) - DG::mean(u[1])) / sqr(dt);
        double const polynomial = 0.5 - z / 6 + (N == 4 ? z * z / 24 : 0);
        check(std::abs(result - polynomial) < 2e-10, "Isotropic P1 energy response");
        std::cout << N << ',' << z << ',' << exact << ',' << result << ','
                  << imexTransfer<N>(z, true) << '\n';
    }
}

// A repeated-step check including all intercell fluxes. P1 perturbation
// energy integral (E^2 + 3 F^2) has derivative -6 chi integral F^2.
// The zero-mean cosine is a perturbation about any uniform background.
template <int N>
void periodicWave() {
    using DG = typename Radiation<N>::DG;
    constexpr int count = 32;
    constexpr double courant = 0.6 / (2 * N - 1);
    std::array<typename Radiation<N>::Cell, count> initial{};
    for (int i = 0; i < count; ++i) {
        for (int j = 0; j < N; ++j) {
            double const x = (i + 0.5 + 0.5 * DG::nodes[j]) / count;
            initial[i][1][j] = std::cos(2 * std::numbers::pi * x);
        }
    }
    auto const norm = [](auto const& grid) {
        double sum = 0;
        for (auto const& cell : grid) {
            for (int j = 0; j < N; ++j) {
                sum += DG::weights[j] * (sqr(cell[1][j]) + 3 * sqr(cell[0][j]));
            }
        }
        return std::sqrt(sum);
    };

    for (double z : {0., 0.1, 1., 3., 10., 30., 100.}) {
        Radiation<N> const step(courant, implicit_ader::LinearDecay<N>(z));
        auto grid = initial;
        double const base = norm(grid);
        double peak = 0, ratio = 1;
        int steps = 0;
        while (steps < 128 && ratio < 1e6) {
            step.advance(grid);
            ++steps;
            ratio = norm(grid) / base;
            check(std::isfinite(ratio), "Nonfinite P1 perturbation");
            peak = std::max(peak, ratio);
        }
        std::cout << N << ',' << z << ',' << steps << ',' << peak << ',' << ratio << '\n';
    }
}

double profile(double x) {
    return 1 + 0.2 * std::sin(2 * std::numbers::pi * x);
}

struct Error {
    double energy, flux, scalar, drift;
};

template <int N>
Error evolve(int count) {
    using DG = typename Radiation<N>::DG;
    using Rule = DgNodal<double, 1, 8>;
    constexpr double time = 0.2, reactionRate = 3;
    double const dx = 1.0 / count;
    int const steps = count * (2 * N - 1) / 3;    // counts are multiples of three
    double const dt = time / steps;
    Radiation<N> const radiation(
        dt / dx, implicit_ader::LinearDecay<N>(dt * kGaussianOpacities.chi));
    Reaction<N> const reaction(dt / dx, {dt * reactionRate});
    std::vector<typename Radiation<N>::Cell> gas(count);
    std::vector<typename Reaction<N>::Cell> scalar(count);
    long double initial = 0, final = 0;
    for (int i = 0; i < count; ++i) {
        for (int j = 0; j < N; ++j) {
            double const x = (i + 0.5 + 0.5 * DG::nodes[j]) * dx;
            gas[i][0][j] = 0;
            gas[i][1][j] = GaussianPulse::energy(x);
            scalar[i][0][j] = profile(x);
        }
        initial += DG::mean(gas[i][1]);
    }
    for (int s = 0; s < steps; ++s) {
        radiation.advance(gas);
        reaction.advance(scalar);
    }

    // Measure solution error between the collocation nodes as well.
    GaussianPulse const reference(time);
    auto const sample = [](auto const& data) {
        auto const coefficients = DG::toLegendre(data);
        typename Rule::Volume padded{};
        for (int j = 0; j < N; ++j) {
            padded[j] = coefficients[j];
        }
        return Rule::fromLegendre(padded);
    };
    double e2 = 0, f2 = 0, u2 = 0;
    for (int i = 0; i < count; ++i) {
        final += DG::mean(gas[i][1]);
        auto const energy = sample(gas[i][1]);
        auto const flux = sample(gas[i][0]);
        auto const solution = sample(scalar[i][0]);
        for (int j = 0; j < 8; ++j) {
            double const x = (i + 0.5 + 0.5 * Rule::nodes[j]) * dx;
            auto const [e, f] = reference(x);
            double const a = profile(x - time);
            double const exact = a / (1 + time * reactionRate * a);
            double const w = 0.5 * dx * Rule::weights[j];
            e2 += w * sqr(energy[j] - e);
            f2 += w * sqr(flux[j] - f);
            u2 += w * sqr(solution[j] - exact);
        }
    }
    return {
        std::sqrt(e2), std::sqrt(f2), std::sqrt(u2), double(std::abs(final - initial) / initial)};
}

template <int N>
void convergence() {
    checkLocal<N>();
    Error old{};
    for (int count : {24, 48, 96, 192, 384}) {
        auto const e = evolve<N>(count);
        auto const rate = [](double previous, double error) {
            return previous == 0 ? 0.0 : std::log2(previous / error);
        };
        double const er = rate(old.energy, e.energy);
        double const fr = rate(old.flux, e.flux);
        double const ur = rate(old.scalar, e.scalar);
        std::cout << N << ',' << count << ',' << e.energy << ',' << er << ',' << e.flux << ',' << fr
                  << ',' << e.scalar << ',' << ur << ',' << e.drift << '\n';
        check(e.drift < 5e-13, "Radiation energy drift");
        if (count == 384) {
            check(er > N - 0.3 && fr > N - 0.3 && ur > N - 0.3, "Convergence rate");
        }
        old = e;
    }
}

}    // namespace

int main() {
    try {
        std::cout << std::scientific << std::setprecision(10)
                  << "order,cells,E_L2,E_rate,F_L2,F_rate,u_L2,u_rate,relative_energy_drift\n";
        convergence<1>();
        convergence<2>();
        convergence<3>();
        convergence<4>();
        std::cout << "\norder,chi_dt,transfer_exact,transfer_ader,transfer_imex,damping_exact,"
                     "damping_ader\n";
        transient<2>();
        transient<3>();
        transient<4>();
        std::cout << "\norder,chi_dt,isotropic_exact,isotropic_ader,isotropic_imex\n";
        isotropic<3>();
        isotropic<4>();
        std::cout << "\norder,chi_dt,steps,peak_norm_ratio,last_norm_ratio\n";
        periodicWave<1>();
        periodicWave<2>();
        periodicWave<3>();
        periodicWave<4>();
    } catch (std::exception const& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
