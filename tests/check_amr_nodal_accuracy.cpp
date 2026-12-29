// Compare the production periodic Q3 stepper with and without the extra
// element bound. Keep HLLC on element faces, as in the nodal Euler driver.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <numbers>

#include "nodal_simd.hpp"
#include "sod_shock_tube.hpp"

namespace {

using Gas = EulerState<double, 2>;
using Policy = nodal::DensityBounds;
enum class Problem { sod, wave, contact };

// Smooth right-going isentropic simple wave. For gamma=5/3 and initial
// sound speed one at u=0, the invariant u-3c=-3 gives dx/dt=1+4u/3.
// Invert the characteristics before steepening produces a shock.
Gas smooth(Problem problem, double x, double t) {
    constexpr double k = 2 * std::numbers::pi;
    double v = 1, rho = 1, p = 1;
    if (problem == Problem::wave) {
        v = 0;
        for (int j = 0; j < 5; ++j) {
            double const phase = k * (x - t * (1 + 4 * v / 3));
            v -= (v - .1 * std::sin(phase)) / (1 + .1 * k * t * 4 / 3 * std::cos(phase));
        }
        double const c = 1 + v / 3;
        rho = c * c * c;
        p = rho * c * c / Gas::kGamma;
    } else {
        rho = 1 + .2 * std::sin(k * (x - t));
    }
    Gas u{};
    u.setDensity(rho);
    u.setMomentum(0, rho * v);
    double const thermal = p * Gas::kInverseGammaMinusOne;
    u.setEnergy(thermal + .5 * rho * v * v);
    u.setTau(Gas::entropyTracer(thermal));
    return u;
}

// In a Q3 line the two interior receivers have five times the
// endpoint weight. Embed this same budget in an interior row of a
// tensor element. Payment can exhaust the donor exactly, although
// 1 - (1 - .1) rounds two ulps below .1 in binary64.
template <int D>
bool donorTest() {
    using State = nodal::detail::State<D>;
    using Line = nodal::detail::Line<4>;
    constexpr int first = D == 1 ? 0 : 4;
    for (int test : {0, 1, 2}) {
        double const scale = test ? 0x1p-800 : 1.;
        double const floor = .1 * scale;
        double const donor = test == 2 ? 1. : scale;
        std::array<State, D == 1 ? 4 : 16> low{}, update{};
        for (int i = 0; i < int(low.size()); ++i) {
            double const v = i == first          ? donor :
                i == first + 1 || i == first + 2 ? .01000000000000001 * scale :
                                                   floor;
            low[i].setDensity(v);
            low[i].setTau(v);
            low[i].setEnergy(1.);
        }
        nodal::detail::InitialBounds bounds;
        bounds.lower = {floor, .1, floor};
        nodal::Statistics stats;
        nodal::detail::boundedUpdate<4>(bounds, low, update, 1., stats);
        if (stats.boundRepairs != 1 || stats.boundFailures)
            return false;
        double change = 0;
        for (int i = 0; i < int(low.size()); ++i) {
            auto const& u = update[i];
            double const rho = u.getDensity();
            if (!(rho >= floor && std::isfinite(1. / rho)) || u.getTau() != rho ||
                u.getEnergy() != 1. || (test != 2 && rho != floor))
                return false;
            double const w = .5 * Line::weights[i % 4] * (D == 1 ? 1. : .5 * Line::weights[i / 4]);
            change += w * (rho - low[i].getDensity());
        }
        if (!(std::abs(change) <= std::numeric_limits<double>::epsilon() * donor))
            return false;
    }
    return true;
}

// The energy spacing at K=2^49 is 1/8. A requested 0.15 of
// thermal energy rounds to 0.125. The represented pressure is positive,
// but the candidate misses its target by one sixth. Roll back all fields.
bool pressureTest() {
    std::array<Gas, 16> low{}, update{};
    for (auto& u : low) {
        u.setDensity(1.);
        u.setEnergy(1.);
        u.setTau(1.);
    }
    low[0].setMomentum(0, 0x1p25);
    low[0].setEnergy(0x1p49 + .15);
    low[1].setTau(.49);
    nodal::detail::InitialBounds bounds;
    bounds.lower = {1., .1, .5};
    nodal::Statistics stats;
    nodal::detail::boundedUpdate<4>(bounds, low, update, 1., stats);
    return !stats.boundRepairs && stats.boundFailures == 1 && update == low &&
        std::abs(stats.maxBoundShortfall - 1. / 6) < 1.e-15;
}

// Exercise a deficient FV node and a cell that cannot pay its deficit.
// The latter must return the positive FCT state without adding material.
bool repairTest() {
    using Cell = std::array<Gas, 16>;
    nodal::detail::InitialBounds bounds;
    bounds.lower = {1., 1., 1.};
    for (bool possible : {false, true}) {
        Cell low{}, update{};
        double const background = possible ? 1.25 : 1.;
        for (int i = 0; i < 16; ++i) {
            double const value = i ? background : .75;
            low[i].setDensity(value);
            low[i].setTau(value);
            low[i].setMomentum(0, .25 * value);
            low[i].setEnergy(value * (Gas::kInverseGammaMinusOne + 1. / 32));
        }
        nodal::Statistics stats;
        nodal::detail::boundedUpdate<4>(bounds, low, update, 1., stats);
        if (stats.boundRepairs != size_t(possible) || stats.boundFailures != size_t(!possible))
            return false;
        if (possible ? stats.maxBoundShortfall != 0 : stats.maxBoundShortfall < .25)
            return false;
        using Line = nodal::detail::Line<4>;
        Gas change{};
        for (int i = 0; i < 16; ++i) {
            if (possible) {
                auto const v = nodal::detail::values(update[i]);
                if (!(v.rho >= 1 && v.tau >= 1 && v.p >= 1 - 1.e-14))
                    return false;
            } else if (update[i] != low[i]) {
                return false;
            }
            change += (.25 * Line::weights[i / 4] * Line::weights[i % 4]) * (update[i] - low[i]);
        }
        for (double x : change)
            if (!(std::abs(x) < 1.e-14))
                return false;
    }
    return true;
}

struct Errors {
    double rho = 0, p = 0, balance = 0;
    bool ok = true;
};

template <RiemannSolver solver, Policy policy>
Errors measure(int cells, Problem problem) {
    using Grid = nodal::SimdHydro<2, 4, policy, solver>;
    Grid grid(cells, RiemannSolver::hllc, nodal::Integrator::ssprk104);
    bool const shock = problem == Problem::sod;
    grid.initialize([&](auto const& x, size_t i) {
        // Give duplicate Lobatto endpoints the value of the owning element.
        size_t const row = i / (16 * cells);
        return shock ? initSodShockTube<double, 2>({(row + .5) / cells, 0.}) :
                       smooth(problem, x[0], 0.);
    });
    double const end = shock ? .06 : .2;
    auto const initial = grid.integral();
    double time = 0;
    int steps = 0;
    Errors e;
    while (time < end) {
        double const left = end - time;
        double const dt = grid.advance(left, (steps ? 1. : .5) / 7);
        time = dt == left ? end : time + dt;
        ++steps;
        auto const now = grid.integral();
        for (int f = 0; f < Gas::kFields; ++f) {
            e.ok &= std::isfinite(now[f]);
            e.balance = std::max(e.balance, std::abs(now[f] - initial[f]));
        }
    }
    SodSolver const exact(1, 0, 1, .125, 0, .1, Gas::kGamma);
    grid.visit([&](size_t i, auto const& x, double weight) {
        auto const u = grid.state()[i];
        double rho, p;
        if (shock) {
            auto const [density, velocity, pressure] = exact(std::min(x[0], 1 - x[0]) - .25, time);
            rho = density;
            p = pressure;
        } else {
            auto const ref = smooth(problem, x[0], time);
            rho = ref.getDensity();
            p = ref.getPressure();
        }
        e.rho += weight * std::abs(u.getDensity() - rho);
        e.p += weight * std::abs(u.getPressure() - p);
    });
    constexpr bool bounded = policy == Policy::boundedCubic;
    auto const& s = grid.statistics();
    constexpr double tol = 64 * std::numeric_limits<double>::epsilon();
    e.ok &= e.balance < 1.e-13 && std::isfinite(e.rho) && std::isfinite(e.p);
    if (shock && bounded)
        e.ok &= s.boundCuts && s.maxBoundShortfall <= tol && s.minDensity >= .125 - tol &&
            s.minPressure >= .1 - tol &&
            s.minTau >= Gas::entropyTracer(.1 * Gas::kInverseGammaMinusOne) - tol;
    std::printf(
        "q3 solver=%s bounded=%d problem=%s cells=%d steps=%d cuts=%zu repairs=%zu failures=%zu "
        "shortfall=%.17g min_rho=%.17g min_p=%.17g min_tau=%.17g low_p=%.17g "
        "L1_rho=%.10g L1_p=%.10g balance=%.4g ok=%d\n",
        solver == RiemannSolver::hllc ? "HLLC" : "LLF", int(bounded),
        shock                        ? "sod" :
            problem == Problem::wave ? "wave" :
                                       "contact",
        cells, steps, s.boundCuts, s.boundRepairs, s.boundFailures, s.maxBoundShortfall,
        s.minDensity, s.minPressure, s.minTau, s.minPredictorPressure, e.rho, e.p, e.balance,
        int(e.ok));
    return e;
}

template <RiemannSolver solver>
bool compare() {
    bool ok = true;
    for (auto problem : {Problem::sod, Problem::contact, Problem::wave}) {
        for (int n : {8, 16, 32, 64}) {
            auto const base = measure<solver, Policy::cubic>(n, problem);
            auto const bounded = measure<solver, Policy::boundedCubic>(n, problem);
            ok &= base.ok && bounded.ok;
            // Smooth controls must stay on the original high-order path.
            if (problem != Problem::sod)
                ok &= base.rho == bounded.rho && base.p == bounded.p;
            // A strict local minimum can suppress almost all high-order
            // corrections. Guard the fine-grid Sod errors against that loss.
            else if (n == 64)
                ok &= bounded.rho <= 1.01 * base.rho && bounded.p <= 1.01 * base.p;
        }
    }
    return ok;
}

}    // namespace

int main() {
    bool ok = repairTest() && donorTest<1>() && donorTest<2>() && pressureTest();
    std::printf("repair and insufficient budget valid=%d\n", int(ok));
    ok &= compare<RiemannSolver::llf>();
    ok &= compare<RiemannSolver::hllc>();
    return ok ? 0 : 1;
}
