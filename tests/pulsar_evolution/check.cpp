#include <bit>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

#include "pulsar_evolution.hpp"
#include "sources.hpp"

namespace {

using namespace pulsar::v1;
using std::numbers::pi;

void require(bool ok, char const *message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

void rejects(auto &&test) {
    try {
        test();
    } catch (std::logic_error const &) {
        return;
    }
    throw std::runtime_error("Accepted an invalid exchange");
}

void same(gr::Magnetosphere const &a, gr::Magnetosphere const &b) {
    require(a.time() == b.time(), "Clock mismatch");
    auto const grid = a.mesh().grid();
    auto vector = [](ffe::Vector x, ffe::Vector y) {
        auto bits = [](double v) { return std::bit_cast<std::uint64_t>(v); };
        return bits(x.x) == bits(y.x) && bits(x.y) == bits(y.y) && bits(x.z) == bits(y.z);
    };
    for (int i = 0; i < grid.radial; ++i) {
        for (int j = 0; j < grid.polar; ++j) {
            for (int k = 0; k < grid.azimuth; ++k) {
                auto const x = a.fields(i, j, k), y = b.fields(i, j, k);
                require(vector(x.e, y.e) && vector(x.b, y.b), "Field parity lost");
            }
        }
    }
}

void parity() {
    double const omega = 0.01509;
    tov::RotatingStar const star(omega, tov::gamma, 128, 6);
    for (double tilt : {0., pi / 3}) {
        auto const grid = gr::rotatingMesh({13, 12, 12, 42}, star);
        gr::Dipole const dipole{1., tilt, 0.3};
        Evolution run(grid, omega, dipole);
        gr::Magnetosphere direct(grid, omega, dipole);
        double const before = sample(run.shell()).field.killingEnergy;
        double const dt = grid.maxStep();
        rejects([&] { run.advance(1.1 * dt); });
        for (int i = 0; i < 8; ++i) {
            run.advance(dt);
            direct.step(dt);
        }
        auto resumed = run; // in-memory continuation, including the cumulative budget
        for (int i = 0; i < 16; ++i) {
            run.advance(dt);
            direct.step(dt);
            resumed.advance(dt);
        }
        same(run.shell(), direct);
        same(resumed.shell(), direct);
        auto const &b = run.totals();
        auto const d = sample(run.shell());
        auto const change = d.field.killingEnergy - before;
        require(!b.spin && b.steps == 24 && resumed.totals().steps == b.steps &&
                resumed.totals().energyError(change) == b.energyError(change) &&
                resumed.totals().impulse == b.impulse, "Continuation totals");
        require(d.field.maxDivB < 1.e-12 && d.field.maxEB < 1.e-12 &&
                d.field.minInvariant > 0 && d.field.maxDrift2 < 1., "GRFFE constraints");
        require(std::abs(b.energyError(change)) < 0.05 * before, "Startup balance");
        require(std::abs(d.surface.power - omega * d.surface.torque) < 1.e-16 &&
                std::abs(d.surface.torque) > 1.e-10, "Surface work");
        std::cout << "tilt=" << tilt << " residual/E0=" << b.energyError(change) / before
                  << " torque=" << d.surface.torque << " maxDivB=" << d.field.maxDivB << '\n';
        // Same physical time at every resolution. Report the residual
        // relative to both the initial reservoir and the injected energy.
        for (int n : {8, 12, 16}) {
            Evolution refined(gr::rotatingMesh({n + 1, n, n, 42}, star), omega, dipole);
            double const e0 = refined.shell().diagnostics().killingEnergy;
            int const steps = static_cast<int>(std::ceil(4 / refined.shell().mesh().maxStep()));
            for (int k = 0; k < steps; ++k) {
                refined.advance(4. / steps);
            }
            auto const &total = refined.totals();
            auto const state = sample(refined.shell());
            double const error = total.energyError(state.field.killingEnergy - e0);
            require(total.fields.injected > 0 && std::abs(error) < 0.01 * e0 &&
                    state.field.maxDivB < 1.e-12 && state.field.maxEB < 1.e-12,
                "Refined stellar control failed");
            std::cout << "startup tilt=" << tilt << " n=" << n << " steps=" << steps
                      << " mean_torque=" << total.impulse / 4 << " residual/E0=" << error / e0
                      << " residual/injected=" << error / total.fields.injected
                      << " loss/injected=" << total.fields.killingLoss / total.fields.injected
                      << '\n';
        }
    }
}

double wind(int n, double omega) {
    constexpr double q = 0.8;
    Evolution run(gr::flatMesh({9, n, 8, 3}, 1), omega, gr::MichelWind{q});
    double const initial = sample(run.shell()).field.killingEnergy;
    double const dt = run.shell().mesh().maxStep();
    for (int i = 0; i < 12; ++i) {
        run.advance(dt);
    }
    auto const d = sample(run.shell());
    auto const &b = run.totals();
    double const exact = 8 * pi / 3 * q * q * omega;
    require(b.fields.injected > 0 && b.impulse * omega > 0 &&
            std::abs(b.energyError(d.field.killingEnergy - initial)) < 2.e-12 &&
            std::abs(d.enclosedCharge) < 1.e-13, "Michel sign, energy or charge");
    return std::abs(b.impulse / (run.shell().time() * exact) - 1.);
}

void exchange() {
    auto const s = Scale::solar();
    auto const c = getCgsConstants();
    require(std::abs(s.lengthCm / s.seconds / c.c - 1) < 1.e-15 &&
            std::abs(s.erg / (c.msol * c.c * c.c) - 1) < 1.e-15 &&
            std::abs(s.statC * s.fieldGauss * s.lengthCm / s.erg - 1) < 1.e-15,
        "Gaussian conversion");

    // Manufactured transfer with nonzero internal work, stored field,
    // incident photons and heat. None may be counted twice.
    struct Receipt {
        double storage, supplied, returned, heat, escaped, photonsIn, photonsOut;
        double pairs, exteriorWork, driver, fieldChange;
        double charge, suppliedCharge, returnedCharge, escapedCharge;
    };
    double const e = s.erg, q = s.statC;
    Receipt const r{e, 3 * e, 2.5 * e, 0.5 * e, e, 1.5 * e, e,
        65, 4, 4.125 * e, 0.125 * e, -q, -4 * q, -q, -q};
    Interval const window{0, 1, 0.25};
    Step step{window, {.injected = 9, .escaped = 2, .killingLoss = 1, .local = {}},
        {}, SpinLoss{9, 18}, 18};
    step.patches.add(s, q, r);
    Totals totals;
    rejects([&] { totals.accept(window, step, 1.5); });
    auto stale = step;
    stale.interval.sequence = 1;
    rejects([&] { totals.accept(window, stale, 1.25); });
    require(totals.steps == 0, "Partial commit");
    totals.accept(window, step, 1.25);
    rejects([&] { totals.accept(window, step, 1.25); });
    auto const &p = totals.patches;
    require(std::abs(p.chargeError()) < 1.e-14 && std::abs(p.netCost() - 4) < 1.e-14 &&
            std::abs(totals.energyError(2)) < 1.e-14 && totals.shellError(2) == 0 &&
            totals.spin && totals.angularMomentumError() == 0 && p.heat == 0.5 && p.pairs == 65,
        "Transfer counted twice");
    require(std::abs(p.kineticError()) < 1.e-14 && std::abs(p.couplingError()) < 1.e-14,
        "Kinetic or exterior work mismatch");
    totals.fields.injected += 0.75;
    require(std::abs(totals.energyError(2)) < 1.e-14 && totals.shellError(2) == -0.75,
        "Stellar loss must replace the internal flux");
    totals.patches.storage += 1.;
    totals.patches.exteriorWork -= 0.5;
    require(std::abs(totals.patches.kineticError() - 1) < 1.e-14 &&
            std::abs(totals.patches.couplingError() - 0.5) < 1.e-14 &&
            std::abs(totals.energyError(2) - totals.shellError(2) - totals.surfaceError() -
                totals.patches.kineticError() - totals.patches.couplingError()) < 1.e-14,
        "Residual decomposition");

    Evolution run(gr::flatMesh({7, 6, 6, 3}, 1), 0.1, gr::MichelWind{1});
    double const dt = run.shell().mesh().maxStep();
    rejects([&] { run.advance(dt, [](auto &, Interval w) { return Step{w, {}}; }); });
    rejects([&] { run.advance(dt); });
    require(!run.totals().steps, "Unaccepted source booked");
}

double sources(int steps) {
    auto const initial = Uniform::expanding();
    auto u = initial;
    require(std::abs(initial.residual().hamiltonian) < 1.e-13, "Initial Hamiltonian");
    for (int i = 0; i < steps; ++i) {
        u.advance(0.04 / steps);
    }
    auto const c = u.residual();
    require(std::abs(u.balance(initial)) < 1.e-16 && u.absorbed > 0 && u.geometricWork < 0 &&
            u.g[fo::at(0, 1)] > 0 && u.g[fo::K] != initial.g[fo::K] &&
            u.gas[grmhd::mass] == initial.gas[grmhd::mass] &&
            u.gas[grmhd::magnetic] == initial.gas[grmhd::magnetic] &&
            std::hypot(c.momentum[0], c.momentum[1], c.momentum[2]) < 1.e-13,
        "GRMHD, FO or M1 update inconsistent");
    return std::abs(c.hamiltonian);
}

}    // namespace

int main() try {
    std::cout << std::setprecision(12);
    exchange();
    parity();
    for (double omega : {-0.1, 0.1}) {
        double const a = wind(8, omega), b = wind(16, omega), c = wind(32, omega);
        std::cout << "omega=" << omega << " Michel relative impulse " << a << ' ' << b
                  << ' ' << c << '\n';
        require(a > 8 * b && b > 8 * c && c < 3.e-6, "Wind quadrature refinement");
    }
    double const a = sources(16), b = sources(32), c = sources(64);
    std::cout << "homogeneous |H| " << a << ' ' << b << ' ' << c << '\n';
    require(a > 1.8 * b && b > 1.8 * c, "Source refinement");
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
