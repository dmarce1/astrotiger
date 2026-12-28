// Paired pulsation experiment, built with the two pinned sets of headers
// and the fixed gravity library in nodal_hermite_radial.md.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>

#include "nodal_hermite_long.hpp"

// Use the same parallel contractions and serial startup check as the
// unperturbed control. Only this benchmark translation unit is redirected.
#define reciprocalGravity long_star::evaluate
#include "nodal_gravity.hpp"
#undef reciprocalGravity
#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
constexpr double amplitude = 1.e-3;

double perturb(Mesh const &m, State &s, double rate) {
    double vmax = 0, pressureError = 0, roundoff = 0;
    for (int i = 0; i < m.n; ++i) {
        auto &u = s.u[i];
        if (!u[rho])
            continue;
        double const heat = internalEnergy(u);
        for (int d = 0; d < 3; ++d)
            u[d] += rate * m.geo[i].x[d] * u[rho];
        u[E] = heat + .5 * norm2(u) / u[rho];
        // In cold surface gas the small internal energy is recovered by
        // subtracting kinetic energy from total energy. Bound the absolute
        // change at the scale of that subtraction, and track relative error too.
        double const after = internalEnergy(u);
        if (!(heat > 0 && after > 0 && std::isfinite(after)))
            throw std::runtime_error("Invalid pressure after impulse");
        pressureError = std::max(pressureError, std::abs(after / heat - 1));
        roundoff = std::max(roundoff, std::abs(after - heat) / u[E]);
        vmax = std::max(vmax, std::sqrt(norm2(u)) / u[rho]);
    }
    std::cerr << "Maximum fractional pressure change " << pressureError
              << " max |delta heat|/E " << roundoff << '\n';
    if (!(roundoff <= 8 * std::numeric_limits<double>::epsilon()))
        throw std::runtime_error("Radial perturbation changed pressure");
    return vmax;
}

struct Trajectory {
    Run run;
    State state;

    Trajectory(Mesh &m, State const &start, State const &model, V const &spin, bool bypass)
      : run(m, true, true, false)
      , state(start) {
        run.transport = Transport::directed;
        run.conserveMomentum = run.conserveAngular = run.neighborHeat = run.simdSurface = true;
        run.policy = EnergyPolicy::positive;
        run.setReference(model, spin);
        if (bypass)
            run.densityAudit = [](Patch const &, int, int, int, int, double, double) { return 1.; };
    }

    void advance(double dt, State &a, State &b, State &anchor) {
        run.stats = {};
        run.advance(state, dt, a, b, anchor);
    }

    void write(Mesh const &m, State const &start, Totals const &init, long double rate) const {
        Totals const now(m, state, start);
        Metrics metrics;
        metrics.update(m, state, now, start, init);
        long double dilation = 0, radial = 0, axial = 0, inertia = 0;
        for (int i = 0; i < m.n; ++i) {
            auto const &u = state.u[i];
            auto const &q = m.geo[i];
            long double const x = q.x[0], y = q.x[1], z = q.x[2];
            inertia += q.w * (x * x + y * y) * (u[rho] - start.u[i][rho]);
            if (!u[rho])
                continue;
            long double const r2 = x * x + y * y + z * z;
            long double const xp = x * u[0] + y * u[1] + z * u[2];
            dilation += q.w * xp;
            axial += q.w * z * u[2];
            if (r2 > 0)
                radial += q.w * xp * xp / (u[rho] * r2);
        }
        // Average all eight copies of the central Lobatto point.
        long double center = 0;
        for (int corner = 0; corner < 8; ++corner) {
            int i = m.center;
            for (int d = 0; d < 3; ++d)
                if (corner & (1 << d))
                    i += 3 * stride[d] - N * m.step[d];
            center += state.u[i][rho] / start.u[i][rho] - 1;
        }
        auto const &z = run.stats;
        std::cout << ',' << dilation / (rate * init.r2) << ',' << axial / (rate * init.r2)
                  << ',' << radial / (rate * rate * init.r2)
                  << ',' << std::sqrt((now.r2 / now.mass) / (init.r2 / init.mass)) - 1
                  << ',' << center / 8 << ',' << inertia / init.r2
                  << ',' << (now.angular[2] - init.angular[2]) / init.angular[2]
                  << ',' << metrics.massBalance << ',' << metrics.energyBalance
                  << ',' << metrics.angular / magnitude(init.angular)
                  << ',' << state.escapedMass / init.mass << ',' << now.external / init.mass
                  << ',' << z.stages << ',' << z.limited << ',' << z.interior << ',' << z.cuts
                  << ',' << z.shortfalls << ',' << z.fallbacks << ',' << z.retries
                  << ',' << z.limitedSpeeds << ',' << z.redistributions;
    }
};
}    // namespace

int main(int argc, char **argv) try {
    if (argc != 2 || (std::string(argv[1]) != "old" && std::string(argv[1]) != "mixed"))
        throw std::invalid_argument("Expected old or mixed");
    auto const opts = hermiteOptions();
    if (!opts.independent || !opts.james || opts.degree != 3 || !useSimdSmoother())
        throw std::invalid_argument("Expected jet3 and the SIMD smoother");
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Mesh m(16);
    LaneEmden le;
    V const spin{0., 0., .09};
    State start(m.n), model(m.n);
    initialize(m, start, le, false, spin);
    std::cerr << std::setprecision(17) << "Serial field matched. Initial SCF complete.\n";
    // Fit before the impulse so the well-balanced reference is exactly the
    // one from the equilibrium control. The impulse leaves rho and phi alone.
    auto const fit = recover(m, StarIntegrals(m, start.u), model);
    Totals const equilibrium(m, start, start);
    double const tdyn = std::sqrt(std::pow(le.surface, 3) / (G * double(equilibrium.mass)));
    double const rate = amplitude / tdyn;
    double const vmax = perturb(m, start, rate);
    Totals const init(m, start, start);
    long double const kick = .5L * rate * rate * init.r2;
    long double const angular = (init.angular[2] - equilibrium.angular[2]) / equilibrium.angular[2];
    long double const added = (init.etot - equilibrium.etot) / kick;
    std::cerr << "tdyn " << tdyn << " surface velocity " << rate * le.surface << " kick " << kick
              << " energy ratio " << added << " relative Lz change " << angular << '\n';
    if (init.mass != equilibrium.mass || !(std::abs(angular) < 1.e-13) ||
        !(std::abs(added - 1) < 1.e-7))
        throw std::runtime_error("Initial impulse failed conservation checks");

    int const count = int(std::ceil(tdyn * 3 * (std::sqrt(gm) + vmax) / (m.h * .24)));
    double const dt = tdyn / count, period = 2 * std::numbers::pi / spin[2];
    int const steps = int(std::ceil(period / dt));
    std::cerr << "Steps " << steps << " per dynamical time " << count << " dt " << dt << '\n';
    Trajectory on(m, start, model, fit.spin, false), off(m, start, model, fit.spin, true);
    State a(m.n), b(m.n), anchor(m.n);
    std::cout << std::setprecision(17) << "projection,step,time,t_dyn,turns,amplitude";
    for (auto prefix : {"on_", "off_"})
        for (auto name : {"dilation", "axial", "radial_ke", "drms", "center", "dIz", "dLz",
                 "mass_err", "energy_err", "L_err", "escaped", "external", "stages", "limited",
                 "interior", "cuts", "shortfalls", "fallbacks", "retries", "speed_caps",
                 "redistributions"})
            std::cout << ',' << prefix << name;
    std::cout << '\n';
    for (int k = 0; k <= steps; ++k) {
        double const time = k == steps ? period : k * dt;
        if (k) {
            double const step = k == steps ? period - (k - 1) * dt : dt;
            on.advance(step, a, b, anchor);
            off.advance(step, a, b, anchor);
            if (off.run.stats.limited)
                throw std::runtime_error("Limiter active in bypass control");
        }
        std::cout << argv[1] << ',' << k << ',' << time << ',' << time / tdyn << ','
                  << time / period << ',' << amplitude;
        on.write(m, start, init, rate);
        off.write(m, start, init, rate);
        std::cout << std::endl;
        if (!std::cout)
            throw std::runtime_error("Cannot write radial history");
    }
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
