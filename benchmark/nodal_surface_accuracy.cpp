// Independent moving-star error study. See the companion profile generator.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#define main nodal_star_main
#include "nodal_star_3d.cpp"
#undef main

namespace {
struct Profile {
    int n, modes;
    double mass, omega;
    Values data;
    explicit Profile(char const *path) {
        std::ifstream input(path, std::ios::binary);
        if (!(input >> n >> modes >> mass >> omega) || input.get() != '\n' || n < 4 || n > 65536 ||
            modes < 1 || modes > 128 || !(mass > 0))
            throw std::runtime_error("invalid profile header");
        data.resize((n + 1) * modes);
        if (!input.read(reinterpret_cast<char *>(data.data()), data.size() * sizeof(double)))
            throw std::runtime_error("incomplete profile data");
    }
    // Interpolate signed enthalpy before taking its positive part.
    double enthalpy(V const &x) const {
        double const r = std::sqrt(norm2(x));
        if (r >= 5.)
            return -1.;
        if (r == 0.)
            return 1.;
        double const mu = x[2] / r, s = r * (n / 5.);
        int const j = std::clamp(int(s) - 1, 0, n - 3);
        double const t = s - j;
        std::array<double, 4> const b{(1 - t) * (2 - t) * (3 - t) / 6, t * (2 - t) * (3 - t) / 2,
            t * (t - 1) * (3 - t) / 2, t * (t - 1) * (t - 2) / 6};
        double odd = 0., even = 1., h = 0.;
        for (int k = 0; k < modes; ++k) {
            if (k) {
                int const l = 2 * k;
                odd = ((2 * l - 3) * mu * even - (l - 2) * odd) / (l - 1);
                even = ((2 * l - 1) * mu * odd - (l - 1) * even) / l;
            }
            double z = 0;
            for (int d = 0; d < 4; d++)
                z += b[d] * data[(j + d) * modes + k];
            h += even * z;
        }
        return h;
    }
    V velocity(V const &x, double boost) const {
        return {boost - omega * x[1], omega * x[0], 0.};
    }
    U sample(V const &x, double boost) const {
        U u = gas(enthalpy(x));
        auto const v = velocity(x, boost);
        for (int d = 0; d < 3; ++d)
            u[d] = v[d] * u[rho];
        u[E] += .5 * u[rho] * norm2(v);
        return u;
    }
};
struct Error {
    long double l1 = 0, l2 = 0, ref2 = 0, mass = 0, dp = 0, p0 = 0, velocity = 0, momentum = 0,
                signal = 0;
    long double shell = 0, shellMass = 0, outside = 0, model = 0, refGap = 0, near = 0, core = 0,
                far = 0;
    long double change = 0, shellChange = 0, tracer = 0, tracerSignal = 0, tracerBand = 0,
                drift = 0, tracer0 = 0;
    double maximum = 0, refMax = 0, heat = std::numeric_limits<double>::infinity();
    Error(Mesh const &m, State const &s, State const &start, State const &background,
        Profile const &p, Profile const &coarse, double speed, double time, bool dye) {
        double const offset = speed * time;
        double const cosine = dye ? std::cos(p.omega * time) : 1.;
        double const sine = dye ? std::sin(p.omega * time) : 0.;
        for (int i = 0; i < m.n; ++i) {
            V x = m.geo[i].x;
            x[0] -= offset;
            auto const &u = s.u[i];
            check(u, "final gas");
            double const w = m.geo[i].w, h = p.enthalpy(x);
            double const target = power32(std::max(0., h)), pressure0 = .4 * target * h;
            double const e = std::abs(u[rho] - target);
            double const ref = std::abs(target - power32(std::max(0., coarse.enthalpy(x))));
            refGap += w * ref;
            refMax = std::max(refMax, ref);
            mass += w * target;
            double const initial = power32(std::max(0., p.enthalpy(m.geo[i].x)));
            signal += w * std::abs(initial - target);
            double const diffRho = (u[rho] - start.u[i][rho]) - (target - initial);
            change += w * std::abs(diffRho);
            drift += w * std::abs(u[rho] - start.u[i][rho]);
            if (std::abs(h) <= .05)
                shellChange += w * std::abs(diffRho);
            if (dye) {
                double const x0 = x[0] * cosine + x[1] * sine;
                double const tau0 = start.u[i][tau] / (1 + .05 * x[0]);
                double const exact = tau0 * (1 + .05 * x0);
                double const error = w * std::abs(u[tau] - exact);
                tracer += error;
                tracer0 += w * tau0;
                tracerSignal += w * std::abs(exact - start.u[i][tau]);
                if (std::abs(h) <= .05)
                    tracerBand += error;
            }
            l1 += w * e;
            l2 += w * e * e;
            ref2 += w * target * target;
            maximum = std::max(maximum, e);
            dp += w * std::abs(pressure0 - pressure(u));
            p0 += w * pressure0;
            model += w * std::abs(start.u[i][rho] - background.u[i][rho]);
            if (h <= 0)
                outside += w * u[rho];
            if (std::abs(h) <= .05) {
                shell += w * e;
                shellMass += w * target;
                if (h <= 0)
                    near += w * u[rho];
            } else if (h > .05)
                core += w * e;
            else
                far += w * e;
            V const v = p.velocity(x, speed);
            V diff{};
            for (int d = 0; d < 3; ++d)
                diff[d] = u[d] - target * v[d];
            momentum += w * std::sqrt(norm2(diff));
            if (u[rho]) {
                heat = std::min(heat, internalEnergy(u));
                for (int d = 0; d < 3; ++d)
                    diff[d] = u[d] / u[rho] - v[d];
                velocity += w * u[rho] * norm2(diff);
            }
        }
    }
};
}    // namespace
int main(int argc, char **argv) try {
    if (argc != 8)
        throw std::invalid_argument(
            "LLF|HLLC elements full|lift|base steps speed end_time continuum|discrete|dye");
    std::string const solver = argv[1], variant = argv[3];
    int const M = std::stoi(argv[2]), steps = std::stoi(argv[4]);
    double const speed = std::stod(argv[5]), end = std::stod(argv[6]);
    if ((solver != "LLF" && solver != "HLLC") ||
        (variant != "full" && variant != "lift" && variant != "base") || M < 6 || M > 32 || M % 2 ||
        steps < 1 || !(end > 0) || !(std::abs(speed) * end < 1.))
        throw std::invalid_argument("bad case");
    globalOptions.hydro.dualEnergy.pressureSwitch = 0;
    Profile const profile("fine.bin"), coarse("coarse.bin");
    std::string const initial = argv[7];
    bool const dye = initial == "dye";
    if ((dye && speed != 0.) || (!dye && initial != "discrete" && initial != "continuum"))
        throw std::invalid_argument("bad initial profile");
    Mesh m(M);
    State s(m.n), model(m.n);
    if (initial == "continuum") {
        for (int i = 0; i < m.n; ++i)
            s.u[i] = profile.sample(m.geo[i].x, speed);
        m.field(s);
    } else {
        initialize(m, s, LaneEmden{}, false, {0., 0., profile.omega});
        for (int i = 0; i < m.n; i++) {
            auto &u = s.u[i];
            if (dye)
                u[tau] *= 1 + .05 * m.geo[i].x[0];
            else {
                u[E] += speed * (u[0] + .5 * speed * u[rho]);
                u[0] += speed * u[rho];
            }
        }
    }
    auto const fit = recover(m, StarIntegrals(m, s.u), model);
    State const start = s;
    Totals const init(m, s, start);
    Run run(m, solver == "HLLC", true, false);
    run.setReference(model, fit.spin);
    run.conserveAngular = run.conserveMomentum = run.neighborHeat = true;
    run.transport = Transport::directed;
    run.surfacePenalty = variant == "full";
    run.effectiveLift = variant != "base";
    State a(m.n), b(m.n), anchor(m.n);
    double const dt = end / steps;
    std::cout
        << std::scientific << std::setprecision(15)
        << "solver,M,variant,steps,speed,end,step,t,h,dt,mass0,profile_mass,fit_omega,fit_residual,"
           "model_l1,"
           "rho_l1,rho_l2,rho_max,pressure_l1,velocity_rms,momentum_l1,shell_l1,shell_mass,shell_"
           "relative,"
           "core_l1,far_l1,exterior_mass,near_exterior,signal,quadrature_floor,reference_l1,"
           "reference_max,"
           "com_error,mass_error,energy_error,P_error,L_error,peak_mass,peak_energy,peak_P,peak_L,"
           "min_heat,stages,fallbacks,splits,shortfalls,interior,surface,active,limited,cuts,wet,"
           "escaped_mass,escaped_energy,initial,change_l1,shell_change,tracer_l1,tracer_signal,"
           "tracer_shell,drift_l1,redistributions,redistributed,"
           "speed_limited,returned_energy,max_limited_specific,neighbor_transfers,"
           "face_returns,face_energy,rounding_energy,saturated,residual_heat,"
           "max_reserve_courant,max_reserve_specific\n";
    Metrics peak;
    for (int k = 0; k <= steps; ++k) {
        if (k)
            run.advance(s, dt, a, b, anchor);
        Totals const now(m, s, start);
        peak.update(m, s, now, start, init);
        if (k != 0 && k != steps && 2 * k != steps)
            continue;
        double const t = k * dt;
        Error const e(m, s, start, model, profile, coarse, speed, t, dye);
        Metrics cur;
        cur.update(m, s, now, start, init);
        auto const &z = run.stats;
        long double const l0 = magnitude(init.angular);
        double const minHeat = std::min({e.heat, z.work.minThermal, z.mixing.minThermal,
            z.transport.minThermal, z.flux.minHeat, z.momentum.minThermal});
        std::cout << solver << ',' << M << ',' << variant << ',' << steps << ',' << speed << ','
                  << end << ',' << k;
        auto write = [&](auto... args) { ((std::cout << ',' << args), ...); };
        write(t, m.h, dt, init.mass, profile.mass, fit.spin[2], fit.residual, e.model / init.mass,
            e.l1 / profile.mass, std::sqrt(e.l2 / e.ref2), e.maximum, e.dp / e.p0,
            std::sqrt(e.velocity / now.mass), e.momentum / profile.mass, e.shell / profile.mass,
            e.shellMass / profile.mass, e.shell / e.shellMass, e.core / profile.mass,
            e.far / profile.mass, e.outside / profile.mass, e.near / profile.mass,
            e.signal / profile.mass, std::abs(e.mass - init.mass + s.escapedMass) / profile.mass,
            e.refGap / profile.mass, e.refMax,
            now.com[0] / now.mass - init.com[0] / init.mass - speed * t, cur.massBalance,
            cur.energyBalance, cur.balance, cur.angular / l0, peak.massBalance, peak.energyBalance,
            peak.balance, peak.angular / l0, minHeat, z.stages, z.fallbacks, z.retries,
            z.shortfalls, z.interior, z.surface, z.active, z.limited, z.cuts, now.wet,
            s.escapedMass / init.mass, s.escapedEnergy / std::abs(init.etot), initial,
            e.change / profile.mass, e.shellChange / profile.mass, dye ? e.tracer / e.tracer0 : 0.L,
            dye ? e.tracerSignal / e.tracer0 : 0.L, dye ? e.tracerBand / e.tracer0 : 0.L,
            e.drift / profile.mass, z.redistributions, z.redistributed / profile.mass,
            z.limitedSpeeds, z.returnedEnergy / std::abs(init.etot), z.peakLimitedSpecific,
            z.neighborTransfers, z.faceReturns, z.faceEnergy / std::abs(init.etot),
            z.roundingEnergy / std::abs(init.etot), z.saturated, z.residualHeat / std::abs(init.etot),
            z.maxReserveCourant, z.maxReserveSpecific);
        std::cout << std::endl;
    }
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
