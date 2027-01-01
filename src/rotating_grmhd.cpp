// Uniform-grid evolution. No live magnetosphere or AMR.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "rotating_grmhd_data.hpp"
#include "rotating_grmhd_surface.hpp"

namespace {

struct Options {
    double spin = .01509, current = .005, moment = .005, floor = 1e-9;
    double length = 24, end = .01, rho = 0, cfl = .15, pulse = 0;
    int cells = 8, radial = 192, modes = 8, interval = 0;
    bool hybrid = false, seed = false, dynamic = false, balance = false;
    bool balanceStar = false, fixedExterior = false;
};

Options parse(int argc, char **argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::string_view const arg(argv[i]);
        auto read = [&](std::string_view key, auto &v) {
            if (!arg.starts_with(key)) {
                return false;
            }
            auto const *end = arg.data() + arg.size();
            auto const result = std::from_chars(arg.data() + key.size(), end, v);
            if (result.ec != std::errc{} || result.ptr != end || !std::isfinite(v)) {
                throw std::invalid_argument("Invalid numeric option");
            }
            return true;
        };
        if (arg == "--bsk24") {
            o.hybrid = true;
        } else if (arg == "--seed") {
            o.seed = true;
        } else if (arg == "--dynamic") {
            o.dynamic = true;
        } else if (arg == "--balance-hydro") {
            o.balance = true;
        } else if (arg == "--balance-star") {
            o.balanceStar = true;
        } else if (arg == "--fixed-exterior") {
            o.fixedExterior = true;
        } else if (!read("--pulse=", o.pulse) && !read("--cfl=", o.cfl) &&
            !read("--omega=", o.spin) && !read("--current=", o.current) &&
            !read("--moment=", o.moment) && !read("--floor=", o.floor) &&
            !read("--length=", o.length) && !read("--time=", o.end) &&
            !read("--rho=", o.rho) && !read("--cells=", o.cells) &&
            !read("--radial=", o.radial) && !read("--modes=", o.modes) &&
            !read("--report-steps=", o.interval)) {
            throw std::invalid_argument("Unknown rotating_grmhd option");
        }
    }
    if (o.rho == 0) {
        o.rho = o.hybrid ? valencia::bsk24CentralDensity : tov::centralDensity;
    }
    if (!(o.cells >= 4 && o.cells % 2 == 0 && o.length > 0 && o.end >= 0 && o.interval >= 0 &&
            o.floor > 0 && 1.01 * o.floor < o.rho)) {
        throw std::invalid_argument("Expected an even grid >=4, positive box and dilute floor");
    }
    if (!(o.cfl > 0 && o.cfl <= 1 && std::abs(o.pulse) < 1)) {
        throw std::invalid_argument("Expected 0 < CFL <= 1 and |pulse| < 1");
    }
    if (o.hybrid && o.pulse < 0) {
        throw std::invalid_argument("A negative pressure pulse would put BSk24 below its cold curve");
    }
    if (o.balanceStar && (o.dynamic || o.seed || o.balance)) {
        throw std::invalid_argument("Stellar balance needs a fixed metric and an aligned model");
    }
    if (o.fixedExterior && !o.balanceStar) {
        throw std::invalid_argument("Fixed exterior requires --balance-star");
    }
    return o;
}

using Grid = fo_ccz4::Dg<3, 2, tov::StellarSystem>;

struct StationaryFluid {
    std::vector<grmhd::Conserved> fluid;

    auto const &trace(std::size_t cell, int node) const {
        return fluid[8 * cell + node];
    }
};

template <class Star>
struct Pulsed {
    Star const &star;
    double amplitude, rhoC;

    tov::MagneticSample sample(grmhd::Vector const &x) const {
        auto s = star.sample(x);
        double const r = s.rho / rhoC;
        // Pressure-only perturbation, tapered smoothly to zero in the envelope.
        s.pressure *= 1 + amplitude * r * r;
        return s;
    }
};

struct Measures {
    double mass{}, spin{}, density{}, energy{}, magnetic{}, div{}, h{}, m{};
};

Measures measure(Grid const &grid, double length, valencia::Eos eos) {
    Measures a;
    double const mid = length * .5;
    constexpr int offset = fo_ccz4::State{}.size() + grmhd::magnetic;
    int centers = 0;
    grid.forEachNodeWithGradient<offset>([&](auto const &x, auto const &u, double weight,
        fo_ccz4::Gradient const &du, double div) {
        grmhd::Point const gas(u.geometry, u.fluid, eos);
        if (std::all_of(x.begin(), x.end(), [&](double coord) {
            return std::abs(coord - mid) <= 4 * std::numeric_limits<double>::epsilon() * mid;
        })) {
            ++centers;
            a.density += gas.primitive.rho;
        }
        a.mass += weight * u.fluid[grmhd::mass];
        a.energy += weight * u.fluid[grmhd::tau];
        for (int i = 0; i < 3; ++i) {
            a.magnetic += weight * u.fluid[grmhd::magnetic + i] * gas.lowerMagnetic[i];
        }
        a.spin += weight * ((x[0] - mid) * u.fluid[1] - (x[1] - mid) * u.fluid[0]);
        div /= gas.volume;
        a.div += weight * div * div;
        auto const c = grmhd::constraints(u.geometry, du, gas);
        a.h += weight * c.hamiltonian * c.hamiltonian;
        for (double const v : c.momentum) {
            a.m += weight * v * v;
        }
    });
    if (centers != 8) {
        throw std::logic_error("Expected eight central Lobatto traces");
    }
    a.density /= centers;
    a.energy += a.mass;
    a.magnetic *= .5;
    double const volume = length * length * length;
    a.div = std::sqrt(a.div / volume);
    a.h = std::sqrt(a.h / volume);
    a.m = std::sqrt(a.m / volume);
    return a;
}

template <class Star>
void evolve(Options const &o, Star const &star, tov::Equilibrium const &q, valencia::Eos eos,
    tov::RotatingStar const *hydro) {
    if (q.equator >= o.length * .5) {
        throw std::invalid_argument("Box must enclose the star");
    }
    std::printf("model=%s eos=%s omega=%.12g cells=%d floor=%.12g M=%.12g J=%.12g "
        "Re=%.12g re=%.12g rp=%.12g update=%.5g balance=%s cfl=%g pulse=%g exterior=%s\n",
        o.seed ? "perturbed" : "aligned", o.hybrid ? "bsk24" : "poly", o.spin, o.cells,
        o.floor, q.mass, q.angularMomentum, q.circumferentialRadius, q.equator, q.pole, q.residual,
        o.balanceStar ? "star" : (o.balance ? "hydro" : "none"), o.cfl, o.pulse,
        o.fixedExterior ? "fixed" : "live");
    grmhd::Parameters const p{.gamma = eos.gamma, .fixedMetric = !o.dynamic,
        .atmosphere = {o.floor, tov::kappa * o.floor * o.floor, 1.01, 1}, .hybrid = eos.hybrid};
    tov::SurfaceExchange exchange;
    tov::StellarSystem::Parameters const settings{p, o.fixedExterior ? &exchange : nullptr};
    Grid grid(o.cells, settings, {.length = o.length, .periodic = false});
    StationaryFluid stationary;
    if (o.pulse == 0 || (o.balanceStar && o.end > 0)) {
        tov::initializeMagnetic(grid, star, o.cells, o.length, p);
    }
    if (o.balanceStar && o.end > 0) {
        // Only the unperturbed fixed-metric aligned model defines the reference.
        // The hydro seed and any subsequent forcing remain live.
        stationary.fluid.reserve(8ULL * o.cells * o.cells * o.cells);
        grid.forEachNode([&](auto const &, grmhd::State const &u, double) {
            stationary.fluid.push_back(u.fluid);
        });
    }
    if (o.pulse != 0) {
        tov::initializeMagnetic(grid, Pulsed<Star>{star, o.pulse, o.rho}, o.cells, o.length, p);
    }
    auto const initial = measure(grid, o.length, eos);
    double const floorMass = grid.statistics().massChange;
    double const floorTau = grid.statistics().energyChange;
    // The separate hydro-only control leaves the full magnetic force live.
    auto reference = [&](grmhd::Vector x) {
        for (double &v : x) {
            v -= .5 * o.length;
        }
        auto const s = hydro->sample(x);
        grmhd::State u{s.geometry, {}};
        if (s.rho > p.atmosphere.cutoff * p.atmosphere.density) {
            u.fluid = grmhd::fromPrimitive(s.geometry, {s.rho, s.velocity, s.pressure, {}, 0}, eos);
        }
        // Coupled::projectEquilibrium applies the same projection and atmosphere.
        return u;
    };
    double time = 0;
    long long steps = 0;
    auto report = [&] {
        auto const last = steps ? measure(grid, o.length, eos) : initial;
        std::printf("steps=%lld time=%.12g rotations=%.9g Mb0=%.12g dMb=%.9g floorMass=%.9g "
            "J0=%.12g dJ=%.9g rho0=%.12g drho=%.9g divB0=%.9g divB=%.9g "
            "H0=%.9g H=%.9g Mom0=%.9g Mom=%.9g "
            "E0=%.12g dE=%.9g Emag0=%.12g dEmag=%.9g floorTau=%.9g netBoundary=%.9g", steps, time,
            time * std::abs(o.spin) / (2 * std::numbers::pi), initial.mass, last.mass - initial.mass,
            grid.statistics().massChange - floorMass, initial.spin, last.spin - initial.spin,
            initial.density, last.density - initial.density, initial.div, last.div, initial.h,
            last.h, initial.m, last.m, initial.energy, last.energy - initial.energy,
            initial.magnetic, last.magnetic - initial.magnetic, grid.statistics().energyChange - floorTau,
            last.mass - initial.mass - (grid.statistics().massChange - floorMass) - exchange.exteriorMass);
        if (o.fixedExterior) {
            std::printf(" exteriorMass=%.9g exteriorTau=%.9g exteriorJ=%.9g transferJ=%.9g rejected=%zu",
                exchange.exteriorMass, exchange.exteriorTau, exchange.exteriorJ, exchange.transferJ,
                exchange.rejected);
        }
        std::putchar('\n');
        std::fflush(stdout);
    };
    while (time < o.end) {
        double const dt = std::min(grid.stableStep(o.cfl), o.end - time);
        if (!(time + dt > time)) {
            throw std::runtime_error("Time step did not advance");
        }
        if (o.balanceStar) {
            grid.stepBalanced(dt, stationary);
        } else if (hydro) {
            grid.stepBalanced(dt, reference);
        } else {
            grid.step(dt);
        }
        time += dt;
        ++steps;
        if (o.interval && steps % o.interval == 0 && time < o.end) {
            report();
        }
    }
    report();
}

} // namespace

int main(int argc, char **argv) try {
    auto const o = parse(argc, argv);
    valencia::Eos const eos(o.hybrid ? 1.75 : 2, o.hybrid);
    if (o.seed) {
        tov::RotatingStar const star(o.spin, eos, o.rho, o.radial, o.modes);
        evolve(o, tov::DipoleSeed(star, o.moment), star.equilibrium(), eos,
            o.balance ? &star : nullptr);
    } else {
        tov::MagneticStar const star(o.spin, o.current, eos, o.rho, o.radial, o.modes);
        auto const &q = star.equilibrium();
        std::printf("current=%.12g Bc=%.12g Bp=%.12g moment=%.12g Mb=%.12g\n",
            o.current, q.centralField, q.polarField, q.moment, q.baryonMass);
        std::optional<tov::RotatingStar> hydro;
        if (o.balance && o.end > 0) {
            hydro.emplace(o.spin, eos, o.rho, o.radial, o.modes);
        }
        evolve(o, star, q, eos, hydro ? &*hydro : nullptr);
    }
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "rotating_grmhd failed: %s\n", e.what());
    return 1;
}
