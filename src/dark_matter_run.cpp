#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "checkpoint.hpp"
#include "constants.hpp"
#include "dark_matter.hpp"
#include "dark_matter_io.hpp"
#include "dark_matter_run.hpp"
#include "lpt.hpp"
#include "options.hpp"
#include "pending_output.hpp"
#include "problems.hpp"
#include "random.hpp"

namespace problems {

using dark_matter::Particle;
using dark_matter::Snapshot;

std::vector<Particle> initialParticles(Options const &options, double length) {
    auto const [total, count] = options.initial;
    if (count == 0 || count > std::vector<Particle>().max_size() ||
        !(total > 0 && std::isfinite(total))) {
        throw std::invalid_argument(
            "Dark matter requires positive particleCount and totalMass");
    }
    double const mass = total / count;
    std::vector<Particle> particles;
    if (options.run.mode == "wave") {
        // A cold, sinusoidally displaced lattice, with one wavelength in x.
        std::size_t const n = std::llround(std::cbrt(double(count)));
        if (n * n * n != count || n < 2) {
            throw std::invalid_argument("Dark matter wave needs a cubic particleCount >= 8");
        }
        particles.reserve(count);
        double const h = length / n;
        double const k = 2 * std::numbers::pi;
        for (std::size_t i = 0; i < n; ++i) {
            double const q = (i + 0.5) / n;
            double const x = length * (q - 0.05 * std::sin(k * q) / k);
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t l = 0; l < n; ++l) {
                    particles.push_back({{x, (j + 0.5) * h, (l + 0.5) * h}, {}, mass});
                }
            }
        }
    } else {
        particles.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            auto x = randomUnitVector3D();
            double const radius = 0.25 * std::cbrt(rand1());
            for (double &coordinate : x) {
                coordinate = length * (0.5 + radius * coordinate);
            }
            particles.push_back({x, {}, mass});
        }
    }
    return particles;
}

void particleSnapshot(std::string const &base, Snapshot step, std::span<Particle const> particles) {
    auto const filename = base + "." + std::to_string(step.cycle) + ".csv";
    output_detail::PendingOutput pending(filename + ".tmp");
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(pending.path, std::ios::noreplace);
    pending.owned = true;
    out << std::setprecision(17) << "id,time,a,mass,x,y,z,px,py,pz\n";
    std::size_t id = 0;
    for (auto const &[position, momentum, mass] : particles) {
        out << id++ << ',' << step.time << ',' << step.expansion.a << ',' << mass;
        for (double x : position) {
            out << ',' << x;
        }
        for (double p : momentum) {
            out << ',' << p;
        }
        out << '\n';
    }
    out.close();
    pending.publish(filename);
}

namespace {

    void report(Snapshot step, std::span<Particle const> particles,
        dark_matter::Evolution const &evolution, gravity::Method method) {
        double const a = step.expansion.a;
        auto const [mass, momentum, kinetic] = ParticleTotals(particles, a);
        std::printf("steps=%d time=%.17g scale_factor=%.15g particles=%zu mass=%.15Lg "
                    "px=%.9g py=%.9g pz=%.9g kinetic_energy=%.15g potential_energy=%.15g ",
            step.cycle, step.time, a, particles.size(), mass, momentum[0], momentum[1], momentum[2],
            kinetic, evolution.potentialEnergy() / a);
        if (method == gravity::Method::fmm)
            std::puts("solver=fmm");
        else
            std::printf("residual=%.9g\n", evolution.residual());
    }

}    // namespace

void runDarkMatter(Options const &options) {
    if (options.amr.distributed || options.amr.levels || options.amr.layout == "octree" ||
        options.hydro.integrator != "rk" || options.hydro.eos != "ideal" ||
        options.grid.omega.rotating()) {
        throw std::invalid_argument("Dark matter requires a uniform nonrotating local mesh");
    }
    auto const &mode = options.run.mode;
    if (!mode.empty() && mode != "sphere" && mode != "wave" && mode != "2lpt") {
        throw std::invalid_argument("Dark matter mode must be sphere, wave or 2lpt");
    }
    auto const &grid = options.grid;
    dark_matter::Parameters const config{grid.cellsPerAxis ? grid.cellsPerAxis : 32,
        grid.order ? grid.order : 2, grid.boxLength, getCodeConstants().g, grid.scale,
        options.gravity.solver};
    double const end = options.run.finalTime ? options.run.finalTime : 1.;
    if (!(end > 0 && std::isfinite(end) && config.length > 0 && std::isfinite(config.length))) {
        throw std::invalid_argument("Invalid dark matter final time or box length");
    }
    auto const &checkpoint = options.checkpoint;
    std::vector<Particle> particles;
    Snapshot step{0, 0., grid.scale.at(0)};
    grid.scale.at(end);    // Reject evolution through a singularity before creating output.
    if (!checkpoint.restart.empty()) {
        step = dark_matter::readCheckpoint(checkpoint.restart, config, end, particles);
    } else if (mode == "2lpt") {
#ifdef ASTROTIGER_DISTRIBUTED_2LPT
        particles = dark_matter::generate2LptDistributed(options.lpt, step.expansion.a,
            config.length, options.initial.particleCount, config.constant);
#else
        particles = dark_matter::generate2Lpt(options.lpt, step.expansion.a, config.length,
            options.initial.particleCount, config.constant);
#endif
    } else {
        particles = initialParticles(options, config.length);
    }
    dark_matter::Evolution evolution(
        particles, config.width, config.length, config.constant, config.order, config.method);
    std::printf("problem=dark_matter final_time=%.12g width=%d order=%d integrator=kdk "
                "gravity=periodic\n",
        end, config.width, config.order);
    if (options.output.enabled) {
        particleSnapshot("dark_matter", step, particles);
    }
    while (step.time < end) {
        step.cycle = checkpoint::nextCycle(step.cycle);
        double const remaining = end - step.time;
        double const dt = evolution.advance(grid.scale, step.expansion, remaining);
        if (!(step.time + dt > step.time)) {
            throw std::runtime_error("Dark matter time step stalled");
        }
        step.time = dt == remaining ? end : step.time + dt;
        if (options.output.enabled) {
            if (checkpoint.interval &&
                (step.cycle % checkpoint.interval == 0 || step.time >= end)) {
                dark_matter::writeCheckpoint(
                    "dark_matter." + std::to_string(step.cycle) + ".chk.h5", config, step,
                    particles);
            }
            int const every = options.output.interval;
            if (step.time >= end || (every && step.cycle % every == 0)) {
                particleSnapshot("dark_matter", step, particles);
            }
        }
    }
    report(step, particles, evolution, config.method);
}

}    // namespace problems
