#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <iomanip>
#include <numbers>
#include <optional>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "checkpoint.hpp"
#include "constants.hpp"
#include "dark_matter.hpp"
#include "dark_matter_io.hpp"
#include "dark_matter_stream.hpp"
#include "lightcone.hpp"
#include "lpt.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "random.hpp"
#include "rockstar.hpp"

namespace problems {

using dark_matter::Particle;
using dark_matter::Snapshot;

std::size_t initialWaveWidth(Options const &options) {
    auto const [total, count] = options.initial;
    if (count == 0 || count > std::vector<Particle>().max_size() ||
        !(total > 0 && std::isfinite(total))) {
        throw std::invalid_argument(
            "Dark matter requires positive particleCount and totalMass");
    }
    if (options.run.mode == "wave" || options.run.mode == "boosted_wave") {
        // A cold, sinusoidally displaced lattice, with one wavelength in x.
        std::size_t const n = std::llround(std::cbrt(double(count)));
        if (n * n * n != count || n < 2) {
            throw std::invalid_argument("Dark matter wave needs a cubic particleCount >= 8");
        }
        return n;
    }
    return 0;
}

std::vector<Particle> initialParticles(Options const &options, double length) {
    auto const n = initialWaveWidth(options);
    std::vector<Particle> particles(options.initial.particleCount);
    initialParticleBlock(options, length, n, 0, particles);
    return particles;
}

static void generateParticles(Options const &options, double length, std::size_t n,
    std::size_t first, std::size_t count, std::mt19937_64 *engine, auto const &put) {
    double const mass = options.initial.totalMass / options.initial.particleCount;
    if (n) {
        double const h = length / n;
        double const k = 2 * std::numbers::pi;
        for (std::size_t id = first; id < first + count;) {
            auto const i = id / (n * n);
            double const q = (i + 0.5) / n;
            double const x = length * (q - 0.05 * std::sin(k * q) / k);
            auto const last = std::min((i + 1) * n * n, first + count);
            for (; id < last; ++id) {
                put(id - first, {{x, (id / n % n + 0.5) * h, (id % n + 0.5) * h}, {}, mass});
            }
        }
    } else {
        for (std::size_t i = 0; i < count; ++i) {
            auto x = engine ? randomUnitVector3D(*engine) : randomUnitVector3D();
            double const radius = 0.25 * std::cbrt(engine ? rand1(*engine) : rand1());
            for (double &coordinate : x) {
                coordinate = length * (0.5 + radius * coordinate);
            }
            put(i, {x, {}, mass});
        }
    }
}

void initialParticleBlock(Options const &options, double length, std::size_t n, std::size_t first,
    std::span<Particle> particles, std::mt19937_64 *engine) {
    generateParticles(options, length, n, first, particles.size(), engine,
        [&](std::size_t i, Particle const &body) { particles[i] = body; });
}

void initialParticleBlock(Options const &options, double length, std::size_t n, std::size_t first,
    dark_matter::ParticleBlock &particles) {
    generateParticles(options, length, n, first, particles.size(), nullptr,
        [&](std::size_t i, Particle const &body) { particles.put(i, body); });
}

// Convert only a bounded chunk to the seven-column external representation.
static void particleChunks(std::size_t count, auto const &apply) {
    std::vector<Particle> buffer(std::min<std::size_t>(count, 4096));
    for (std::size_t i = 0; i < count; i += buffer.size())
        apply(i, std::span(buffer).first(std::min(buffer.size(), count - i)));
}

ParticleCsv::ParticleCsv(std::string const &base, Snapshot step)
  : filename_(base + "." + std::to_string(step.cycle) + ".csv")
  , pending_(filename_ + ".tmp")
  , step_(step) {
    out_.exceptions(std::ios::badbit | std::ios::failbit);
    out_.open(pending_.path, std::ios::noreplace);
    pending_.owned = true;
    out_ << std::setprecision(17) << "id,time,a,mass,x,y,z,px,py,pz\n";
}

void ParticleCsv::append(std::span<Particle const> particles) {
    for (auto const &[position, momentum, mass] : particles) {
        out_ << id_++ << ',' << step_.time << ',' << step_.expansion.a << ',' << mass;
        for (double x : position) {
            out_ << ',' << x;
        }
        for (double p : momentum) {
            out_ << ',' << p;
        }
        out_ << '\n';
    }
}

void ParticleCsv::finish() {
    out_.close();
    pending_.publish(filename_);
}

void particleSnapshot(std::string const &base, Snapshot step, std::span<Particle const> particles) {
    ParticleCsv csv(base, step);
    csv.append(particles);
    csv.finish();
}

static void particleSnapshot(std::string const &base, Snapshot step,
    dark_matter::ParticleBlock const &particles) {
    ParticleCsv csv(base, step);
    particleChunks(particles.size(), [&](std::size_t i, auto chunk) {
        particles.extract(i, chunk);
        csv.append(chunk);
    });
    csv.finish();
}

void reportParticles(Snapshot step, std::size_t count, ParticleTotals const &totals,
    double potential, double residual, gravity::Method method) {
    auto const &[mass, momentum, kinetic] = totals;
    std::printf("steps=%d time=%.17g scale_factor=%.15g particles=%zu mass=%.15Lg "
                "px=%.9g py=%.9g pz=%.9g kinetic_energy=%.15g potential_energy=%.15g ",
        step.cycle, step.time, step.expansion.a, count, mass, momentum[0], momentum[1], momentum[2],
        kinetic, potential / step.expansion.a);
    if (method != gravity::Method::multigrid)
        std::printf("solver=%s\n", gravity::methodName(method));
    else
        std::printf("residual=%.9g\n", residual);
}

void runAmrDarkMatter(double constant, double end);

void runDarkMatter(Options const &options) {
    if (options.amr.levels > 0) {
        runAmrDarkMatter(getCodeConstants().g, options.run.finalTime ? options.run.finalTime : 1.);
        return;
    }
    if (options.amr.layout == "octree" ||
        options.hydro.integrator != "rk" || options.hydro.eos != "ideal" ||
        options.grid.omega.rotating()) {
        throw std::invalid_argument("Dark matter requires a uniform nonrotating mesh");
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
    if (options.amr.distributed) {
        runDistributedDarkMatter(config, end);
        return;
    }
    auto const &checkpoint = options.checkpoint;
    dark_matter::ParticleBlock particles;
    Snapshot step{0, 0., grid.scale.at(0)};
    grid.scale.at(end);    // Reject evolution through a singularity before creating output.
    if (!checkpoint.restart.empty()) {
        dark_matter::CheckpointReader reader(checkpoint.restart, config, end);
        particles.resize(reader.size());
        particleChunks(particles.size(), [&](std::size_t i, auto chunk) {
            reader.read(i, chunk);
            for (auto const &body : chunk)
                particles.put(i++, body);
        });
        step = reader.state();
    } else if (mode == "2lpt") {
#ifdef OCTOII_DISTRIBUTED_2LPT
        particles = dark_matter::generate2LptDistributedBlock(options.lpt, step.expansion.a,
            config.length, options.initial.particleCount, config.constant);
#else
        particles = dark_matter::generate2LptBlock(options.lpt, step.expansion.a, config.length,
            options.initial.particleCount, config.constant);
#endif
    } else {
        auto const wave = initialWaveWidth(options);
        particles.resize(options.initial.particleCount);
        initialParticleBlock(options, config.length, wave, 0, particles);
    }
    std::optional<lightcone::View> view;
    if (options.output.enabled && options.lightcone.enabled)
        view.emplace(options.lightcone, grid.scale, config.length, end, particles.size(),
            step.cycle, step.time, step.expansion);
    dark_matter::Evolution evolution(
        particles, config.width, config.length, config.constant, config.order, config.method);
    std::printf("problem=dark_matter final_time=%.12g width=%d order=%d integrator=kdk "
                "gravity=periodic\n",
        end, config.width, config.order);
    rockstar::Series halos(options.rockstar, {config.length, config.constant, grid.scale});
    auto const snapshot = [&] {
        particleSnapshot("dark_matter", step, particles);
        halos.write("dark_matter", step, particles);
    };
    if (options.output.enabled) {
        snapshot();
    }
    while (step.time < end) {
        step.cycle = checkpoint::nextCycle(step.cycle);
        double const remaining = end - step.time;
        double const dt = evolution.advance(grid.scale, step.expansion, remaining,
            view ? &*view : nullptr);
        if (!(step.time + dt > step.time)) {
            throw std::runtime_error("Dark matter time step stalled");
        }
        step.time = dt == remaining ? end : step.time + dt;
        if (options.output.enabled) {
            bool const save = checkpoint.interval &&
                (step.cycle % checkpoint.interval == 0 || step.time >= end);
            if (view)
                view->finish(step.cycle, save);
            if (save) {
                dark_matter::CheckpointWriter writer(
                    "dark_matter." + std::to_string(step.cycle) + ".chk.h5", config, step,
                    particles.size());
                particleChunks(particles.size(), [&](std::size_t i, auto chunk) {
                    particles.extract(i, chunk);
                    writer.append(chunk);
                });
                writer.finish();
            }
            int const every = options.output.interval;
            if (step.time >= end || (every && step.cycle % every == 0)) {
                snapshot();
            }
        }
    }
    reportParticles(step, particles.size(), ParticleTotals(particles, step.expansion.a),
        evolution.potentialEnergy(), evolution.residual(), config.method);
}

}    // namespace problems
