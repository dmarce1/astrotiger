// Independent primitives, phase, conservation and repartitioned air restarts.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>

#include <H5Cpp.h>

#include "amr_gas.hpp"
#include "amr_io.hpp"
#include "amr_launch.hpp"
#include "amr_workers.hpp"
#include "hydro_initial.hpp"

namespace volume_check {
void check(bool, char const *);
void setup(std::string, int, double);
void compare(amr::AirHydro<3> const &, problems::ResidentMesh<amr::AirHydro<3>> const &);

namespace {
namespace d = amr::distributed;
using Air = amr::AirHydro<3>;
using Gas = problems::ResidentMesh<Air>;
using Kind = amr::Advection;
using Clock = amr::ProfileClock;
using Modes = std::array<std::complex<double>, 3>;
constexpr double pi = std::numbers::pi;
constexpr auto mode = amr::LayoutMode::octree;
constexpr int width = 8;

struct Probe {
    using State = Air::State;
    static constexpr int dimensions = 3;
    static constexpr bool isSrhd = false, isHelmholtz = false;
    std::array<double, 3> x;
    State value{};
    int baseWidth() const { return width; }
    void initialize(auto profile) { value = profile(x); }
    void initializeSpecies(auto &&...) { throw std::logic_error("unexpected species"); }
};

void primitives(std::string const &name, Kind kind) {
    auto const point = [&](std::array<double, 3> q, double rho, double u, double v, double w, double p) {
        Probe probe{q};
        problems::initializePatchGas(probe, name);
        auto const &s = probe.value;
        check(std::abs(s[3] - rho) < 1.e-13 && std::abs(s[0] / rho - u) < 1.e-13 &&
            std::abs(s[1] / rho - v) < 1.e-13 && std::abs(s[2] / rho - w) < 1.e-13 &&
            std::abs(s.getPressure() - p) < 1.e-12 && std::abs(s.energyResidual(1 / rho) - 2.5 * p) < 1.e-10,
            "air primitive mismatch");
    };
    if (kind != Kind::vortex) {
        double const u = kind == Kind::fast ? 142.3 : 1, v = kind == Kind::fast ? -31.4 : -1;
        point({0.5, 0.5, 0.5}, 4, u, v, 1, 2.5);
        point({0.5, 0.5, 0.8}, 1, u, v, 1, 2.5);
        point({0.2, 0.5, 0.5}, 1, u, v, 1, 2.5);
    } else {
        // X=1, Y=0 on either side of the diagonal wrapping seam.
        double const a = 5 / (2 * pi);
        double const rho = std::pow(1 - a * a / 7, 2.5);
        for (double x : {0.05, 0.55})
            point({x, 0.5, x}, rho, 0.5, 1 + a, 0.5, std::pow(rho, 1.4));
        double const u = 0.5 - a / std::sqrt(2.);
        point({0.25, 0.5 + 0.1 / std::sqrt(2.), 0.75}, rho, u, 1, u, std::pow(rho, 1.4));
    }
}

void negatives(std::string const &file, Kind kind) {
    auto const reject = [&](std::string const &path, Kind id) {
        Gas empty(width, 1, mode, 2, {});
        Clock clock{0, -1, id};
        int phase = -1;
        try {
            amr::readCheckpoint(empty, path, 10., std::nullopt, 0, &phase, &clock);
        } catch (std::runtime_error const &) {
            check(!empty.size() && phase == -1 && clock.tau == -1, "failed read published state");
            return;
        }
        throw std::runtime_error("accepted invalid air restart");
    };
    reject(file, kind == Kind::fast ? Kind::slow : Kind::fast);
    if (kind != Kind::vortex) return;
    namespace fs = std::filesystem;
    auto const copy = file + ".corrupt";
    auto const damage = [&](auto change) {
        fs::copy_file(file, copy, fs::copy_options::overwrite_existing);
        {
            H5::H5File h(copy, H5F_ACC_RDWR);
            change(h);
        }
        reject(copy, kind);
        fs::remove(copy);
    };
    damage([](auto &h) { h.removeAttr("refinement_ratio"); });
    damage([](auto &h) { h.removeAttr("advected_profile"); });
    for (int cycle : {0, std::numeric_limits<int>::max()})
        damage([&](auto &h) { h.openAttribute("cycle").write(H5::PredType::NATIVE_INT, &cycle); });
    for (auto key : {"advected_tau", "advected_length", "gamma"})
        damage([&](auto &h) {
            double const wrong = 1.;
            h.openAttribute(key).write(H5::PredType::NATIVE_DOUBLE, &wrong);
        });
    damage([](auto &h) {
        double const zero = 0;
        for (auto key : {"time", "advected_tau"})
            h.openAttribute(key).write(H5::PredType::NATIVE_DOUBLE, &zero);
    });
    constexpr int last = std::numeric_limits<int>::max();
    auto const &a = getOptions().amr;
    amr::RegridSchedule const schedule(a, 1);
    problems::Run const run{"", 1., width, 3, false, 0, {}, 0};
    check(d::batchLimit(last - 1, a, run, schedule) == 1, "batch crosses cycle limit");
    try {
        (void)d::batchLimit(last, a, run, schedule);
    } catch (std::overflow_error const &) {
        return;
    }
    throw std::runtime_error("batch past cycle limit");
}

// Integrate each leaf's constant density residual against the first harmonics.
// The tilted core translates in x+z and y, and is uniform along the tube.
Modes measure(Gas const &gas, Kind kind, double time) {
    Modes modes{};
    double low = 1.e30, pressure = low, heat = low, maxError = 0, rhoL1 = 0;
    namespace lh = problems::literature_hydro;
    lh::Domain const coarse("isentropic_vortex_3d", gas.baseWidth());
    lh::Domain const fine("isentropic_vortex_3d", gas.baseWidth() * amr::refinementPower(1));
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const &[level, box] = gas.region(p);
        double const h = 1. / (gas.baseWidth() * amr::refinementPower(level));
        double const sinc = std::sin(pi * h) / (pi * h);
        auto const &fields = gas.state(p);
        forEach(box, [&](auto const &i) {
            Air::State s;
            for (int f = 0; f < 6; ++f) s[f] = fields[f][0][box.flatten(i)];
            double const raw = s.energyResidual(1 / s[3]);
            double const pr = s.getPressure();
            check(s[3] > 0 && s[5] > 0 && raw > 0 && pr > 0 && std::isfinite(pr + raw), "invalid cell mean");
            low = std::min(low, s[3]);
            pressure = std::min(pressure, pr);
            heat = std::min(heat, raw);
            if (kind == Kind::vortex) {
                auto const exact = lh::volumeProfile<Air::State>(level ? fine : coarse, i[0], i[1], i[2], time);
                rhoL1 += h * h * h * std::abs(s[3] - exact[3]);
            } else {
                maxError = std::max(maxError, std::abs(pr - 2.5));
            }
            for (int k = 0; k < 3; ++k) {
                bool const tilt = kind == Kind::vortex && k == 0;
                double const x = i[k] + 0.5 + (tilt ? i[2] + 0.5 : 0);
                modes[k] += (s[3] - 1) * h * h * h * sinc * (tilt ? sinc : 1.) *
                    std::polar(1., 2 * pi * h * x);
            }
        });
    }
    if (kind == Kind::vortex) {
        std::printf("VORTEX width=%d t=%.9g rho_l1=%.9g\n", gas.baseWidth(), time, rhoL1);
        check(std::isfinite(rhoL1), "invalid density error");
    }
    std::printf("AIR kind=%d t=%.9g cells=%zu minRho=%.8g minP=%.8g minHeat=%.8g maxDeltaP=%.5g\n",
        int(kind), time, gas.cells(), low, pressure, heat, maxError);
    std::fflush(stdout);
    if (kind != Kind::vortex) check(maxError < 1.e-6, "lost cube pressure equilibrium");
    return modes;
}

void evolve(std::string name, Kind kind, std::string const &prefix, bool sustained,
    int n = width) {
    bool const vortex = kind == Kind::vortex;
    bool const fast = kind == Kind::fast;
    double const threshold = vortex ? 0.04 : 0.08;
    std::string alias = name;
    std::replace(alias.begin(), alias.end(), '_', '-');
    setup(alias, n, threshold);
    primitives(name, kind);
    Clock clock{0, 0., kind};
    double const length = clock.boxLength();
    // Use one x crossing for cubes and the documented W16 t=1 vortex reference.
    double const extended = fast ? 1. / 142.3 : (vortex && n == width ? 10. : 1.);
    double const end = sustained ? extended : (fast ? .00025 : .01 * length);
    std::string const file = prefix + name + ".h5";
    bool const two = d::sites() == 2;
    Air serial(n, 1, mode, 2);
    problems::initializePatchGas(serial, name);
    auto const initial = serial.totals();
    if (!vortex) check(std::abs(initial[3] - 1.375) < 1.e-12, "wrong cube mass");
    int cycle = 0, changes = 0;
    std::size_t updates = 0, bytes = 0, buffers = 0;
    double drift = 0;
    auto const advance = [&](Gas &gas, double target, int count) {
        double const start = clock.tau;
        auto const result = gas.advance(start, target / length, count, 0., 0., false);
        check(result.time > start && result.time <= target / length && result.cycles > 0 &&
            result.updates == std::size_t(result.cycles) * gas.cells(), "transport step");
        check(two ? result.bytes && result.packets : !result.bytes && !result.packets, "missing halo");
        clock.tau = result.time;
        cycle += result.cycles;
        updates += result.updates;
        bytes += result.bytes;
        buffers += result.packets;
        if (cycle == 1 || !sustained) {
            double const dt = serial.advance(start, target / length);
            check(Air::Grid::stepEndTime(start, dt, target / length) == clock.tau, "serial dt");
            compare(serial, gas);
        }
    };
    Modes reference{};
    {
        Gas gas(n, 1, mode, 2, {});
        gas.create();
        gas.initialize(0.);
        compare(serial, gas);
        check(serial.adapt(threshold) && gas.adapt(threshold), "no air refinement");
        compare(serial, gas);
        reference = measure(gas, kind, 0);
        int const cells = n * n * n;
        check(gas.cells() > cells && gas.cells() < 8 * cells, "expected mixed mesh");
        advance(gas, fast ? .0001 : .005 * length, 1);
        auto const local = problems::gasOwnedUpdates(problems::gasMesh<Air>(gas.key()));
        check(local && (two ? local < updates : local == updates), "remote work");
        std::printf("FIRST %s sites=%zu cells=%zu remote=%zu t=%.17g tau=%.17g\n",
            name.c_str(), d::sites(), gas.cells(), updates - local, length * clock.tau, clock.tau);
        if (!two || (sustained && vortex)) {
            amr::writeCheckpoint(gas, file, cycle, length * clock.tau, std::nullopt, 0, clock);
            if (!two) negatives(file, kind);
        }
    }
    Gas gas(n, 1, mode, 2, {});
    Clock restored{0, -1, kind};
    auto const saved = amr::readCheckpoint(gas, file, end, std::nullopt, 0, nullptr, &restored);
    check(restored.tau == clock.tau && saved.time == clock.tau * length && saved.cycle == cycle, "clock");
    compare(serial, gas);
    std::array<double, 3> const speeds{fast ? 142.3 : 1., fast ? -31.4 : vortex ? 1. : -1., 1.};
    for (int i = sustained ? 1 : 4; i <= 4; ++i) {
        double const target = end * i / 4;
        while (clock.tau < target / length) {
            advance(gas, target, sustained ? 4 - cycle % 4 : 1);
            if (cycle % 4 == 0) {
                bool const changed = gas.adapt(threshold);
                changes += changed;
                if (!sustained) {
                    check(serial.adapt(threshold) == changed, "air regrid");
                    compare(serial, gas);
                }
            }
        }
        auto const totals = gas.totals();
        for (std::size_t f = 0; f < totals.size(); ++f) {
            double const volume = length * length * length;
            double const error = volume * std::abs(totals[f] - initial[f]) /
                std::max(1., volume * std::abs(initial[f]));
            drift = std::max(drift, error);
            check(error < 1.e-10, "nonconservative air evolution");
        }
        auto const modes = measure(gas, kind, target);
        for (int k = 0; k < (vortex ? 2 : 3); ++k) {
            check(std::abs(reference[k]) > .001, "weak initial harmonic");
            auto const ratio = modes[k] / reference[k];
            double const error = std::remainder(std::arg(ratio) - 2 * pi * speeds[k] * target / length, 2 * pi);
            std::printf("MODE k=%d amplitude=%.9g phaseError=%.8g\n", k, std::abs(ratio), error);
            check(std::abs(ratio) > .25 && std::abs(error) < .25, "lost transport signal");
        }
        std::fflush(stdout);
    }
    std::printf("PASS %s cycles=%d regrids=%d updates=%zu haloBytes=%zu buffers=%zu drift=%.4g\n",
        name.c_str(), cycle, changes, updates, bytes, buffers, drift);
    std::fflush(stdout);
}
}    // namespace

void transport(std::string const &prefix, bool sustained) {
    evolve("advected_square_3d", Kind::fast, prefix, sustained);
    evolve("advected_square_slow_3d", Kind::slow, prefix, sustained);
    if (!sustained) evolve("isentropic_vortex_3d", Kind::vortex, prefix, false);
}

void vortexReference(std::string const &prefix, bool coarse) {
    evolve("isentropic_vortex_3d", Kind::vortex, prefix + "reference_", true, coarse ? width : 16);
}
}    // namespace volume_check
