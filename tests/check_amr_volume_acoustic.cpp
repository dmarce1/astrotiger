// Diagnostic and signed-wave controls for the 3D acoustic volume problems.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

#include <H5Cpp.h>
#include <hpx/hpx.hpp>

#include "amr_gas.hpp"
#include "amr_io.hpp"
#include "amr_regrid.hpp"
#include "amr_workers.hpp"
#include "hydro_initial.hpp"

namespace volume_check {
namespace d = amr::distributed;
using Mesh = amr::Hydro3D;
using Resident = problems::ResidentMesh<Mesh>;

void check(bool, char const *);
void setup(std::string, int, double);
void compare(Mesh const &, Resident const &);

namespace {
using Wave = amr::AcousticClock;
constexpr int n = 12;
constexpr auto mode = amr::LayoutMode::octree;
constexpr double twoPi = 2 * std::numbers::pi;

struct Sample {
    using State = Mesh::State;
    static constexpr int dimensions = 3;
    static constexpr bool isSrhd = false, isHelmholtz = false;
    std::array<double, 3> point;
    State value{};
    int baseWidth() const { return n; }
    void initialize(auto profile) { value = profile(point); }
    void initializeSpecies(auto &&...) { throw std::logic_error("unexpected species"); }
};

void points(std::string const &name, int direction) {
    for (int crest : {-1, 1}) {
        // Sum of coordinates = 1 +/- 1/4, at opposite extrema.
        Sample test{{0.25, 0.25, 0.5 + 0.25 * crest}};
        problems::initializePatchGas(test, name);
        auto const &q = test.value;
        double const delta = crest * 1.e-6;
        double const speed = direction ? direction * delta : -1 + delta;
        check(std::abs(q.getDensity() - (1 + delta)) < 1.e-15 &&
            std::abs(q.getPressure() - (0.6 + delta)) < 1.e-15, "wrong acoustic primitive state");
        for (int f = 0; f < 3; ++f)
            check(std::abs(q[f] * std::sqrt(3.) / q.getDensity() - speed) < 1.e-15, "wrong wave drift");
    }
}

// Fit the two volume-averaged Fourier basis functions. Mixed leaves need
// different sinc factors and the two columns need not be orthogonal.
void measure(Resident const &gas, int direction, double t) {
    double ss = 0, sc = 0, cc = 0, ds = 0, dc = 0;
    for (std::size_t p = 0; p < gas.size(); ++p) {
        auto const &[level, box] = gas.region(p);
        auto const &rho = gas.state(p)[3][0];
        double const h = 1. / (n * amr::refinementPower(level));
        double const x = std::numbers::pi * h;
        double const smooth = std::pow(std::sin(x) / x, 3);
        double const dv = h * h * h;
        forEach(box, [&](auto const &i) {
            double const angle = twoPi * h * (i[0] + i[1] + i[2] + 1.5);
            double const s = smooth * std::sin(angle), c = smooth * std::cos(angle);
            double const delta = (rho[box.flatten(i)] - 1) * 1.e6;
            ss += dv * s * s;
            sc += dv * s * c;
            cc += dv * c * c;
            ds += dv * delta * s;
            dc += dv * delta * c;
        });
    }
    double const det = ss * cc - sc * sc;
    double const a = (cc * ds - sc * dc) / det;
    double const b = (ss * dc - sc * ds) / det;
    double const ratio = std::hypot(a, b);
    double const phase = std::atan2(-b, a);
    double const error = std::remainder(phase - twoPi * direction * t, twoPi);
    std::printf("WAVE dir=%d t=%.9g amplitudeRatio=%.12g phase=%.12g phaseError=%.12g cells=%zu\n",
        direction, t, ratio, phase, error, gas.cells());
    std::fflush(stdout);
    check(det > 0 && std::abs(error) < 0.1 && std::abs(1 - ratio) < 0.2, "bad phase or amplitude");
}

void badRestart(std::string const &file, int direction) {
    auto const expect = [&](Wave *wave, std::string const &path) {
        Resident empty(n, 1, mode, 2, {});
        int phase = -1;
        try {
            amr::readCheckpoint(empty, path, 1., std::nullopt, 0, &phase, wave);
        } catch (std::runtime_error const &) {
            check(empty.size() == 0 && phase == -1 && (!wave || wave->tau == -1), "published failed restart");
            return;
        }
        throw std::runtime_error("accepted incompatible acoustic checkpoint");
    };
    Wave wrong{direction == 0 ? 1 : 0, -1};
    expect(&wrong, file);
    expect(nullptr, file);
    Wave expected{direction, -1};
    auto &opts = globalOptions.amr;
    opts.subcycle = !opts.subcycle;
    expect(&expected, file);
    opts.subcycle = !opts.subcycle;
    opts.regridByFineStep = true;
    expect(&expected, file);
    opts.regridByFineStep = false;
    std::string const copy = file + ".bad" + std::to_string(d::sites());
    auto const corrupt = [&](auto edit) {
        namespace fs = std::filesystem;
        fs::copy_file(file, copy, fs::copy_options::overwrite_existing);
        {
            H5::H5File input(copy, H5F_ACC_RDWR);
            edit(input);
        }
        expect(&expected, copy);
        fs::remove(copy);
    };
    corrupt([](auto &h) { h.removeAttr("acoustic_length"); });
    corrupt([](auto &h) {
        double const bad = std::numeric_limits<double>::quiet_NaN();
        h.openAttribute("acoustic_tau").write(H5::PredType::NATIVE_DOUBLE, &bad);
    });
    corrupt([](auto &h) {
        double const unit = 1;
        h.openAttribute("acoustic_length").write(H5::PredType::NATIVE_DOUBLE, &unit);
    });
    corrupt([](auto &h) {
        double const bad = 0.125;
        h.openAttribute("time").write(H5::PredType::NATIVE_DOUBLE, &bad);
    });
    corrupt([](auto &h) {
        int const offset = 1;
        auto const &type = H5::PredType::NATIVE_INT;
        h.createAttribute("regrid_offset", type, H5::DataSpace(H5S_SCALAR)).write(type, &offset);
    });
}

void schedule(Resident const &gas, std::string const &file, double time, Wave wave) {
    auto &o = globalOptions.amr;
    std::string const bad = file + ".invalid-offset";
    check(gas.cells() == 9792, "phase test requires mixed resolution");
    auto const rejected = [&](int offset) {
        try {
            amr::writeCheckpoint(gas, bad, 3, time, std::nullopt, offset, wave);
        } catch (std::runtime_error const &) {
            check(!std::filesystem::exists(bad) && !std::filesystem::exists(bad + ".tmp"),
                "published invalid checkpoint");
            return;
        }
        throw std::runtime_error("accepted invalid phase");
    };
    rejected(1);
    o.subcycle = o.regridByFineStep = true;
    o.regridInterval = 4;
    // Mixed octree levels reduce the four-fine-step interval to two cycles.
    rejected(2);
    amr::writeCheckpoint(gas, file + ".auto", 3, time, std::nullopt, 1, wave);
    Mesh restored(n, 1, mode, 2);
    Wave clock{wave.direction};
    int offset = -1;
    amr::readCheckpoint(restored, file + ".auto", 1., std::nullopt, 0, &offset, &clock);
    check(offset == 1 && clock.tau == wave.tau, "automatic regrid phase");
    compare(restored, gas);
    o.subcycle = o.regridByFineStep = false;
    o.regridInterval = 4;
}

void propagate(std::string name, int direction, std::string const &prefix, double end) {
    double const threshold = direction ? 7.8e-7 : 4.7e-7;
    std::string spelling = name;
    std::replace(spelling.begin(), spelling.end(), '_', '-');
    setup(spelling, n, threshold);
    points(name, direction);
    Mesh serial(n, 1, mode, 2);
    problems::initializePatchGas(serial, name);
    auto const before = serial.totals();
    auto const file = prefix + name + ".h5";
    bool const two = d::sites() == 2;
    bool const sustained = end > 0.02;
    double const length = std::sqrt(3.);
    Wave wave{direction};
    std::size_t bytes = 0, packets = 0, updates = 0;
    int cycle = 0, changes = 0;
    double drift = 0;
    auto const balance = [&](Resident const &gas) {
        auto const totals = gas.totals();
        for (std::size_t f = 0; f < totals.size(); ++f) {
            double const error = std::abs(before[f] - totals[f]) * length * length * length;
            check(error < 1.e-10, "physical conservation");
            drift = std::max(drift, error);
        }
    };
    auto const advance = [&](Resident &gas, double target, int cycles) {
        auto const state = gas.advance(wave.tau, target / length, cycles, 0., 0., false);
        check(state.time > wave.tau && state.time <= target / length && state.cycles > 0 &&
            state.updates == std::size_t(state.cycles) * gas.cells(), "wave step mismatch");
        check(two ? state.bytes && state.packets : !state.bytes && !state.packets, "halo traffic");
        bytes += state.bytes;
        packets += state.packets;
        updates += state.updates;
        wave.tau = state.time;
        cycle += state.cycles;
    };
    {
        Resident gas(n, 1, mode, 2, {});
        gas.create();
        gas.initialize(0.);
        compare(serial, gas);
        check(serial.adapt(threshold) && gas.adapt(threshold), "wave refinement");
        compare(serial, gas);
        check(gas.cells() == 9792, "expected 576 coarse and 9216 fine cells");
        balance(gas);
        measure(gas, direction, 0);
        advance(gas, 0.01, 1);
        check(wave.tau == serial.advance(0., 0.01 / length), "first wave clock");
        compare(serial, gas);
        auto const &layout = problems::gasMesh<Mesh>(gas.key());
        auto const local = problems::gasOwnedUpdates(layout);
        check(local && (two ? local < updates : local == updates), "no remote wave work");
        if (!two) {
            amr::writeCheckpoint(gas, file, cycle, length * wave.tau, std::nullopt, 0, wave);
            if (!direction) schedule(gas, file, length * wave.tau, wave);
        }
        std::printf("FIRST %s sites=%zu remote=%zu physicalTime=%.17g tau=%.17g\n",
            name.c_str(), d::sites(), updates - local, length * wave.tau, wave.tau);
    }
    if (!direction) badRestart(file, direction);
    Resident restored(n, 1, mode, 2, {});
    Wave restart{direction};
    auto const saved = amr::readCheckpoint(restored, file, end, std::nullopt, 0, nullptr, &restart);
    check(saved.cycle == cycle && saved.time == length * wave.tau && restart.tau == wave.tau,
        "checkpoint changed physical or logical clock");
    compare(serial, restored);
    // Include an accepted step after repartition against an uninterrupted reference.
    double const start = restart.tau;
    advance(restored, end, 1);
    auto const dt = serial.advance(start, end / length);
    check(Mesh::Grid::stepEndTime(start, dt, end / length) == wave.tau, "continued clock");
    compare(serial, restored);
    int const samples = sustained ? 4 : 1;
    for (int m = 1; m <= samples; ++m) {
        double const target = end * m / samples;
        while (wave.tau < target / length) {
            double const previous = wave.tau;
            advance(restored, target, sustained ? 4 - cycle % 4 : 1);
            if (!sustained) {
                double const t = serial.advance(previous, target / length);
                check(Mesh::Grid::stepEndTime(previous, t, target / length) == wave.tau, "wave step");
                compare(serial, restored);
            }
            if (cycle % 4 == 0) {
                bool const changed = restored.adapt(threshold);
                if (changed) ++changes;
                if (!sustained) {
                    check(serial.adapt(threshold) == changed, "wave regrid");
                    compare(serial, restored);
                }
            }
        }
        check(wave.tau == target / length, "wave endpoint");
        balance(restored);
        measure(restored, direction, target);
    }
    std::printf("PASS %s cycles=%d changesAfterSplit=%d updates=%zu haloBytes=%zu buffers=%zu drift=%.4g\n",
        name.c_str(), cycle, changes, updates, bytes, packets, drift);
    std::fflush(stdout);
}
}    // namespace

void acoustic(std::string const &prefix, double end) {
    propagate("acoustic_left_3d", -1, prefix, end);
    propagate("acoustic_right_3d", 1, prefix, end);
    propagate("acoustic_standing_3d", 0, prefix, end);
}
}    // namespace volume_check
