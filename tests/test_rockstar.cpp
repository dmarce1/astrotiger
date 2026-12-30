#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "rockstar.hpp"

namespace {

using dark_matter::Particle;
using namespace rockstar;
Frame const frame{1, 1, {.omegaMatter = 1, .omegaLambda = 0}};
constexpr double a = 0.5;

void require(bool condition, char const *message) {
    if (!condition)
        throw std::runtime_error(message);
}

void near(double actual, double expected, char const *message) {
    require(std::abs(actual - expected) <= 1.e-12 * std::max(1., std::abs(expected)), message);
}

void invalid(auto const &call) {
    try {
        call();
    } catch (std::invalid_argument const &) {
        return;
    }
    throw std::runtime_error("Expected invalid ROCKSTAR input");
}

void periodic() {
    // Distinct particles separated by a box seam. A second clump straddles
    // a different seam and falls one particle short of the outer cutoff.
    std::vector<Particle> particles;
    for (int i = 0; i < 24; ++i) {
        double const x = (i % 2 ? 1. : 0.) + (i % 2 ? -1. : 1.) * (0.5 + i / 2) / 4096.;
        particles.push_back({{x, 0.25, 0.5}, {1., 0., 0.}, 0.125});
    }
    for (int i = 0; i < 19; ++i)
        particles.push_back({{0.5, 0.75, i % 2 ? 0.999 : 0.001}, {}, 0.125});
    auto const before = particles;
    auto const c = rockstar::find(particles, frame, a);
    require(before == particles, "Analysis changed the input");
    require(c.halos.size() == 1, "Periodic FOF or minimum outer size");
    auto const &h = c.halos[0];
    require(h.id == 0 && h.fof == 0 && h.host == none && h.count == 24, "Periodic membership");
    require(h.center[0] >= 0 && h.center[0] < 1, "Wrapped center");
    near(std::min(h.center[0], 1 - h.center[0]), 0, "Minimum image center");
    near(h.bulk[0], 2., "Peculiar bulk velocity");
    near(h.mVir, 3, "Total mass");
    double const pi = std::numbers::pi;
    near(h.rVir, std::cbrt(3. * 24 / (4 * pi * 18 * pi * pi * 43)), "EdS comoving radius");
    for (std::size_t i = 0; i < particles.size(); ++i)
        require(c.member[i] == (i < 24 ? 0u : Catalogue::field), "Exclusive particle labels");

    dark_matter::ParticleBlock block;
    block.resize(particles.size());
    for (std::size_t i = 0; i < particles.size(); ++i) {
        auto p = particles[i];
        for (double &x : p.position)
            x *= a;
        for (double &v : p.momentum)
            v /= a;
        p.mass *= 0.75;
        block.put(i, p);
    }
    Frame coupled = frame;
    coupled.coldFraction = 0.75;
    auto const physical = rockstar::find(block, coupled, a, {}, &c);
    auto const &copy = physical.halos.at(0);
    near(copy.mVir, h.mVir, "Cold mass rescaling");
    near(copy.rVir, h.rVir, "Coupled radius");
    near(copy.potential, h.potential, "Coupled binding energy");
    near(copy.bulk[0], h.bulk[0], "Coupled velocity");
    require(physical.member == c.member && physical.descendants.at(0).overlap == 24,
        "Stable tags across representations");
}

void periodicLinkCutoff() {
    // Mean spacing is 1/4. The two clumps may remain distinct phase-space
    // halos even when they share one spatial friends-of-friends group.
    std::vector<Particle> rows(64, {{0.25, 0., 0.5}, {}, 1. / 64});
    for (double radius : {0.1, 0.125}) {
        Settings const settings{.linkingLength = 4 * radius};
        for (double gap : {std::nextafter(radius, 0.), radius, std::nextafter(radius, 1.)}) {
            for (bool highFirst : {false, true}) {
                for (std::size_t i = 0; i < rows.size(); ++i) {
                    bool const high = i >= 32;
                    // The x bin fixes traversal order. This one-ulp offset
                    // cannot change the rounded squared separation.
                    rows[i].position[0] = high == highFirst ? std::nextafter(0.25, 0.) : 0.25;
                    rows[i].position[1] = high ? 0.96875 : gap - 0.03125;
                }
                auto const c = rockstar::find(rows, frame, 1., settings);
                auto const left = c.halos.at(c.member[0]).fof;
                auto const right = c.halos.at(c.member[32]).fof;
                require((left == right) == (gap < radius), "Periodic FOF cutoff changed across seam");
            }
        }
    }
}

void separateFofHosts() {
    // The smaller clump lies inside the larger virial sphere but beyond
    // the default FOF link (0.28 / 4). Translate the pair across the seam.
    constexpr double separation = 0.078125;
    std::vector<Particle> rows(64, {{0., 0.5, 0.5}, {}, 1. / 64});
    for (double const x : {0.25, 0.96875}) {
        for (std::size_t i = 0; i < rows.size(); ++i)
            rows[i].position[0] = i < 44 ? x : std::fmod(x + separation, 1.);
        auto const c = rockstar::find(rows, frame, 1.);
        require(c.halos.size() == 2, "Expected two cold clumps");
        auto const &large = c.halos.at(c.member[0]);
        auto const &small = c.halos.at(c.member[44]);
        require(large.fof != small.fof && large.rVir > separation,
            "Expected SO containment across separate spatial groups");
        require(large.host == none && small.host == none,
            "Host assignment crossed an outer FOF boundary");
        near(large.mVir, 44. / 64, "Large halo mass crossed an outer FOF boundary");
        near(small.mVir, 20. / 64, "Small halo mass crossed an outer FOF boundary");
    }
}

void phaseAndHistory() {
    std::vector<Particle> rows(64, {{0.25, 0.25, 0.25}, {}, 1.});
    auto const initial = rockstar::find(rows, frame, a);
    require(initial.halos.size() == 1, "Coincident group termination");
    for (int i = 0; i < 64; ++i)
        rows[i].momentum[0] = i < 24 ? -1 : 1;
    auto const split = rockstar::find(rows, frame, a, {}, &initial);
    require(split.halos.size() == 2, "Kinematically distinct co-spatial subhalo");
    auto const &small = split.halos.at(split.member[0]);
    auto const &large = split.halos.at(split.member[24]);
    require(small.id == 0 && large.id == 24 && small.host == 24 && large.host == none,
        "Host IDs must be particle IDs, not array indices");
    require(small.count == 24 && large.count == 40 && large.mVir == 64, "Inclusive virial mass");
    auto const &d = split.descendants.at(0);
    require(d.previous == 0 && d.id == 24 && d.overlap == 40, "Largest exclusive overlap");

    for (int i = 0; i < 64; ++i)
        rows[i].position = {(i / 16) / 4., (i / 4 % 4) / 4., (i % 4) / 4.};
    auto const diffuse = rockstar::find(rows, frame, a, {}, &split);
    require(diffuse.halos.empty() && diffuse.descendants.size() == 2, "Empty catalogue");
    for (auto const &lost : diffuse.descendants)
        require(lost.id == none && !lost.overlap, "Disrupted halo");
    invalid([&] { rockstar::find(rows, frame, 0); });
    invalid([&] { rockstar::find(rows, frame, a, {.linkingLength = 0}); });
    invalid([&] { rockstar::find(rows, frame, a, {.softening = -1}); });
    rows[3].mass *= 2;
    invalid([&] { rockstar::find(rows, frame, a); });
    rows[3].mass = 1;
    rows[1].momentum[2] = std::numeric_limits<double>::quiet_NaN();
    invalid([&] { rockstar::find(rows, frame, a); });
}

std::string contents(std::string const &path) {
    std::ifstream in(path);
    require(in.good(), "Missing output");
    return {std::istreambuf_iterator<char>(in), {}};
}

void output() {
    namespace fs = std::filesystem;
    std::string const base = "rockstar_test_snapshot";
    std::vector<Particle> rows(32, {{0.25, 0.5, 0.75}, {1., 2., 3.}, 1.});
    Series series({.enabled = true}, frame);
    dark_matter::Snapshot const step{1, 0.2, {a, 0}};
    series.write(base, step, rows);
    series.begin(rows.size());
    series.append(std::span(rows).first(15));
    series.append(std::span(rows).subspan(15));
    series.finish(base, {2, step.time, step.expansion});
    auto const first = base + ".rockstar.1";
    auto const second = base + ".rockstar.2";
    for (auto const *suffix : {".csv", ".members.csv", ".complete"})
        require(contents(first + suffix) == contents(second + suffix), "Local vs HPX output chunks");
    require(contents(second + ".descendants.csv").ends_with("0,0,32\n"), "Serialized overlap");
    require(contents(second + ".complete").contains("so_density_reference critical"),
        "SO unit metadata");
    auto const saved = contents(first + ".complete");
    std::string const busy = first + ".members.csv.tmp";
    std::ofstream(busy) << "occupied";
    bool failed = false;
    try {
        series.write(base, step, rows);
    } catch (std::ios_base::failure const &) {
        failed = true;
    }
    require(failed && contents(busy) == "occupied" && contents(first + ".complete") == saved,
        "Protect published data and another writer's temporary");
    fs::remove(busy);
    for (auto const &prefix : {first, second})
        for (auto const *suffix : {".csv", ".members.csv", ".descendants.csv", ".complete"})
            fs::remove(prefix + suffix);
}

}    // namespace

int main() {
    periodic();
    periodicLinkCutoff();
    separateFofHosts();
    phaseAndHistory();
    output();
}
