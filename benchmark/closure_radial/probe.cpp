// Matched single-worker probe for two independent strict-arithmetic changes.
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "ps_radial.hpp"
#include "volume_radiation_dg.hpp"

namespace {
namespace ps = radiation::angular::pairs::ps;
namespace p2 = problems::volume::p2;
using radiation::M3;
using Cell = p2::Cell<M3>;
using Clock = std::chrono::steady_clock;

void emit(auto const &value) {
    std::cout.write(reinterpret_cast<char const *>(&value), sizeof(value));
}

Cell cell(double skew, double curvature) {
    Cell u{};
    u[0] = {1, 0, 0, 0, 1. / 3, 0, 0, 1. / 3};
    u[0][13] = skew;
    u[4][0] = curvature;
    return u;
}

struct Output {
    Cell state{}, rhs{};
    p2::Packets<M3> packet{};
    std::array<double, 54> trace{};
};

bool prepare(Cell const &input, Output &out) {
    out.state = input;
    return p2::prepare(out.state, out.packet, out.rhs, 0, 0., out.trace.data());
}

void checkCell(Cell u, int edge, bool trace, bool meanOnly, bool expectFailure = false) {
    Output out;
    out.state = u;
    auto const data = trace ? out.trace.data() : nullptr;
    bool limited = false;
    try {
        limited = meanOnly ? p2::prepare<M3, true>(out.state, out.packet, nullptr, edge, 0., data)
                           : p2::prepare(out.state, out.packet, out.rhs, edge, 0., data);
    } catch (std::domain_error const &) {
        if (!expectFailure)
            throw;
        emit(-1);
        return;
    }
    if (expectFailure)
        throw std::runtime_error("Invalid mean accepted");
    emit(int(limited));
    emit(out.state);
    emit(out.packet);
    emit(out.rhs);
    emit(out.trace);
}

struct Sample {
    ps::Level level;
    double q, root;
};

std::vector<Sample> inputs() {
    std::vector<Sample> samples;
    for (int i = 0; i < 6; ++i) {
        auto const level = ps::Level(i);
        double const k = ps::radial::bound(level).k;
        for (double q : {0., 1.e-30, .001, .005})
            samples.push_back({level, q, std::hypot(1., q)});
        for (int j = 1; j < 128; ++j) {
            double const x = j / 32.;
            double const root = .5*x*k + std::sqrt(1+k*k*(.25*x*x-1));
            samples.push_back({level, std::sqrt(x*k*root-k*k), root});
        }
    }
    return samples;
}

struct Wave {
    ps::radial::Bound const *bound;
    int j;
    double q, root;
};

std::vector<Wave> channels(std::vector<Sample> const &samples) {
    std::vector<Wave> waves;
    for (auto const &s : samples) {
        auto const &b = ps::radial::bound(s.level);
        waves.push_back({&b, b.l + 1, s.q, s.root});
        if (b.l)
            waves.push_back({&b, b.l - 1, s.q, s.root});
    }
    return waves;
}

void check() {
    for (double skew : {-.03845007933160597, -.01, 0., .01, .03845007933160597}) {
        for (bool trace : {true, false})
            checkCell(cell(skew, 1.e6), 0, trace, false);
    }
    auto u = cell(.01, 1.e6);
    u[0][1] = -0.;
    checkCell(u, 0, true, false);
    checkCell(u, 1, true, false);
    checkCell(u, 0, false, true);
    checkCell(cell(.01, 2.), 0, true, false);
    checkCell(cell(.01, .01), 0, true, false);
    checkCell({}, 0, true, false);
    u[0][1] = 2.;
    checkCell(u, 0, false, false, true);
    auto const samples = inputs();
    for (auto const &w : channels(samples)) {
        auto const a = ps::radial::integrate(*w.bound, w.j, w.q, w.root);
        if (!std::isfinite(a.length) || !std::isfinite(a.unit) || !std::isfinite(a.phase))
            throw std::runtime_error("Invalid radial moment");
        emit(a.length);
        emit(a.unit);
        emit(a.phase);
    }
    for (auto const &s : samples) {
        auto const d = ps::radial::dipole(s.level, s.q, s.root);
        emit(d.rate);
        emit(d.beta);
    }
}

// Print results outside the clock. A compiler barrier makes every
// packet and moment observable even when an input repeats.
void measure(auto const &run, std::size_t width, int repeat) {
    double const warm = run();
    auto const start = Clock::now();
    double sum = 0.;
    for (int i = 0; i < repeat; ++i)
        sum += run();
    auto const end = Clock::now();
    if (!std::isfinite(sum))
        throw std::runtime_error("Nonfinite checksum");
    auto const ns = std::chrono::duration_cast<std::chrono::nanoseconds>(end - start).count();
    std::cout << repeat * width << ',' << ns << ',' << std::hexfloat << warm << ',' << sum << '\n';
}

void bench(std::string_view mode, int repeat) {
    if (mode == "dipole") {
        auto const samples = inputs();
        std::vector<ps::radial::Dipole> values(samples.size());
        measure([&] {
            std::size_t n = 0;
            for (auto const &s : samples)
                values[n++] = ps::radial::dipole(s.level, s.q, s.root);
            asm volatile("" : : "r"(values.data()) : "memory");
            return values.back().rate;
        }, samples.size(), repeat);
    } else if (mode == "radial") {
        auto const waves = channels(inputs());
        std::vector<ps::radial::Integral> values(waves.size());
        measure([&] {
            std::size_t n = 0;
            for (auto const &w : waves)
                values[n++] = ps::radial::integrate(*w.bound, w.j, w.q, w.root);
            asm volatile("" : : "r"(values.data()) : "memory");
            return values.back().length;
        }, waves.size(), repeat);
    } else {
        if (mode != "retry" && mode != "skew" && mode != "regular")
            throw std::invalid_argument("Unknown measurement");
        auto const input = cell(mode == "skew" ? .03845007933160597 : .01,
            mode == "regular" ? .01 : 1.e6);
        Output out;
        measure([&] {
            if (prepare(input, out) != (mode != "regular"))
                throw std::runtime_error("Unexpected limiter path");
            asm volatile("" : : "m"(out) : "memory");
            return out.packet[53][0];
        }, 1, repeat);
    }
}
}    // namespace

int main(int argc, char **argv) {
    std::cout.exceptions(std::ios::badbit | std::ios::failbit);
    if (argc == 2 && std::string_view(argv[1]) == "check") {
        check();
    } else if (argc == 3 && std::atoi(argv[2]) > 0) {
        bench(argv[1], std::atoi(argv[2]));
    } else {
        return 2;
    }
}
