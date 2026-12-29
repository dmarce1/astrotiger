// Time complete owner sweeps on mixed shells. Keep setup and checks outside.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

#include "amr_emitting_sphere.hpp"

namespace {
namespace sphere = problems::radial_sphere;

template <int N>
void solve(bool opaque, bool measure, std::ofstream& states, double rsla = 0.) {
    auto& a = globalOptions.amr;
    a.layout = opaque && !rsla ? "patch" : "octree";
    a.levels = 1;
    a.blockSize = 4;
    a.ratio = opaque && !rsla ? 3 : 2;
    a.threshold = .05;
    globalOptions.run.mode = opaque ? "opaque" : "";
    globalOptions.radiation.clightRsla = rsla ? rsla : opaque ? 2. : 1.;
    int const width = rsla ? 16 : N == 1 ? 256 : 64;
    auto const mesh = sphere::layout(width);
    sphere::Line<N> line;
    line.deposited.resize(mesh.size());
    sphere::Job job{width, 1, 1, N, 0., false, 0, 0, {}};
    int levels = 0;
    double initial = 0;
    for (auto const& [level, box] : mesh) {
        levels |= 1 << level;
        double const h = job.dx(level);
        for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
            auto const exact = problems::radtest::shell(i * h, (i + 1) * h, line.chi);
            initial += line.ratio * sphere::measure(i, h) * exact[0];
            std::copy_n(exact.begin(), N + 1, line.data.emplace_back().begin());
        }
    }
    if (levels != 3) throw std::runtime_error("Expected mixed shells");
    double const dt = rsla ? (rsla > 1 ? 3.e304 : .01) : .24 * job.dx(1) / (1. / line.ratio);
    int const steps = rsla ? 1 : N == 1 ? 256 : 24;
    using Clock = std::chrono::steady_clock;
    auto const start = measure ? Clock::now() : Clock::time_point{};
    for (int s = 0; s < steps; ++s) {
        if (!line.step(job, mesh, dt)) throw std::runtime_error("Invalid step");
        if (!measure) {
            for (auto const& u : line.data)
                states.write(reinterpret_cast<char const*>(u.data()), (N + 1) * sizeof(double));
        }
    }
    auto const stop = measure ? Clock::now() : Clock::time_point{};
    double final = 0, source = 0;
    std::size_t j = 0;
    for (auto const& [level, box] : mesh)
        for (int i = box.lowerBound(0); i < box.upperBound(0); ++i)
            final += line.ratio * sphere::measure(i, job.dx(level)) * line.data[j++][0];
    for (double const value : line.deposited) source += value;
    double const error = std::abs(final - initial + line.escaped - source) / initial;
    if (!(line.escaped > 0 && error < 2.e-12)) throw std::runtime_error("Sphere budget");
    if (measure)
        std::printf("sphere-%d-%d %.0f %a\n", N, a.ratio,
            std::chrono::duration<double, std::nano>(stop - start).count(), final);
    else
        std::printf("sphere-%d-%d cells %zu steps %d error %.8g final %a escape %a source %a\n",
            N, a.ratio, j, steps, error, final, line.escaped, source);
}
}

int main(int argc, char** argv) {
    bool const measure = argc == 2 && std::string(argv[1]) == "time";
    std::ofstream states;
    if (!measure) {
        states.exceptions(std::ios::failbit | std::ios::badbit);
        states.open("sphere.bin", std::ios::binary);
    }
    if (argc == 2 && std::string(argv[1]) == "scale") {
        try {
            for (double rsla : {1., 3.e306}) {
                solve<1>(true, false, states, rsla);
                solve<2>(true, false, states, rsla);
                solve<3>(true, false, states, rsla);
            }
        } catch (std::runtime_error const& e) {
            std::fprintf(stderr, "scale: %s\n", e.what());
            return 2;
        }
        return 0;
    }
    for (bool opaque : {false, true}) {
        solve<1>(opaque, measure, states);
        solve<2>(opaque, measure, states);
        solve<3>(opaque, measure, states);
    }
}
