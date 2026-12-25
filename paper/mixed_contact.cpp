// Extend the mixed-face test in tests/test_amr_hydro.cpp to four base meshes.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <stdexcept>

#include "amr_hydro.hpp"

namespace {

auto contact3D(std::array<double, 3> const &x) {
    double const phase = 2 * std::numbers::pi * (x[0] - x[1] + x[2]);
    double const rho = 1.0 + 0.15 * std::sin(phase);
    EulerStateHLLC<double, 3> state;
    state.setDensity(rho);
    state.setMomentum({rho * 0.5, rho * -0.25, rho * 0.125});
    state.setEnergy(1.5 + 0.5 * rho * (0.25 + 0.0625 + 0.015625));
    state.setTau(state.entropyTracer(1.5));
    return state;
}

template <typename Mesh>
void measure(char const *method, int width) {
    Mesh mesh(width, 1);
    mesh.reset({{0, {{0, 0, 0}, {width, width, width / 2}}},
        {1, {{0, 0, width}, {2 * width, 2 * width, 2 * width}}}});
    mesh.initialize(contact3D);
    double constexpr end = 0.01;
    double time = 0;
    int cycles = 0;
    while (time < end) {
        ++cycles;
        double const dt = mesh.advance(time, end, amr::TimeStepping::subcycle);
        if (!(time + dt > time)) {
            throw std::runtime_error("Non-advancing contact step");
        }
        time += dt;
    }
    long double error = 0;
    double constexpr k = 2 * std::numbers::pi;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        double const h = 1. / (width << level);
        double const sinc = std::sin(k * h / 2) / (k * h / 2);
        forEach(box, [&](auto const &x) {
            double const phase = k * ((x[0] - x[1] + x[2] + 0.5) * h - 0.875 * end);
            double const exact = 1 + 0.15 * sinc * sinc * sinc * std::sin(phase);
            error += h * h * h * std::abs(mesh.state(p).getDensity()[0][box.flatten(x)] - exact);
        });
    }
    std::printf("%s,%d,%d,%.17g,%.17Lg\n", method, width, cycles, time, error);
    std::fflush(stdout);
}

} // namespace

int main() {
    std::puts("integrator,width,cycles,time,density_l1");
    for (int const width : {4, 8, 16, 32}) {
        measure<amr::Hydro3D>("rk", width);
        measure<amr::AderHydro3D>("ader", width);
    }
}
