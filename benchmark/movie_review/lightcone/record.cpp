// Single-observer radial light-cone recorder for the OctoII movie review.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>

#include "constants.hpp"
#include "dark_matter.hpp"
#include "lightcone.hpp"
#include "lpt.hpp"

namespace {
constexpr int side = 64;
constexpr int depth = 200;    // 1 Mpc shells, numbered from the observer.
constexpr int pixels = 12 * side * side;
using Sky = std::array<double, pixels>;
std::array<std::unique_ptr<Sky>, depth> layers;
std::array<std::uint64_t, depth> crossings{};
int remaining = depth;

// The cone contracts monotonically. Write completed layers from far to near
// after each drift so that only the current radial span occupies memory.
void flush(std::ostream &out, double radius) {
    while (remaining > 0 && remaining - 1 >= radius) {
        int const i = --remaining;
        if (!layers[i])
            layers[i] = std::make_unique<Sky>();
        out.write(reinterpret_cast<char const *>(layers[i]->data()), pixels * sizeof(double));
        layers[i].reset();
    }
}
}    // namespace

namespace lightcone {
void recordCrossing(int nside, int pixel, Vector const &p, double weight) {
    double const r = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    int const i = int(std::ceil(r)) - 1;
    if (nside != side || pixel < 0 || pixel >= pixels || i < 0 || i >= remaining)
        throw std::runtime_error("Crossing outside the active sky layers");
    if (!layers[i])
        layers[i] = std::make_unique<Sky>();
    (*layers[i])[pixel] += weight;
    ++crossings[i];
}
}    // namespace lightcone

int main() {
    constexpr int width = 128;
    constexpr std::size_t count = width * width * width;
    constexpr double end = 4220.768683117;
    constexpr double initial = 0.02;
    cosmology::LptParameters params;
    params.sigma8 = 0.8;
    params.seed = 42;
    auto const scale = params.background.expansion(initial);
    auto state = scale.at(0);
    double const gravityConstant = getCodeConstants().g;
    lightcone::Parameters const settings{true, side, "sky"};
    if (std::filesystem::exists(settings.directory))
        throw std::runtime_error("Run in a fresh directory");
    static_assert(sizeof(double) == 8);
    std::ofstream output;
    output.exceptions(std::ios::badbit | std::ios::failbit);
    output.open("layers.f64", std::ios::binary | std::ios::noreplace);

    std::puts("Generating 128^3 2LPT start, seed 42");
    auto particles = dark_matter::generate2LptBlock(params, state.a, depth, count, gravityConstant);
    lightcone::View view(settings, scale, depth, end, count, 0, 0., state);
    dark_matter::Evolution evolution(particles, width, depth, gravityConstant, 2, gravity::Method::fft);
    int cycle = 0;
    double time = 0;
    while (time < end) {
        double const left = end - time;
        double const dt = evolution.advance(scale, state, left, &view);
        if (!(time + dt > time))
            throw std::runtime_error("Stalled KDK step");
        time = dt == left ? end : time + dt;
        view.finish(++cycle, false);
        if (layers[depth - 1] || remaining < depth || time == end)
            flush(output, time == end ? 0. : scale.advance(state, end - time).conformal);
        if (cycle % 20 == 0 || remaining < depth)
            std::printf("cycle %d   a %.12f   layers saved %d\n", cycle, state.a, depth - remaining);
    }
    output.close();
    std::uint64_t total = 0;
    for (auto n : crossings)
        total += n;
    if (!total || remaining || std::abs(state.a - 1.) > 1.e-8)
        throw std::runtime_error("Incomplete past light cone");
    std::printf("Final crossing count %llu\n", static_cast<unsigned long long>(total));
}
