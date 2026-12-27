// Record a material plane and its middle row in the periodic dark-matter wave.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

#include "dark_matter.hpp"

namespace {

using dark_matter::Particle;

// Same cold lattice and ordering as problems::initialParticles in wave mode.
// G = L = a = 1. Choose the time unit so sqrt(4 pi G rho_mean) = 1.
std::vector<Particle> wave(int n) {
    std::size_t const count = std::size_t(n) * n * n;
    double const mass = 1 / (4 * std::numbers::pi * count);
    double const h = 1. / n;
    double const k = 2 * std::numbers::pi;
    std::vector<Particle> particles;
    particles.reserve(count);
    for (int i = 0; i < n; ++i) {
        double const q = (i + .5) / n;
        double const x = q - .05 * std::sin(k * q) / k;
        for (int j = 0; j < n; ++j)
            for (int l = 0; l < n; ++l)
                particles.push_back({{x, (j + .5) * h, (l + .5) * h}, {}, mass});
    }
    return particles;
}

void run(std::filesystem::path const &folder, int width, int n) {
    if (width < 8 || width > 256 || !std::has_single_bit(unsigned(width)) ||
        n < 8 || n > 256 || n % 2)
        throw std::invalid_argument("Expected a power-of-two mesh and even particle width in [8,256]");
    auto bodies = wave(n);
    cosmology::ScaleFactor const scale{};
    auto state = scale.at(0);
    dark_matter::Evolution evolution(bodies, width, 1., 1., 4);

    static_assert(std::endian::native == std::endian::little);
    static_assert(sizeof(float) == 4 && sizeof(double) == 8);
    std::filesystem::create_directories(folder);
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(folder / "fold.bin", std::ios::binary | std::ios::trunc);
    out.write("ATFOLD01", 8);
    std::uint32_t const info[]{std::uint32_t(width), std::uint32_t(n)};
    out.write(reinterpret_cast<char const *>(info), sizeof(info));
    int const plane = n * n;
    std::vector<float> data(2 * plane + n);
    // Wrap the periodic domain so the overdensity at x = 0 stays centered.
    // i, j, k refer to persistent particle labels, never re-sorted by position.
    auto particle = [&](int i, int j) -> Particle const & {
        return bodies[((i + n / 2) % n) * plane + j * n + n / 2];
    };
    auto gap = [&] {
        double minimum = 1.;
        for (int i = 0; i < n; ++i) {
            double const dx = particle(i + 1, n / 2).position[0] - particle(i, n / 2).position[0];
            // Signed nearest-image distance, including the pair straddling x = 0.
            minimum = std::min(minimum, std::remainder(dx, 1.));
        }
        return minimum;
    };
    double t = 0, crossingLo = -1, crossingHi = -1;
    double maxResidual = 0;
    int frames = 0, steps = 0;
    constexpr double end = 5.8;
    for (;;) {
        double const spacing = gap();
        double const header[]{t, spacing};
        out.write(reinterpret_cast<char const *>(header), sizeof(header));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                auto const &x = particle(i, j).position;
                data[i * n + j] = float(std::remainder(x[0], 1.));
                data[plane + i * n + j] = float(x[1]);
            }
            data[2 * plane + i] = float(particle(i, n / 2).momentum[0]);
        }
        out.write(reinterpret_cast<char const *>(data.data()), std::streamsize(data.size() * sizeof(float)));
        ++frames;
        if (t == end)
            break;
        // Increase the sampling rate as neighboring layers approach each other.
        bool const slow = crossingHi < 0 ? n * spacing < .24 : t < crossingHi + .32;
        double const target = std::min(end, t + (slow ? .01 : .06));
        while (t < target) {
            double const previous = t;
            double const dt = evolution.advance(scale, state, target - t);
            t = (dt >= target - t) ? target : t + dt;
            if (!(t > previous) || !std::isfinite(evolution.residual()) || ++steps > 50000)
                throw std::runtime_error("Invalid dark matter evolution");
            maxResidual = std::max(maxResidual, evolution.residual());
            if (crossingHi < 0 && gap() <= 0) {
                crossingLo = previous;
                crossingHi = t;
            }
        }
    }
    out.close();
    if (crossingHi < 0)
        throw std::runtime_error("No particle order reversal reached");
    std::printf("mesh=%d particle_width=%d frames=%d steps=%d first_crossing=(%.12g,%.12g] "
                "max_relative_residual=%.8g final_time=%.12g\n",
        width, n, frames, steps, crossingLo, crossingHi, maxResidual, t);
}

}    // namespace

int main(int argc, char **argv) {
    if (argc < 2 || argc > 4) {
        std::fprintf(stderr, "usage: fold FOLDER [mesh_width=32] [particle_width=64]\n");
        return 2;
    }
    run(argv[1], argc > 2 ? std::stoi(argv[2]) : 32, argc > 3 ? std::stoi(argv[3]) : 64);
}
