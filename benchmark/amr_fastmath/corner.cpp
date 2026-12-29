// Exercise the production Euler and RK2 corner steppers, including regrids.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>

#include "amr_corner_fv.hpp"

namespace {
using namespace amr::corner;

void solve(int ratio, int order, bool measure, std::ofstream& states) {
    auto& options = globalOptions.amr;
    options.levels = 1;
    options.ratio = ratio;
    options.threshold = .08;
    options.layout = order == 1 ? "patch" : "octree";
    options.blockSize = 4;
    auto mesh = initial(16);
    History h;
    h.initial = totals(mesh);
    std::optional<Stepper> step;
    std::uint64_t mixed = 0;
    constexpr double end = .4;
    using Clock = std::chrono::steady_clock;
    auto const start = measure ? Clock::now() : Clock::time_point{};
    while (h.time < end) {
        if (!step) {
            step.emplace(mesh, order);
            for (auto const& face : mesh.plan.interfaces)
                mixed += mesh.layout[face.left.patch].level != mesh.layout[face.right.patch].level;
        }
        step->advance(h, end - h.time);
        if (h.cycle % 4 == 0) {
            auto const count = h.regrids;
            adapt(mesh, h);
            if (h.regrids != count) step.reset();
        }
        if (!measure) {
            std::printf("step %d %d %d %a %zu %zu %zu %zu %zu\n", ratio, order, int(h.cycle),
                h.time, std::size_t(h.updates), std::size_t(h.tauUses), std::size_t(h.retries),
                std::size_t(h.regrids), mesh.layout.size());
            for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
                auto const& patch = mesh.layout[p];
                std::printf("%d %d %d %d %d\n", patch.level, patch.box.lowerBound(0),
                    patch.box.lowerBound(1), patch.box.upperBound(0), patch.box.upperBound(1));
                for (auto const& u : mesh.cells[p]) {
                    if (!(u.getDensity() > 0 && u.getPressure() > 0 && u.getTau() > 0))
                        throw std::runtime_error("Invalid corner state");
                    for (double const x : u)
                        states.write(reinterpret_cast<char const*>(&x), sizeof x);
                }
            }
        }
    }
    auto const stop = measure ? Clock::now() : Clock::time_point{};
    double error = 0;
    auto const final = totals(mesh);
    for (int i = 0; i < 4; ++i)
        error = std::max(error, std::abs(final[i] - h.initial[i] - h.wall[i] + h.inlet[i]));
    if (!(mixed && h.regrids && h.refined && h.updates * order == h.samples &&
            h.wall[2] == 0 && h.wall[3] == 0 && error < 2.e-12))
        throw std::runtime_error("Invalid corner history");
    if (measure)
        std::printf("corner-%d-%d %.0f %a\n", ratio, order,
            std::chrono::duration<double, std::nano>(stop - start).count(), final[2]);
    else
        std::fprintf(stderr, "corner-%d-%d cycles %d mixed %zu error %.8g\n", ratio, order,
            int(h.cycle), std::size_t(mixed), error);
}
}

int main(int argc, char** argv) {
    bool const measure = argc == 2 && std::string(argv[1]) == "time";
    std::ofstream states;
    if (!measure) {
        states.exceptions(std::ios::failbit | std::ios::badbit);
        states.open("corner.bin", std::ios::binary);
    }
    for (int ratio : {2, 3})
        for (int order : {1, 2}) solve(ratio, order, measure, states);
}
