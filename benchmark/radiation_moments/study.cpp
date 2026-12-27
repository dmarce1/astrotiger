// Invoke the production single-grid problem functions with identical settings.
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "options.hpp"
#include "problems.hpp"
#include "util.hpp"

namespace problems {
void runRadiationPlane(Run const& run);
}

int main(int argc, char** argv) try {
    if (argc != 6)
        throw std::invalid_argument("expected case rank width time repeats (0 for profile)");
    using namespace problems;
    std::string const base = argv[1];
    int const rank = std::stoi(argv[2]);
    int const width = std::stoi(argv[3]);
    double const time = std::stod(argv[4]);
    int const count = std::stoi(argv[5]);
    if (rank < 1 || rank > 4 || width < 4 || width > 512 || !(time > 0) || count < 0)
        throw std::invalid_argument("invalid study parameters");
    auto const choose = [&] {
        if (base == "gaussian_pulse" && width == kPulse.width)
            return std::array{runGaussianM1, runGaussianM2, runGaussianM3, runGaussianM4}[rank - 1];
        if (base == "radiation" && width == kExchange.width)
            return std::array{runRadiationM1, runRadiationM2, runRadiationM3, runRadiationM4}[rank - 1];
        if (base == "marshak" && width == kSlab.width)
            return std::array{runMarshak, runMarshakM2, runMarshakM3, runMarshakM4}[rank - 1];
        if (base == "line_source" || base == "single_shadow" ||
            base == "double_shadow" || base == "crossing_beams")
            return &runRadiationPlane;
        if (base == "streaming_front" || base == "streaming_wave" || base == "gaussian_diffusion")
            return &runPeriodicRadiation;
        throw std::invalid_argument("unknown case or unsupported fixed grid");
    };
    auto const solve = choose();
    std::string const name = base + "_m" + std::to_string(rank);
    std::string const empty;
    Run const run{name, time, width, base == "gaussian_pulse" ? 3 : 1, count == 0, 0, empty, 0};
    enableFPE();
    using Clock = std::chrono::steady_clock;
    auto const start = Clock::now();
    for (int i = 0; i < (count ? count : 1); ++i)
        solve(run);
    std::chrono::duration<double> const elapsed = Clock::now() - start;
    if (count)
        std::printf("seconds=%.12g\n", elapsed.count() / count);
    return 0;
} catch (std::exception const& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
