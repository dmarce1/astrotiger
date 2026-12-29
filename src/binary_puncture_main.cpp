#include <charconv>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

#include "binary_puncture.hpp"
#include "binary_puncture_snapshot.hpp"

namespace {

template <typename T>
T number(std::string_view text) {
    T value{};
    auto const end = text.data() + text.size();
    auto const result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end)
        throw std::invalid_argument("Invalid number");
    return value;
}

void save(fo_ccz4::binary::Frame const &frame, void *context) {
    auto const &prefix = *static_cast<std::string const *>(context);
    auto const path = prefix + "." + std::to_string(frame.diagnostics.steps);
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(path, std::ios::binary | std::ios::noreplace);
    fo_ccz4::binary::writeOctant(out, frame);
    out.close();
}

}    // namespace

int main(int argc, char **argv) try {
    if (argc != 1 && argc != 6 && argc != 7) {
        std::fprintf(
            stderr, "Usage: binary_puncture [N END HALF_WIDTH CFL INTERVAL [OCTANT_PREFIX]]\n");
        return 2;
    }
    fo_ccz4::binary::Run run;
    std::string prefix;
    if (argc > 1) {
        run.width = number<int>(argv[1]);
        run.endTime = number<double>(argv[2]);
        run.edge = number<double>(argv[3]);
        run.cfl = number<double>(argv[4]);
        run.interval = number<int>(argv[5]);
        if (argc == 7) {
            prefix = argv[6];
            if (prefix.empty())
                throw std::invalid_argument("Empty snapshot prefix");
            run.observe = save;
            run.context = &prefix;
        }
    }
    run.history = &std::cout;
    fo_ccz4::binary::evolve(run);
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "binary_puncture: %s\n", e.what());
    return 1;
}
