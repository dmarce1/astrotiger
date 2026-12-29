#include <charconv>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

#include "binary_inspiral.hpp"

namespace {
template <class T>
T number(std::string_view s) {
    T v{};
    auto const end = s.data() + s.size();
    auto const result = std::from_chars(s.data(), end, v);
    if (result.ec != std::errc{} || result.ptr != end)
        throw std::invalid_argument("Invalid number");
    return v;
}

void save(fo_ccz4::inspiral::Frame const& f, void* context) {
    auto const& prefix = *static_cast<std::string const*>(context);
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(
        prefix + "." + std::to_string(f.diagnostics.step), std::ios::binary | std::ios::noreplace);
    writeSnapshot(out, f);
    out.close();
}
}    // namespace

int main(int argc, char** argv) try {
    if (argc != 1 && argc != 4 && argc != 5 && argc != 10 && argc != 11) {
        std::fprintf(stderr,
            "Usage: binary_inspiral [N END INTERVAL [HALF_SEPARATION MASS PY CENTRAL_SPAN EDGE "
            "CFL] [PREFIX]]\n");
        return 2;
    }
    fo_ccz4::inspiral::Run r;
    std::string prefix;
    if (argc > 1) {
        r.n = number<int>(argv[1]);
        r.endTime = number<double>(argv[2]);
        r.interval = number<int>(argv[3]);
    }
    if (argc >= 10) {
        r.halfSeparation = number<double>(argv[4]);
        r.mass = number<double>(argv[5]);
        r.momentum = number<double>(argv[6]);
        r.centralSpan = number<double>(argv[7]);
        r.edge = number<double>(argv[8]);
        r.cfl = number<double>(argv[9]);
    }
    if (argc == 5 || argc == 11) {
        prefix = argv[argc - 1];
        if (prefix.empty())
            throw std::invalid_argument("Empty snapshot prefix");
        r.observe = save;
        r.context = &prefix;
    }
    r.history = &std::cout;
    fo_ccz4::inspiral::evolve(r);
    return 0;
} catch (std::exception const& e) {
    std::fprintf(stderr, "binary_inspiral: %s\n", e.what());
    return 1;
}
