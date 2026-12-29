// Fixed W8 diagnostic. Every process reads just its predecessor's native file.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>

#include "amr_collectives.hpp"
#include "amr_mhd_stage_seed.hpp"

namespace sheet_chain {

inline constexpr double initialTime = 0.10757156819112565;
inline unsigned first;
inline sheet_seed::Snapshot input;

// The serial control spans all three legs. Only the last two-owner
// leg places its driver on locality one. No clock comes from the oracle.
inline void configure(bool resume, unsigned end, double time, unsigned fine) {
    auto const sites = amr::distributed::sites();
    if (!resume && end == 388 && (sites == 1 || sites == 2) && fine == 0)
        first = 372;
    else if (resume && end == 378 && sites == 2 && fine == 0)
        first = 372;
    else if (resume && end == 382 && sites == 1 && fine == 0)
        first = 378;
    else if (resume && end == 388 && sites == 2 && fine == 1)
        first = 382;
    else
        throw std::runtime_error("unexpected sheet restart leg");
    if (!std::isfinite(time) || !(first == 372 ? time == initialTime : time > initialTime && time < 10))
        throw std::runtime_error("invalid predecessor clock");
    input = {"seed.bin", time};
}

// Restore moves the fluid and potential arrays, then regenerates B.
// Stream the saved values in their original order without a second grid.
inline void checkLoaded(sheet_seed::Grid const &grid) {
    std::ifstream source;
    source.exceptions(std::ios::failbit | std::ios::badbit);
    source.open(input.file, std::ios::binary);
    size_t values = 0, regenerated = 0;
    double largest = 0;
    auto const check = [&](double value, bool derived = false) {
        double saved;
        source.read(reinterpret_cast<char *>(&saved), sizeof(saved));
        ++values;
        if (std::memcmp(&saved, &value, sizeof(value)) == 0)
            return;
        if (!derived)
            throw std::runtime_error("changed sheet data on restore");
        // Same bound as MHD::restore, only for nonconstant curl modes.
        double const error = std::abs(value - saved);
        double const limit = 256 * std::numeric_limits<double>::epsilon() * std::max(1., std::abs(value));
        if (!(error <= limit))
            throw std::runtime_error("changed sheet projection on restore");
        largest = std::max(largest, error);
        ++regenerated;
    };
    check(input.time);
    for (size_t p = 0; p < grid.size(); ++p) {
        for (int f = 0; f < 9; ++f) {
            auto const &field = grid.state(p)[f];
            for (size_t m = 0; m < field.size(); ++m)
                for (double x : field[m])
                    check(x, f >= 5 && f < 8 && m != 0);
        }
        for (auto const &potential : grid.potential(p))
            for (double x : potential)
                check(x);
    }
    if (source.peek() != std::ifstream::traits_type::eof() || values != 1 + 2304 * (90 + 144))
        throw std::runtime_error("wrong sheet length on restore");
    std::fprintf(stderr, "Loaded step=%u time=%.17g values=%zu regenerated=%zu largest=%.17g\n",
        first, input.time, values, regenerated, largest);
}

}    // namespace sheet_chain
