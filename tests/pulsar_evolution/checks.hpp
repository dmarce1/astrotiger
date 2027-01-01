#pragma once

#include <bit>
#include <cstdint>
#include <stdexcept>

#include "pulsar_evolution.hpp"

namespace pulsar::checks {

inline void require(bool ok, char const *message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

inline void rejects(auto &&test) {
    try {
        test();
    } catch (std::logic_error const &) {
        return;
    }
    throw std::runtime_error("Accepted an invalid exchange");
}

inline void same(v1::gr::Magnetosphere const &a, v1::gr::Magnetosphere const &b) {
    require(a.time() == b.time(), "Clock mismatch");
    auto const grid = a.mesh().grid();
    auto vector = [](ffe::Vector x, ffe::Vector y) {
        auto bits = [](double v) { return std::bit_cast<std::uint64_t>(v); };
        return bits(x.x) == bits(y.x) && bits(x.y) == bits(y.y) && bits(x.z) == bits(y.z);
    };
    for (int i = 0; i < grid.radial; ++i) {
        for (int j = 0; j < grid.polar; ++j) {
            for (int k = 0; k < grid.azimuth; ++k) {
                auto const x = a.fields(i, j, k), y = b.fields(i, j, k);
                require(vector(x.e, y.e) && vector(x.b, y.b), "Field parity lost");
            }
        }
    }
}

}    // namespace pulsar::checks
