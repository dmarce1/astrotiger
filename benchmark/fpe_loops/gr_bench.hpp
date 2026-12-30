#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <span>

#include "fo_ccz4.hpp"
#include "grrad_transport.hpp"
#include "multigroup.hpp"

// Each sample advances one gray M1 cell and one three-band streaming M1 cell.
// Use batches of 64 points with fixed geometry and one shared material.
inline auto grBench(int n) -> double {
    constexpr std::size_t batch = 64;
    std::array<radiation::FrequencyGroup, 3> const bands{{
        {1, 0, 0}, {2, 0, 0}, {std::numeric_limits<double>::infinity(), 0, 0}}};
    grrad::Transport tr(1, false, 10);
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::K] = .03;
    grrad::Material const gray{{.1, 0, 0}, .25, .125, .75}, vacuum{};
    std::array<double, 4 * batch> gas{};
    std::array<double, 12 * batch> spectral{}, output{};
    for (std::size_t i = 0; i < batch; ++i) {
        gas[4 * i] = 1 + double(i) / batch;
        gas[4 * i + 1] = .25;
        for (std::size_t b = 0; b < bands.size(); ++b) {
            auto const j = 12 * i + 4 * b;
            spectral[j] = spectral[j + 1] = gas[4 * i] / (1 + b);
        }
    }
    double checksum = 0;
    for (int start = 0; start < n;) {
        std::size_t const count = std::min<std::size_t>(batch, n - start);
        grrad::Shape const shape{count, 1, 1};
        tr.advance(shape, {1, 0, 0}, .125, {&g, 1}, std::span(gas).first(4 * count),
            std::span(output).first(4 * count), {&gray, 1});
        for (std::size_t i = 0; i < 4 * count; ++i) checksum += output[i];
        tr.advance(shape, {1, 0, 0}, .125, {&g, 1}, std::span(spectral).first(12 * count),
            std::span(output).first(12 * count), {&vacuum, 1}, bands);
        for (std::size_t i = 0; i < 12 * count; ++i) checksum += (1 + i % 12) * output[i];
        start += int(count);
    }
    return checksum;
}
