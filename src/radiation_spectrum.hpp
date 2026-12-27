#pragma once

#include <charconv>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

#include "multigroup.hpp"
#include "options.hpp"
#include "planck.hpp"

namespace problems {

inline std::vector<double> groupValues(std::string_view list) {
    std::vector<double> values;
    if (list.empty()) {
        return values;
    }
    for (;;) {
        auto const comma = list.find(',');
        auto const field = list.substr(0, comma);
        double value = 0;
        auto const end = field.data() + field.size();
        auto const result = std::from_chars(field.data(), end, value);
        if (result.ec != std::errc{} || result.ptr != end ||
            !(value >= 0 && std::isfinite(value))) {
            throw std::invalid_argument(
                "Expected comma-separated nonnegative radiation group values");
        }
        values.push_back(value);
        if (comma == std::string_view::npos) {
            return values;
        }
        list.remove_prefix(comma + 1);
    }
}

// Interior frequencies are specified relative to the initial uniform gas
// temperature. Only this conversion uses T_ref. The physical edges stay fixed.
struct Spectrum {
    std::vector<radiation::FrequencyGroup> bands;
    std::vector<double> fractions;

    Spectrum() = default;

    Spectrum(Options::Radiation const &options, double temperature, double background) {
        auto edges = groupValues(options.groupEdges);
        edges.push_back(std::numeric_limits<double>::infinity());
        auto const coefficients = [&](auto const &list, double fallback) {
            auto values = groupValues(list);
            if (values.size() > 1 && values.size() != edges.size()) {
                throw std::invalid_argument("Expected one opacity or one per frequency group");
            }
            values.resize(edges.size(), values.empty() ? fallback : values.front());
            return values;
        };
        auto const absorption = coefficients(options.absorption, 10);
        auto const scattering = coefficients(options.scattering, 30);
        bands.reserve(edges.size());
        fractions.reserve(edges.size());
        double lower = 0;
        for (std::size_t g = 0; g < edges.size(); ++g) {
            double const upper = edges[g];
            if (!(upper > lower) || (g + 1 < edges.size() && upper >= 800)) {
                throw std::invalid_argument(
                    "Radiation group edges must be positive and strictly increasing");
            }
            double const weight = radiation::planckBand(lower, upper).fraction;
            if (!std::isnormal(weight * background)) {
                throw std::invalid_argument("Initial group energy is too small for transport");
            }
            bands.push_back({upper * temperature, absorption[g], scattering[g]});
            fractions.push_back(weight);
            lower = upper;
        }
    }
};

}    // namespace problems
