#pragma once

#include <vector>

#include "coherent_radio.hpp"
#include "polar_cap_gap.hpp"

namespace radiation::radio::detail {

inline constexpr double height = 100;
inline constexpr double field = gap::rest / (gap::e * height);
inline constexpr int duration = 10;
inline constexpr int window = 6;
inline constexpr double frequency = 9;

struct Plane {
    std::vector<double> ex, by;
    double flux = 0;
    explicit Plane(int samples)
      : ex(samples)
      , by(samples) {}
};

void analyze(Case const &problem, Plane &near, Plane &far, Result &result);
void validate(Case const &problem);

}    // namespace radiation::radio::detail
