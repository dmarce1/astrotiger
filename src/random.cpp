#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <stdexcept>

#include "random.hpp"

namespace {

// Advance one deterministic sequence across distributions. Restarting
// each engine at the same seed correlates draws from different helpers.
thread_local std::mt19937_64 rng(42);

std::array<double, 2> interior(double a, double b) {
    if (!(a < b && std::isfinite(a) && std::isfinite(b))) {
        throw std::invalid_argument("Expected increasing finite random bounds");
    }
    double const lower = std::nextafter(a, b);
    double const upper = std::nextafter(b, a);
    if (lower > upper) {
        throw std::invalid_argument("Random interval has no representable interior");
    }
    return {lower, upper};
}

void checkNormal(double mean, double stddev) {
    if (!(std::isfinite(mean) && stddev > 0 && std::isfinite(stddev))) {
        throw std::invalid_argument("Expected a finite mean and positive finite deviation");
    }
}

}    // namespace

double randomLogNormal(double const mean, double const stddev) {
    checkNormal(mean, stddev);
    std::lognormal_distribution<double> dist(mean, stddev);
    return dist(rng);
}

double random(double const a, double const b) {
    auto const [lower, upper] = interior(a, b);
    // A direct uniform distribution requires upper - lower to fit in double.
    return std::lerp(lower, upper, std::uniform_real_distribution<double>{}(rng));
}

double rand1(std::mt19937_64 &engine) {
    auto const [lower, upper] = interior(0., 1.);
    return std::lerp(lower, upper, std::uniform_real_distribution<double>{}(engine));
}

double rand1() {
    return rand1(rng);
}

double randomLog(double const a, double const b) {
    if (!(a > 0)) {
        throw std::invalid_argument("Expected positive logarithmic sampling range");
    }
    auto const [lower, upper] = interior(a, b);
    double const u = std::uniform_real_distribution<double>{}(rng);
    // Nearby bounds can have identical rounded logarithms. Interpolate the
    // relative change there and keep rounding of the inverse inside the bounds.
    double const width = upper - lower;
    double const value = width < lower ? lower + lower * std::expm1(u * std::log1p(width / lower)) :
                                        std::exp(std::lerp(std::log(lower), std::log(upper), u));
    return std::clamp(value, lower, upper);
}

double randomNormal(double const mean, double const stddev) {
    checkNormal(mean, stddev);
    std::normal_distribution<double> dist(mean, stddev);
    return dist(rng);
}

// Marsaglia (1972)
std::array<double, 3> randomUnitVector3D() {
    return randomUnitVector3D(rng);
}

std::array<double, 3> randomUnitVector3D(std::mt19937_64 &engine) {
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    double x1, x2, s;
    do {
        x1 = dist(engine);
        x2 = dist(engine);
        s = x1 * x1 + x2 * x2;
    } while (s >= 1.0 || s == 0.0);
    double const factor = std::sqrt(1 - s);
    return {2 * x1 * factor, 2 * x2 * factor, 1 - 2 * s};
}
