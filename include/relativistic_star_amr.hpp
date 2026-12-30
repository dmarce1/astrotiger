#pragma once

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <type_traits>

#include "relativistic_amr.hpp"
#include "rotating_star.hpp"

namespace amr::relativistic {

// Same cold polytrope, rotation law and magnetic seed as the uniform
// stellar benchmarks. Only the unmagnetized solution is stationary.
template <class Model>
class Star {
    static constexpr bool magnetic = std::is_same_v<Model, grmhd::Coupled>;
    tov::Profile star_;
    std::optional<tov::RotatingStar> rotating_;
    std::optional<tov::PoloidalSeed> seed_;
    double half_;

public:
    explicit Star(double length, std::optional<double> omega = {}) : half_(0.5 * length) {
        if constexpr (magnetic) {
            if (omega) throw std::invalid_argument("Magnetized rotating AMR data unavailable");
            seed_.emplace(star_);
        } else if (omega) rotating_.emplace(*omega);
        if (!(half_ > (rotating_ ? rotating_->equilibrium().equator : star_.radius())))
            throw std::invalid_argument("Relativistic AMR box must enclose the star");
    }

    typename Model::State sample(std::array<double, 3> x, bool initial, double perturb = 0) const {
        for (auto &z : x) z -= half_;
        auto const data = rotating_ ? rotating_->sample(x) : tov::RotatingSample{star_.sample(x), {}};
        auto const &g = data.geometry;
        double const pressure = data.pressure * (initial ? 1 + perturb : 1);
        if constexpr (magnetic) {
            auto const b = initial ? seed_->field(x, data) : valencia::Vector{};
            return {g, grmhd::fromPrimitive(g, {data.rho, {}, pressure, b, 0}, star_.eos())};
        } else {
            return {g, valencia::fromPrimitive(g, {data.rho, data.velocity, pressure}, star_.eos())};
        }
    }
    static typename Model::Parameters parameters() {
        return {.gamma = tov::gamma, .atmosphere = {1.e-10, 1.e-18}};
    }
};

} // namespace amr::relativistic
