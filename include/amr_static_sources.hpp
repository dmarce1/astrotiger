// Native isolated comparison profiles on the physical AMR leaves.  See
// benchmark/literature_gravity.md for the references and normalizations.
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
#include <string_view>

#include "literature_gravity.hpp"
#include "smooth_gravity.hpp"

namespace problems::static_gravity {

class LiteratureSource {
    using Vec = self_gravity::Vec;
    using Field = self_gravity::Field;
    enum class Shape { binary, prism, spheroid };

    Shape shape_;
    bool single_ = false, smooth_ = false;
    double radius_;
    Vec axis_{1, 0, 0};
    Vec half_{};
    double offset_ = 0;

    // Tomida & Stone (2023), section 4.2. The oblique configuration
    // rotates both centers about the common center of mass.
    Vec relative(Vec x, int component) const {
        double const center = (component ? -2 : 1) * radius_;
        for (int d = 0; d < 3; ++d)
            x[d] -= center * axis_[d];
        return x;
    }

public:
    LiteratureSource(std::string_view label, double length) : radius_(length / 8) {
        constexpr std::string_view suffix = "_smooth";
        smooth_ = label.ends_with(suffix);
        if (smooth_) label.remove_suffix(suffix.size());
        if (label == "binary_potential" || label == "binary_potential_oblique" ||
            label == "binary_potential_single") {
            shape_ = Shape::binary;
            single_ = label == "binary_potential_single";
            if (label == "binary_potential_oblique")
                axis_ = {1. / 3, 2. / 3, 2. / 3};
        } else if (!smooth_ && (label == "gravity_prism" || label == "gravity_prism_cube" ||
            label == "gravity_prism_translated")) {
            shape_ = Shape::prism;
            half_ = {radius_, label == "gravity_prism_cube" ? radius_ : 2 * radius_, radius_};
            if (label == "gravity_prism_translated")
                offset_ = 2 * radius_;
        } else if (label == "maclaurin_spheroid") {
            shape_ = Shape::spheroid;
            double const a = 0.375 * length;
            half_ = {a, a, a * std::sqrt(1 - 0.9 * 0.9)};
        } else {
            throw std::invalid_argument("Unknown isolated literature source");
        }
    }

    Vec const &axis() const {
        return axis_;
    }

    bool single() const {
        return single_;
    }

    // Normalize sampled binary components separately over the physical leaves.
    // As in the smooth gravity benchmark, sample tapered density at centers.
    std::array<double, 2> density(Vec const &x, double h) const {
        if (shape_ == Shape::binary) {
            auto const weight = [&](Vec const &r) {
                return smooth_ ? self_gravity::taper(self_gravity::norm2(r) / (radius_ * radius_)) :
                                 self_gravity::fraction(r, h, radius_, radius_);
            };
            return {weight(relative(x, 0)), single_ ? 0 : weight(relative(x, 1))};
        }
        if (shape_ == Shape::spheroid)
            return {smooth_ ? self_gravity::ferrersDensity(x, half_[0], half_[2]) :
                              self_gravity::fraction(x, h, half_[0], half_[2]), 0};
        // All prism faces coincide with cell faces at both resolutions.
        bool const inside = std::abs(x[0] - offset_) < half_[0] && std::abs(x[1]) < half_[1] &&
            std::abs(x[2]) < half_[2];
        return {inside ? 1. : 0., 0};
    }

    Field exact(Vec x) const {
        if (shape_ == Shape::spheroid)
            return smooth_ ? self_gravity::ferrers(x, half_[0], half_[2]) :
                             self_gravity::spheroid(x, half_[0], half_[2]);
        if (shape_ == Shape::prism) {
            x[0] -= offset_;
            return self_gravity::prism(x, half_);
        }
        auto const field = [&](Vec const &r, double mass) {
            return smooth_ ? self_gravity::smoothSphere(r, radius_, mass) :
                             self_gravity::sphere(r, radius_, mass);
        };
        Field a = field(relative(x, 0), 2);
        if (!single_) {
            Field const b = field(relative(x, 1), 1);
            a.phi += b.phi;
            for (int d = 0; d < 3; ++d)
                a.g[d] += b.g[d];
        }
        return a;
    }
};

}    // namespace problems::static_gravity
