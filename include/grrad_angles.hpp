#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace grrad {

using Vec = std::array<double, 3>;

// Angular directions, weights and moments live in a local orthonormal frame.
// Weights integrate dOmega/(4 pi), so the average intensity is the energy.
class Angles {
public:
    Angles(int degree, bool pn, int latitudes = 16);

    int degree() const {
        return degree_;
    }
    bool pn() const {
        return pn_;
    }
    std::size_t fields() const {
        return (degree_ + 1) * (degree_ + 1);
    }
    std::size_t size() const {
        return 2 * half_;
    }

    // One hemisphere, followed by the antipodal samples in the same order.
    Vec direction(std::size_t q) const {
        bool const opposite = q >= half_;
        if (opposite) {
            q -= half_;
        }
        auto const& row = rows_[q / ring_.size()];
        auto const& p = ring_[q % ring_.size()];
        double const r = opposite ? -row.radius : row.radius;
        return {r * p[0], r * p[1], opposite ? -row.z : row.z};
    }
    double weight(std::size_t q) const {
        return rows_[(q >= half_ ? q - half_ : q) / ring_.size()].weight;
    }

    // Contract the Cartesian gradients with the (tangent) angular velocity.
    // Pass an empty gradient span when only the basis values are needed.
    void basis(Vec const& n, std::span<double> values, std::span<Vec> gradients = {}) const;

    // A delta distribution may lie between ordinates. Integrate its weight
    // u[0] directly at the returned direction in this case.
    std::optional<Vec> beam(std::span<double const> u) const;

    // Recover undensitized intensities in a disjoint buffer. An entropy state
    // outside the discrete realizability domain raises a domain error.
    void reconstruct(std::span<double const> u, std::span<double> intensity) const;

private:
    struct Latitude {
        double z, radius, weight;
    };
    int degree_;
    bool pn_;
    std::size_t half_;
    std::vector<Latitude> rows_;
    std::vector<std::array<double, 2>> ring_, legendre_;
};

}    // namespace grrad
