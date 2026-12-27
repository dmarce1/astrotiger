#pragma once

#include <array>
#include <cstddef>
#include <span>
#include <vector>

#include "grrad_transport.hpp"

namespace grrad {

// Periodic, nodal strong form on a tensor product grid. Each spatial
// direction may be collapsed to one node. Elements are x fastest, then
// within each element the nodes are x fastest. Each node holds all bands
// in Transport's densitized layout. The stage operator uses only one point
// of closure and flux scratch per worker, irrespective of the grid size.
class Nodal {
public:
    // orders[d] = 1..4 Lobatto points. One selects the FV operator.
    Nodal(Transport &transport, Shape cells, Shape orders, Vec const &width);
    std::size_t size() const { return points; }
    Vec position(std::size_t point) const;
    double volume(std::size_t point) const;

    // Geometry and material sample either one value or one per point at
    // the stage time. Returns a conservative timestep estimate for spatial
    // transport only. Explicit material and frequency rates also bound dt.
    double rhs(std::span<fo_ccz4::State const> geometry, std::span<double const> u,
        std::span<double> rate, std::span<Material const> matter = {},
        std::span<radiation::FrequencyGroup const> groups = {}, std::span<State> gasGain = {},
        std::span<Moments> stress = {});

private:
    friend class Parallel;
    struct Rule {
        std::array<double, 4> x{}, w{};
        std::array<std::array<double, 4>, 4> d{};
    };
    Transport &tr;
    Shape cells, orders, stride, step;
    Vec width;
    std::size_t nodes = 1, points = 1;
    std::array<Rule, 3> rules;
    std::vector<double> flux, local, red, blue, transfer;

    static Rule rule(std::size_t n);
};

} // namespace grrad
